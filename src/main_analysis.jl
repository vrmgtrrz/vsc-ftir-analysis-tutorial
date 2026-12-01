using DataFrames
using LsqFit

"""
    select_range(df::DataFrame; mode::Symbol=:cropped, range::Tuple{Float64,Float64}=(1900.0, 2200.0))

Returns either the cropped wavenumber window (`mode = :cropped`)
or the full spectrum (`mode = :full`) with original Absorbance / %T amplitudes untouched.
"""
function select_range(df::DataFrame; mode::Symbol=:cropped, range::Tuple{Float64,Float64}=(1900.0, 2200.0))
    if mode == :full
        return copy(df)
    elseif mode == :cropped
        wmin, wmax = minmax(range[1], range[2])
        return filter(row -> wmin <= row.wavenumber <= wmax, df)
    else
        error("Unknown range mode: $mode. Use :cropped or :full.")
    end
end

"""
    find_spectral_peaks(df::DataFrame; min_prominence::Float64=0.1) -> DataFrame

Detects local maxima above `min_prominence` and estimates initial FWHM via linear
interpolation at half-prominence.
"""
function find_spectral_peaks(df::DataFrame; min_prominence::Float64=0.1)
    wn = df.wavenumber
    y = df.value
    n = length(y)

    results = DataFrame(
        wavenumber = Float64[],
        amplitude  = Float64[],
        prominence = Float64[],
        fwhm       = Float64[]
    )

    for i in 2:(n - 1)
        if y[i] > y[i - 1] && y[i] >= y[i + 1]
            left_min = y[i]
            for j in (i - 1):-1:1
                left_min = min(left_min, y[j])
                y[j] > y[i] && break
            end

            right_min = y[i]
            for j in (i + 1):n
                right_min = min(right_min, y[j])
                y[j] > y[i] && break
            end

            ref_base = max(left_min, right_min)
            prom = y[i] - ref_base
            prom < min_prominence && continue

            half_h = ref_base + 0.5 * prom

            w_left = wn[1]
            for j in i:-1:2
                if y[j - 1] <= half_h <= y[j]
                    frac = (half_h - y[j - 1]) / (y[j] - y[j - 1])
                    w_left = wn[j - 1] + frac * (wn[j] - wn[j - 1])
                    break
                end
            end

            w_right = wn[end]
            for j in i:(n - 1)
                if y[j + 1] <= half_h <= y[j]
                    frac = (half_h - y[j + 1]) / (y[j] - y[j + 1])
                    w_right = wn[j + 1] + frac * (wn[j] - wn[j + 1])
                    break
                end
            end

            push!(results, (wn[i], y[i], prom, abs(w_right - w_left)))
        end
    end

    return results
end

# 4-parameter lineshape models: p = [y0, A, w0, fwhm]
lorentzian_model(w, p) = @. p[1] + p[2] * ((0.5 * p[4])^2) / ((w - p[3])^2 + (0.5 * p[4])^2)
gaussian_model(w, p)   = @. p[1] + p[2] * exp(-4.0 * log(2.0) * ((w - p[3]) / p[4])^2)

"""
    fit_single_peak(wn::AbstractVector, y::AbstractVector, w0_init::Float64, amp_init::Float64, fwhm_init::Float64;
                    shape::Symbol=:lorentzian, window_mult::Float64=2.5)

Fits a local peak window around `w0_init` with a `:lorentzian` or `:gaussian` lineshape
using `LsqFit.curve_fit`.
"""
function fit_single_peak(
    wn::AbstractVector,
    y::AbstractVector,
    w0_init::Float64,
    amp_init::Float64,
    fwhm_init::Float64;
    shape::Symbol = :lorentzian,
    window_mult::Float64 = 3.5
)
    fwhm0 = fwhm_init > 0.5 ? fwhm_init : 15.0
    half_win = clamp(window_mult * fwhm0, 20.0, 90.0)

    mask = abs.(wn .- w0_init) .<= half_win
    if count(mask) < 6
        mask = abs.(wn .- w0_init) .<= 120.0
    end

    x_sub = Float64.(wn[mask])
    y_sub = Float64.(y[mask])

    y0_init = minimum(y_sub)
    A_init  = max(amp_init - y0_init, 1e-3)
    wmin, wmax = extrema(x_sub)

    p0    = [y0_init, A_init, clamp(w0_init, wmin + 1e-3, wmax - 1e-3), clamp(fwhm0, 0.5, 150.0)]
    lower = [-Inf, 0.0, wmin, 0.2]
    upper = [Inf, Inf, wmax, 200.0]

    model = if shape == :lorentzian
        lorentzian_model
    elseif shape == :gaussian
        gaussian_model
    else
        error("Unsupported lineshape: $shape. Use :lorentzian or :gaussian.")
    end

    fit = curve_fit(model, x_sub, y_sub, p0; lower = lower, upper = upper)
    p = coef(fit)

    rmse = sqrt(sum(abs2, fit.resid) / max(length(x_sub) - 4, 1))
    w_grid = collect(range(wmin, wmax, length = 250))
    y_grid = model(w_grid, p)

    return (
        shape    = shape,
        y0       = p[1],
        A        = p[2],
        w0       = p[3],
        fwhm     = p[4],
        peak_val = p[1] + p[2],
        rmse     = rmse,
        w_fit    = w_grid,
        y_fit    = y_grid
    )
end

"""
    fit_coupled_dispersion(pol_df::DataFrame, w0::Float64)

Fits the coupled two-oscillator dispersion model to measured (θ, ω_LP, ω_UP).
"""
function fit_coupled_dispersion(pol_df::DataFrame, w0::Float64)
    valid = filter(r -> !ismissing(r.w_LP) && !ismissing(r.w_UP), pol_df)
    θ_deg = Float64.(valid.angle_deg)
    w_lp_obs = Float64.(valid.w_LP)
    w_up_obs = Float64.(valid.w_UP)

    w_cav_emp = w_lp_obs .+ w_up_obs .- w0
    diff_emp  = w_up_obs .- w_lp_obs

    cav_fn(th, wc0, neff) = wc0 / sqrt(1.0 - (sind(th) / neff)^2)
    lp_fn(th, wc0, neff, omR) = begin
        wc = cav_fn(th, wc0, neff)
        0.5 * (w0 + wc) - 0.5 * sqrt((wc - w0)^2 + omR^2)
    end
    up_fn(th, wc0, neff, omR) = begin
        wc = cav_fn(th, wc0, neff)
        0.5 * (w0 + wc) + 0.5 * sqrt((wc - w0)^2 + omR^2)
    end

    best_err  = Inf
    best_wc0  = w_cav_emp[1]
    best_neff = 2.0
    best_omR  = minimum(diff_emp)

    for neff in 1.1:0.001:4.0
        s_term = [1.0 / sqrt(1.0 - (sind(th) / neff)^2) for th in θ_deg]
        wc0 = sum(w_cav_emp .* s_term) / sum(s_term .^ 2)
        wc = wc0 .* s_term
        om2 = sum(diff_emp .^ 2 .- (wc .- w0) .^ 2) / length(θ_deg)
        om2 <= 0 && continue
        omR = sqrt(om2)

        lp_pred = 0.5 .* (w0 .+ wc) .- 0.5 .* sqrt.((wc .- w0) .^ 2 .+ om2)
        up_pred = 0.5 .* (w0 .+ wc) .+ 0.5 .* sqrt.((wc .- w0) .^ 2 .+ om2)
        err = sum((lp_pred .- w_lp_obs) .^ 2 .+ (up_pred .- w_up_obs) .^ 2)

        if err < best_err
            best_err  = err
            best_wc0  = wc0
            best_neff = neff
            best_omR  = omR
        end
    end

    ratio = best_wc0 / w0
    arg = ratio < 1.0 ? best_neff * sqrt(1.0 - ratio^2) : NaN
    θ_cross = (!isnan(arg) && arg <= 1.0) ? asind(arg) : NaN

    return (
        angles_deg = θ_deg,
        wc0        = best_wc0,
        n_eff      = best_neff,
        omega_R    = best_omR,
        theta_zero = θ_cross,
        eval_cav   = th -> cav_fn(th, best_wc0, best_neff),
        eval_lp    = th -> lp_fn(th, best_wc0, best_neff, best_omR),
        eval_up    = th -> up_fn(th, best_wc0, best_neff, best_omR)
    )
end

"""
    analyze_vsc(spectra::Vector{FTIRSpectrum}; mode::Symbol=:cropped, range::Tuple{Float64,Float64}=(1900.0, 2200.0), bare_shape::Symbol=:auto)
"""
function analyze_vsc(
    spectra::Vector{FTIRSpectrum};
    mode::Symbol = :cropped,
    range::Tuple{Float64,Float64} = (1900.0, 2200.0),
    bare_shape::Symbol = :auto
)
    bare_specs    = filter(s -> classify_role(s) == :bare, spectra)
    cavity_specs  = filter(s -> classify_role(s) == :cavity, spectra)
    coupled_specs = sort(filter(s -> classify_role(s) == :coupled, spectra), by = s -> something(s.angle_deg, 0.0))

    # 1. Bare sample analysis + lineshape fit
    bare_summary = DataFrame(
        sample    = String[],
        w0        = Float64[],
        max_abs   = Float64[],
        fwhm_est  = Float64[],
        fwhm_fit  = Float64[],
        lineshape = Symbol[]
    )
    bare_fits = NamedTuple[]

    for s in bare_specs
        df_sub = select_range(s.data; mode=mode, range=range)
        peaks = find_spectral_peaks(df_sub; min_prominence=0.05)
        if nrow(peaks) > 0
            best = peaks[argmax(peaks.amplitude), :]
            fit_res = if bare_shape == :auto
                f_lor = fit_single_peak(df_sub.wavenumber, df_sub.value, best.wavenumber, best.amplitude, best.fwhm; shape=:lorentzian)
                f_gau = fit_single_peak(df_sub.wavenumber, df_sub.value, best.wavenumber, best.amplitude, best.fwhm; shape=:gaussian)
                f_lor.rmse <= f_gau.rmse ? f_lor : f_gau
            else
                fit_single_peak(df_sub.wavenumber, df_sub.value, best.wavenumber, best.amplitude, best.fwhm; shape=bare_shape)
            end

            push!(bare_fits, fit_res)
            push!(bare_summary, (s.sample, fit_res.w0, fit_res.peak_val, best.fwhm, fit_res.fwhm, fit_res.shape))
        end
    end

    w0_ref = nrow(bare_summary) > 0 ? bare_summary.w0[1] : 2055.0

    # 2. Solvent-only cavity analysis + Lorentzian mode fits
    cavity_summary = DataFrame(
        sample    = String[],
        spacer_um = Union{Float64,Missing}[],
        angle_deg = Union{Float64,Missing}[],
        w_cav     = Float64[],
        trans_pct = Float64[],
        fwhm_est  = Float64[],
        fwhm_fit  = Float64[],
        q_factor  = Float64[]
    )
    cavity_fits = NamedTuple[]

    for s in cavity_specs
        df_sub = select_range(s.data; mode=mode, range=range)
        peaks = find_spectral_peaks(df_sub; min_prominence=0.5)
        for p in eachrow(peaks)
            fit_res = fit_single_peak(df_sub.wavenumber, df_sub.value, p.wavenumber, p.amplitude, p.fwhm; shape=:lorentzian)
            q_val = fit_res.fwhm > 0 ? fit_res.w0 / fit_res.fwhm : NaN
            push!(cavity_fits, merge(fit_res, (sample = s.sample, spacer_um = s.spacer_um, q_factor = q_val)))
            push!(cavity_summary, (
                s.sample,
                something(s.spacer_um, missing),
                something(s.angle_deg, missing),
                fit_res.w0,
                fit_res.peak_val,
                p.fwhm,
                fit_res.fwhm,
                q_val
            ))
        end
    end

    # 3. Coupled system polariton tracking (excludes adjacent m ± 1 cavity modes)
    polariton_summary = DataFrame(
        angle_deg = Float64[],
        w_LP      = Union{Float64, Missing}[],
        T_LP      = Union{Float64, Missing}[],
        w_UP      = Union{Float64, Missing}[],
        T_UP      = Union{Float64, Missing}[],
        splitting = Union{Float64, Missing}[]
    )

    for s in coupled_specs
        df_sub = select_range(s.data; mode=mode, range=range)
        # Low prominence threshold catches weak polariton branches at large detuning
        peaks = find_spectral_peaks(df_sub; min_prominence=0.005)

        # Bound search window well inside half the cavity FSR to avoid m ± 1 modes
        max_shift = isnothing(s.spacer_um) ? 75.0 : min(75.0, 0.30 * (1e4 / (2.0 * 1.45 * s.spacer_um)))

        lp_candidates = filter(r -> (w0_ref - max_shift) <= r.wavenumber < (w0_ref - 3.0), peaks)
        up_candidates = filter(r -> (w0_ref + 3.0) < r.wavenumber <= (w0_ref + max_shift), peaks)

        # Pick the polariton branch closest to ω₀ rather than the globally tallest peak
        lp_row = nrow(lp_candidates) > 0 ? lp_candidates[argmin(abs.(lp_candidates.wavenumber .- w0_ref)), :] : nothing
        up_row = nrow(up_candidates) > 0 ? up_candidates[argmin(abs.(up_candidates.wavenumber .- w0_ref)), :] : nothing

        w_lp = isnothing(lp_row) ? missing : lp_row.wavenumber
        t_lp = isnothing(lp_row) ? missing : lp_row.amplitude
        w_up = isnothing(up_row) ? missing : up_row.wavenumber
        t_up = isnothing(up_row) ? missing : up_row.amplitude
        omega = (!ismissing(w_lp) && !ismissing(w_up)) ? (w_up - w_lp) : missing

        push!(polariton_summary, (something(s.angle_deg, 0.0), w_lp, t_lp, w_up, t_up, omega))
    end

    # 4. Fit coupled polariton & cavity dispersion curves
    disp_fit = fit_coupled_dispersion(polariton_summary, w0_ref)

    return (
        bare        = bare_summary,
        bare_fits   = bare_fits,
        cavity      = cavity_summary,
        cavity_fits = cavity_fits,
        polaritons  = polariton_summary,
        disp_fit    = disp_fit
    )
end