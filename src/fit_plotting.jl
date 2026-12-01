using GLMakie
using DataFrames

"""
    plot_fit_diagnostics(spectra::Vector{FTIRSpectrum}; crop_range::Tuple{Float64,Float64}=(1990.0, 2150.0))

Launches a 6-panel GLMakie figure (3 spectra on top, 3 aligned residual plots on bottom)
over `crop_range` (default 1990–2200 cm⁻¹) comparing:
  1. Bare sample absorbance + Gaussian fit
  2. Bare sample absorbance + Lorentzian fit
  3. Solvent-only cavity transmittance + Lorentzian fit(s)
"""
function plot_fit_diagnostics(
    spectra::Vector{FTIRSpectrum};
    crop_range::Tuple{Float64,Float64} = (1950.0, 2150.0)
)

    bare_specs    = filter(s -> classify_role(s) == :bare, spectra)
    cavity_specs  = filter(s -> classify_role(s) == :cavity, spectra)
    coupled_specs = filter(s -> classify_role(s) == :coupled, spectra)

    isempty(bare_specs)   && error("No bare sample (:Abs) spectrum found.")
    isempty(cavity_specs) && error("No solvent cavity (:Trans) spectrum found.")

    bare_spec = first(bare_specs)

    # Match solvent cavity spacer to coupled cavity if present
    cav_spec = if !isempty(coupled_specs)
        target_spacer = first(coupled_specs).spacer_um
        matched = filter(s -> s.spacer_um == target_spacer, cavity_specs)
        isempty(matched) ? first(cavity_specs) : first(matched)
    else
        first(cavity_specs)
    end

    wmin, wmax = minmax(crop_range[1], crop_range[2])

    # --- 1. Fit Bare Sample (Gaussian & Lorentzian) ---
    df_bare = select_range(bare_spec.data; mode = :cropped, range = (wmin, wmax))
    bare_peaks = find_spectral_peaks(df_bare; min_prominence = 0.05)
    isempty(bare_peaks) && error("No bare sample peak detected in $(wmin)–$(wmax) cm⁻¹.")
    best_bare = bare_peaks[argmax(bare_peaks.amplitude), :]

    fit_gau = fit_single_peak(df_bare.wavenumber, df_bare.value,
        best_bare.wavenumber, best_bare.amplitude, best_bare.fwhm; shape = :gaussian)
    fit_lor = fit_single_peak(df_bare.wavenumber, df_bare.value,
        best_bare.wavenumber, best_bare.amplitude, best_bare.fwhm; shape = :lorentzian)

    wn_bare  = Float64.(df_bare.wavenumber)
    y_bare   = Float64.(df_bare.value)
    yg_curve = gaussian_model(wn_bare, [fit_gau.y0, fit_gau.A, fit_gau.w0, fit_gau.fwhm])
    yl_curve = lorentzian_model(wn_bare, [fit_lor.y0, fit_lor.A, fit_lor.w0, fit_lor.fwhm])

    res_gau  = y_bare .- yg_curve
    res_lor  = y_bare .- yl_curve
    rmse_gau = sqrt(sum(abs2, res_gau) / length(res_gau))
    rmse_lor = sqrt(sum(abs2, res_lor) / length(res_lor))

    # --- 2. Fit Solvent Cavity Mode(s) (Lorentzian) ---
    df_cav = select_range(cav_spec.data; mode = :cropped, range = (wmin, wmax))
    cav_peaks = find_spectral_peaks(df_cav; min_prominence = 0.5)
    isempty(cav_peaks) && error("No solvent cavity mode detected in $(wmin)–$(wmax) cm⁻¹.")

    wn_cav = Float64.(df_cav.wavenumber)
    y_cav  = Float64.(df_cav.value)

    cav_mode_fits = [
        fit_single_peak(wn_cav, y_cav, p.wavenumber, p.amplitude, p.fwhm; shape = :lorentzian)
        for p in eachrow(cav_peaks)
    ]

    # Combine fitted Lorentzian components above shared baseline across [wmin, wmax]
    y0_cav = sum(f.y0 for f in cav_mode_fits) / length(cav_mode_fits)
    yc_curve = fill(y0_cav, length(wn_cav))
    for f in cav_mode_fits
        yc_curve .+= lorentzian_model(wn_cav, [0.0, f.A, f.w0, f.fwhm])
    end
    res_cav  = y_cav .- yc_curve
    rmse_cav = sqrt(sum(abs2, res_cav) / length(res_cav))

    # --- Build 6-Panel Figure ---
    fig = Figure(size = (1440, 740), fontsize = 13)
    grid = fig[1, 1] = GridLayout()

    # Upper 3 panels (Fits)
    ax_g = Axis(grid[1, 1],
        title = "Bare Sample — Gaussian Fit\n($(format_sample_label(bare_spec.sample)))",
        ylabel = "Absorbance (a.u.)",
        xticklabelsvisible = false
    )
    ax_l = Axis(grid[1, 2],
        title = "Bare Sample — Lorentzian Fit\n($(format_sample_label(bare_spec.sample)))",
        ylabel = "Absorbance (a.u.)",
        xticklabelsvisible = false
    )
    ax_c = Axis(grid[1, 3],
        title = "Solvent Cavity — Lorentzian Fit\n($(format_sample_label(cav_spec.sample; is_solvent = true)), $(cav_spec.spacer_um) μm spacer)",
        ylabel = "Transmittance (%T)",
        xticklabelsvisible = false
    )

    # Lower 3 panels (Residuals)
    ax_rg = Axis(grid[2, 1],
        xlabel = "Wavenumber (cm⁻¹)",
        ylabel = "Residual (Data − Fit)"
    )
    ax_rl = Axis(grid[2, 2],
        xlabel = "Wavenumber (cm⁻¹)",
        ylabel = "Residual (Data − Fit)"
    )
    ax_rc = Axis(grid[2, 3],
        xlabel = "Wavenumber (cm⁻¹)",
        ylabel = "Residual (Data − Fit)"
    )

    # Enforce equal 1/3 widths for the 3 columns and 72%/28% vertical split
    colsize!(fig.layout, 1, Relative(1.0))
    colsize!(grid, 1, Relative(1/3))
    colsize!(grid, 2, Relative(1/3))
    colsize!(grid, 3, Relative(1/3))
    rowsize!(grid, 1, Relative(0.72))
    rowsize!(grid, 2, Relative(0.28))
    rowgap!(grid, 10)
    colgap!(grid, 18)

    for (ax_top, ax_bot) in ((ax_g, ax_rg), (ax_l, ax_rl), (ax_c, ax_rc))
        linkxaxes!(ax_top, ax_bot)
        xlims!(ax_top, wmin, wmax)
        xlims!(ax_bot, wmin, wmax)
    end

    # Helper to set headroom on upper panels and symmetric zero-centered limits on residuals
    function style_pair!(ax_top, ax_bot, y_data, y_fit, res_vec)
        ymax = max(maximum(y_data), maximum(y_fit))
        ymin = min(0.0, minimum(y_data), minimum(y_fit))
        ypad = ymax > 0 ? ymax / 0.88 : 1.0
        ylims!(ax_top, ymin - 0.03 * ypad, ypad)

        rmax = max(maximum(abs, res_vec), 1e-4)
        ylims!(ax_bot, -1.25 * rmax, 1.25 * rmax)
    end

    # --- Panel 1: Bare Gaussian ---
    lines!(ax_g, wn_bare, y_bare, color = :firebrick, linewidth = 2.0, label = "Data")
    lines!(ax_g, wn_bare, yg_curve, color = :black, linestyle = :dash, linewidth = 2.0, label = "Gaussian Fit")
    axislegend(ax_g, position = :lt, labelsize = 11, padding = (6, 6, 3, 3))
    text!(ax_g, wmax - 4.0, maximum(y_bare) * 0.96,
        text = "ω₀ = $(round(fit_gau.w0, digits=1)) cm⁻¹\nFWHM = $(round(fit_gau.fwhm, digits=1)) cm⁻¹\nRMSE = $(round(rmse_gau, digits=4))",
        align = (:right, :top), fontsize = 12, font = :bold, color = :gray20
    )

    hlines!(ax_rg, [0.0], color = :gray40, linestyle = :dash, linewidth = 1.2)
    lines!(ax_rg, wn_bare, res_gau, color = :firebrick, linewidth = 1.6)
    style_pair!(ax_g, ax_rg, y_bare, yg_curve, res_gau)

    # --- Panel 2: Bare Lorentzian ---
    lines!(ax_l, wn_bare, y_bare, color = :firebrick, linewidth = 2.0, label = "Data")
    lines!(ax_l, wn_bare, yl_curve, color = :black, linestyle = :dash, linewidth = 2.0, label = "Lorentzian Fit")
    axislegend(ax_l, position = :lt, labelsize = 11, padding = (6, 6, 3, 3))
    text!(ax_l, wmax - 4.0, maximum(y_bare) * 0.96,
        text = "ω₀ = $(round(fit_lor.w0, digits=1)) cm⁻¹\nFWHM = $(round(fit_lor.fwhm, digits=1)) cm⁻¹\nRMSE = $(round(rmse_lor, digits=4))",
        align = (:right, :top), fontsize = 12, font = :bold, color = :gray20
    )

    hlines!(ax_rl, [0.0], color = :gray40, linestyle = :dash, linewidth = 1.2)
    lines!(ax_rl, wn_bare, res_lor, color = :firebrick, linewidth = 1.6)
    style_pair!(ax_l, ax_rl, y_bare, yl_curve, res_lor)

    # Link Gaussian and Lorentzian bare residual y-axes on a shared scale
    linkyaxes!(ax_rg, ax_rl)
    rmax_bare = max(maximum(abs, res_gau), maximum(abs, res_lor), 1e-4)
    ylims!(ax_rg, -1.25 * rmax_bare, 1.25 * rmax_bare)
    linkyaxes!(ax_g, ax_l)

    # --- Panel 3: Solvent Cavity Lorentzian ---
    lines!(ax_c, wn_cav, y_cav, color = :steelblue, linewidth = 2.0, label = "Data")
    lines!(ax_c, wn_cav, yc_curve, color = :black, linestyle = :dash, linewidth = 2.0, label = "Lorentzian Fit")
    axislegend(ax_c, position = :lt, labelsize = 11, padding = (6, 6, 3, 3))

    mode_lines = [
        "Mode $(i): ω = $(round(f.w0, digits=1)) cm⁻¹, FWHM = $(round(f.fwhm, digits=1)) cm⁻¹ (Q = $(round(f.w0 / f.fwhm, digits=0)))"
        for (i, f) in enumerate(cav_mode_fits)
    ]
    push!(mode_lines, "RMSE = $(round(rmse_cav, digits=4)) %T")

    text!(ax_c, wmin + 4.0, maximum(y_cav) * 0.76,
        text = join(mode_lines, "\n"),
        align = (:left, :top), fontsize = 11.5, font = :bold, color = :midnightblue
    )

    hlines!(ax_rc, [0.0], color = :gray40, linestyle = :dash, linewidth = 1.2)
    lines!(ax_rc, wn_cav, res_cav, color = :steelblue, linewidth = 1.6)
    style_pair!(ax_c, ax_rc, y_cav, yc_curve, res_cav)

    # --- Bottom Bar: Save PNG Button (tellwidth = false prevents column collapse) ---
    bar_gl = fig[2, 1] = GridLayout(halign = :right, tellwidth = false)
    rowsize!(fig.layout, 2, Auto())
    btn_save = Button(bar_gl[1, 1], label = "Save PNG")
    lbl_status = Label(bar_gl[1, 2], "", halign = :left, fontsize = 12, color = :gray35)

    on(btn_save.clicks) do _
        out_dir = normpath(joinpath(@__DIR__, "..", "output"))
        mkpath(out_dir)
        tag_str = !isempty(cavity_spec.remarks) ? cavity_spec.remarks : bare_spec.remarks
        set_tag = isempty(tag_str) ? "" : "_$(tag_str)"
        fname = "$(bare_spec.sample)_fit_residuals_$(Int(wmin))-$(Int(wmax))$(set_tag).png"
        out_path = joinpath(out_dir, fname)
        save(out_path, fig; px_per_unit = 2)
        lbl_status.text = "Saved: output/$(fname)"
    end

    DataInspector(fig)
    display(fig)
    return (
        fig      = fig,
        bare_gau = fit_gau,
        bare_lor = fit_lor,
        cav_lor  = cav_mode_fits,
        rmse     = (gaussian = rmse_gau, lorentzian = rmse_lor, cavity = rmse_cav)
    )
end