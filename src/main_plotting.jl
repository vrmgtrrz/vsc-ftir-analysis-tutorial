using GLMakie
using DataFrames

"""
    set_window_limits!(ax::Axis, wn::AbstractVector, val::AbstractVector, wmin::Real, wmax::Real)

Sets x-limits to [wmin, wmax] and scales y-limits strictly from the data inside
that window so the maximum visible peak reaches 90% of the vertical axis height.
"""
function set_window_limits!(ax::Axis, wn::AbstractVector, val::AbstractVector, wmin::Real, wmax::Real)
    mask = (wn .>= wmin) .& (wn .<= wmax)
    sub_val = any(mask) ? val[mask] : val
    ymax = maximum(sub_val)
    ymin = min(0.0, minimum(sub_val))
    ypad = ymax > 0 ? ymax / 0.9 : 1.0
    xlims!(ax, wmin, wmax)
    ylims!(ax, ymin - 0.03 * ypad, ypad)
    return ypad
end

"""
    plot_vsc_dashboard(spectra::Vector{FTIRSpectrum}, res; crop_range::Tuple{Float64,Float64}=(1900.0, 2200.0))
"""
function plot_vsc_dashboard(
    spectra::Vector{FTIRSpectrum},
    res;
    crop_range::Tuple{Float64,Float64} = (1900.0, 2200.0)
)
    bare_specs    = filter(s -> classify_role(s) == :bare, spectra)
    cavity_specs  = filter(s -> classify_role(s) == :cavity, spectra)
    coupled_specs = sort(filter(s -> classify_role(s) == :coupled, spectra), by = s -> something(s.angle_deg, 0.0))

    isempty(bare_specs)    && error("No bare sample (:Abs) spectrum found.")
    isempty(cavity_specs)  && error("No solvent cavity (:Trans) spectrum found.")
    isempty(coupled_specs) && error("No coupled cavity (:Trans) spectra found.")

    bare_spec = first(bare_specs)

    target_spacer = first(coupled_specs).spacer_um
    matched_cav = filter(s -> s.spacer_um == target_spacer, cavity_specs)
    cav_spec = isempty(matched_cav) ? first(cavity_specs) : first(matched_cav)

    w0_ref   = nrow(res.bare) > 0 ? res.bare.w0[1] : 2055.0
    pol_df   = res.polaritons
    disp_fit = res.disp_fit
    angles   = pol_df.angle_deg
    n_angles = length(coupled_specs)

    fig = Figure(size = (1320, 800), fontsize = 14)

    # --- Two-Column Grid Layout ---
    left_gl  = fig[1, 1] = GridLayout()
    right_gl = fig[1, 2] = GridLayout()
    colsize!(fig.layout, 1, Relative(0.55))
    colsize!(fig.layout, 2, Relative(0.45))
    colsize!(right_gl, 1, Relative(1.0))

    # --- Initialize Control Grid & Slider ---
    ctrl_gl = right_gl[2, 1] = GridLayout()
    rowsize!(right_gl, 1, Relative(0.75))
    rowsize!(right_gl, 2, Relative(0.25))
    colsize!(ctrl_gl, 1, Relative(1.0))

    sl_angle  = Slider(ctrl_gl[2, 1], range = 1:n_angles, startvalue = 1)
    angle_idx = sl_angle.value

    angle_label_txt = Observable("Highlighted Angle: $(Int(round(angles[1])))°")
    Label(ctrl_gl[1, 1], angle_label_txt, halign = :left, font = :bold)

    # --- Left Column: 3 Stacked Spectral Panels ---
    ax_bare = Axis(left_gl[1, 1],
        title = "Bare Sample: $(format_sample_label(bare_spec.sample))",
        ylabel = "Absorbance (a.u.)",
        xticklabelsvisible = false
    )
    ax_cav = Axis(left_gl[2, 1],
        title = "$(format_sample_label(cav_spec.sample; is_solvent = true)) ($(cav_spec.spacer_um) μm spacer)",
        ylabel = "Transmittance (%T)",
        xticklabelsvisible = false
    )
    coup_title = Observable("")
    ax_coup = Axis(left_gl[3, 1],
        title = coup_title,
        xlabel = "Wavenumber (cm⁻¹)",
        ylabel = "Transmittance (%T, offset)"
    )

    linkxaxes!(ax_bare, ax_cav, ax_coup)
    rowgap!(left_gl, 12)
    rowsize!(left_gl, 1, Relative(0.27))
    rowsize!(left_gl, 2, Relative(0.27))
    rowsize!(left_gl, 3, Relative(0.46))

    # Bare sample spectrum + fitted lineshape overlay
    lines!(ax_bare, bare_spec.data.wavenumber, bare_spec.data.value,
        color = :firebrick, linewidth = 2, label = "Data")

    bare_fit_text = "ωvib₀ = $(Integer(round(w0_ref, digits=0))) cm⁻¹"
    if hasproperty(res, :bare_fits) && !isempty(res.bare_fits)
        bf = first(res.bare_fits)
        shape_tag = bf.shape == :lorentzian ? "Lorentz" : "Gauss"
        lines!(ax_bare, bf.w_fit, bf.y_fit,
            color = :black, linestyle = :dash, linewidth = 1.6, label = "$(shape_tag) Fit")
        bare_fit_text = "ωvib₀ = $(Integer(round(bf.w0, digits=0))) cm⁻¹\nFWHM = $(Integer(round(bf.fwhm, digits=0))) cm⁻¹ ($(shape_tag))"
        axislegend(ax_bare, position = :lt, labelsize = 14, padding = (6, 6, 3, 3), nbanks = 1)
    end

    # Solvent cavity spectrum + Lorentzian mode fits overlay
    lines!(ax_cav, cav_spec.data.wavenumber, cav_spec.data.value,
        color = :steelblue, linewidth = 2, label = "Data")
    
    cav_mode_texts = Any[]

    if hasproperty(res, :cavity_fits) && !isempty(res.cavity_fits)
        matched_fits = filter(f -> f.sample == cav_spec.sample, res.cavity_fits)
        for (idx_f, cf) in enumerate(matched_fits)
            lbl_arg = idx_f == 1 ? (label = "Lorentz Fit",) : NamedTuple()
            lines!(ax_cav, cf.w_fit, cf.y_fit;
                color = :black, linestyle = :dash, linewidth = 1.5, lbl_arg...)

            # Annotate each fitted cavity mode with w_cav, FWHM, and Q-factor
            mode_txt = "ω = $(Integer(round(cf.w0, digits=0))) cm⁻¹\nFWHM = $(Integer(round(cf.fwhm, digits=0))) cm⁻¹\n(Q = $(Integer(round(cf.q_factor, digits=0))))"
            align_dir = cf.w0 > 0.5 * (crop_range[1] + crop_range[2]) ? (:right, :bottom) : (:left, :bottom)
            x_off     = align_dir[1] == :right ? -25 : 25
            t = text!(ax_cav, cf.w0, cf.peak_val * 0.7,
                text = mode_txt,
                align = align_dir,
                offset = (x_off, 0),
                fontsize = 14,
                font = :bold,
                color = :midnightblue
            )
            push!(cav_mode_texts, t)
        end
        axislegend(ax_cav, position = :rt, labelsize = 14, padding = (6, 6, 3, 3))
    end

    w0_label_pos = Observable(Point2f(w0_ref + 10.0, 1.0))
    bare_mode_text = text!(ax_bare, w0_label_pos,
    text = bare_fit_text,
    align = (:left, :top), fontsize = 14, font = :bold, color = :gray20
    )

    for ax in (ax_bare, ax_cav, ax_coup)
        vlines!(ax, [w0_ref], color = (:gray30, 0.75), linestyle = :dash, linewidth = 1.5)
    end

    # --- Waterfall Plot of All Angle-Resolved Coupled Spectra ---
    dy_offset = Observable(0.5)
    x_lbl_pos = Observable(crop_range[1] + 6.0)

    col_active   = to_color(:darkgreen)
    col_inactive = to_color((:gray40, 0.45))
    lbl_inactive = to_color(:gray45)

    trace_colors = [Observable(i == 1 ? col_active : col_inactive) for i in 1:n_angles]
    trace_widths = [Observable(i == 1 ? 2.8f0 : 1.3f0) for i in 1:n_angles]
    lbl_colors   = [Observable(i == 1 ? col_active : lbl_inactive) for i in 1:n_angles]
    lbl_sizes    = [Observable(i == 1 ? 13 : 11) for i in 1:n_angles]

    for (i, s) in enumerate(coupled_specs)
        y_shifted = @lift(s.data.value .+ (i - 1) * $dy_offset)
        lines!(ax_coup, s.data.wavenumber, y_shifted,
            color = trace_colors[i], linewidth = trace_widths[i])

        lbl_pt  = @lift(Point2f($x_lbl_pos, (i - 1) * $dy_offset + 0.12 * $dy_offset))
        ang_txt = "$(Int(round(angles[i])))°"

        text!(ax_coup, lbl_pt,
            text = ang_txt,
            align = (:left, :bottom),
            fontsize = lbl_sizes[i],
            color = lbl_colors[i],
            font = :bold
        )
    end

    lp_pt = Observable(Point2f[])
    up_pt = Observable(Point2f[])

    scatter!(ax_coup, lp_pt, color = :dodgerblue, markersize = 11, label = "LP")
    scatter!(ax_coup, up_pt, color = :darkorange, markersize = 11, label = "UP")
    axislegend(ax_coup, position = :rt, nbanks = 2, labelsize = 14, padding = (8, 8, 5, 5))

    # --- Right Column (Top): Polariton & Cavity Dispersion ---
    θ_min, θ_max = extrema(angles)
    angle_ticks = (angles, string.(Int.(round.(angles))))

    ax_disp = Axis(right_gl[1, 1],
        title = "Polariton Dispersion",
        xlabel = "Incidence Angle θ (deg)",
        ylabel = "Wavenumber (cm⁻¹)",
        xautolimitmargin = (0.06, 0.06),
        yautolimitmargin = (0.08, 0.22),
        xticks = angle_ticks,
    )

    valid_lp = filter(r -> !ismissing(r.w_LP), pol_df)
    valid_up = filter(r -> !ismissing(r.w_UP), pol_df)
    θ_fine   = range(θ_min, θ_max, length = 200)

    # 1. Bare molecular resonance & fitted uncoupled cavity mode
    hlines!(ax_disp, [w0_ref], color = (:firebrick, 0.8), linestyle = :dash, linewidth = 1.8)
    text!(ax_disp, θ_max, w0_ref,
        text = "ωvib₀ = $(Integer(round(w0_ref, digits=0))) cm⁻¹",
        align = (:right, :bottom), offset = (0, 4),
        fontsize = 18, font = :bold, color = :firebrick
    )
    lines!(ax_disp, θ_fine, disp_fit.eval_cav.(θ_fine),
        color = (:steelblue, 0.9), linestyle = :dashdot, linewidth = 2.0)
    text!(ax_disp, θ_min, disp_fit.eval_cav(θ_min),
        text = "ωcav₀ = $(Integer(round(disp_fit.wc0, digits=0))) cm⁻¹",
        align = (:left, :top), offset = (2, -5),
        fontsize = 18, font = :bold, color = :steelblue
    )

    # 2. Fitted LP & UP dispersion curves
    lines!(ax_disp, θ_fine, disp_fit.eval_up.(θ_fine),
        color = :darkorange, linewidth = 2.2, label = "UP Fit")
    lines!(ax_disp, θ_fine, disp_fit.eval_lp.(θ_fine),
        color = :dodgerblue, linewidth = 2.2, label = "LP Fit")

    # 3. Measured LP & UP peak positions (scatter only)
    scatter!(ax_disp, valid_up.angle_deg, Float64.(valid_up.w_UP),
        color = :darkorange, markersize = 10, label = "UP Data")
    scatter!(ax_disp, valid_lp.angle_deg, Float64.(valid_lp.w_LP),
        color = :dodgerblue, markersize = 10, label = "LP Data")

    # 4. Vertical line at zero-detuning crossing (true Rabi splitting Ω_R)
    text_rabi_min = isnan(disp_fit.theta_zero) ?
        "Ω_R_min = $(Integer(round(disp_fit.omega_R, digits=0))) cm⁻¹" :
        "Ω_R_min = $(Integer(round(disp_fit.omega_R, digits=0))) cm⁻¹\nθ₀ = $(Integer(round(disp_fit.theta_zero, digits=0)))°"
    if !isnan(disp_fit.theta_zero)
        vlines!(ax_disp, [disp_fit.theta_zero],
            color = (:purple, 0.85), linestyle = :dash, linewidth = 2.0)
# Flip label to the left of the vertical θ₀ line when θ₀ is near the right edge
    # (You can use `theta_0 > 13.0` or make it relative to the angle range: `theta_0 > maximum(angles) - 5.0`)
    theta_zero   = res.disp_fit.theta_zero
    y_rabi_label = 0.5 * (res.bare.w0[1] + res.disp_fit.eval_up(theta_zero))
    place_left   = theta_zero > maximum(angles) - 5.0
    x_offset     = place_left ? -0.35 : 0.35
    h_align      = place_left ? :right : :left

    text!(
        ax_disp,
        theta_zero + x_offset,
        y_rabi_label;
        text     = "Ω_R_min = $(round(Int, res.disp_fit.omega_R)) cm⁻¹\nθ₀ = $(round(Int, theta_zero))°",
        align    = (h_align, :center),
        color    = :purple,
        fontsize = 18,
        font     = :bold
    )
    end

    # 5. Current slider angle tracker
    curr_angle = Observable([angles[1]])
    vlines!(ax_disp, curr_angle, color = (:darkgreen, 0.65), linestyle = :dot, linewidth = 2)

    axislegend(ax_disp, position = :lt, labelsize = 14, padding = (8, 8, 5, 5), nbanks = 2)

    # --- Single Unified Callback for Slider & Offset Updates ---
    function refresh_highlight(idx::Int)
        row = pol_df[idx, :]
        s   = coupled_specs[idx]
        dy  = dy_offset[]

        for i in 1:n_angles
            is_sel = (i == idx)
            trace_colors[i][] = is_sel ? col_active : col_inactive
            trace_widths[i][] = is_sel ? 2.8f0 : 1.3f0
            lbl_colors[i][]   = is_sel ? col_active : lbl_inactive
            lbl_sizes[i][]    = is_sel ? 13 : 11
        end

        lp_pt[] = ismissing(row.w_LP) ? Point2f[] : [Point2f(row.w_LP, row.T_LP + (idx - 1) * dy)]
        up_pt[] = ismissing(row.w_UP) ? Point2f[] : [Point2f(row.w_UP, row.T_UP + (idx - 1) * dy)]

        curr_angle[]      = [angles[idx]]
        angle_label_txt[] = "Highlighted Angle: $(Int(round(angles[idx])))°"

        split_str = ismissing(row.splitting) ? "N/A" : "$(round(row.splitting, digits=1)) cm⁻¹"
        coup_title[] = "Coupled: $(format_sample_label(s.sample)) | Highlighted: θ = $(Int(round(row.angle_deg)))° | Δω = $(split_str)"
    end

    on(angle_idx) do idx
        refresh_highlight(idx)
    end

    # --- Remaining Interactive Controls (Toggle & Save Button) ---
    action_gl = ctrl_gl[3, 1] = GridLayout(halign = :left)
    tg_crop = Toggle(action_gl[1, 1], active = true)
    range_label = @lift($(tg_crop.active) ?
        "Cropped ($(Int(crop_range[1]))–$(Int(crop_range[2])) cm⁻¹)" :
        "Full FTIR Range")
    Label(action_gl[1, 2], range_label, halign = :left)

    btn_save = Button(action_gl[1, 3], label = "Save PNG")
    status_label = Label(ctrl_gl[4, 1], "", halign = :left, fontsize = 12, color = :gray35)

    on(btn_save.clicks) do _
        out_dir = normpath(joinpath(@__DIR__, "..", "output"))
        mkpath(out_dir)

        set_tag = isempty(cavity_spec.remarks) ? "" : "_$(cavity_spec.remarks)"
        fname = "fit_check_$(bare_spec.sample)$(set_tag).png"
        out_path = joinpath(out_dir, fname)

        save(out_path, fig; px_per_unit = 2)
        status_label.text = "Saved: output/$(fname)"
    end

    # Helper to update x-limits, waterfall offset, and 90% vertical peak scaling
    function apply_view_range(is_cropped::Bool)
        wmin = is_cropped ? crop_range[1] : minimum(bare_spec.data.wavenumber)
        wmax = is_cropped ? crop_range[2] : maximum(bare_spec.data.wavenumber)

        ypad_bare = set_window_limits!(ax_bare, bare_spec.data.wavenumber, bare_spec.data.value, wmin, wmax)
        w0_label_pos[] = Point2f(w0_ref + 10.0, 0.90 * ypad_bare)

        set_window_limits!(ax_cav, cav_spec.data.wavenumber, cav_spec.data.value, wmin, wmax)

        max_coup = maximum(coupled_specs) do s
            mask = (s.data.wavenumber .>= wmin) .& (s.data.wavenumber .<= wmax)
            any(mask) ? maximum(s.data.value[mask]) : maximum(s.data.value)
        end
        step_y = 0.65 * max_coup
        dy_offset[] = step_y
        x_lbl_pos[] = wmin + 0.015 * (wmax - wmin)

        top_peak = (n_angles - 1) * step_y + max_coup
        ypad_coup = top_peak > 0 ? top_peak / 0.9 : 1.0
        xlims!(ax_coup, wmin, wmax)
        ylims!(ax_coup, -0.03 * ypad_coup, ypad_coup)

        bare_mode_text.visible = is_cropped
        for t in cav_mode_texts
            t.visible = is_cropped
        end

        refresh_highlight(angle_idx[])
    end

    on(tg_crop.active) do is_cropped
        apply_view_range(is_cropped)
    end

    apply_view_range(true)
    DataInspector(fig)

    display(fig)
    return fig
end