using DataFrames

const ROOT = normpath(joinpath(@__DIR__, ".."))

include(joinpath(ROOT, "src", "loader.jl"))
include(joinpath(ROOT, "src", "main_analysis.jl"))
include(joinpath(ROOT, "src", "fit_plotting.jl"))

# 1. Load all FTIR CSV files in data/
spectra = load_folder(joinpath(ROOT, "data"))

# 2. Launch 6-panel Gaussian/Lorentzian fit & residual diagnostic window (1950–2150 cm⁻¹)
diag = plot_fit_diagnostics(spectra; crop_range = (1950.0, 2150.0))

# 3. Print compact fit comparison summary in terminal
println("\n=== Lineshape Fit Comparison (1950–2150 cm⁻¹) ===")
spectra_names = ["Bare (Gaussian)", "Bare (Lorentzian)"]
centers       = [round(diag.bare_gau.w0, digits = 1), round(diag.bare_lor.w0, digits = 1)]
fwhms         = [round(diag.bare_gau.fwhm, digits = 1), round(diag.bare_lor.fwhm, digits = 1)]
rmses         = [round(diag.rmse.gaussian, digits = 4), round(diag.rmse.lorentzian, digits = 4)]

for (i, cf) in enumerate(diag.cav_lor)
    push!(spectra_names, "Solvent Cavity Mode $(i) (Lorentzian)")
    push!(centers, round(cf.w0, digits = 1))
    push!(fwhms, round(cf.fwhm, digits = 1))
    push!(rmses, round(diag.rmse.cavity, digits = 4))
end

summary_df = DataFrame(
    Spectrum   = spectra_names,
    Center_cm1 = centers,
    FWHM_cm1   = fwhms,
    RMSE       = rmses
)
show(stdout, summary_df; eltypes = false, summary = false)
println()

# Keep window open when launched via double-click
if !isinteractive()
    while isopen(diag.fig.scene)
        sleep(0.1)
    end
end