using DataFrames

const ROOT = normpath(joinpath(@__DIR__, ".."))

include(joinpath(ROOT, "src", "loader.jl"))
include(joinpath(ROOT, "src", "main_analysis.jl"))
include(joinpath(ROOT, "src", "main_plotting.jl"))

# Helper to round all numeric columns (including Missing-union columns) to 1 decimal place
function format_table(df::DataFrame; digits::Int = 1)
    out = copy(df)
    for col in names(out)
        if nonmissingtype(eltype(out[!, col])) <: Real
            out[!, col] = [ismissing(v) ? missing : round(Float64(v), digits = digits) for v in out[!, col]]
        end
    end
    return out
end

function print_clean_table(title::String, df::DataFrame)
    println("\n=== $title ===")
    if nrow(df) == 0
        println("(No data found)")
    else
        show(stdout, format_table(df; digits = 1); eltypes = false, summary = false)
        println()
    end
end

# 1. Load all FTIR CSV files in data/
spectra = load_folder(joinpath(ROOT, "data"))

# 2. Extract bare peak, solvent-cavity modes, and polariton dispersion
res = analyze_vsc(spectra; mode = :cropped, range = (1950.0, 2150.0), bare_shape = :auto)

# 3. Print clean terminal report (rounded to 1 decimal place)
print_clean_table("Bare Sample", res.bare)
print_clean_table("Solvent Cavity", res.cavity)
print_clean_table("Coupled Polaritons", res.polaritons)

println("\n=== Dispersion Fit Summary ===")
df_fit = DataFrame(
    w_cav0_cm1   = [res.disp_fit.wc0],
    n_eff        = [res.disp_fit.n_eff],
    theta_0_deg  = [isnan(res.disp_fit.theta_zero) ? missing : res.disp_fit.theta_zero],
    Omega_R_cm1  = [res.disp_fit.omega_R]
)
show(stdout, format_table(df_fit; digits = 1); eltypes = false, summary = false)
println()

# 4. Launch interactive GLMakie dashboard
fig = plot_vsc_dashboard(spectra, res; crop_range = (1950.0, 2150.0))

# Keep window alive when launched outside an interactive REPL (e.g., double-click)
if !isinteractive()
    while isopen(fig.scene)
        sleep(0.1)
    end
end