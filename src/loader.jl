using CSV
using DataFrames

const BARE_WINDOWS = Set(["CAF2", "BAF2", "ZNSE", "KBR", "NACL"])

struct FTIRSpectrum
    filename::String
    date::String
    type::Symbol          # :Abs or :Trans
    sample::String
    spacer_um::Union{Float64, Nothing}
    angle_deg::Union{Float64, Nothing}
    remarks::String
    yunits::String
    data::DataFrame       # columns: :wavenumber, :value
end

"""
    parse_filename(filepath::AbstractString)

Extracts date, measurement type (:Abs or :Trans), sample name, spacer thickness (in μm),
incident angle (in degrees, if numeric remark), and remarks from filenames like:
`250422_Trans_1M_NH4SCN_DMF_DBR_7-5um_00.csv`
"""
function parse_filename(filepath::AbstractString)
    fname = basename(filepath)
    stem = splitext(fname)[1]
    parts = split(stem, "_")

    date_str = length(parts) >= 1 ? parts[1] : ""
    type_sym = length(parts) >= 2 ? Symbol(parts[2]) : :Unknown

    # Locate the spacer token (e.g., "7-5um" or "12-0um") to anchor sample vs. remarks
    spacer_idx = findfirst(p -> occursin(r"^\d+(?:-\d+)?um$"i, p), parts)

    if !isnothing(spacer_idx) && spacer_idx >= 3
        sample_str = join(parts[3:spacer_idx-1], "_")
        spacer_val = parse(Float64, replace(lowercase(parts[spacer_idx]), "um" => "", "-" => "."))

        angle_token = spacer_idx + 1 <= length(parts) ? parts[spacer_idx+1] : ""
        angle_val   = occursin(r"^\d+(?:\.\d+)?$", angle_token) ? parse(Float64, angle_token) : nothing
        remarks_str = spacer_idx + 2 <= length(parts) ? join(parts[spacer_idx+2:end], "_") : ""
    else
        sample_str  = length(parts) >= 3 ? join(parts[3:end], "_") : ""
        spacer_val  = nothing
        angle_val   = nothing
        remarks_str = ""
    end

    angle_val = occursin(r"^\d+(?:\.\d+)?$", remarks_str) ? parse(Float64, remarks_str) : nothing

    return (
        filename  = fname,
        date      = date_str,
        type      = type_sym,
        sample    = sample_str,
        spacer_um = spacer_val,
        angle_deg = angle_val,
        remarks   = remarks_str
    )
end

"""
    extract_mirror(sample_parts::AbstractVector{<:AbstractString}) -> String

Extracts the mirror/window token located immediately before the `*um` spacer token.
Example: `["1M", "NH4SCN", "DMSO", "Dichroic"]` -> `"Dichroic"`
"""
function extract_mirror(sample_parts::AbstractVector{<:AbstractString})
    isempty(sample_parts) && return ""
    return String(sample_parts[end])
end

"""
    classify_role(s::FTIRSpectrum) -> Symbol

Classifies each spectrum as :bare, :cavity (solvent-only), :coupled, or :unknown
using measurement type, concentration prefix, and the mirror token placed before the spacer.
"""
function classify_role(s::FTIRSpectrum)
    t = uppercase(String(s.type))
    t == "ABS" && return :bare

    if t == "TRANS"
        sample_parts = split(s.sample, "_")
        mirror = uppercase(extract_mirror(sample_parts))
        (isempty(mirror) || mirror in BARE_WINDOWS) && return :unknown

        has_conc = any(p -> occursin(r"^\d+(\.\d+)?M$"i, p), sample_parts)
        return has_conc ? :coupled : :cavity
    end

    return :unknown
end

"""
    format_sample_label(raw_name::AbstractString; is_solvent::Bool = false) -> String

Formats sample metadata into a clean plot title using the mirror/window token before the spacer.
Examples:
  `format_sample_label("1M_NH4SCN_DMF_CaF2")`                    -> `"1M NH4SCN DMF inside CaF2"`
  `format_sample_label("DMSO_Dichroic"; is_solvent = true)`      -> `"DMSO solvent inside Dichroic cavity"`
  `format_sample_label("1M_NH4SCN_DMSO_Dichroic")`               -> `"1M NH4SCN DMSO inside Dichroic cavity"`
"""
function format_sample_label(raw_name::AbstractString; is_solvent::Bool = false)
    parts = split(raw_name, "_")
    length(parts) < 2 && return replace(raw_name, "_" => " ")

    substance = join(parts[1:end-1], " ")
    enclosure = parts[end]

    if is_solvent
        return "$(substance) solvent inside $(enclosure) cavity"
    elseif uppercase(enclosure) in BARE_WINDOWS
        return "$(substance) inside $(enclosure)"
    else
        return "$(substance) inside $(enclosure) cavity"
    end
end

"""
    load_jasco_csv(filepath::AbstractString) -> FTIRSpectrum

Reads JASCO FTIR CSV files up to `NPOINTS` rows after `XYDATA`, safely bypassing
the Japanese (Shift-JIS) metadata footer.
"""
function load_jasco_csv(filepath::AbstractString)
    meta = parse_filename(filepath)
    header_info = Dict{String, String}()
    xy_line = 0

    open(filepath, "r") do io
        for (idx, raw_line) in enumerate(eachline(io))
            line = strip(raw_line)
            if line == "XYDATA"
                xy_line = idx
                break
            elseif occursin(",", line)
                k, v = split(line, ",", limit=2)
                header_info[strip(k)] = strip(v)
            end
        end
    end

    xy_line == 0 && error("Could not find 'XYDATA' marker in $(meta.filename)")

    npoints = parse(Int, header_info["NPOINTS"])
    yunits  = get(header_info, "YUNITS", "")

    df = CSV.read(
        filepath,
        DataFrame;
        skipto = xy_line + 1,
        limit  = npoints,
        header = [:wavenumber, :value],
        types  = [Float64, Float64]
    )

    return FTIRSpectrum(
        meta.filename,
        meta.date,
        meta.type,
        meta.sample,
        meta.spacer_um,
        meta.angle_deg,
        meta.remarks,
        yunits,
        df
    )
end

"""
    load_folder(folder::AbstractString="data") -> Vector{FTIRSpectrum}

Loads all `.csv` FTIR spectra found in `folder`.
"""
function load_folder(folder::AbstractString="data")
    csv_files = filter(f -> isfile(f) && endswith(lowercase(f), ".csv"), readdir(folder, join=true))
    return [load_jasco_csv(f) for f in sort(csv_files)]
end