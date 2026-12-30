# Readers for the Wannier90 file formats: .win (input), .amn (projections),
# .mmn (overlaps), .eig (band energies). Writers live in output.jl.

using StaticArrays

"Parse a Fortran-style float, tolerating `d`/`D` exponent markers (e.g. \"17.0d0\")."
parse_f64(s::AbstractString) = parse(Float64, replace(strip(s), r"[dD]" => "e"))

# ---------------------------------------------------------------------------
# Input validation. Three tiers:
#   SUPPORTED    — consumed by this package (silent)
#   IGNORED_OK   — recognised, genuinely irrelevant to what we compute (silent)
#   known        — in the reference parser's catalogue but not supported here (warn once)
#   anything else — a typo: error, with a did-you-mean suggestion
# ---------------------------------------------------------------------------

const SUPPORTED_KEYWORDS = Set{String}([
    "num_wann", "num_bands", "mp_grid", "num_iter", "kmesh_tol", "search_shells",
    "use_ws_distance", "dis_win_min", "dis_win_max", "dis_froz_min", "dis_froz_max",
    "dis_num_iter", "dis_mix_ratio", "conv_tol", "conv_window", "trial_step", "num_cg_steps",
    "bands_plot", "bands_num_points", "write_hr", "hr_plot", "write_tb", "guiding_centres",
    "postproc_setup", "exclude_bands", "gamma_only", "spinors",
    "site_symmetry", "symmetrize_eps", "higher_order_n", "dis_conv_tol", "dis_conv_window",
    "use_ss_functional",
    "transport", "transport_mode", "one_dim_axis", "tran_win_min", "tran_win_max",
    "tran_energy_step", "tran_write_ht", "dist_cutoff", "dist_cutoff_mode", "hr_cutoff",
    "wannier_plot", "wannier_plot_list", "wannier_plot_supercell", "wannier_plot_format",
    "berry", "berry_task", "berry_kmesh", "fermi_energy",
    # read by postw90 and the special localisation and disentanglement modes
    "adpt_smr", "adpt_smr_fac", "adpt_smr_max", "smr_fixed_en_width", "smr_max_arg", "smr_type",
    "num_elec_per_state", "spin_axis_polar", "spin_axis_azimuth", "spin_kmesh", "dos_smr_type",
    "kubo_smr_type", "berry_curv_adpt_kmesh", "berry_curv_adpt_kmesh_thresh", "berry_curv_unit",
    "boltz_calc_also_dos", "boltz_dos_adpt_smr", "boltz_dos_adpt_smr_fac",
    "boltz_dos_energy_max", "boltz_dos_energy_min", "boltz_dos_energy_step",
    "boltz_dos_adpt_smr_max", "boltz_dos_smr_fixed_en_width", "boltz_dos_smr_type",
    "boltz_kmesh", "boltz_mu_max", "boltz_mu_min", "boltz_2d_dir",
    "boltz_mu_step", "boltz_relax_time", "boltz_tdf_energy_step",
    "boltz_tdf_smr_fixed_en_width", "boltz_temp_max", "boltz_temp_min", "boltz_temp_step",
    "boltzwann", "dis_froz_proj", "dis_proj_max", "dis_proj_min", "dis_spheres_first_wann",
    "dis_spheres_num", "dos", "dos_adpt_smr", "dos_adpt_smr_fac", "dos_adpt_smr_max",
    "dos_energy_max", "dos_energy_min", "dos_energy_step", "dos_kmesh", "dos_project",
    "dos_smr_fixed_en_width", "fermi_energy_max", "fermi_energy_min", "fermi_energy_step",
    "geninterp", "geninterp_alsofirstder", "gyrotropic", "gyrotropic_band_list",
    "gyrotropic_box_b1", "gyrotropic_box_b2", "gyrotropic_box_b3", "gyrotropic_box_center",
    "gyrotropic_degen_thresh", "gyrotropic_eigval_max", "gyrotropic_freq_min",
    "gyrotropic_freq_max", "gyrotropic_freq_step", "gyrotropic_kmesh",
    "gyrotropic_smr_fixed_en_width", "gyrotropic_smr_max_arg", "gyrotropic_task",
    "kdotp_bands", "kdotp_kpoint", "kdotp_num_bands", "kmesh", "kpath",
    "kpath_bands_colour", "kpath_num_points", "kpath_task", "kslice", "kslice_2dkmesh",
    "kslice_b1", "kslice_b2", "kslice_corner", "kslice_task", "kubo_adpt_smr",
    "kubo_adpt_smr_fac", "kubo_adpt_smr_max", "kubo_eigval_max", "kubo_freq_min",
    "kubo_freq_max", "kubo_freq_step", "kubo_smr_fixed_en_width", "precond", "sc_eta",
    "sc_phase_conv", "sc_use_eta_corr",
    "sc_w_thr", "select_projections", "shc_alpha", "shc_bandshift",
    "shc_bandshift_energyshift", "shc_bandshift_firstband", "shc_beta", "shc_freq_scan",
    "shc_gamma", "shc_method", "slwf_constrain", "slwf_lambda", "slwf_num", "spin_decomp",
    "spin_moment", "tetrahedron_method", "transl_inv_full",
])
const IGNORED_KEYWORDS = Set{String}([
    "wvfn_formatted", "num_print_cycles",
    "uhu_formatted", "spn_formatted",       # the .uHu format is detected, .spn is read as text
    "iprint", "timing_level", "optimisation", "num_dump_cycles",
])
const SUPPORTED_BLOCKS = Set{String}([
    "unit_cell_cart", "kpoints", "kpoint_path", "atoms_frac", "atoms_cart", "projections",
    "dis_spheres", "slwf_centres",
])

"Levenshtein edit distance (for did-you-mean suggestions)."
function _levenshtein(a::AbstractString, b::AbstractString)
    m, n = length(a), length(b)
    d = collect(0:n)
    for (i, ca) in enumerate(a)
        prev = d[1]
        d[1] = i
        for (j, cb) in enumerate(b)
            cur = d[j+1]
            d[j+1] = min(d[j+1] + 1, d[j] + 1, prev + (ca == cb ? 0 : 1))
            prev = cur
        end
    end
    return d[n+1]
end

function _closest(name::String, pool)
    best, bestd = "", typemax(Int)
    for cand in pool
        dist = _levenshtein(name, cand)
        dist < bestd && ((best, bestd) = (cand, dist))
    end
    return bestd <= max(2, length(name) ÷ 3) ? best : ""
end

"Validate parsed keys/blocks against the reference catalogue; error on typos."
function _validate_win(raw::Dict{String,String}, blocks::Dict{String,Vector{String}},
                       path::AbstractString; strict::Bool=true)
    for key in keys(raw)
        key in SUPPORTED_KEYWORDS && continue
        key in IGNORED_KEYWORDS && continue
        # range-vector keywords (kdotp_bands, gyrotropic_band_list, …) are catalogued as
        # blocks but may equally appear inline
        if key in W90_KNOWN_KEYWORDS || key in W90_KNOWN_BLOCKS
            @warn "$path: keyword `$key` is a valid wannier90 or postw90 keyword, but " *
                  "WannierFunctions.jl does not use it" _id = Symbol(:unsup_, key) maxlog = 1
        else
            sugg = _closest(key, union(W90_KNOWN_KEYWORDS, SUPPORTED_KEYWORDS))
            msg = "$path: unknown keyword `$key`" * (isempty(sugg) ? "" : " — did you mean `$sugg`?")
            strict ? error(msg) : @warn msg
        end
    end
    for name in keys(blocks)
        name in SUPPORTED_BLOCKS && continue
        if name in W90_KNOWN_BLOCKS || name in W90_KNOWN_KEYWORDS
            @warn "$path: block `$name` is recognised but not supported by WannierFunctions.jl — " *
                  "ignoring it" _id = Symbol(:unsupblk_, name) maxlog = 1
        else
            sugg = _closest(name, union(W90_KNOWN_BLOCKS, SUPPORTED_BLOCKS))
            msg = "$path: unknown block `$name`" * (isempty(sugg) ? "" : " — did you mean `$sugg`?")
            strict ? error(msg) : @warn msg
        end
    end
    return nothing
end

# ---------------------------------------------------------------------------
# .win input file
# ---------------------------------------------------------------------------

"""
    WinInput

Parsed `.win` input. Scalar parameters not promoted to typed fields are kept in `raw`
(lower-cased keys), and block bodies (raw lines, comments stripped) in `blocks`.
"""
struct WinInput
    num_wann::Int
    num_bands::Int
    mp_grid::NTuple{3,Int}
    unit_cell::SMatrix{3,3,Float64,9}   # columns = lattice vectors a₁,a₂,a₃ (Å)
    kpoints::Vector{SVector{3,Float64}}
    num_iter::Int
    kmesh_tol::Float64
    search_shells::Int
    use_ws_distance::Bool
    dis_win_min::Float64
    dis_win_max::Float64
    dis_froz_min::Float64
    dis_froz_max::Float64
    dis_num_iter::Int
    dis_mix_ratio::Float64
    gamma_only::Bool
    raw::Dict{String,String}
    blocks::Dict{String,Vector{String}}
end

"Strip a trailing `!`/`#` comment and surrounding whitespace."
function strip_comment(line::AbstractString)
    for (i, c) in pairs(line)
        (c == '!' || c == '#') && return strip(line[1:prevind(line, i)])
    end
    return strip(line)
end

"Split the raw text of a `.win` file into scalar key/value pairs and named blocks."
function _parse_win_structure(text::AbstractString)
    raw = Dict{String,String}()
    blocks = Dict{String,Vector{String}}()
    lines = split(text, '\n')
    i = 1
    while i <= length(lines)
        line = strip_comment(lines[i])
        if isempty(line)
            i += 1
            continue
        end
        low = lowercase(line)
        if startswith(low, "begin ")
            name = strip(low[7:end])
            body = String[]
            i += 1
            while i <= length(lines)
                inner = strip_comment(lines[i])
                if startswith(lowercase(inner), "end ")
                    break
                end
                isempty(inner) || push!(body, String(inner))
                i += 1
            end
            blocks[name] = body
        else
            # scalar assignment: key = value  OR  key : value
            m = match(r"^([A-Za-z0-9_]+)\s*[:=]\s*(.*)$", line)
            if m !== nothing
                raw[lowercase(m.captures[1])] = String(strip(m.captures[2]))
            end
        end
        i += 1
    end
    return raw, blocks
end

_getint(raw, key, default) = haskey(raw, key) ? parse(Int, split(raw[key])[1]) : default
_getfloat(raw, key, default) = haskey(raw, key) ? parse_f64(split(raw[key])[1]) : default
function _getbool(raw, key, default)
    haskey(raw, key) || return default
    v = lowercase(first(split(raw[key])))
    v in ("t", ".true.", "true", ".t.", "1") && return true
    v in ("f", ".false.", "false", ".f.", "0") && return false
    error("logical keyword `$key` has unparseable value `$(raw[key])` " *
          "(expected true/false/.true./.false./t/f/1/0)")
end

"Parse a `unit_cell_cart` block into a 3×3 matrix whose columns are the lattice vectors (Å)."
function _parse_cell(body::Vector{String})
    scale = 1.0
    rows = SVector{3,Float64}[]
    for ln in body
        toks = split(ln)
        if length(toks) == 1
            u = lowercase(toks[1])
            (u == "bohr" || u == "b") && (scale = BOHR)
            continue                     # "ang"/"angstrom" ⇒ scale stays 1
        end
        length(toks) >= 3 || continue
        push!(rows, SVector{3,Float64}(parse_f64.(toks[1:3])))
    end
    length(rows) == 3 || error("unit_cell_cart must have 3 lattice-vector rows")
    # w90 lists each lattice vector as a ROW; store as columns.
    A = hcat((scale .* rows)...)         # columns = a₁,a₂,a₃
    return SMatrix{3,3,Float64}(A)
end

"Parse a `kpoints` block (fractional coordinates, one k-point per row)."
function _parse_kpoints(body::Vector{String})
    kpts = SVector{3,Float64}[]
    for ln in body
        toks = split(ln)
        length(toks) >= 3 || continue
        push!(kpts, SVector{3,Float64}(parse_f64.(toks[1:3])))
    end
    return kpts
end

"""
    read_win(path; strict=true) -> WinInput

Parse a Wannier90 `.win` input file. Only the parameters needed for wannierisation and
interpolation are promoted to typed fields; the remainder stay in `raw`/`blocks`.

Unknown keywords (not in the reference wannier90 parser's catalogue) are an **error** with a
did-you-mean suggestion — a silently ignored typo like `num_itre` is worse than a hard stop.
Recognised-but-unsupported keywords warn once and are ignored. Pass `strict=false` to downgrade
unknown-keyword errors to warnings.
"""
function read_win(path::AbstractString; strict::Bool=true)
    text = read(path, String)
    raw, blocks = _parse_win_structure(text)
    _validate_win(raw, blocks, path; strict=strict)

    haskey(raw, "num_wann") || error("$path: num_wann is required")
    num_wann = parse(Int, split(raw["num_wann"])[1])
    num_bands = _getint(raw, "num_bands", num_wann)

    haskey(raw, "mp_grid") || error("$path: mp_grid is required")
    mp = parse.(Int, split(raw["mp_grid"]))
    length(mp) == 3 || error("$path: mp_grid needs 3 integers")

    haskey(blocks, "unit_cell_cart") || error("$path: unit_cell_cart block is required")
    cell = _parse_cell(blocks["unit_cell_cart"])

    haskey(blocks, "kpoints") || error("$path: kpoints block is required")
    kpoints = _parse_kpoints(blocks["kpoints"])

    return WinInput(
        num_wann, num_bands, (mp[1], mp[2], mp[3]), cell, kpoints,
        _getint(raw, "num_iter", 100),
        _getfloat(raw, "kmesh_tol", KMESH_TOL_DEFAULT),
        _getint(raw, "search_shells", 36),
        _getbool(raw, "use_ws_distance", true),
        _getfloat(raw, "dis_win_min", -Inf),
        _getfloat(raw, "dis_win_max", Inf),
        _getfloat(raw, "dis_froz_min", -Inf),
        _getfloat(raw, "dis_froz_max", -Inf),
        _getint(raw, "dis_num_iter", 200),
        _getfloat(raw, "dis_mix_ratio", 0.5),
        _getbool(raw, "gamma_only", false),
        raw, blocks,
    )
end

# Low-allocation record tokenizers: `eachsplit` avoids materialising a token array per
# line — the .amn/.mmn record loops run num_bands²·nntot·num_kpts times on large systems.
@inline function _split2(ln::AbstractString)
    it = eachsplit(ln)
    a = iterate(it);       a === nothing && error("malformed 2-token record: `$ln`")
    b = iterate(it, a[2]); b === nothing && error("malformed 2-token record: `$ln`")
    return a[1], b[1]
end

@inline function _split5(ln::AbstractString)
    it = eachsplit(ln)
    a = iterate(it);       a === nothing && error("malformed 5-token record: `$ln`")
    b = iterate(it, a[2]); b === nothing && error("malformed 5-token record: `$ln`")
    c = iterate(it, b[2]); c === nothing && error("malformed 5-token record: `$ln`")
    d = iterate(it, c[2]); d === nothing && error("malformed 5-token record: `$ln`")
    e = iterate(it, d[2]); e === nothing && error("malformed 5-token record: `$ln`")
    return a[1], b[1], c[1], d[1], e[1]
end

# ---------------------------------------------------------------------------
# .amn — projection overlaps A[m,n,k] = ⟨ψ_{m,k}|g_n⟩
# ---------------------------------------------------------------------------

"""
    read_amn(path) -> (A, num_bands, num_kpts, num_wann)

`A[m,n,k]` is (num_bands × num_wann × num_kpts) complex. File layout: comment line;
`num_bands num_kpts num_wann`; then num_bands·num_wann·num_kpts records `m n k Re Im`.
"""
function read_amn(path::AbstractString)
    open(path, "r") do io
        readline(io)                                   # comment
        nb, nk, nw = parse.(Int, split(readline(io)))
        A = Array{ComplexF64,3}(undef, nb, nw, nk)
        for _ in 1:(nb * nw * nk)
            t1, t2, t3, t4, t5 = _split5(readline(io))
            m, n, k = parse(Int, t1), parse(Int, t2), parse(Int, t3)
            A[m, n, k] = complex(parse_f64(t4), parse_f64(t5))
        end
        return A, nb, nk, nw
    end
end

# ---------------------------------------------------------------------------
# .mmn — overlaps M[m,n,b,k] = ⟨u_{m,k}|u_{n,k+b}⟩ + neighbour connectivity
# ---------------------------------------------------------------------------

"""
    read_mmn(path) -> (M, kpb, gpb, num_bands, num_kpts, nntot)

`M[m,n,b,k]` is (num_bands × num_bands × nntot × num_kpts). `kpb[b,k]` is the neighbour
k-index and `gpb[:,b,k]` its reciprocal-lattice fold. File layout: comment line;
`num_bands num_kpts nntot`; then num_kpts·nntot blocks, each a line `k kb g1 g2 g3`
followed by num_bands² records `Re Im` with the row index m varying fastest.
"""
function read_mmn(path::AbstractString)
    open(path, "r") do io
        readline(io)                                   # comment
        nb, nk, nntot = parse.(Int, split(readline(io)))
        M = Array{ComplexF64,4}(undef, nb, nb, nntot, nk)
        kpb = Matrix{Int}(undef, nntot, nk)
        gpb = Array{Int,3}(undef, 3, nntot, nk)
        slot = zeros(Int, nk)                          # per-k running neighbour counter
        for _ in 1:(nk * nntot)
            h1, h2, h3, h4, h5 = _split5(readline(io))
            k = parse(Int, h1)
            b = (slot[k] += 1)
            kpb[b, k] = parse(Int, h2)
            gpb[1, b, k] = parse(Int, h3)
            gpb[2, b, k] = parse(Int, h4)
            gpb[3, b, k] = parse(Int, h5)
            for n in 1:nb, m in 1:nb                   # m fastest
                t1, t2 = _split2(readline(io))
                M[m, n, b, k] = complex(parse_f64(t1), parse_f64(t2))
            end
        end
        return M, kpb, gpb, nb, nk, nntot
    end
end

# ---------------------------------------------------------------------------
# .eig — band energies eig[m,k] (eV)
# ---------------------------------------------------------------------------

"""
    read_eig(path) -> eig

`eig[m,k]` (num_bands × num_kpts), eV. Each line: `band_index kpt_index energy`.
"""
function read_eig(path::AbstractString)
    entries = Tuple{Int,Int,Float64}[]
    nb = nk = 0
    for ln in eachline(path)
        t = split(ln)
        isempty(t) && continue
        m, k = parse(Int, t[1]), parse(Int, t[2])
        nb = max(nb, m); nk = max(nk, k)
        push!(entries, (m, k, parse_f64(t[3])))
    end
    eig = Matrix{Float64}(undef, nb, nk)
    for (m, k, e) in entries
        eig[m, k] = e
    end
    return eig
end
