# Drop-in `postw90.x` driver: read the postw90 keywords from `seedname.win`, build the
# interpolation models from `seedname.chk(.fmt)` + companion files, dispatch every requested
# module, and write the reference-named output files in the reference formats.
#
# The physics lives in the individual modules (berry/kubo/dos/shc/…, each oracle-validated);
# this file is the keyword → kwargs mapping, the output files that had no writer yet
# (kubo_S/A, jdos, ahc/morb fermi scans, BoltzWann set), and the Fortran G-format needed for
# byte parity of the geninterp/BoltzWann outputs.

using LinearAlgebra
using Printf
using StaticArrays

"""
    fortran_g(x, w, d) -> String

Fortran `Gw.d` edit descriptor: numbers with `0.1 ≤ |x| < 10^d` (after rounding to d
significant digits) print as `F(w-4).(d-n)` followed by four blanks (n = digits before the
point, 0 for |x| < 1); everything else falls back to `Ew.d`.
"""
function fortran_g(x::Real, w::Int, d::Int)
    if x == 0
        return lpad(@sprintf("%.*f", d - 1, 0.0), w - 4) * "    "
    end
    ax = abs(x)
    r = round(ax, sigdigits=d)
    if 0.1 <= r < 10.0^d
        n = r < 1.0 ? 0 : floor(Int, log10(r)) + 1
        return lpad(@sprintf("%.*f", d - n, Float64(x)), w - 4) * "    "
    end
    return fortran_e(Float64(x), w, d)
end

# ---------------------------------------------------------------------------
# keyword parsing helpers
# ---------------------------------------------------------------------------

_pw_tokens(s) = [lowercase(t) for t in split(s, r"[,;+\s]+") if !isempty(t)]

"Parse `key = n` or `key = n1 n2 n3` into an NTuple{3,Int} k-mesh."
function _pw_kmesh(raw, key, default::NTuple{3,Int})
    haskey(raw, key) || return default
    v = parse.(Int, split(raw[key]))
    return length(v) == 1 ? (v[1], v[1], v[1]) : (v[1], v[2], v[3])
end

"The postw90 Fermi-level list: fermi_energy, or fermi_energy_min/max(/step)."
function _pw_fermi_list(raw)
    if haskey(raw, "fermi_energy_min")
        fmin = parse_f64(split(raw["fermi_energy_min"])[1])
        fmax = haskey(raw, "fermi_energy_max") ? parse_f64(split(raw["fermi_energy_max"])[1]) : fmin
        step = haskey(raw, "fermi_energy_step") ? parse_f64(split(raw["fermi_energy_step"])[1]) : 0.01
        n = floor(Int, (fmax - fmin) / step + 1e-8) + 1
        return [fmin + (i - 1) * step for i in 1:n]
    end
    haskey(raw, "fermi_energy") && return [parse_f64(split(raw["fermi_energy"])[1])]
    return Float64[]
end

"kubo/gyrotropic-style frequency list from `<prefix>_freq_min/max/step`."
function _pw_freq_list(raw, prefix, fmax_default)
    fmin = _getfloat(raw, prefix * "_freq_min", 0.0)
    fmax = _getfloat(raw, prefix * "_freq_max", fmax_default)
    step = _getfloat(raw, prefix * "_freq_step", 0.01)
    n = floor(Int, (fmax - fmin) / step + 1e-8) + 1
    return [fmin + (i - 1) * step for i in 1:n]
end

"""
Smearing options of a module (`prefix` is e.g. `"dos_"`): each keyword falls back to the global
one without prefix, then to the default of the user guide. Only Gaussians are implemented.
"""
function _pw_smearing(raw, prefix::AbstractString)
    key(name) = haskey(raw, prefix * name) ? prefix * name : name
    kind = lowercase(strip(get(raw, key("smr_type"), "gauss")))
    startswith(kind, "gauss") ||
        @warn "$(key("smr_type")) = $kind is not implemented: using Gaussian smearing"
    return (adaptive=_getbool(raw, key("adpt_smr"), true),
            adpt_fac=_getfloat(raw, key("adpt_smr_fac"), sqrt(2.0)),
            adpt_max=_getfloat(raw, key("adpt_smr_max"), 1.0),
            smr_width=_getfloat(raw, key("smr_fixed_en_width"), 0.0))
end

# Width for the spin Hall term along a path or on a slice. The adaptive width scales with the
# spacing of a k-mesh, which does not exist here, so only the fixed width applies.
function _pw_path_width(smr)
    smr.adaptive && @warn "spin Hall term on a k-path or slice: adaptive smearing is not " *
        "defined there, using the fixed width of $(smr.smr_width) eV; set kubo_adpt_smr = false " *
        "and kubo_smr_fixed_en_width to choose it" maxlog = 1
    return smr.smr_width
end

"`boltz_2d_dir`: the normal of a layered system (`x`, `y`, `z`), or `no` for a bulk one → 1, 2, 3 or 0."
function _pw_2d_dir(value::AbstractString)
    dir = findfirst(==(lowercase(strip(value))), ("no", "x", "y", "z"))
    dir === nothing && error("boltz_2d_dir must be x, y, z or no (got `$value`)")
    return dir - 1
end

"Largest optical frequency by default: up to the top of the frozen window, else all bands."
function _pw_freq_max(win::WinInput, fermis, eig)
    win.dis_froz_max != -Inf && !isempty(fermis) &&
        return win.dis_froz_max - fermis[1] + 2.0 / 3.0
    return maximum(eig) - minimum(eig) + 2.0 / 3.0
end

"`<prefix>_eigval_max`; by default the frozen-window top + 2/3, else max eigenvalue + 2/3."
function _pw_eigval_max(raw, prefix::AbstractString, win::WinInput, eigmax::Float64)
    key = prefix * "_eigval_max"
    haskey(raw, key) && return parse_f64(split(raw[key])[1])
    win.dis_froz_max != -Inf && return win.dis_froz_max + 2.0 / 3.0
    return eigmax + 2.0 / 3.0
end

# ---------------------------------------------------------------------------
# output files
# ---------------------------------------------------------------------------

"Write `-kubo_S_ab.dat` / `-kubo_A_ab.dat` / `-jdos.dat` (rows of E16.8 numbers)."
function write_kubo(seedname::AbstractString, res::KuboResult)
    dirs = ("x", "y", "z")
    pairs_S = ((1, 1), (1, 2), (1, 3), (2, 2), (2, 3), (3, 3))
    pairs_A = ((1, 2), (2, 3), (3, 1))
    for (i, j) in pairs_S
        open(seedname * "-kubo_S_" * dirs[i] * dirs[j] * ".dat", "w") do io
            for f in 1:length(res.freqs)
                z = kubo_S(res, i, j, f)
                println(io, fortran_e(res.freqs[f], 16, 8), fortran_e(real(z), 16, 8),
                        fortran_e(imag(z), 16, 8))
            end
        end
    end
    for (i, j) in pairs_A
        open(seedname * "-kubo_A_" * dirs[i] * dirs[j] * ".dat", "w") do io
            for f in 1:length(res.freqs)
                z = kubo_A(res, i, j, f)
                println(io, fortran_e(res.freqs[f], 16, 8), fortran_e(real(z), 16, 8),
                        fortran_e(imag(z), 16, 8))
            end
        end
    end
    open(seedname * "-jdos.dat", "w") do io
        for f in 1:length(res.freqs)
            println(io, fortran_e(res.freqs[f], 16, 8), fortran_e(res.jdos[f], 16, 8))
        end
    end
    return seedname
end

"Write `-ahc-fermiscan.dat` or `-morb-fermiscan.dat`: Fermi level and x, y, z components."
function write_fermiscan(path::AbstractString, fermis::Vector{Float64}, vals)
    open(path, "w") do io
        for (i, ef) in enumerate(fermis)
            @printf(io, "%12.6f %12.6f %12.6f %12.6f \n", ef, vals[i][1], vals[i][2], vals[i][3])
        end
    end
    return path
end

"""
    write_boltzwann(seedname, r) -> seedname

Write `_tdf.dat`, `_elcond.dat`, `_sigmas.dat`, `_seebeck.dat` and `_kappa.dat`, rows of G18.10
numbers. Symmetric tensors are written as xx xy yy xz yz zz, the Seebeck tensor row by row.
"""
function write_boltzwann(seedname::AbstractString, r::BoltzWannResult)
    voigt = ((1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (3, 3))
    voigt_names = "xx, xy, yy, xz, yz, zz"
    g(x) = fortran_g(x, 18, 10)
    open(seedname * "_tdf.dat", "w") do io
        _write_header(io, "Written by WannierFunctions.jl",
                      "Transport distribution function in the relaxation-time approximation",
                      "summed over bands and averaged over k-points",
                      "Energies in eV",
                      "TDF in eV fs/(hbar^2 Angstrom)",
                      "Columns: E, " * voigt_names)
        for i in 1:length(r.energies)
            println(io, g(r.energies[i]), (g(r.tdf[c, i]) for c in 1:6)...)
        end
    end
    mu_T = "Columns: mu (eV), T (K), "
    blocks = (
        ("_elcond.dat", ("Electrical conductivity sigma in 1/(Ohm m)", mu_T * voigt_names),
         r.elcond, false),
        ("_sigmas.dat", ("sigma*S (conductivity times Seebeck coefficient) in A/(m K)",
                         mu_T * voigt_names), r.sigmas, false),
        ("_seebeck.dat", ("Seebeck coefficient S in V/K",
                          mu_T * "xx, xy, xz, yx, yy, yz, zx, zy, zz"), r.seebeck, true),
        ("_kappa.dat", ("Transport coefficient K in W/(m K)",
                        "K is not the full thermal conductivity: the open-circuit",
                        "correction T S sigma S is not subtracted", mu_T * voigt_names),
         r.kappa, false))
    for (suffix, description, arr, full) in blocks
        open(seedname * suffix, "w") do io
            _write_header(io, "Written by WannierFunctions.jl", description...)
            for (iμ, μ) in enumerate(r.mus), (iT, T) in enumerate(r.temps)
                comps = full ? vec(permutedims(arr[:, :, iμ, iT])) :   # row-major: xx xy xz yx …
                        [arr[i, j, iμ, iT] for (i, j) in voigt]
                println(io, g(μ), g(T), (g(c) for c in comps)...)
            end
        end
    end
    return seedname
end

_write_header(io::IO, lines::AbstractString...) = foreach(l -> println(io, "# ", l), lines)

"""
    write_boltzdos(seedname, es, dos; smr_width=0.0, adaptive=false, volume) -> seedname

Write `_boltzdos.dat`: energy (eV) and DOS. `adaptive`, `smr_width` (eV) and `volume` (Å³) only
describe in the header how the DOS was computed.
"""
function write_boltzdos(seedname::AbstractString, es::Vector{Float64}, dos::Vector{Float64};
                        smr_width::Float64=0.0, adaptive::Bool=false,
                        volume::Float64)
    g(x) = fortran_g(x, 18, 10)
    binwidth = length(es) > 1 ? es[2] - es[1] : 1.0
    open(seedname * "_boltzdos.dat", "w") do io
        smearing = adaptive ? "adaptive Gaussian width" :
                   smr_width < 2 * binwidth ? "none (width below two energy steps)" :
                   "Gaussian of fixed width $smr_width eV"
        _write_header(io, "Written by WannierFunctions.jl",
                      "Density of states computed along with the Boltzmann transport",
                      "Smearing: " * smearing,
                      @sprintf("Cell volume: %.8f Angstrom^3", volume),
                      "Columns: E (eV), DOS (states/eV per cell)")
        for i in 1:length(es)
            println(io, " ", g(es[i]), g(dos[i]))
        end
    end
    return seedname
end

# ---------------------------------------------------------------------------
# the driver
# ---------------------------------------------------------------------------

"""
    postw90_main(seedname; verbose=true)

Drop-in `postw90.x`: dispatch every module requested in `seedname.win` (berry tasks
ahc/morb/kubo/sc/shc/kdotp, gyrotropic, dos, kpath, kslice, geninterp, boltzwann,
spin_moment) and write the reference-named output files.
"""
function postw90_main(seedname::AbstractString; verbose::Bool=true)
    win = read_win(seedname * ".win")
    raw = win.raw
    say(x) = verbose && println(x)

    eig = read_eig(seedname * ".eig")
    eigmax = maximum(eig)
    fermis = _pw_fermi_list(raw)
    # postw90's global interpolation mesh keyword is `kmesh`; module-specific ones override.
    kmesh_glob = _pw_kmesh(raw, "kmesh", win.mp_grid)
    kmesh_def = _pw_kmesh(raw, "berry_kmesh", kmesh_glob)

    # lazy, shared model instances (typed small-Union Refs: `Any` here would make every
    # downstream `bm()`/`mm()` call dynamically dispatched)
    _bm = Ref{Union{Nothing,BerryModel}}(nothing)
    bm() = (_bm[] === nothing && (_bm[] = BerryModel(seedname)); _bm[]::BerryModel)
    _mm = Ref{Union{Nothing,MorbModel}}(nothing)
    mm() = (_mm[] === nothing &&
            (_mm[] = MorbModel(seedname; transl_inv_full=_getbool(raw, "transl_inv_full", false)));
            _mm[]::MorbModel)
    function shcmodel()
        method = lowercase(get(raw, "shc_method", "qiao"))
        kw = Dict{Symbol,Any}()
        if _getbool(raw, "shc_bandshift", false)
            kw[:scissors_shift] = _getfloat(raw, "shc_bandshift_energyshift", 0.0)
            kw[:num_valence_bands] = _getint(raw, "shc_bandshift_firstband", 1) - 1
        end
        occursin("ryoo", method) &&
            return ShcRyooModel(seedname; transl_inv_full=_getbool(raw, "transl_inv_full", false))
        return ShcModel(seedname; kw...)
    end
    smr_kubo = _pw_smearing(raw, "kubo_")
    emax_kubo = _pw_eigval_max(raw, "kubo", win, eigmax)
    _getbool(raw, "spin_decomp", false) &&
        ((_getbool(raw, "berry", false) && occursin("kubo", lowercase(get(raw, "berry_task", "")))) ||
         _getbool(raw, "boltzwann", false)) &&
        @warn "spin_decomp is only implemented for dos: no spin columns in the kubo and boltzwann files"
    # components of σ^{spin γ}_{αβ}, spin axis (degrees) and electrons per state
    shc_dirs = (γ=_getint(raw, "shc_gamma", 3), α=_getint(raw, "shc_alpha", 1),
                β=_getint(raw, "shc_beta", 2))
    spin_axis = (polar=_getfloat(raw, "spin_axis_polar", 0.0),
                 azimuth=_getfloat(raw, "spin_axis_azimuth", 0.0))
    elec_per_state = _getint(raw, "num_elec_per_state",
                             _getbool(raw, "spinors", false) ? 1 : 2)

    # ---------------- berry ----------------
    if _getbool(raw, "berry", false)
        # a task counts wherever its name appears, so "eval_shc" and "ahc+morb" both work
        taskstr = lowercase(get(raw, "berry_task", ""))
        tasks = [t for t in ("ahc", "morb", "kubo", "sc", "shc", "kdotp") if occursin(t, taskstr)]
        if "ahc" in tasks
            isempty(fermis) && error("berry_task=ahc needs fermi_energy(_min/max)")
            ahc = ahc_fermiscan(bm(); fermi_energies=fermis, kmesh=kmesh_def,
                                adpt_kmesh=_getint(raw, "berry_curv_adpt_kmesh", 1),
                                adpt_thresh=_getfloat(raw, "berry_curv_adpt_kmesh_thresh", 100.0))
            vals = collect(eachcol(ahc))                  # 3 × nf matrix → per-Fermi vectors
            if length(fermis) > 1
                write_fermiscan(seedname * "-ahc-fermiscan.dat", fermis, vals)
                say("  * $(seedname)-ahc-fermiscan.dat")
            end
            for (ef, v) in zip(fermis, vals)
                say(@sprintf("  AHC (S/cm)  E_f=%10.4f   x: %10.4f  y: %10.4f  z: %10.4f",
                             ef, v[1], v[2], v[3]))
            end
        end
        if "morb" in tasks
            isempty(fermis) && error("berry_task=morb needs fermi_energy(_min/max)")
            vals = [orbital_magnetisation(mm(); fermi_energy=ef, kmesh=kmesh_def) for ef in fermis]
            if length(fermis) > 1
                write_fermiscan(seedname * "-morb-fermiscan.dat", fermis, vals)
                say("  * $(seedname)-morb-fermiscan.dat")
            end
            for (ef, v) in zip(fermis, vals)
                say(@sprintf("  M_orb (μ_B/cell)  E_f=%10.4f   x: %10.4f  y: %10.4f  z: %10.4f",
                             ef, v[1], v[2], v[3]))
            end
        end
        if "kubo" in tasks
            isempty(fermis) && error("berry_task=kubo needs fermi_energy")
            freqs = _pw_freq_list(raw, "kubo", _pw_freq_max(win, fermis, eig))
            res = optical_conductivity(bm(); fermi_energy=fermis[1], kmesh=kmesh_def,
                                       freqs=freqs,
                                       eigval_max=emax_kubo, smr_kubo...)
            write_kubo(seedname, res)
            say("  * $(seedname)-kubo_S_*.dat / -kubo_A_*.dat / -jdos.dat")
        end
        if "sc" in tasks
            isempty(fermis) && error("berry_task=sc needs fermi_energy")
            freqs = _pw_freq_list(raw, "kubo", _pw_freq_max(win, fermis, eig))
            sc = shift_current(seedname; fermi_energy=fermis[1], freqs=freqs, kmesh=kmesh_def,
                               phase_conv=_getint(raw, "sc_phase_conv", 1),
                               sc_eta=_getfloat(raw, "sc_eta", 0.04),
                               w_thr=_getfloat(raw, "sc_w_thr", 5.0),
                               eta_corr=_getbool(raw, "sc_use_eta_corr", true),
                               eigval_max=emax_kubo, smr_kubo...)
            write_shift_current(seedname, freqs, sc.sc)
            say("  * $(seedname)-sc_*.dat")
        end
        if "shc" in tasks
            isempty(fermis) && error("berry_task=shc needs fermi_energy(_min/max)")
            sm = shcmodel()
            if _getbool(raw, "tetrahedron_method", false)
                if _getbool(raw, "shc_freq_scan", false)
                    freqs = _pw_freq_list(raw, "kubo", _pw_freq_max(win, fermis, eig))
                    out = shc_tetra(sm; kmesh=kmesh_def, freqs=freqs, fermi_energy=fermis[1],
                                    shc_dirs...)
                    write_shc(seedname * "-shc-freqscan.dat", freqs, out; freq_scan=true)
                else
                    out = shc_tetra(sm; kmesh=kmesh_def, fermi_energies=fermis,
                                    shc_dirs...)
                    write_shc(seedname * "-shc-fermiscan.dat", fermis, out)
                end
            elseif _getbool(raw, "shc_freq_scan", false)
                freqs = _pw_freq_list(raw, "kubo", _pw_freq_max(win, fermis, eig))
                out = shc_freqscan(sm; freqs=freqs, fermi_energy=fermis[1], kmesh=kmesh_def,
                                   shc_dirs..., eigval_max=emax_kubo, smr_kubo...)
                write_shc(seedname * "-shc-freqscan.dat", freqs, out; freq_scan=true)
            else
                out = shc_fermiscan(sm; fermi_energies=fermis, kmesh=kmesh_def,
                                    shc_dirs..., eigval_max=emax_kubo, smr_kubo...)
                write_shc(seedname * "-shc-fermiscan.dat", fermis, out)
            end
            say("  * $(seedname)-shc-*.dat")
        end
        if "kdotp" in tasks
            kp = haskey(raw, "kdotp_kpoint") ? parse_f64.(split(raw["kdotp_kpoint"])) : [0.0, 0.0, 0.0]
            bands = haskey(raw, "kdotp_bands") ?
                    parse_range_list(raw["kdotp_bands"]) :
                    collect(1:_getint(raw, "kdotp_num_bands", 0))
            res = kdotp(bm(); kpoint=kp, bands=bands)
            write_kdotp(seedname, res)
            say("  * $(seedname)-kdotp_*.dat")
        end
    end

    # ---------------- gyrotropic ----------------
    if _getbool(raw, "gyrotropic", false)
        # tasks may be written without separators ("-C-dos-D0"), so look for each name
        ts = lowercase(get(raw, "gyrotropic_task", "-d0-dw-c-k-noa-dos"))
        gtasks = Tuple(sym for (key, sym) in (("-d0", :D0), ("-dw", :Dw), ("-c", :C),
                                              ("-k", :K), ("-noa", :NOA), ("-dos", :dos))
                       if occursin(key, ts))
        with_spin = occursin("-spin", ts)          # spin parts of K and NOA, from the .spn file
        m = :K in gtasks ? mm() : bm()
        # integration box: b1/b2/b3 rows (fractional) around gyrotropic_box_center
        box = Matrix{Float64}(I, 3, 3)
        for (r, key) in enumerate(("gyrotropic_box_b1", "gyrotropic_box_b2", "gyrotropic_box_b3"))
            haskey(raw, key) && (box[r, :] = parse_f64.(split(raw[key])))
        end
        center = haskey(raw, "gyrotropic_box_center") ?
                 parse_f64.(split(raw["gyrotropic_box_center"])) : [0.5, 0.5, 0.5]
        corner = center - 0.5 .* vec(sum(box; dims=1))
        res = gyrotropic(m;
                         tasks=gtasks, fermi_energies=fermis,
                         freqs=_pw_freq_list(raw, "gyrotropic", 0.0),
                         kmesh=_pw_kmesh(raw, "gyrotropic_kmesh", kmesh_glob),
                         smr_width=_getfloat(raw, "gyrotropic_smr_fixed_en_width",
                                             _getfloat(raw, "smr_fixed_en_width", 0.1)),
                         smr_max_arg=_getfloat(raw, "gyrotropic_smr_max_arg",
                                               _getfloat(raw, "smr_max_arg", 5.0)),
                         box=box, box_corner=corner,
                         degen_thresh=_getfloat(raw, "gyrotropic_degen_thresh", 0.0),
                         eigval_max=_pw_eigval_max(raw, "gyrotropic", win, eigmax),
                         spin=with_spin ? SpinModel(seedname) : nothing,
                         band_list=(haskey(raw, "gyrotropic_band_list") ?
                                    parse_range_list(raw["gyrotropic_band_list"]) : nothing))
        write_gyrotropic(seedname, res; tasks=gtasks, spin=with_spin)
        say("  * $(seedname)-gyrotropic-*.dat")
    end

    # ---------------- dos ----------------
    if _getbool(raw, "dos", false)
        emin = _getfloat(raw, "dos_energy_min", minimum(eig) - 0.6667)
        emax_ = _getfloat(raw, "dos_energy_max",
                          (win.dis_froz_max == -Inf ? eigmax : win.dis_froz_max) + 0.6667)
        step = _getfloat(raw, "dos_energy_step", 0.01)
        n = floor(Int, (emax_ - emin) / step + 1e-8) + 1
        es = [emin + (i - 1) * step for i in 1:n]
        spinm = _getbool(raw, "spin_decomp", false) ? SpinModel(seedname) : nothing
        project = haskey(raw, "dos_project") ?
                  parse_range_list(raw["dos_project"]) : nothing
        out = density_of_states(bm(); energies=es,
                                kmesh=_pw_kmesh(raw, "dos_kmesh", kmesh_glob),
                                spin=spinm, project=project, elec_per_state=elec_per_state,
                                spin_axis..., _pw_smearing(raw, "dos_")...)
        write_dos(seedname * "-dos.dat", out[1], out[2:end]...)
        say("  * $(seedname)-dos.dat")
    end

    # ---------------- kpath ----------------
    if _getbool(raw, "kpath", false)
        tokens = _pw_tokens(get(raw, "kpath_task", "bands"))
        ktasks0 = [Symbol(t) for t in tokens if t in ("bands", "curv", "morb", "shc")]
        if :morb in ktasks0 && !isfile(seedname * ".uHu")
            @warn "kpath morb task skipped: no $(seedname).uHu"
            filter!(!=(:morb), ktasks0)
        end
        ktasks = Tuple(ktasks0)
        colour = Symbol(lowercase(strip(get(raw, "kpath_bands_colour", "none"))))
        with_shc = :shc in ktasks || colour == :shc
        m = with_shc ? shcmodel() : (:morb in ktasks ? mm() : bm())
        res = kpath(m;
                    segments=kpath_segments(win),
                    num_points=_getint(raw, "kpath_num_points", 100),
                    tasks=ktasks,
                    bands_colour=colour,
                    spin=(colour == :spin ? SpinModel(seedname) : nothing),
                    spin_axis..., shc_dirs..., eigval_max=emax_kubo,
                    smr_width=(with_shc ? _pw_path_width(smr_kubo) : 0.0),
                    fermi_energy=(isempty(fermis) ? nothing : fermis[1]),
                    curv_unit=Symbol(lowercase(get(raw, "berry_curv_unit", "ang2"))))
        write_kpath(seedname, res)
        say("  * $(seedname)-path.kpt / -bands.dat / task files")
    end

    # ---------------- kslice ----------------
    if _getbool(raw, "kslice", false)
        tokens = _pw_tokens(get(raw, "kslice_task", "bands"))
        # fermi_lines is a plot-script task; its data is the bands grid we always write
        "fermi_lines" in tokens && !("bands" in tokens) && push!(tokens, "bands")
        stasks0 = [Symbol(t) for t in tokens if t in ("bands", "curv", "morb", "shc")]
        if :morb in stasks0 && !isfile(seedname * ".uHu")
            @warn "kslice morb task skipped: no $(seedname).uHu"
            filter!(!=(:morb), stasks0)
        end
        stasks = Tuple(stasks0)
        m = :shc in stasks ? shcmodel() : (:morb in stasks ? mm() : bm())
        n2d = haskey(raw, "kslice_2dkmesh") ? parse.(Int, split(raw["kslice_2dkmesh"])) : [50]
        mesh2 = length(n2d) == 1 ? (n2d[1], n2d[1]) : (n2d[1], n2d[2])
        res = kslice(m;
                     corner=(haskey(raw, "kslice_corner") ?
                             parse_f64.(split(raw["kslice_corner"])) : [0.0, 0.0, 0.0]),
                     b1=parse_f64.(split(get(raw, "kslice_b1", "1 0 0"))),
                     b2=parse_f64.(split(get(raw, "kslice_b2", "0 1 0"))),
                     mesh=mesh2, tasks=stasks, shc_dirs..., eigval_max=emax_kubo,
                     smr_width=(:shc in stasks ? _pw_path_width(smr_kubo) : 0.0),
                     fermi_energy=(isempty(fermis) ? nothing : fermis[1]),
                     curv_unit=Symbol(lowercase(get(raw, "berry_curv_unit", "ang2"))))
        write_kslice(seedname, res.coords, res.bands;
                     curv=(:curv in stasks ? res.curv : nothing),
                     morb=(:morb in stasks ? res.morb : nothing),
                     shc=(:shc in stasks ? res.shc : nothing))
        say("  * $(seedname)-kslice-*.dat")
    end

    # ---------------- geninterp ----------------
    if _getbool(raw, "geninterp", false)
        geninterp(bm(), seedname; alsofirstder=_getbool(raw, "geninterp_alsofirstder", false))
        say("  * $(seedname)_geninterp.dat")
    end

    # ---------------- boltzwann ----------------
    if _getbool(raw, "boltzwann", false)
        μmin = _getfloat(raw, "boltz_mu_min", NaN)
        μmax = _getfloat(raw, "boltz_mu_max", μmin)
        μstep = _getfloat(raw, "boltz_mu_step", 1.0)
        isnan(μmin) && error("boltzwann needs boltz_mu_min")
        nμ = max(1, floor(Int, (μmax - μmin) / μstep + 1e-8) + 1)
        mus = [μmin + (i - 1) * μstep for i in 1:nμ]
        Tmin = _getfloat(raw, "boltz_temp_min", 300.0)
        Tmax = _getfloat(raw, "boltz_temp_max", Tmin)
        Tstep = _getfloat(raw, "boltz_temp_step", 1.0)
        nT = max(1, floor(Int, (Tmax - Tmin) / Tstep + 1e-8) + 1)
        temps = [Tmin + (i - 1) * Tstep for i in 1:nT]
        # the TDF energy window is the disentanglement window (eig bounds when unset)
        wmin = win.dis_win_min == -Inf ? minimum(eig) : win.dis_win_min
        wmax = win.dis_win_max == Inf ? eigmax : win.dis_win_max
        r = boltzwann(bm();
                      kmesh=_pw_kmesh(raw, "boltz_kmesh", kmesh_glob),
                      relax_time=_getfloat(raw, "boltz_relax_time", 10.0),
                      mus=mus, temps=temps,
                      tdf_energy_step=_getfloat(raw, "boltz_tdf_energy_step", 0.001),
                      tdf_smr_width=_getfloat(raw, "boltz_tdf_smr_fixed_en_width", 0.0),
                      win=(wmin, wmax),
                      elec_per_state=elec_per_state,
                      dir_2d=_pw_2d_dir(get(raw, "boltz_2d_dir", "no")))
        write_boltzwann(seedname, r)
        say("  * $(seedname)_tdf/_elcond/_sigmas/_seebeck/_kappa.dat")
        if _getbool(raw, "boltz_calc_also_dos", false)
            emin = _getfloat(raw, "boltz_dos_energy_min", minimum(eig) - 0.6667)
            emax_ = _getfloat(raw, "boltz_dos_energy_max", eigmax + 0.6667)
            step = _getfloat(raw, "boltz_dos_energy_step", 0.001)
            n = floor(Int, (emax_ - emin) / step + 1e-8) + 1
            es = [emin + (i - 1) * step for i in 1:n]
            smr = _pw_smearing(raw, "boltz_dos_")
            _, d = density_of_states(bm(); energies=es,
                                     kmesh=_pw_kmesh(raw, "boltz_kmesh", kmesh_glob), smr...,
                                     elec_per_state=elec_per_state)
            write_boltzdos(seedname, es, d; smr_width=smr.smr_width, adaptive=smr.adaptive,
                           volume=cell_volume(bm().lattice))
            say("  * $(seedname)_boltzdos.dat")
        end
    end

    # ---------------- spin moment ----------------
    if _getbool(raw, "spin_moment", false)
        isempty(fermis) && error("spin_moment needs fermi_energy")
        r = spin_moment(SpinModel(seedname); fermi_energy=fermis[1],
                        kmesh=_pw_kmesh(raw, "spin_kmesh", kmesh_glob))
        say(@sprintf("  Spin moment (μ_B/cell): (%.6f %.6f %.6f)  |S| = %.6f",
                     r.moment..., norm(r.moment)))
    end

    return nothing
end
