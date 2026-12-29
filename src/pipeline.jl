# High-level pipeline: run the full wannierisation for a model, auto-selecting the isolated-bands
# path (num_bands == num_wann) or the disentanglement path (num_bands > num_wann), then expose a
# uniform result that the interpolation routines consume.

"""
    WannierResult

Outcome of a full wannierisation. `U` is the final square gauge (num_wann × num_wann × nkpt);
`eig_interp` are the per-k energies to Fourier-interpolate (the DFT eigenvalues for the isolated
case, or the disentangled subspace eigenvalues), both num_wann × nkpt. After a symmetry-adapted
disentanglement the rows of `U` refer to a symmetric basis of the subspace, not to its energy
eigenstates; use `build_hr(model, result, irvec)`, which is right in every case.
"""
struct WannierResult
    U::Array{ComplexF64,3}
    Mrot::Array{ComplexF64,4}      # final-gauge num_wann overlaps (position operator, spreads)
    eig_interp::Union{Nothing,Matrix{Float64}}
    spread::SpreadResult
    disentangled::Bool
    omega_I::Float64
    niter::Int
    converged::Bool
    dis::Union{Nothing,DisentangleResult}
end

"""
    BandGauge

Complete Bloch-to-Wannier gauge returned by [`band_gauge`](@ref).
`band_indices[k]` contains the absolute one-based source band represented by each row of
`coefficients[k]`, and `centres_cartesian` stores the Wannier centres in Cartesian Å.
"""
struct BandGauge
    band_indices::Vector{Vector{Int}}
    coefficients::Vector{Matrix{ComplexF64}}
    centres_cartesian::Matrix{Float64}

    function BandGauge(band_indices, coefficients, centres_cartesian)
        indices = [Int.(collect(rows)) for rows in band_indices]
        matrices = [Matrix{ComplexF64}(C) for C in coefficients]
        centres = Matrix{Float64}(centres_cartesian)
        isempty(matrices) && throw(ArgumentError("a BandGauge must contain at least one k-point"))
        length(indices) == length(matrices) ||
            throw(DimensionMismatch("band_indices and coefficients must have the same length"))
        nw = size(first(matrices), 2)
        nw > 0 || throw(ArgumentError("a BandGauge must contain at least one Wannier function"))
        size(centres) == (3, nw) ||
            throw(DimensionMismatch("centres_cartesian must have size (3, $nw)"))
        all(isfinite, centres) || throw(ArgumentError("centres_cartesian must be finite"))
        identity_wannier = Matrix{ComplexF64}(I, nw, nw)
        for k in eachindex(matrices)
            rows, C = indices[k], matrices[k]
            isempty(rows) && throw(ArgumentError("band_indices[$k] must not be empty"))
            all(>(0), rows) ||
                throw(ArgumentError("band_indices[$k] must contain positive indices"))
            length(unique(rows)) == length(rows) ||
                throw(ArgumentError("band_indices[$k] must contain unique indices"))
            size(C) == (length(rows), nw) ||
                throw(DimensionMismatch(
                    "coefficients[$k] must have size ($(length(rows)), $nw)",
                ))
            all(isfinite, C) || throw(ArgumentError("coefficients[$k] must be finite"))
            isapprox(C' * C, identity_wannier; atol=1e-10, rtol=1e-10) ||
                throw(ArgumentError("coefficients[$k] must have orthonormal columns"))
        end
        new(indices, matrices, centres)
    end
end

"""
    band_gauge(model, result) -> BandGauge

Return the complete Bloch-to-Wannier coefficients from a finished wannierisation.

For isolated bands, the coefficients are the final square gauge `result.U` and the
absolute band rows are `1:model.num_bands`. For a disentangled calculation, this composes
the optimal-subspace embedding with the final localising rotation,
`result.dis.Uopt[k] * result.U[:, :, k]`, and uses the authoritative, possibly
non-contiguous rows retained in `result.dis.window_data.winbands`.
"""
function band_gauge(model::Model, result::WannierResult)
    nk = nkpt(model.kgrid)
    nw = model.num_wann
    size(result.U) == (nw, nw, nk) ||
        throw(DimensionMismatch("result.U is incompatible with the model"))
    size(result.spread.centres) == (3, nw) ||
        throw(DimensionMismatch("result centres are incompatible with the model"))

    indices = Vector{Vector{Int}}(undef, nk)
    coefficients = Vector{Matrix{ComplexF64}}(undef, nk)
    if result.disentangled
        dis = result.dis
        dis === nothing && error("disentangled result does not contain disentanglement data")
        length(dis.Uopt) == nk ||
            throw(DimensionMismatch("result.dis.Uopt is incompatible with the model"))
        length(dis.window_data.winbands) == nk ||
            throw(DimensionMismatch("result window data is incompatible with the model"))
        for k in 1:nk
            indices[k] = copy(dis.window_data.winbands[k])
            maximum(indices[k]; init=0) <= model.num_bands ||
                throw(DimensionMismatch("result band rows exceed model.num_bands"))
            size(dis.Uopt[k]) == (length(indices[k]), nw) ||
                throw(DimensionMismatch("result.dis.Uopt[$k] is incompatible with its band rows"))
            coefficients[k] = dis.Uopt[k] * @view(result.U[:, :, k])
        end
    else
        model.num_bands == nw ||
            throw(DimensionMismatch("an isolated result requires num_bands == num_wann"))
        rows = collect(1:model.num_bands)
        for k in 1:nk
            indices[k] = copy(rows)
            coefficients[k] = Matrix(@view result.U[:, :, k])
        end
    end
    BandGauge(indices, coefficients, result.spread.centres)
end

"""
    build_hr(model, result, irvec) -> (Hr, Hk)

Wannier-gauge Hamiltonian of a finished wannierisation, at the mesh k-points and in real space.
After disentanglement H(k) = C† diag(ε_k) C with the complete gauge C of [`band_gauge`](@ref), which
does not depend on the basis chosen inside the optimal subspace.
"""
function build_hr(model::Model, result::WannierResult, irvec::Vector{NTuple{3,Int}})
    result.disentangled || return build_hr(result.U, result.eig_interp, model.kgrid, irvec)
    gauge = band_gauge(model, result)
    Hk = stack(axes(result.U, 3)) do k
        C = gauge.coefficients[k]
        C' * (model.eig[gauge.band_indices[k], k] .* C)
    end
    return fourier_q_to_R(Hk, model.kgrid, irvec), Hk
end

"""
    run_wannier(model; win_min=-Inf, win_max=Inf, froz_min=-Inf, froz_max=nothing,
                dis_num_iter=200, dis_mix_ratio=0.5, algorithm=:rcg,
                num_iter=(algorithm === :rcg ? 1000 : 100), verbose=false) -> WannierResult

Keyword-first full pipeline. Disentangles first when `num_bands > num_wann` (using the given
energy windows, eV), then localises. `algorithm` selects the spread minimiser: `:rcg` (Riemannian
conjugate gradient with a true convergence criterion, for which `num_iter` is only a maximum — the
native default) or `:w90` (the
iterates of `wannier90.x` to within rounding, fixed `num_iter`).

The `run_wannier(model, win::WinInput)` / `run_wannier(seedname)` methods drive everything from a
parsed `.win` instead and default to `:w90` for drop-in parity with `wannier90.x`.
"""
function run_wannier(model::Model;
                     win_min::Float64=-Inf, win_max::Float64=Inf,
                     froz_min::Float64=-Inf, froz_max::Union{Nothing,Float64}=nothing,
                     dis_num_iter::Int=200, dis_mix_ratio::Float64=0.5,
                     algorithm::Symbol=:rcg,
                     num_iter::Int=default_num_iter(algorithm), verbose::Bool=false)
    if model.num_bands > model.num_wann
        dis = disentangle(model; win_min=win_min, win_max=win_max,
                          froz_min=froz_min, froz_max=froz_max,
                          num_iter=dis_num_iter, mix_ratio=dis_mix_ratio, verbose=verbose)
        res = localize(dis.U0, dis.Mrot0, model.bvectors;
                       num_iter=num_iter, algorithm=algorithm, verbose=verbose)
        return WannierResult(res.U, res.Mrot, dis.eigval_opt, res.spread, true, dis.omega_I, res.niter, res.converged, dis)
    else
        res = wannierise(model; num_iter=num_iter, algorithm=algorithm, verbose=verbose)
        return WannierResult(res.U, res.Mrot, model.eig, res.spread, false, res.spread.ΩI, res.niter, res.converged, nothing)
    end
end

"Compat method: drive the pipeline from a parsed `.win` (`:w90` optimiser)."
function run_wannier(model::Model, win::WinInput; verbose::Bool=false, sitesym=nothing)
    # Optional :w90-path localisation controls from the .win.
    lopts = Dict{Symbol,Any}()
    sitesym === nothing || (lopts[:sitesym] = sitesym)
    if _getbool(win.raw, "guiding_centres", false)
        # Branch-cut guides initialised from the projection centres (Cartesian Å), in WF order.
        projs = parse_projections(win)
        if length(projs) == model.num_wann
            lopts[:guides] = Matrix{Float64}(hcat([model.lattice.A * p.site for p in projs]...))
        end
    end
    if _getbool(win.raw, "precond", false)
        irvec, ndegen = wigner_seitz(model.lattice, model.kgrid.mp_grid)
        Rcart = [model.lattice.A * SVector{3,Float64}(r...) for r in irvec]
        lopts[:precond] = (kfrac=model.kgrid.frac, irvec=irvec, ndegen=ndegen, Rcart=Rcart)
    end
    # SLWF+C selective localisation (isolated case): route through the :rcg path which carries
    # the Ω_C objective + gradient. Active when slwf_num < num_wann.
    slwf = _slwf_from_win(win, model)
    # Stengel–Spaldin functional: alternative single-point objective. It stays on the :w90
    # optimiser, because its surface has several minima and the path decides which one is reached.
    # Guiding centres only steer the per-k log branch cut, which the single-point objective does
    # not evaluate — drop them.
    if _getbool(win.raw, "use_ss_functional", false)
        lopts[:ss] = ss_data(model.bvectors)
        delete!(lopts, :guides)
    end
    if slwf !== nothing || sitesym !== nothing
        algo, ni = :rcg, max(win.num_iter, 2000)      # SLWF+C / site_symmetry use the :rcg path
    elseif win.gamma_only
        # Jacobi sweeps over real rotations: real gauge, real WFs. Guiding centres do not steer
        # the sweeps, only the log branch of the centres.
        algo, ni = :gamma, win.num_iter
        (haskey(lopts, :ss) || haskey(lopts, :precond)) &&
            error("gamma_only does not support use_ss_functional / precond")
    else
        algo, ni = :w90, win.num_iter
    end
    # Step and convergence keywords; the :rcg route above keeps its own.
    if algo != :rcg
        lopts[:conv_tol] = _getfloat(win.raw, "conv_tol", CONV_TOL_DEFAULT)
        lopts[:conv_window] = _getint(win.raw, "conv_window", -1)
    end
    if algo == :w90
        lopts[:trial_step] = _getfloat(win.raw, "trial_step", 2.0)
        lopts[:num_cg_steps] = _getint(win.raw, "num_cg_steps", 5)
    end
    if model.num_bands > model.num_wann
        # win-aware disentanglement (honours dis_spheres / dis_froz_proj / dis_proj_* / windows;
        # with site_symmetry, the constrained Ω_I minimiser keeps the subspaces symmetry-adapted)
        dis = disentangle(model, win; verbose=verbose, sitesym=sitesym, gamma=win.gamma_only)
        # After disentanglement the gauge is square: the localisation phase symmetrises in the
        # Wannier representation.
        sitesym === nothing || (lopts[:sitesym] = wannier_only(sitesym))
        res = localize(dis.U0, dis.Mrot0, model.bvectors;
                       num_iter=ni, algorithm=algo, verbose=verbose, slwf=slwf, lopts...)
        return WannierResult(res.U, res.Mrot, dis.eigval_opt, res.spread, true, dis.omega_I,
                             res.niter, res.converged, dis)
    else
        res = wannierise(model; num_iter=ni, algorithm=algo, verbose=verbose, slwf=slwf, lopts...)
        return WannierResult(res.U, res.Mrot, model.eig, res.spread, false, res.spread.ΩI,
                             res.niter, res.converged, nothing)
    end
end

"Build an `SLWF` from the .win keywords (slwf_num/slwf_constrain/slwf_lambda/slwf_centres), or nothing."
function _slwf_from_win(win::WinInput, model::Model)
    num = _getint(win.raw, "slwf_num", model.num_wann)
    num >= model.num_wann && return nothing        # slwf_num == num_wann → selective_loc off
    constrain = _getbool(win.raw, "slwf_constrain", false)
    lambda = _getfloat(win.raw, "slwf_lambda", 1.0)
    centres = zeros(3, num)
    if constrain && haskey(win.blocks, "slwf_centres")
        for ln in win.blocks["slwf_centres"]
            t = split(ln)
            length(t) >= 4 || continue
            iw = parse(Int, t[1])
            1 <= iw <= num || continue
            centres[:, iw] = model.lattice.A * SVector{3,Float64}(parse_f64.(t[2:4])...)
        end
    end
    return SLWF(num, lambda, constrain, centres)
end

"""
    run_wannier(seedname; verbose=false) -> (model, WinInput, WannierResult)

Convenience: read `seedname.{win,amn,mmn,eig}` and run the full pipeline.
"""
function run_wannier(seedname::AbstractString; verbose::Bool=false)
    model = read_model(seedname)
    win = read_win(seedname * ".win")
    # site_symmetry: load the .dmn (symmetry-adapted Wannier functions).
    ss = nothing
    if _getbool(win.raw, "site_symmetry", false) && isfile(seedname * ".dmn")
        ss = read_dmn(seedname * ".dmn", model.num_bands, model.num_wann;
                      eps=_getfloat(win.raw, "symmetrize_eps", 1e-3))
    end
    return model, win, run_wannier(model, win; verbose=verbose, sitesym=ss)
end

"""
    interpolate(model, result, kpts; use_ws_distance=false) -> energies

Interpolate band energies (num_wann × npts) at fractional k-points `kpts`, using the wannierised
gauge and (subspace) eigenvalues in `result`. Requires `result.eig_interp !== nothing`. With
`use_ws_distance=true` the per-Wannier-pair minimal-image improvement (the reference default) is
applied — slightly more accurate near cell boundaries.
"""
function interpolate(model::Model, result::WannierResult, kpts::Vector{SVector{3,Float64}};
                     use_ws_distance::Bool=false)
    result.eig_interp !== nothing ||
        error("no band energies available for interpolation (isolated case without .eig)")
    if use_ws_distance
        irvec, ndegen = wigner_seitz(model.lattice, model.kgrid.mp_grid)
        Hr, _ = build_hr(model, result, irvec)
        return interpolate_bands_ws(Hr, irvec, ndegen, result.spread.centres,
                                    model.lattice, model.kgrid.mp_grid, kpts)
    end
    return bands(hamiltonian_operator(model, result), kpts)
end
