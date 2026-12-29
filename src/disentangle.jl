# Disentanglement of entangled bands (Souza, Marzari, Vanderbilt, PRB 65, 035109 (2001), "SMV01").
#
# At each k the bands kept by the energy or projectability windows span an n(k)-dimensional space.
# In it we look for the num_wann-dimensional subspace, with orthonormal basis V(k), that contains
# the frozen bands and minimises the gauge-invariant spread
#
#   Ω_I[V] = (1/N_k) Σ_k Σ_b w_b [N_w − Σ_mn |(V(k)† M(k,b) V(k+b))_mn|²]
#          = N_w Σ_b w_b − (1/N_k) Σ_k tr(V(k)† Z(k) V(k)),
#   Z(k)   = Σ_b w_b X X†,   X = M(k,b) V(k+b).
#
# Z(k) over all kept bands is therefore the only quantity an iteration needs: its non-frozen block
# has the new V(k) as leading eigenvectors, and its trace over V(k) gives Ω_I.

using LinearAlgebra
using StaticArrays

# ---------------------------------------------------------------------------
# Windows
# ---------------------------------------------------------------------------

"""
Which bands take part at each k-point. "Kept" bands are numbered by position 1…`num_kept[k]` in
`winbands[k]`; that list may have gaps when bands are chosen by projectability.
"""
struct WindowData
    first_band::Vector{Int}            # absolute index of the lowest kept band
    num_kept::Vector{Int}              # number of kept bands
    num_frozen::Vector{Int}            # number of frozen bands
    frozen_rows::Vector{Vector{Int}}   # positions of the frozen bands among the kept ones
    free_rows::Vector{Vector{Int}}     # positions of the other kept bands
    is_frozen::Vector{Vector{Bool}}    # frozen mask over the kept bands
    has_frozen::Bool                   # whether the calculation uses frozen bands
    winbands::Vector{Vector{Int}}      # absolute indices of the kept bands, ascending
end

"Windows whose kept bands are contiguous, starting at `first_band[k]`."
WindowData(first_band, num_kept, num_frozen, frozen_rows, free_rows, is_frozen, has_frozen) =
    WindowData(first_band, num_kept, num_frozen, frozen_rows, free_rows, is_frozen, has_frozen,
               [collect(range(first; length)) for (first, length) in zip(first_band, num_kept)])

"Windows from the kept bands and their frozen mask; checks that `num_wann` functions fit."
function WindowData(winbands::Vector{Vector{Int}}, is_frozen::Vector{Vector{Bool}},
                    has_frozen::Bool, num_wann::Int)
    for (k, (bands, mask)) in enumerate(zip(winbands, is_frozen))
        length(bands) >= num_wann ||
            error("disentangle: only $(length(bands)) bands in the outer window at k-point $k, " *
                  "fewer than num_wann = $num_wann")
        count(mask) <= num_wann ||
            error("disentangle: $(count(mask)) frozen bands at k-point $k, " *
                  "more than num_wann = $num_wann")
    end
    return WindowData(first.(winbands), length.(winbands), count.(is_frozen), findall.(is_frozen),
                      [findall(!, mask) for mask in is_frozen], is_frozen, has_frozen, winbands)
end

"Test for the frozen energy window; no band passes without an upper edge."
_in_frozen_window(froz_min, froz_max) = ε -> froz_max !== nothing && froz_min <= ε <= froz_max

"""
    energy_windows(eig, num_wann; win_min, win_max, froz_min, froz_max, spheres, kfrac, recip,
                sphere_first_wann) -> WindowData

Keep the bands inside the outer window `[win_min, win_max]` and freeze those inside
`[froz_min, froz_max]` (SMV01 Sec. III; no frozen bands if `froz_max` is `nothing`).

`spheres` is a list of `(centre, radius)`, fractional and Å⁻¹. Disentanglement then acts only
at k-points inside a sphere (or a periodic image). Elsewhere the `num_wann` bands from
`sphere_first_wann` on are kept, whatever their energy. `kfrac` and `recip` (columns b_i) are
needed for this test.
"""
function energy_windows(eig::Matrix{Float64}, num_wann::Int;
                     win_min::Float64=-Inf, win_max::Float64=Inf,
                     froz_min::Float64=-Inf, froz_max::Union{Nothing,Float64}=nothing,
                     spheres=nothing, kfrac=nothing, recip=nothing, sphere_first_wann::Int=1)
    num_bands, nk = size(eig)
    in_frozen = _in_frozen_window(froz_min, froz_max)
    outside = sphere_first_wann:sphere_first_wann+num_wann-1
    spheres === nothing || issubset(outside, 1:num_bands) ||
        error("disentangle: bands $outside kept outside dis_spheres exceed 1:$num_bands")
    winbands = map(1:nk) do k
        spheres === nothing || _in_any_sphere(kfrac[k], spheres, recip) || return collect(outside)
        bands = findall(ε -> win_min <= ε <= win_max, @view eig[:, k])
        isempty(bands) && error("disentangle: no band in [$win_min, $win_max] eV at k-point $k")
        return bands
    end
    is_frozen = [Bool[in_frozen(eig[n, k]) for n in winbands[k]] for k in 1:nk]
    return WindowData(winbands, is_frozen, froz_max !== nothing, num_wann)
end

"Whether k-point `kf`, or a periodic image of it, lies strictly inside one of the `spheres`."
_in_any_sphere(kf, spheres, recip)::Bool = any(spheres) do (centre, radius)
    Δ = kf - SVector{3,Float64}(centre...)
    norm(recip * (Δ - round.(Δ))) < radius
end

"""
    projectability_windows(eig, A, num_wann; win_min, win_max, froz_min, froz_max, proj_min,
                     proj_max) -> WindowData

Windows from the projectabilities `p_n(k) = Σ_w |A_nw(k)|²` (Qiao, Pizzi, Marzari, npj Comput.
Mater. 9, 208 (2023)). Among the bands in `[win_min, win_max]`, those with `p ≥ proj_max` or
inside the frozen window (if given) are frozen, and those with `p < proj_min` are dropped.
"""
function projectability_windows(eig::Matrix{Float64}, A::Array{ComplexF64,3}, num_wann::Int;
                          win_min::Float64=-Inf, win_max::Float64=Inf,
                          froz_min::Float64=-Inf, froz_max::Union{Nothing,Float64}=nothing,
                          proj_min::Float64=0.0, proj_max::Float64=1.0)
    nk = size(eig, 2)
    in_frozen = _in_frozen_window(froz_min, froz_max)
    winbands = Vector{Vector{Int}}(undef, nk)
    is_frozen = Vector{Vector{Bool}}(undef, nk)
    for k in 1:nk
        bands, mask = Int[], Bool[]
        for n in axes(eig, 1)
            win_min <= eig[n, k] <= win_max || continue
            p = _projectability(@view(A[n, :, k]), n, k)
            freeze = p >= proj_max || in_frozen(eig[n, k])
            (freeze || p >= proj_min) || continue
            push!(bands, n)
            push!(mask, freeze)
        end
        isempty(bands) && error("disentangle: no band kept at k-point $k")
        winbands[k], is_frozen[k] = bands, mask
    end
    return WindowData(winbands, is_frozen, froz_max !== nothing || any(any, is_frozen), num_wann)
end

"Projectability of band `n` at k-point `k`; the trial orbitals must be close to orthonormal."
function _projectability(a, n::Int, k::Int)
    p = sum(abs2, a)
    p <= 1.05 || error("disentangle: projectability $p > 1 for band $n at k-point $k; " *
                       "are the trial orbitals orthonormal?")
    return min(p, 1.0)
end

"""
    slim_data(eig, A, M, kpb, wd) -> (eigwin, Awin, Mwin)

Energies, projections and overlaps restricted to the kept bands: `eigwin[k]`, `Awin[k]` and
`Mwin[k][b]` (n(k) × n(k+b)).
"""
function slim_data(eig, A, M, kpb, wd::WindowData)
    bands, nk = wd.winbands, size(eig, 2)
    eigwin = [eig[bands[k], k] for k in 1:nk]
    Awin = [A[bands[k], :, k] for k in 1:nk]
    Mwin = [[M[bands[k], bands[kpb[b, k]], b, k] for b in axes(M, 3)] for k in 1:nk]
    return eigwin, Awin, Mwin
end

# ---------------------------------------------------------------------------
# Trial subspace
# ---------------------------------------------------------------------------

"Isometry closest to `A` (unitary polar factor `U·V†` of `A = U·Σ·V†`)."
function svd_orthonormalize(A::AbstractMatrix{<:Union{Float64,ComplexF64}})
    F = svd(A)
    return F.U * F.Vt
end

"""
    trial_subspaces(Awin, wd, num_wann) -> Uopt

Trial subspace at each k: the span of the projected trial orbitals, corrected to contain the
frozen bands.
"""
function trial_subspaces(Awin::Vector{Matrix{ComplexF64}}, wd::WindowData, num_wann::Int)
    Uopt = svd_orthonormalize.(Awin)
    wd.has_frozen && lock_frozen_bands!(Uopt, wd, num_wann)
    return Uopt
end

"""
    lock_frozen_bands!(Uopt, wd, num_wann) -> Uopt

Force the f frozen bands into each trial subspace. Columns 1…f become unit vectors on them; the
other num_wann − f columns are the directions in the non-frozen bands with the largest weight in
the trial subspace, i.e. the leading eigenvectors of QPQ (SMV01 Sec. III.G, Eq. 27).

With W the non-frozen rows of the trial V, that block of QPQ is WW†, so the vectors are the
leading left singular vectors of W. They have no component on the frozen bands and stay
orthonormal even if some of the weights vanish.
"""
function lock_frozen_bands!(Uopt::Vector{Matrix{ComplexF64}}, wd::WindowData, num_wann::Int)
    for (k, V) in enumerate(Uopt)
        f, free = wd.num_frozen[k], wd.free_rows[k]
        f == 0 && continue
        W = svd(V[free, :]).U
        fill!(V, 0)
        for (column, row) in enumerate(wd.frozen_rows[k])
            V[row, column] = 1
        end
        V[free, f+1:num_wann] = @view W[:, 1:num_wann-f]
    end
    return Uopt
end

# ---------------------------------------------------------------------------
# Minimisation of Ω_I
# ---------------------------------------------------------------------------

"""
    zmatrix(Mwin, Uopt, kpb, wb) -> Z

`Z(k) = Σ_b w_b X X†` with `X = M(k,b) V(k+b)`, over all kept bands of each k-point: SMV01
Eq. 21 extended to the frozen rows.
"""
function zmatrix(Mwin, Uopt::Vector{Matrix{ComplexF64}}, kpb::Matrix{Int}, wb::Matrix{Float64})
    Z = Vector{Matrix{ComplexF64}}(undef, length(Uopt))
    @maybe_threads (length(Uopt) >= SUBSPACE_THREAD_MIN) for k in 1:length(Uopt)
        Z[k] = _zmatrix_kpoint(Mwin[k], Uopt, @view(kpb[:, k]), @view(wb[:, k]))
    end
    return Z
end

# Each k-point costs several matrix products and an eigenproblem, so threads pay off early.
const SUBSPACE_THREAD_MIN = 16

function _zmatrix_kpoint(Mk::Vector{Matrix{ComplexF64}}, Uopt::Vector{Matrix{ComplexF64}},
                         neighbours, weights)
    n, num_wann = size(Mk[1], 1), size(Uopt[1], 2)
    Z = zeros(ComplexF64, n, n)
    X = Matrix{ComplexF64}(undef, n, num_wann)
    for (b, kb) in enumerate(neighbours)
        mul!(X, Mk[b], Uopt[kb])
        BLAS.herk!('U', 'N', weights[b], X, 1.0, Z)
    end
    for j in 1:n, i in 1:j-1                 # herk! fills the upper triangle only
        Z[j, i] = conj(Z[i, j])
    end
    return Z
end

"Weight `tr(V† Z V)` of the subspace `V` in `Z`; Ω_I is what is missing from `N_w Σ_b w_b`."
_subspace_weight(V, Z) = real(dot(V, Z * V))

"""
    omega_invariant(Uopt, Z, wb) -> Ω_I

Gauge-invariant spread (SMV01 Eq. 12) of the subspaces `Uopt`, given `Z = zmatrix(…)` computed
from these same subspaces.
"""
function omega_invariant(Uopt, Z, wb::Matrix{Float64})
    num_wann = size(first(Uopt), 2)
    return (num_wann * sum(wb) - sum(_subspace_weight.(Uopt, Z))) / length(Uopt)
end

"""
    _minimise_omega_I!(Uopt, Mwin, bv, wd; num_iter, mix_ratio, conv_tol, conv_window, sitesym,
                       verbose) -> (Ω_I, trace)

Self-consistent minimisation of Ω_I (SMV01 Sec. III). In iteration i the free part of V(k) is
replaced by the leading eigenvectors of the mixed `Z̄_i = β Z_i + (1−β) Z̄_{i−1}`, where Z_i holds
the neighbours' subspaces of iteration i−1 for all k. `trace` lists `(i, Ω_prev, Ω_new, Δ)`:
Ω_prev is the value predicted from the eigenvalues of Z̄_i, equal to Ω_I[V_{i−1}] at
self-consistency; Ω_new is Ω_I[V_i]; and Δ = Ω_prev/Ω_new − 1.
"""
function _minimise_omega_I!(Uopt::Vector{Matrix{ComplexF64}}, Mwin, bv::BVectors, wd::WindowData;
                            num_iter::Int, mix_ratio::Float64, conv_tol::Float64,
                            conv_window::Int, sitesym, verbose::Bool)
    nk, num_wann = length(Uopt), size(Uopt[1], 2)
    trace = Tuple{Int,Float64,Float64,Float64}[]
    Z = zmatrix(Mwin, Uopt, bv.kpb, bv.wb)
    Ω = omega_invariant(Uopt, Z, bv.wb)
    Zmix = Matrix{ComplexF64}[]
    settled = 0                                  # iterations in a row with |Δ| < conv_tol
    for iter in 1:num_iter
        Zfree = _free_blocks(Z, wd, sitesym)
        if iter == 1
            Zmix = Zfree
        else
            for (mixed, new) in zip(Zmix, Zfree)
                mixed .= mix_ratio .* new .+ (1 - mix_ratio) .* mixed
            end
        end
        weight = _update_subspaces!(Uopt, Zmix, Z, wd, sitesym)
        Ωprev = (num_wann * sum(bv.wb) - weight) / nk
        Z = zmatrix(Mwin, Uopt, bv.kpb, bv.wb)
        Ω = omega_invariant(Uopt, Z, bv.wb)
        Δ = Ωprev / Ω - 1
        push!(trace, (iter, Ωprev, Ω, Δ))
        verbose && @info "disentangle" iter omega_I_prev = Ωprev omega_I = Ω delta = Δ
        settled = abs(Δ) < conv_tol ? settled + 1 : 0
        settled >= max(conv_window, 1) && break
    end
    return Ω, trace
end

"The part of each Z(k) that acts on the non-frozen bands."
_free_blocks(Z, wd::WindowData, ::Nothing) =
    [Zk[free, free] for (Zk, free) in zip(Z, wd.free_rows)]

"""
Update every V(k) from `Zmix`; returns the total weight `Σ_k tr(V† Z V)` it predicts. The frozen
columns do not change and contribute their diagonal elements of the unmixed `Z`.
"""
function _update_subspaces!(Uopt, Zmix, Z, wd::WindowData, ::Nothing)
    weight = zeros(length(Uopt))
    @maybe_threads (length(Uopt) >= SUBSPACE_THREAD_MIN) for k in 1:length(Uopt)
        weight[k] = sum(m -> real(Z[k][m, m]), wd.frozen_rows[k]; init=0.0) +
                    _update_free_columns!(Uopt[k], Zmix[k], wd.free_rows[k])
    end
    return sum(weight)
end

"Put the leading eigenvectors of `Zfree` in the last columns of `V`; returns their eigenvalues' sum."
function _update_free_columns!(V::Matrix{ComplexF64}, Zfree::Matrix{ComplexF64}, free::Vector{Int})
    n, num_wann = size(V)
    nfree = length(free)
    f = n - nfree
    f == num_wann && return 0.0
    values, vectors = _hermitian_eigen!(copy(Zfree))
    leading = nfree-(num_wann-f)+1:nfree
    V[free, f+1:num_wann] = @view vectors[:, leading]
    return sum(@view values[leading])
end

# --- Symmetry-adapted subspaces (Sakuma, PRB 87, 235109 (2013)) ---
#
# Z is averaged over the symmetry star onto one representative k per star, the constrained
# maximisation is done there, and V on the rest of the star follows by symmetry.

"Error unless the windows fit the band representation of the `.dmn` file."
function _check_symmetry_windows(wd::WindowData)
    any(>(0), wd.num_frozen) && error("site_symmetry: frozen bands are not supported")
    # The representation matrices are indexed from the first band of the calculation.
    all(==(1:wd.num_kept[1]), wd.winbands) ||
        error("site_symmetry: all k-points must keep the same bands 1:n in the outer window")
end

_free_blocks(Z, ::WindowData, sitesym) = symmetrize_zmatrix!(copy.(Z), sitesym)

function _update_subspaces!(Uopt, Zmix, Z, wd::WindowData, sitesym)
    # Zmix at a representative is summed over its star, so tr λ counts the whole star.
    weight = sum(sitesym.ir2ik) do k
        real(tr(optimal_symmetric_subspace!(Uopt[k], Zmix[k], sitesym, k, wd.num_kept[k])))
    end
    _symmetrize_uopt!(Uopt, sitesym)
    return weight
end

"Make the subspace bases obey the symmetry relations between and within the stars."
function _symmetrize_uopt!(Uopt::Vector{Matrix{ComplexF64}}, sitesym)
    U = stack(Uopt)
    symmetrize_u!(U, sitesym, sitesym.d_band, sitesym.d_wann)
    for k in eachindex(Uopt)
        Uopt[k] .= @view U[:, :, k]
    end
    return Uopt
end

# ---------------------------------------------------------------------------
# Driver
# ---------------------------------------------------------------------------

"Result of disentanglement, ready for MV localisation and interpolation."
struct DisentangleResult
    U0::Array{ComplexF64,3}        # initial square gauge (num_wann × num_wann × nkpt)
    Mrot0::Array{ComplexF64,4}     # num_wann×num_wann gauge overlaps for the localiser
    eigval_opt::Matrix{Float64}    # subspace eigenvalues (num_wann × nkpt), for interpolation
    Uopt::Vector{Matrix{ComplexF64}}  # optimal-subspace embeddings (num_kept × num_wann) per k
    omega_I::Float64               # converged Ω_I (invariant through localisation)
    omega_I_trace::Vector{Tuple{Int,Float64,Float64,Float64}}  # (iter, ΩI(i-1), ΩI(i), Δ)
    niter::Int
    window_data::WindowData        # authoritative absolute band rows retained for consumers
end

"""
    disentangle(model; win_min, win_max, froz_min, froz_max, num_iter=200, mix_ratio=0.5,
                conv_tol=1e-10, conv_window=3, verbose=false, spheres, sphere_first_wann=1,
                froz_proj=false, proj_min=0.0, proj_max=1.0, sitesym, gamma=false)
        -> DisentangleResult
    disentangle(model, win::WinInput; kwargs...)

Extract the `num_wann`-dimensional subspace of minimal Ω_I from the bands in the outer window
(energies in eV) and the starting gauge for its localisation. The iteration stops when the
relative change of Ω_I stays below `conv_tol` for `conv_window` iterations.

- `froz_max = nothing` means no frozen window. `spheres` and `sphere_first_wann`: see
  [`energy_windows`](@ref).
- `froz_proj` selects and freezes bands by projectability ([`projectability_windows`](@ref)).
- `sitesym` keeps the subspaces symmetry-adapted. `gamma` returns a real gauge (one k-point).
"""
function disentangle(model::Model;
                     win_min::Float64=-Inf, win_max::Float64=Inf,
                     froz_min::Float64=-Inf, froz_max::Union{Nothing,Float64}=nothing,
                     num_iter::Int=200, mix_ratio::Float64=0.5,
                     conv_tol::Float64=1e-10, conv_window::Int=3, verbose::Bool=false,
                     spheres=nothing, sphere_first_wann::Int=1,
                     froz_proj::Bool=false, proj_min::Float64=0.0, proj_max::Float64=1.0,
                     sitesym=nothing, gamma::Bool=false)
    eig, bv, num_wann = model.eig, model.bvectors, model.num_wann
    eig === nothing && error("disentangle: band energies (.eig) are required")
    gamma && nkpt(model.kgrid) != 1 && error("disentangle: gamma requires a single k-point")
    all(issorted, eachcol(eig)) ||
        @warn "disentangle: band energies are not in ascending order at every k-point"

    energies = (; win_min, win_max, froz_min, froz_max)
    wd = froz_proj ?
         projectability_windows(eig, model.A, num_wann; energies..., proj_min, proj_max) :
         energy_windows(eig, num_wann; energies..., spheres, kfrac=model.kgrid.frac,
                     recip=model.lattice.B, sphere_first_wann)
    eigwin, Awin, Mwin = slim_data(eig, model.A, model.M, bv.kpb, wd)

    Uopt = trial_subspaces(Awin, wd, num_wann)
    if sitesym !== nothing
        _check_symmetry_windows(wd)
        _symmetrize_uopt!(Uopt, sitesym)
    end
    omega_I, trace = _minimise_omega_I!(Uopt, Mwin, bv, wd; num_iter, mix_ratio, conv_tol,
                                        conv_window, sitesym, verbose)

    gamma && (Uopt[1] = realify_subspace(Uopt[1]))
    eigval_opt = _subspace_energies!(Uopt, eigwin; rotate=(sitesym === nothing), gamma)
    U0 = _starting_gauge(Uopt, Awin, sitesym, gamma)
    Mrot0 = _subspace_overlaps(Mwin, Uopt, U0, bv.kpb)
    return DisentangleResult(U0, Mrot0, eigval_opt, Uopt, omega_I, trace, length(trace), wd)
end

_hermitian_eigen!(H::Matrix{Float64}) = LAPACK.syev!('V', 'U', H)   # see wannierise.jl

"""
Eigenvalues of the Hamiltonian in each subspace, `V† diag(ε) V` (SMV01 Sec. III.E), ascending.
With `rotate`, the columns of V become the eigenvectors; a symmetry-adapted basis must stay as
it is.
"""
function _subspace_energies!(Uopt, eigwin; rotate::Bool, gamma::Bool)
    eigval_opt = Matrix{Float64}(undef, size(Uopt[1], 2), length(Uopt))
    for (k, V) in enumerate(Uopt)
        H = V' * (eigwin[k] .* V)
        values, vectors = _hermitian_eigen!(gamma ? real(H) : H)
        eigval_opt[:, k] = values
        rotate && (Uopt[k] = V * vectors)
    end
    return eigval_opt
end

"Square gauge at each k closest to the trial orbitals: the unitary polar factor of V†A."
function _starting_gauge(Uopt, Awin, sitesym, gamma::Bool)
    num_wann = size(Uopt[1], 2)
    U0 = zeros(ComplexF64, num_wann, num_wann, length(Uopt))
    for k in (sitesym === nothing ? eachindex(Uopt) : sitesym.ir2ik)
        S = Uopt[k]' * Awin[k]
        U0[:, :, k] = gamma ? svd_orthonormalize(real(S)) : svd_orthonormalize(S)
    end
    if sitesym !== nothing                       # both sides now carry the Wannier representation
        inner = wannier_only(sitesym)
        symmetrize_u!(U0, inner, inner.d_band, inner.d_wann)
    end
    return U0
end

"Overlaps between the starting Wannier-gauge states, `(V U0)(k)† M(k,b) (V U0)(k+b)`."
function _subspace_overlaps(Mwin, Uopt, U0::Array{ComplexF64,3}, kpb::Matrix{Int})
    num_wann, _, nk = size(U0)
    W = [Uopt[k] * @view(U0[:, :, k]) for k in 1:nk]
    Mrot0 = Array{ComplexF64,4}(undef, num_wann, num_wann, size(kpb, 1), nk)
    @maybe_threads (nk >= SUBSPACE_THREAD_MIN) for k in 1:nk
        for b in axes(kpb, 1)
            mul!(view(Mrot0, :, :, b, k), W[k]', Mwin[k][b] * W[kpb[b, k]])
        end
    end
    return Mrot0
end

"Compat method: pull the windows and iteration controls from a parsed `.win`."
function disentangle(model::Model, win::WinInput; kwargs...)
    # dis_spheres block: `kx ky kz radius` rows (fractional k, radius Å⁻¹ 2π convention)
    spheres = nothing
    sphere_first_wann = _getint(win.raw, "dis_spheres_first_wann", 1)
    if _getint(win.raw, "dis_spheres_num", 0) > 0 && haskey(win.blocks, "dis_spheres")
        spheres = Tuple{SVector{3,Float64},Float64}[]
        for ln in win.blocks["dis_spheres"]
            t = split(ln)
            length(t) >= 4 || continue
            push!(spheres, (SVector{3,Float64}(parse_f64.(t[1:3])...), parse_f64(t[4])))
        end
    end
    # PDWF: projectability frozen window
    froz_proj = _getbool(win.raw, "dis_froz_proj", false)
    proj_min = _getfloat(win.raw, "dis_proj_min", 0.0)
    proj_max = _getfloat(win.raw, "dis_proj_max", 1.0)
    return disentangle(model;
        win_min=win.dis_win_min, win_max=win.dis_win_max,
        froz_min=win.dis_froz_min,
        froz_max=(win.dis_froz_max == -Inf ? nothing : win.dis_froz_max),
        num_iter=win.dis_num_iter, mix_ratio=win.dis_mix_ratio,
        conv_tol=_getfloat(win.raw, "dis_conv_tol", 1e-10),
        conv_window=_getint(win.raw, "dis_conv_window", 3),
        spheres=spheres, sphere_first_wann=sphere_first_wann,
        froz_proj=froz_proj, proj_min=proj_min, proj_max=proj_max, kwargs...)
end
