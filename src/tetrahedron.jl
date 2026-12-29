# Spin Hall conductivity by the analytic tetrahedron method.
#
#   σ(ω) = (10⁸ e²/ħV)/2 · ⟨ Σ_n Σ_{m≠n} (−2) f_n J_nm / (Δ² − (ω + i0)²) ⟩_BZ ,  Δ = E_m − E_n,
#
# with J_nm = Im(j_nm v_mn) the spin-current/velocity product of Ryoo, Park and Souza,
# PRB 99, 235113 (2019). J is antisymmetric, so only the part of the zone where exactly one
# band of a pair is occupied contributes; the integral is taken over that region directly.
#
# Per tetrahedron of the mesh: E_n, E_m and J_nm are replaced by linear functions (20-point
# correction of Kawamura et al.), the region E_o < E_F ≤ E_e is cut out (Blöchl et al.) and
# each piece is integrated in closed form with the weights of `tetrahedron_kernels.jl`.
# Mesh points are k = ((i,j,l) + ½)/N.

using LinearAlgebra
using StaticArrays

# A mesh cell is divided into six tetrahedra around one of its four main diagonals. With the
# diagonal running from corner c₀ along the signs s (one sign per axis), every order (a, b, c)
# of the three axes gives the tetrahedron c₀, c₀ + s_a e_a, c₀ + s_a e_a + s_b e_b, c₀ + s:
# the six paths along cell edges from one end of the diagonal to the other.
const _AXIS_ORDERS = ((1, 2, 3), (2, 3, 1), (3, 1, 2), (1, 3, 2), (3, 2, 1), (2, 1, 3))

function _cell_tetrahedra(signs::NTuple{3,Int})
    start = SVector{3,Int}(ntuple(d -> signs[d] > 0 ? 0 : 1, 3))
    step(d) = SVector{3,Int}(ntuple(c -> c == d ? signs[d] : 0, 3))
    return [(start, start + step(a), start + step(a) + step(b), start + step(a) + step(b) + step(c))
            for (a, b, c) in _AXIS_ORDERS]
end

# The shortest main diagonal of the mesh cell gives the most compact tetrahedra, hence the
# smallest interpolation error.
function _shortest_diagonal(lattice::Lattice, mesh::NTuple{3,Int})
    candidates = ((1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1))
    # the tiny bias keeps the choice fixed when several diagonals are equally long
    len(s, i) = norm(lattice.B * (collect(s) ./ collect(mesh))) * (1 + 1e-9 * i)
    return candidates[argmin([len(s, i) for (i, s) in enumerate(candidates)])]
end

# Mesh offsets (−1…2 in each direction) of the 20 samples of each of the six tetrahedra.
_tetra_sample_offsets(signs::NTuple{3,Int}) =
    [NTuple{3,Int}(sum(λ[c] * corners[c] for c in 1:4))
     for λ in TETRA_POINTS, corners in _cell_tetrahedra(signs)]

# Corner gaps Δ = E_e − E_o are positive inside the region E_o < E_F ≤ E_e and vanish where
# the two linear bands cross at E_F. Along such a line ∫ J/Δ² diverges logarithmically; the
# divergence cancels against the region with the two bands interchanged, provided both are
# regularised alike. This is done by keeping the corner gaps of every piece above this floor
# (eV), which amounts to Δ → Δ + floor in the immediate vicinity of the line.
const _STATIC_GAP_FLOOR = 1.0e-9

"Samples on the shifted mesh: band energies `E[n, ik]` and numerators `J[n, m, ik]`."
struct _TetraSamples
    mesh::NTuple{3,Int}
    offsets::Matrix{NTuple{3,Int}}     # [sample, tetrahedron]: mesh offsets from the cell
    E::Matrix{Float64}
    J::Array{Float64,3}
end

@inline function _mesh_index(mesh::NTuple{3,Int}, i::Int, j::Int, l::Int)
    return 1 + mod(i, mesh[1]) + mesh[1] * (mod(j, mesh[2]) + mesh[2] * mod(l, mesh[3]))
end

function _shc_tetra_samples(sm, mesh::NTuple{3,Int}, γ::Int, α::Int, β::Int;
                            diagonal::NTuple{3,Int}=_shortest_diagonal(sm.bm.lattice, mesh))
    nw = num_wann(sm.bm)
    nk = prod(mesh)
    kpoints = Vector{SVector{3,Float64}}(undef, nk)
    for l in 0:mesh[3]-1, j in 0:mesh[2]-1, i in 0:mesh[1]-1
        kpoints[_mesh_index(mesh, i, j, l)] =
            SVector((i + 0.5) / mesh[1], (j + 0.5) / mesh[2], (l + 0.5) / mesh[3])
    end
    offsets = _tetra_sample_offsets(diagonal)
    samples = _TetraSamples(mesh, offsets, zeros(nw, nk), zeros(nw, nw, nk))
    threaded_ksum(
        (st, ik) -> _shc_tetra_sample!(samples, ik, sm, kpoints[ik], γ, α, β, st.work,
                                       st.scratch),
        () -> (work=BerryKWork(nw), scratch=ShcKScratch(nw)),
        nk)
    return samples
end

function _shc_tetra_sample!(samples::_TetraSamples, ik::Int, sm, kf, γ, α, β, work, scratch)
    E, J = shc_numerators!(scratch, sm, kf, γ, α, β, work)
    nw = length(E)
    for n in 1:nw
        samples.E[n, ik] = E[n]
    end
    for m in 1:nw, n in 1:nw
        samples.J[n, m, ik] = n == m ? 0.0 : J[n, m]
    end
    return nothing
end

"What to integrate: a Fermi-level scan at ω = 0 or a frequency scan at one Fermi level."
struct _TetraScan
    fermi_energies::Vector{Float64}
    freqs::Vector{Float64}             # empty for the static Fermi scan
    avoid_deg::Float64
    cut_variant::Int
end
_isstatic(scan::_TetraScan) = isempty(scan.freqs)
_noutput(scan::_TetraScan) = _isstatic(scan) ? length(scan.fermi_energies) : length(scan.freqs)

"Per-task scratch: corrected corner values of one tetrahedron and band-pair bookkeeping."
struct _TetraScratch
    acc::Vector{ComplexF64}
    E::Vector{SVector{4,Float64}}          # corrected corner energies per band
    J::Matrix{SVector{4,Float64}}          # corrected corner numerators per ordered pair
    whole::Matrix{Float64}                 # static integral over the uncut tetrahedron
    skip::Matrix{Bool}                     # pair degenerate at all four corners
end
_TetraScratch(nw::Int, nout::Int) =
    _TetraScratch(zeros(ComplexF64, nout), zeros(SVector{4,Float64}, nw),
                  zeros(SVector{4,Float64}, nw, nw), zeros(nw, nw), zeros(Bool, nw, nw))

# Corrected corner values: the 4×20 matrix of Kawamura et al. applied to the 20 samples.
function _corrected_corners!(st::_TetraScratch, s::_TetraSamples, i::Int, j::Int, l::Int,
                             itet::Int)
    fill!(st.E, zero(SVector{4,Float64}))
    fill!(st.J, zero(SVector{4,Float64}))
    nw = length(st.E)
    for p in 1:20
        off = s.offsets[p, itet]
        ik = _mesh_index(s.mesh, i + off[1], j + off[2], l + off[3])
        c = TETRA_CORRECTION[:, p]
        @inbounds for n in 1:nw
            st.E[n] += c * s.E[n, ik]
        end
        @inbounds for m in 1:nw, n in 1:nw
            st.J[n, m] += c * s.J[n, m, ik]
        end
    end
    return nothing
end

# Calls f(Δ, F, volume) for the pieces of the region E_o < E_F ≤ E_e of one tetrahedron:
# corner values of the gap E_e − E_o and of F, and the fraction of the volume.
@inline function _foreach_piece(f::Fn, Eo::SVector{4,Float64}, Ee::SVector{4,Float64},
                                F::SVector{4,Float64}, ef::Float64, variant::Int) where {Fn}
    no, below = cut_below(Eo, ef; variant)
    for a in 1:no
        Pa = below[a]
        ne, above = cut_below(-(Pa' * Ee), -ef; variant, inclusive=true)     # E_e ≥ E_F
        for b in 1:ne
            Q = Pa * above[b]
            f(Q' * (Ee - Eo), Q' * F, abs(det(Q)))
        end
    end
    return nothing
end

"∫ F/Δ² over one piece, in units of its |det t|; Δ > 0 there (see `_STATIC_GAP_FLOOR`)."
@inline _static_piece(Δ::SVector{4,Float64}, F::SVector{4,Float64}) =
    dot(F, tetra_weights(InverseSquareKernel(), max.(Δ, _STATIC_GAP_FLOOR)))

# ∫ F/(Δ² − (ω + i0)²) over one piece, ω ≠ 0, from
#   1/(Δ² − (ω+i0)²) = [PV 1/(Δ−ω) − PV 1/(Δ+ω)]/2ω + iπ [δ(Δ−ω) + δ(Δ+ω)]/2ω .
@inline function _dynamic_piece(Δ::SVector{4,Float64}, F::SVector{4,Float64}, ω::Float64)
    pv = tetra_weights(PrincipalValueKernel(), Δ .- ω) -
         tetra_weights(PrincipalValueKernel(), Δ .+ ω)
    δs = tetra_weights(DeltaKernel(), Δ .- abs(ω)) + tetra_weights(DeltaKernel(), Δ .+ abs(ω))
    return complex(dot(F, pv) / (2ω), π * dot(F, δs) / (2ω))
end

# One tetrahedron: add ∫ Σ_{o≠e} [E_o < E_F ≤ E_e] J_oe K(E_e − E_o) to st.acc.
function _tetra_integrate!(st::_TetraScratch, scan::_TetraScan)
    nw = length(st.E)
    static = _isstatic(scan)
    fill!(st.whole, NaN)
    # ω = 0: 1/Δ² is not integrable where bands stay degenerate (Kramers pairs); such a pair is
    # left out if all four corner gaps of the uncut tetrahedron are below avoid_deg.
    for e in 1:nw, o in 1:nw
        st.skip[o, e] = o == e || maximum(abs, st.E[e] - st.E[o]) < scan.avoid_deg
    end
    for (ie, ef) in enumerate(scan.fermi_energies), o in 1:nw
        Eo = st.E[o]
        minimum(Eo) < ef || continue
        for e in 1:nw
            Ee = st.E[e]
            (e != o && maximum(Ee) >= ef) || continue
            F = st.J[o, e]
            if !static
                _add_dynamic!(st.acc, scan.freqs, Eo, Ee, F, ef, st.skip[o, e], scan.cut_variant)
            elseif st.skip[o, e]
                continue
            elseif maximum(Eo) < ef && minimum(Ee) >= ef       # uncut: the same for many E_F
                isnan(st.whole[o, e]) && (st.whole[o, e] = _static_piece(Ee - Eo, F))
                st.acc[ie] += st.whole[o, e]
            else
                acc = st.acc
                _foreach_piece(Eo, Ee, F, ef, scan.cut_variant) do Δ, Fp, vol
                    acc[ie] += vol * _static_piece(Δ, Fp)
                end
            end
        end
    end
    return nothing
end

function _add_dynamic!(acc::Vector{ComplexF64}, freqs::Vector{Float64}, Eo, Ee, F, ef,
                       skip_static::Bool, variant::Int)
    _foreach_piece(Eo, Ee, F, ef, variant) do Δ, Fp, vol
        for (iw, ω) in enumerate(freqs)
            if ω != 0
                acc[iw] += vol * _dynamic_piece(Δ, Fp, ω)
            elseif !skip_static
                acc[iw] += vol * _static_piece(Δ, Fp)
            end
        end
    end
    return nothing
end

function _tetra_cell!(st::_TetraScratch, samples::_TetraSamples, scan::_TetraScan, icell::Int)
    n1, n2, _ = samples.mesh
    i, j, l = (icell - 1) % n1, ((icell - 1) ÷ n1) % n2, (icell - 1) ÷ (n1 * n2)
    for itet in 1:6
        _corrected_corners!(st, samples, i, j, l, itet)
        _tetra_integrate!(st, scan)
    end
    return nothing
end

# BZ average of Σ_n Σ_{m≠n} f_n J_nm / (Δ² − (ω+i0)²): every tetrahedron has |det t| = 1/N_cells.
function _tetra_bz_average(samples::_TetraSamples, scan::_TetraScan)
    nw = size(samples.E, 1)
    ncells = prod(samples.mesh)
    states = threaded_ksum((st, icell) -> _tetra_cell!(st, samples, scan, icell),
                           () -> _TetraScratch(nw, _noutput(scan)), ncells)
    return sum(st.acc for st in states) ./ ncells
end

"""
    shc_tetra(sm; kmesh, fermi_energies=nothing, freqs=nothing, fermi_energy=nothing,
              γ=3, α=1, β=2, cutoff=1e-4, avoid_deg=3e-4, cut_variant=1)

Spin Hall conductivity σ^{spin γ}_{αβ} in (ħ/e)·S/cm by the tetrahedron method on the
`kmesh` shifted by half a cell, with the higher-order correction of Kawamura et al.
`sm` is an `ShcModel` or an `ShcRyooModel`.

- `fermi_energies`: static conductivity for each Fermi level → `Vector{Float64}`.
- `freqs` and `fermi_energy`: σ(ω) on the frequency list (eV) → `Vector{ComplexF64}`.

`avoid_deg` (eV): at ω = 0 a band pair is left out in a tetrahedron where all four corner gaps
are below it (degenerate pairs). `cutoff` is accepted for compatibility of input files and
has no effect: the weights are evaluated by a series in the spread of close corner energies,
without moving them. `cut_variant` (1 or 2) selects the triangulation of the cut tetrahedra;
the result does not depend on it. All bands enter: an upper energy limit applied to single
mesh points would spoil the 20-point fit. A band exactly at the Fermi level counts as empty.
"""
function shc_tetra(sm::Union{ShcModel,ShcRyooModel}; kmesh::NTuple{3,Int},
                   fermi_energies::Union{Nothing,AbstractVector{<:Real}}=nothing,
                   freqs::Union{Nothing,AbstractVector{<:Real}}=nothing,
                   fermi_energy::Union{Nothing,Real}=nothing,
                   γ::Int=3, α::Int=1, β::Int=2, cutoff::Real=1e-4,
                   avoid_deg::Real=3e-4, cut_variant::Int=1)
    static = freqs === nothing
    if static
        fermi_energies === nothing &&
            error("shc_tetra: give fermi_energies, or freqs and fermi_energy")
        scan = _TetraScan(collect(Float64, fermi_energies), Float64[], avoid_deg, cut_variant)
    else
        fermi_energy === nothing && error("shc_tetra: a frequency scan needs fermi_energy")
        scan = _TetraScan([Float64(fermi_energy)], collect(Float64, freqs), avoid_deg,
                          cut_variant)
    end
    samples = _shc_tetra_samples(sm, kmesh, γ, α, β)
    prefactor = 1.0e8 * ELEM_CHARGE_SI^2 / (HBAR_SI * cell_volume(sm.bm.lattice)) / 2.0
    σ = (-2 * prefactor) .* _tetra_bz_average(samples, scan)
    return static ? real.(σ) : σ
end
