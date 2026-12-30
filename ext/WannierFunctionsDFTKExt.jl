# Package extension: build a WannierFunctions `Model` from a DFTK.jl SCF result, so an
# all-Julia DFT → Wannier pipeline runs in memory with no file round-trip or external binary.
# Loaded automatically when both WannierFunctions and DFTK are present.
#
# The neighbour b-vector list comes from WannierFunctions' own kmesh search (the `-pp` code
# path, byte-compatible with wannier90), and the overlaps from DFTK's `overlap_Mmn_k_kpb`.
#
# Two entry points:
#   wannier_model(scfres, projections; num_wann)  — explicit trial projections
#   wannier_model(scfres; num_wann)               — SCDM automatic projections (no chemistry
#                                                   input: the initial gauge is selected from
#                                                   the wavefunctions by column-pivoted QR)
#
# Supported: norm-conserving, ultrasoft and PAW pseudopotentials (the last two with a DFTK that
# has them), symmetry-reduced k-points, collinear magnetism (one model per spin channel) and
# spinor wavefunctions (noncollinear magnetism, spin-orbit coupling).
module WannierFunctionsDFTKExt

using WannierFunctions
const WF = WannierFunctions
using DFTK
using StaticArrays

# The SCF data on the full k-mesh, for one spin channel. ψ and the k-points are indexed by
# `kstart + ik`: DFTK lists all k-points of spin up, then all of spin down.
function _full_mesh_bands(scfres, num_bands::Int, spin)
    model = scfres.basis.model
    collinear = model.n_spin_components == 2
    if collinear
        spin in (1, 2) || error("wannier_model: collinear magnetism has separate bands for each " *
                                "spin; pass spin = 1 (up) or spin = 2 (down)")
    else
        spin in (nothing, 1) || error("wannier_model: spin = $spin, but the bands are not spin-resolved")
    end
    DFTK.mpi_nprocs(scfres.basis.comm_kpts) == 1 ||
        error("wannier_model: the k-points are distributed over MPI processes; run it in one process")
    nmesh = prod(Int.(scfres.basis.kgrid.kgrid_size))
    if length(scfres.basis.kpoints) < nmesh * model.n_spin_components
        # Rotate the Bloch functions of the irreducible k-points to the full mesh. Newer DFTK
        # versions can skip the Hamiltonian, which is not needed here.
        skip = hasmethod(DFTK.unfold_bz, Tuple{NamedTuple}, (:skip_hamiltonian,)) ?
               (; skip_hamiltonian=true) : (;)
        scfres = DFTK.unfold_bz(scfres; skip...)
    end
    basis = scfres.basis
    nk = length(basis.kpoints) ÷ model.n_spin_components
    nk == nmesh || error("wannier_model: found $nk k-points for a mesh of $nmesh")
    kstart = spin == 2 ? nk : 0
    available = minimum(ik -> size(scfres.ψ[kstart+ik], 2), 1:nk)
    num_bands <= available ||
        error("wannier_model: num_bands = $num_bands, but the SCF result has $available bands")
    # Ultrasoft/PAW overlap operator, built once; `nothing` for norm-conserving pseudopotentials
    overlap = isdefined(DFTK, :overlap) ? (; S=DFTK.overlap(basis)) : (;)
    return (; basis, scfres.ψ, scfres.eigenvalues, nk, kstart, overlap,
            spinor=model.spin_polarization == :full)
end

# Everything except the .amn content: lattice, k-list, eigenvalues, b-vector neighbour list,
# and the ⟨u_k|u_{k+b}⟩ overlaps.
function _dftk_arrays(bands, num_bands::Int, kmesh_tol::Float64, search_shells::Int)
    (; basis, ψ, nk, kstart) = bands
    unit_cell = Array(basis.model.lattice) .* WF.BOHR     # DFTK lattice is in Bohr
    kpoints = [SVector{3,Float64}(basis.kpoints[kstart+ik].coordinate...) for ik in 1:nk]
    mp_grid = Tuple(Int.(basis.kgrid.kgrid_size))

    eig = zeros(num_bands, nk)
    for ik in 1:nk
        eig[:, ik] = [DFTK.auconvert(DFTK.Unitful.eV, ε).val
                      for ε in bands.eigenvalues[kstart+ik][1:num_bands]]
    end

    # b-vector neighbour list from our own kmesh search (identical to the .nnkp convention)
    lattice = WF.Lattice(SMatrix{3,3,Float64}(unit_cell))
    kpb, gpb, info = WF.mesh_neighbours(kpoints, lattice, mp_grid; tol=kmesh_tol, search_shells)

    # overlaps from DFTK's plane-wave machinery
    M = Array{ComplexF64,4}(undef, num_bands, num_bands, info.nntot, nk)
    for ik in 1:nk, nn in 1:info.nntot
        M[:, :, nn, ik] = DFTK.overlap_Mmn_k_kpb(basis, ψ, kstart + ik, kstart + kpb[nn, ik],
                                                 gpb[:, nn, ik], num_bands; bands.overlap...)
    end
    return (; unit_cell, kpoints, mp_grid, eig, kpb, gpb, M)
end

# ⟨ψ_mk|S|g_n⟩ with normalised g_n, on the plane waves of the k-point. (DFTK's own
# `compute_amn_kpoint` took the wrong plane waves when the density grid is larger than the orbital
# grid.) For spinors every trial orbital is used twice, with spin up and with spin down
# (columns 2n−1 and 2n).
function _projections(bands, projections, ik::Int, num_bands::Int)
    basis, kpt = bands.basis, bands.basis.kpoints[bands.kstart+ik]
    ψk = bands.ψ[bands.kstart+ik]
    S = get(bands.overlap, :S, nothing)
    Sψ = S === nothing ? ψk : S[bands.kstart+ik] * ψk
    p = [G + kpt.coordinate for G in DFTK.G_vectors(basis, kpt)]
    trial = reduce(hcat, [projection(basis, p) for projection in projections])
    trial = trial ./ sqrt.(sum(abs2, trial; dims=1))
    bands.spinor && (trial = kron(trial, [1 0; 0 1])[[1:2:end; 2:2:end], :])
    return ComplexF64.(Sψ[:, 1:num_bands]' * trial)
end

# u_mk(r) on DFTK's orbital grid as columns; for spinors the down component follows the up one.
function _real_space(bands, ik::Int, num_bands::Int)
    kpt, ψk = bands.basis.kpoints[bands.kstart+ik], bands.ψ[bands.kstart+ik]
    ncomponents = bands.spinor ? 2 : 1
    nG = size(ψk, 1) ÷ ncomponents
    component(σ, m) = vec(DFTK.ifft(bands.basis, kpt, ψk[(σ-1)*nG+1:σ*nG, m]))
    return reduce(hcat, [reduce(vcat, [component(σ, m) for σ in 1:ncomponents]) for m in 1:num_bands])
end

"""
    WannierFunctions.wannier_model(scfres, projections; num_wann, num_bands=num_wann,
                                   spin=nothing, kmesh_tol=1e-6, search_shells=36) -> Model

Assemble a wannierisation `Model` from a DFTK `scfres` and a vector of trial `projections`
(e.g. `DFTK.GaussianWannierProjection`). Energies are converted to eV.

- The SCF needs a Monkhorst–Pack grid. If it used symmetries, the Bloch functions are rotated
  to the full grid first (`DFTK.unfold_bz`).
- Collinear magnetism: `spin = 1` (up) or `2` (down) selects the channel, which gives one
  model for each.
- Spinor wavefunctions (`magnetic_moments` as vectors, spin-orbit coupling): each projection is used
  for spin up and spin down, in this order, so `num_wann = 2 * length(projections)`.
"""
function WannierFunctions.wannier_model(scfres::NamedTuple, projections::AbstractVector;
                                        num_wann::Int, num_bands::Int=num_wann, spin=nothing,
                                        kmesh_tol::Float64=1e-6, search_shells::Int=36)
    bands = _full_mesh_bands(scfres, num_bands, spin)
    num_wann == length(projections) * (bands.spinor ? 2 : 1) ||
        error("wannier_model: num_wann = $num_wann does not match $(length(projections)) projections" *
              (bands.spinor ? " with two spins each" : ""))
    arrays = _dftk_arrays(bands, num_bands, kmesh_tol, search_shells)
    A = stack(ik -> _projections(bands, projections, ik, num_bands), 1:bands.nk)
    return WannierFunctions.wannier_model(; arrays..., num_wann, A, kmesh_tol, seedname="dftk")
end

"""
    WannierFunctions.wannier_model(scfres; num_wann, num_bands=num_wann, spin=nothing,
                                   scdm_mode=:isolated, scdm_mu=0.0, scdm_sigma=1.0) -> Model

Projection-free variant: the initial gauge comes from **SCDM** (column-pivoted QR on the
real-space wavefunctions) — no `projections` block, no orbital guesses, no trial centres.
For an isolated manifold (`num_bands == num_wann`, e.g. the valence bands of an insulator)
`num_wann` is the ONLY required input. Entangled manifolds use `scdm_mode = :erfc` (or
`:gaussian`) with `scdm_mu`/`scdm_sigma` in eV, exactly like pw2wannier90's `scdm_proj`.
`spin` selects the channel of a collinear calculation. For spinors the pivots select a point and a
spin component.
"""
function WannierFunctions.wannier_model(scfres::NamedTuple; num_wann::Int,
                                        num_bands::Int=num_wann, spin=nothing,
                                        scdm_mode::Symbol=:isolated, scdm_mu::Float64=0.0,
                                        scdm_sigma::Float64=1.0,
                                        kmesh_tol::Float64=1e-6, search_shells::Int=36)
    bands = _full_mesh_bands(scfres, num_bands, spin)
    arrays = _dftk_arrays(bands, num_bands, kmesh_tol, search_shells)
    # The orbitals live on a smaller grid than the density for ultrasoft and PAW.
    ng = isdefined(DFTK, :fft_size_psi) ? DFTK.fft_size_psi(bands.basis) : bands.basis.fft_size
    A = scdm_amn(ik -> _real_space(bands, ik, num_bands), Tuple(Int.(ng)), arrays.kpoints,
                 num_bands, num_wann; arrays.eig, mode=scdm_mode, mu=scdm_mu, sigma=scdm_sigma)
    return WannierFunctions.wannier_model(; arrays..., num_wann, A, kmesh_tol, seedname="dftk")
end

end # module
