# Berry curvature and the intrinsic anomalous Hall conductivity, Wannier-interpolated.
#
# Wang–Yates–Souza–Vanderbilt PRB 74, 195118 (2006) [WYSV06];
# Lopez–Vanderbilt–Thonhauser–Souza PRB 85, 014435 (2012) [LVTS12].
#
# The curvature of the occupied manifold is the sum of three traces (axial packing
# i: 1=(y,z), 2=(z,x), 3=(x,y); (a,b) = (ALPHA_A[i], BETA_A[i])):
#
#   F_i = Re Tr[P Ω̄_i] − 2 Im Tr[A_a X_b + X_a† A_b] − 2 Im Tr[X_a† X_b]
#
# with P the projector on the occupied states, A the interpolated Berry connection, Ω̄ its
# curl, and X_c the empty←occupied matrix i V_c/(E_m − E_n) built from the velocity V_c.
# All traces are evaluated in the Hamiltonian gauge, where P is diagonal and X_c is an
# (empty × occupied) block. The AHC is the k-average scaled by −10⁸ e²/(ħ V_cell) → S/cm.

using LinearAlgebra
using StaticArrays

const ALPHA_A = (2, 3, 1)     # i=1 → (y,z), 2 → (z,x), 3 → (x,y)
const BETA_A = (3, 1, 2)

"""
    BerryModel

Everything the Berry-curvature interpolation needs, built once from a checkpoint (or a
completed run): H(R), the Berry-connection matrix A(R) (postw90 convention: linear
finite-difference for ALL elements, Hermitised at each q), the Wigner–Seitz R-set, and the
lattice.
"""
struct BerryModel
    lattice::Lattice
    irvec::Vector{NTuple{3,Int}}
    ndegen::Vector{Int}
    Rcart::Vector{SVector{3,Float64}}
    Hr::Array{ComplexF64,3}            # (nw, nw, nr)
    Ar::Array{ComplexF64,4}            # (nw, nw, nr, 3)
    # use_ws_distance (postw90 default): per-(i,j,R) minimal-image R-vectors and degeneracy
    wsdist::Union{Nothing,Array{Vector{NTuple{3,Int}},3}}
end
BerryModel(lat, irvec, nd, Rc, Hr, Ar) = BerryModel(lat, irvec, nd, Rc, Hr, Ar, nothing)

num_wann(b::BerryModel) = size(b.Hr, 1)

function Base.show(io::IO, ::MIME"text/plain", b::BerryModel)
    print(io, "BerryModel: ", num_wann(b), " WF, ", length(b.irvec), " R-vectors")
end

"""
    BerryModel(chk::Checkpoint, eig, bv::BVectors, kgrid::KGrid, lattice) -> BerryModel

Assemble H(R) and A(R) from a Wannier90 checkpoint plus the band energies and the b-vector
geometry (from the `.mmn` connectivity, so slot order matches `chk.m_matrix`).

- `H(q) = v† diag(ε_window) v` with `v = U_opt·U` (window rows) for disentangled runs,
  `U† diag(ε) U` otherwise.
- `A_α(q) = Σ_b i w_b b_α M̃(q,b)` for **all** elements (postw90 default, `transl_inv=F` —
  NB this differs from the `_tb.dat` convention which uses −w_b b Im ln M̃_nn on the diagonal),
  then Hermitised: A ← (A + A†)/2.
- Both transformed with `O(R) = (1/N_q) Σ_q e^{−i2πq·R} O(q)` on the Wigner–Seitz R-set.
- `transl_inv_full = true`: A(R) from the translation-equivariant finite differences
  (`_equivariant_berry_model`); the model then lives on the expanded minimal-image R-set
  with all degeneracies 1 and `wsdist = nothing`.
"""
function BerryModel(chk::Checkpoint, eig::Matrix{Float64}, bv::Union{Nothing,BVectors},
                    kgrid::KGrid, lattice::Lattice; use_ws_distance::Bool=false,
                    transl_inv_full::Bool=false)
    nw = num_wann(chk)
    nk = nkpt(kgrid)
    nb = num_bands(chk)

    # H(q)
    Hq = Array{ComplexF64,3}(undef, nw, nw, nk)
    for q in 1:nk
        if chk.have_disentangled
            nd = chk.ndimwin[q]
            v = chk.u_matrix_opt[1:nd, :, q] * chk.u_matrix[:, :, q]     # ndimwin × nw
            εw = eig[findall(@view chk.lwindow[:, q]), q]
            Hq[:, :, q] = v' * Diagonal(εw) * v
        else
            Uq = @view chk.u_matrix[:, :, q]
            Hq[:, :, q] = Uq' * Diagonal(@view eig[:, q]) * Uq
        end
    end

    irvec, ndegen = wigner_seitz(lattice, kgrid.mp_grid)
    nr = length(irvec)
    Rcart = [lattice.A * SVector{3,Float64}(r...) for r in irvec]

    Hr = fourier_q_to_R(Hq, kgrid, irvec)

    Ar = zeros(ComplexF64, nw, nw, nr, bv === nothing ? 0 : 3)
    if bv !== nothing && !transl_inv_full
        # A(q): linear finite difference on the final-gauge overlaps, then Hermitise.
        Aq = zeros(ComplexF64, nw, nw, nk, 3)
        for q in 1:nk, b in 1:bv.nntot
            w = bv.wb[b, q]
            bb = SVector{3,Float64}(bv.bvec[1, b, q], bv.bvec[2, b, q], bv.bvec[3, b, q])
            @views for c in 1:3
                Aq[:, :, q, c] .+= (im * w * bb[c]) .* chk.m_matrix[:, :, b, q]
            end
        end
        for q in 1:nk, c in 1:3
            @views Aq[:, :, q, c] .= (Aq[:, :, q, c] .+ Aq[:, :, q, c]') ./ 2
        end
        for c in 1:3
            Ar[:, :, :, c] = fourier_q_to_R((@view Aq[:, :, :, c]), kgrid, irvec)
        end
    end
    ws = use_ws_distance ?
         ws_translate_dist(irvec, chk.centres, lattice, kgrid.mp_grid) : nothing
    if bv !== nothing && transl_inv_full
        geo = _equivariant_geometry(chk, bv, lattice, irvec, ndegen, ws)
        return _equivariant_berry_model(chk, kgrid, lattice, Hr, geo)
    end
    return BerryModel(lattice, irvec, ndegen, Rcart, Hr, Ar, ws)
end

"""
    BerryModel(seedname) -> BerryModel

Convenience: assemble from `seedname.{win,mmn,eig,chk}` (a completed Wannier90 or
WannierFunctions run).
"""
function BerryModel(seedname::AbstractString)
    win = read_win(seedname * ".win")
    chk = isfile(seedname * ".chk") ? read_chk(seedname * ".chk") :
          read_chk_fmt(seedname * ".chk.fmt")
    eig = read_eig(seedname * ".eig")
    lattice = Lattice(win.unit_cell)
    kgrid = KGrid(win.kpoints, win.mp_grid)
    if isfile(seedname * ".mmn")
        _, kpb, gpb, _, nk, _ = read_mmn(seedname * ".mmn")
        bv = build_bvectors(kgrid, lattice, kpb, gpb; kmesh_tol=win.kmesh_tol)
        return BerryModel(chk, eig, bv, kgrid, lattice; use_ws_distance=win.use_ws_distance)
    end
    # H(R)-only model (no .mmn): enough for DOS, geninterp, band velocities, BoltzWann.
    # Functions that need the Berry connection refuse such a model (`_require_connection`).
    return BerryModel(chk, eig, nothing, kgrid, lattice; use_ws_distance=win.use_ws_distance)
end

"""
    _expanded_rset(irvec, wsdist) -> (list, index)

Expanded lattice set: every distinct minimal-image vector of a `ws_translate_dist` table,
in lexicographic order, and the lookup `index[R]` of its position. Without a table the
Wigner–Seitz set itself is returned.
"""
function _expanded_rset(irvec::Vector{NTuple{3,Int}}, wsdist)
    list = wsdist === nothing ? copy(irvec) :
           sort!(unique!([R for images in wsdist for R in images]))
    return list, Dict(R => n for (n, R) in enumerate(list))
end

"""
    _scatter_ws(op, irvec, ndegen, wsdist, index, n) -> Array (nw, nw, n)

Move an operator from the Wigner–Seitz set onto the expanded set: each `op[i,j,R]` is
divided by `ndegen[R]` and shared equally among the minimal images of the pair. The result
interpolates with a plain phase sum (all degeneracies 1).
"""
function _scatter_ws(op::AbstractArray{ComplexF64,3}, irvec::Vector{NTuple{3,Int}},
                     ndegen::Vector{Int}, wsdist, index::Dict{NTuple{3,Int},Int}, n::Int)
    nw = size(op, 1)
    out = zeros(ComplexF64, nw, nw, n)
    for ir in eachindex(irvec)
        if wsdist === nothing
            @views out[:, :, index[irvec[ir]]] .+= op[:, :, ir] ./ ndegen[ir]
            continue
        end
        for j in 1:nw, i in 1:nw
            images = wsdist[i, j, ir]
            share = op[i, j, ir] / (ndegen[ir] * length(images))
            for R in images
                out[i, j, index[R]] += share
            end
        end
    end
    return out
end

# ---------------------------------------------------------------------------------------
# Translation-equivariant finite differences (Lihm et al., PRB 114, 225121, Eqs. 41, 44).
#
# For the pair (WF i in the home cell, WF j in cell R) the position operator is expanded
# about the pair midpoint r̄ = (c_i + c_j + R)/2 instead of the origin,
#   r − r̄ ≈ i Σ_b w_b b (e^{−ib·(r−r̄)} − 1),
# so that matrix elements do not change when all centres are shifted by a common vector.
# The midpoint must belong to the actual (minimal-image) copy of the pair, hence all
# operators of this scheme live on the expanded set of `_expanded_rset`.
# ---------------------------------------------------------------------------------------

"One minimal-image copy of the Wannier pair (0 i | R j)."
struct PairImage
    i::Int
    j::Int
    ir::Int                      # position of the parent vector in the Wigner–Seitz set
    slot::Int                    # position of the image in the expanded set
    share::Float64               # 1/(ndegen · number of images)
    mid::SVector{3,Float64}      # r̄ = (c_i + c_j + R)/2 (Cartesian)
    rel::SVector{3,Float64}      # s = r̄ − R = (c_i + c_j − R)/2
end

_centre(centres::Matrix{Float64}, i::Int) = SVector(centres[1, i], centres[2, i], centres[3, i])

"Midpoint r̄ and relative vector s = r̄ − R of the pair (0 i | R j), Cartesian."
function _pair_midpoint(centres::Matrix{Float64}, i::Int, j::Int, Rcart::SVector{3,Float64})
    csum = _centre(centres, i) + _centre(centres, j)
    return (csum + Rcart) / 2, (csum - Rcart) / 2
end

"`at[b0, q]`: position at k-point q of the b-vector equal to the `b0`-th one of q = 1."
function _bvec_positions(bv::BVectors)
    nntot, nk = size(bv.wb)
    scale = maximum(abs, bv.bvec)
    at = zeros(Int, nntot, nk)
    for q in 1:nk, b0 in 1:nntot
        ref = @view bv.bvec[:, b0, 1]
        b = findfirst(b -> maximum(abs, (@view bv.bvec[:, b, q]) .- ref) < 1e-6 * scale, 1:nntot)
        b === nothing && error("k-point $q has no b-vector equal to b-vector $b0 of k-point 1")
        at[b0, q] = b
    end
    return at
end

"""
Everything the equivariant operators share: the expanded set, the list of pair images
with their midpoints, and the b-vectors matched by value between k-points.
"""
function _equivariant_geometry(chk::Checkpoint, bv::BVectors, lattice::Lattice,
                               irvec::Vector{NTuple{3,Int}}, ndegen::Vector{Int}, wsdist)
    list, index = _expanded_rset(irvec, wsdist)
    Rcart = [lattice.A * SVector{3,Float64}(R) for R in list]
    nw = num_wann(chk)
    images = PairImage[]
    for ir in eachindex(irvec), j in 1:nw, i in 1:nw
        copies = wsdist === nothing ? (irvec[ir],) : wsdist[i, j, ir]
        for R in copies
            slot = index[R]
            mid, rel = _pair_midpoint(chk.centres, i, j, Rcart[slot])
            push!(images, PairImage(i, j, ir, slot, 1 / (ndegen[ir] * length(copies)), mid, rel))
        end
    end
    bcart = [SVector(bv.bvec[1, b, 1], bv.bvec[2, b, 1], bv.bvec[3, b, 1]) for b in 1:bv.nntot]
    return (; irvec, ndegen, wsdist, list, index, Rcart, images, centres=chk.centres,
            at=_bvec_positions(bv), bcart, wb=bv.wb[:, 1])
end

"""
Add `coef[a] · e^{i(b_rel·s + b_mid·r̄)} · Xr[i,j,R]` to `out[i,j,R̃,a]` for every pair
image R̃ of R — the phase-and-scatter step common to all equivariant finite differences.
"""
function _add_images!(out::AbstractArray{ComplexF64,4}, Xr::Array{ComplexF64,3}, images,
                      coef::SVector{3,ComplexF64}, b_rel::SVector{3,Float64},
                      b_mid::SVector{3,Float64})
    for p in images
        x = (p.share * cis(dot(b_rel, p.rel) + dot(b_mid, p.mid))) * Xr[p.i, p.j, p.ir]
        for a in 1:3
            out[p.i, p.j, p.slot, a] += coef[a] * x
        end
    end
    return out
end

"""
Finite-difference part of ⟨0i| O (r−R)_a |Rj⟩ on the expanded set:
`(i/N) Σ_{q,b} w_b b_a e^{ib·s_ij(R)} e^{−iq·R} raw(q,b)`. `raw!(Xq, b0)` fills the
Wannier-gauge matrices ⟨u_q| O |u_{q+b}⟩ of all q for the `b0`-th b-vector.
"""
function _equivariant_fd(raw!::F, nw::Int, kgrid::KGrid, geo) where {F}
    out = zeros(ComplexF64, nw, nw, length(geo.list), 3)
    Xq = Array{ComplexF64,3}(undef, nw, nw, nkpt(kgrid))
    for b0 in eachindex(geo.bcart)
        raw!(Xq, b0)
        b = geo.bcart[b0]
        _add_images!(out, fourier_q_to_R(Xq, kgrid, geo.irvec), geo.images,
                     (im * geo.wb[b0]) * b, b, zero(b))
    end
    return out
end

"""
`BerryModel` of the equivariant scheme: A(R) from the phased overlaps with the diagonal of
R = 0 set to the Wannier centres, H(R) scattered onto the expanded set (degeneracies 1).
"""
function _equivariant_berry_model(chk::Checkpoint, kgrid::KGrid, lattice::Lattice,
                                  Hr::Array{ComplexF64,3}, geo)
    nw = num_wann(chk)
    overlaps!(Xq, b0) = for q in axes(Xq, 3)
        @views Xq[:, :, q] .= chk.m_matrix[:, :, geo.at[b0, q], q]
    end
    Ar = _equivariant_fd(overlaps!, nw, kgrid, geo)
    home = geo.index[(0, 0, 0)]
    for a in 1:3, i in 1:nw
        Ar[i, i, home, a] = chk.centres[a, i]
    end
    nR = length(geo.list)
    H = _scatter_ws(Hr, geo.irvec, geo.ndegen, geo.wsdist, geo.index, nR)
    return BerryModel(lattice, geo.list, ones(Int, nR), geo.Rcart, H, Ar, nothing)
end

"""
    BerryKWork(nw)

Per-task scratch for the k-space interpolation kernels: the accumulation targets of
`_berry_kdata!` (`H`, `dH`, `A`, `Ω̄`, `dHh`) plus the Hamiltonian-gauge quantities of the
occupied-manifold traces (`Ah`, `Bh`, `Ωd`, `Λd`, see `_hgauge_connection!` and
`_hgauge_orbital!`). Allocate one per chunk task (see `threaded_ksum`) and reuse it for
every k-point in the chunk — the per-k kernels are then allocation-free apart from the
eigendecomposition.
"""
struct BerryKWork
    H::Matrix{ComplexF64}
    dH::Vector{Matrix{ComplexF64}}
    A::Vector{Matrix{ComplexF64}}
    Ω̄::Vector{Matrix{ComplexF64}}
    dHh::Vector{Matrix{ComplexF64}}
    Hh::Matrix{ComplexF64}                  # U diag(E) U† (morb setup)
    Ah::Vector{Matrix{ComplexF64}}          # U† A_c U
    Bh::Vector{Matrix{ComplexF64}}          # U† B_c U (morb)
    Ωd::Matrix{Float64}                     # [n, i] = Re (U† Ω̄_i U)[n, n]
    Λd::Matrix{Float64}                     # [n, i] = (U† Λ_i U)[n, n] (morb)
    occ::Vector{Float64}
    tmp::Matrix{ComplexF64}
end
function BerryKWork(nw::Int)
    mat() = zeros(ComplexF64, nw, nw)
    three() = [mat() for _ in 1:3]
    return BerryKWork(mat(), three(), three(), three(), three(), mat(), three(), three(),
                      zeros(nw, 3), zeros(nw, 3), zeros(nw), mat())
end

"Interpolated k-space data shared by all Fermi levels at one k: E, U, A, Ω̄, rotated velocity."
_berry_kdata(bm::BerryModel, kfrac::AbstractVector) =
    _berry_kdata!(BerryKWork(num_wann(bm)), bm, kfrac)

"In-place [`_berry_kdata`](@ref): accumulates into `w` and returns a NamedTuple whose
`A`/`Ω̄`/`dHh` alias `w`'s buffers (valid until the next `_berry_kdata!` call on `w`)."
function _berry_kdata!(w::BerryKWork, bm::BerryModel, kfrac::AbstractVector)
    nw = num_wann(bm)
    H = w.H
    dH = w.dH
    A = w.A
    Ω̄ = w.Ω̄
    fill!(H, 0)
    for c in 1:3
        fill!(dH[c], 0); fill!(A[c], 0); fill!(Ω̄[c], 0)
    end
    kf = SVector{3,Float64}(kfrac...)
    if bm.wsdist === nothing
        for ir in 1:length(bm.irvec)
            fac = cis(TWOPI * dot(kf, SVector{3,Float64}(bm.irvec[ir]...))) / bm.ndegen[ir]
            R = bm.Rcart[ir]
            @views H .+= fac .* bm.Hr[:, :, ir]
            @views for c in 1:3
                dH[c] .+= (fac * im * R[c]) .* bm.Hr[:, :, ir]
            end
            if size(bm.Ar, 4) == 3
                @views for c in 1:3
                    A[c] .+= fac .* bm.Ar[:, :, ir, c]
                end
                # Ω̄_i = Σ_R e^{ikR} i (R_α A_β − R_β A_α)
                @views for i in 1:3
                    α, β = ALPHA_A[i], BETA_A[i]
                    Ω̄[i] .+= (fac * im) .* (R[α] .* bm.Ar[:, :, ir, β] .- R[β] .* bm.Ar[:, :, ir, α])
                end
            end
        end
    else
        # use_ws_distance: per-pair minimal-image phases; derivative and curl carry the
        # Cartesian vector of the image, not of the Wigner–Seitz point.
        withA = size(bm.Ar, 4) == 3
        for ir in 1:length(bm.irvec)
            nd0 = bm.ndegen[ir]
            for j in 1:nw, i in 1:nw
                dl = bm.wsdist[i, j, ir]
                wgt = 1.0 / (nd0 * length(dl))
                for Rt in dl
                    ph = wgt * cis(TWOPI * dot(kf, SVector{3,Float64}(Rt...)))
                    Rc = bm.lattice.A * SVector{3,Float64}(Rt...)
                    h = bm.Hr[i, j, ir]
                    H[i, j] += ph * h
                    for c in 1:3
                        dH[c][i, j] += ph * im * Rc[c] * h
                    end
                    if withA
                        for c in 1:3
                            A[c][i, j] += ph * bm.Ar[i, j, ir, c]
                        end
                        for c in 1:3
                            α, β = ALPHA_A[c], BETA_A[c]
                            Ω̄[c][i, j] += ph * im * (Rc[α] * bm.Ar[i, j, ir, β] -
                                                      Rc[β] * bm.Ar[i, j, ir, α])
                        end
                    end
                end
            end
        end
    end
    w.tmp .= (H .+ H') ./ 2
    F = eigen!(Hermitian(w.tmp))
    E, U = F.values, F.vectors
    dHh = w.dHh                             # velocity in the Hamiltonian gauge
    for c in 1:3
        mul!(w.tmp, U', dH[c])
        mul!(dHh[c], w.tmp, U)
    end
    return (; E, U, A, Ω̄, dHh)
end

"ws-aware operator interpolation O(k) from O(R) (shared by the spin/SHC/morb operators)."
function _ft_op(bm::BerryModel, Or::AbstractArray{ComplexF64,3}, kf::SVector{3,Float64})
    return _ft_op!(zeros(ComplexF64, size(Or, 1), size(Or, 2)), bm, Or, kf)
end

"In-place [`_ft_op`](@ref): accumulate into a zeroed-by-us output buffer `O`."
function _ft_op!(O::Matrix{ComplexF64}, bm::BerryModel, Or::AbstractArray{ComplexF64,3},
                 kf::SVector{3,Float64})
    nw = size(Or, 1)
    fill!(O, 0)
    if bm.wsdist === nothing
        for ir in 1:length(bm.irvec)
            fac = cis(TWOPI * dot(kf, SVector{3,Float64}(bm.irvec[ir]...))) / bm.ndegen[ir]
            @views O .+= fac .* Or[:, :, ir]
        end
    else
        for ir in 1:length(bm.irvec)
            nd0 = bm.ndegen[ir]
            for j in 1:nw, i in 1:nw
                dl = bm.wsdist[i, j, ir]
                w = 1.0 / (nd0 * length(dl))
                o = Or[i, j, ir]
                for Rt in dl
                    O[i, j] += w * cis(TWOPI * dot(kf, SVector{3,Float64}(Rt...))) * o
                end
            end
        end
    end
    return O
end

"""
    berry_curvature_k(bm, kfrac, fermi_energy) -> SVector{3,Float64}

Berry curvature summed over the occupied bands, −2 Im f(k) (Ų, axial components yz/zx/xy), at
one fractional k-point.
"""
function berry_curvature_k(bm::BerryModel, kfrac::AbstractVector, fermi_energy::Float64)
    _require_connection(bm, "berry_curvature_k")
    return _curvature_kdata(_berry_kdata(bm, kfrac), fermi_energy)
end

"Occupied-manifold curvature F (Å², axial components) at one Fermi level from shared k-data."
_curvature_kdata(kd, fermi_energy::Float64) = _curvature_occ(kd, Float64.(kd.E .< fermi_energy))

"As `_curvature_kdata`, reusing `w`'s buffers (the kdata buffers are untouched)."
function _curvature_kdata!(w::BerryKWork, kd, fermi_energy::Float64)
    map!(e -> Float64(e < fermi_energy), w.occ, kd.E)
    return _curvature_occ!(w, kd, w.occ)
end

_curvature_occ(kd, occ::Vector{Float64}) = _curvature_occ!(BerryKWork(length(kd.E)), kd, occ)

# Shared by all response functions: D_nm = (U†∂H U)_nm/(E_m − E_n) is set to zero for closer
# pairs. Most quantities do not depend on the value, because D of a degenerate pair drops out
# or is multiplied by the gap. The exception is the spin current of the Qiao method (`_shc_js`
# in shc.jl), which contains the term (σH − σ·diag(E))·D: the factor in front does not vanish
# with the gap, since σ and σH are interpolated separately. Where the interpolated bands of a
# Kramers pair come closer than about 1e-6 eV (they do at k-points of the ab-initio grid) that
# term is large and the result follows the threshold: for the Pt test data at E_F = 17.9 eV
# the conductivity on a 15³ mesh (higher-order finite differences) is 1633 with 1e-7 and 628
# with 1e-6; on a 4³ mesh (first-order data) 77370 with 1e-8 and 1693 with 1e-7 … 1e-4. The
# Ryoo method has no such term. 1e-7 is the value with which the stored benchmark results of
# the Qiao method are reproduced; it is not a converged choice for such models.
"Pairs of bands closer than this (eV) are treated as degenerate: no interband coupling."
const DEGENERATE_GAP = 1.0e-7

"Error unless the model has the position matrix A(R); without it A would silently count as 0."
_require_connection(bm, who::AbstractString) = size(bm.Ar, 4) == 3 ||
    error("$who: the model has no Berry connection A(R) (no .mmn file or position matrix)")

"Diagonal of `U† O U` (real part) written into `d`, with `tmp` as scratch."
function _rotated_diagonal!(d::AbstractVector{Float64}, O::Matrix{ComplexF64},
                            U::Matrix{ComplexF64}, tmp::Matrix{ComplexF64})
    mul!(tmp, O, U)
    for n in eachindex(d)
        d[n] = real(dot(view(U, :, n), view(tmp, :, n)))
    end
    return d
end

"`out = U† O U`, with `tmp` as scratch."
function _rotate!(out::Matrix{ComplexF64}, O::Matrix{ComplexF64}, U::Matrix{ComplexF64},
                  tmp::Matrix{ComplexF64})
    mul!(tmp, U', O)
    return mul!(out, tmp, U)
end

"""
Occupation-independent part of the curvature traces: the connection in the Hamiltonian
gauge, `w.Ah[c] = U† A_c U`, and the band-diagonal curl `w.Ωd[n,i] = Re (U† Ω̄_i U)[n,n]`.
"""
function _hgauge_connection!(w::BerryKWork, kd)
    for c in 1:3
        _rotate!(w.Ah[c], kd.A[c], kd.U, w.tmp)
        _rotated_diagonal!(view(w.Ωd, :, c), kd.Ω̄[c], kd.U, w.tmp)
    end
    return w
end

"""
    _curvature_sum(w, kd, occ) -> SVector{3}

Curvature traces of LVTS12 Eq. 51 for the occupation `occ` (0/1 per band, any order), after
`_hgauge_connection!`. In the Hamiltonian gauge X_c[n,m] = i V_c[n,m]/(E_m − E_n) couples an
empty band n to an occupied band m, so each trace is a sum over such pairs:

    F_i = Σ_m^occ Ω̄_i[m,m] − 2 Im Σ_{n,m} ( A_a[m,n] X_b[n,m] + X_a[n,m]* (A_b[n,m] + X_b[n,m]) )
"""
function _curvature_sum(w::BerryKWork, kd, occ::AbstractVector{Float64})
    E = kd.E
    nw = length(E)
    return SVector{3,Float64}(ntuple(3) do i
        a, b = ALPHA_A[i], BETA_A[i]
        Aa, Ab, Va, Vb = w.Ah[a], w.Ah[b], kd.dHh[a], kd.dHh[b]
        F = 0.0
        for m in 1:nw
            occ[m] == 0 && continue
            F += w.Ωd[m, i]
            for n in 1:nw
                gap = E[m] - E[n]
                (occ[n] != 0 || abs(gap) < DEGENERATE_GAP) && continue
                Xa, Xb = im * Va[n, m] / gap, im * Vb[n, m] / gap
                F -= 2 * imag(Aa[m, n] * Xb + conj(Xa) * (Ab[n, m] + Xb))
            end
        end
        F
    end)
end

"""
    _curvature_occ!(work, kd, occ) -> SVector{3}

Berry curvature (Å², axial components) summed over the bands with `occ == 1`.
"""
function _curvature_occ!(w::BerryKWork, kd, occ::AbstractVector{Float64})
    _hgauge_connection!(w, kd)
    return _curvature_sum(w, kd, occ)
end

"""
Curvature of the occupied manifold at `kf` for every Fermi energy, written into `F[:, f]`.
With `only` given, restricted to the Fermi energies flagged there (others are left alone).
"""
function _curvature_fermi!(F::AbstractMatrix{Float64}, w::BerryKWork, bm::BerryModel,
                     kf::SVector{3,Float64}, fermi_energies::Vector{Float64},
                     only::Union{Nothing,Vector{Bool}}=nothing)
    kd = _berry_kdata!(w, bm, kf)
    _hgauge_connection!(w, kd)
    for (f, ef) in enumerate(fermi_energies)
        only === nothing || only[f] || continue
        map!(e -> Float64(e < ef), w.occ, kd.E)
        F[:, f] = _curvature_sum(w, kd, w.occ)
    end
    return F
end

"Refinement criterion of `ahc_fermiscan`: |F| above the threshold (both in Å²)."
_is_steep(F, thresh::Float64) = norm(F) > thresh

"""
Add the curvature at the mesh point `kf` to `st.acc`. Where it is large for some Fermi
energy (norm above `thresh`, Å²), the value for that Fermi energy is replaced by the average
over `nsub³` points that fill the mesh cell centred on `kf` (centres of the sub-cells).
"""
function _ahc_kpoint!(st, bm::BerryModel, kf::SVector{3,Float64}, kmesh::NTuple{3,Int},
                      fermi_energies::Vector{Float64}, nsub::Int, thresh::Float64)
    F, Fsub, steep = st.F, st.Fsub, st.steep
    _curvature_fermi!(F, st.work, bm, kf, fermi_energies)
    for f in eachindex(steep)
        steep[f] = nsub > 1 && _is_steep(view(F, :, f), thresh)
    end
    if any(steep)
        cell = SVector(1 / kmesh[1], 1 / kmesh[2], 1 / kmesh[3])
        fill!(st.mean, 0)
        for s1 in 1:nsub, s2 in 1:nsub, s3 in 1:nsub
            offset = (SVector(s1, s2, s3) .- 0.5) ./ nsub .- 0.5
            _curvature_fermi!(Fsub, st.work, bm, kf + offset .* cell, fermi_energies, steep)
            st.mean .+= Fsub ./ nsub^3
        end
        for f in eachindex(steep)
            steep[f] && (F[:, f] = view(st.mean, :, f))
        end
    end
    st.acc .+= F
    return st
end

"""
    ahc_fermiscan(bm; fermi_energies, kmesh, adpt_kmesh=1, adpt_thresh=100.0) -> Matrix (3 × nf)

Intrinsic anomalous Hall conductivity (S/cm, axial components x/y/z per column) for a list
of Fermi energies, σ_i = −(e²/ħ) ∫ d³k/(2π)³ F_i (WYSV06), on the uniform mesh
k = (i/N₁, j/N₂, l/N₃). Mesh points whose curvature exceeds `adpt_thresh` (Å²) are refined
on an `adpt_kmesh`³ sub-mesh, separately for each Fermi energy (`adpt_kmesh = 1`: never).
"""
function ahc_fermiscan(bm::BerryModel; fermi_energies::Vector{Float64},
                       kmesh::NTuple{3,Int}=(25, 25, 25), adpt_kmesh::Int=1,
                       adpt_thresh::Float64=100.0)
    _require_connection(bm, "ahc_fermiscan")
    nf = length(fermi_energies)
    nw = num_wann(bm)
    kpoints = vec([SVector(i / kmesh[1], j / kmesh[2], l / kmesh[3])
                   for l in 0:kmesh[3]-1, j in 0:kmesh[2]-1, i in 0:kmesh[1]-1])
    states = threaded_ksum(
        (st, ik) -> _ahc_kpoint!(st, bm, kpoints[ik], kmesh, fermi_energies, adpt_kmesh,
                                 adpt_thresh),
        () -> (work=BerryKWork(nw), acc=zeros(3, nf), F=zeros(3, nf), Fsub=zeros(3, nf),
               mean=zeros(3, nf), steep=fill(false, nf)),
        length(kpoints))
    unit = -1.0e8 * ELEM_CHARGE_SI^2 / (HBAR_SI * cell_volume(bm.lattice))
    return (unit / length(kpoints)) .* sum(st.acc for st in states)
end

"""
    anomalous_hall(bm; fermi_energy, kmesh) -> SVector{3,Float64}

Intrinsic anomalous Hall conductivity (S/cm, axial components x/y/z) as the Berry-curvature
average over a uniform `kmesh` (postw90's `berry_task = ahc` with no adaptive refinement).
"""
function anomalous_hall(bm::BerryModel; fermi_energy::Float64,
                        kmesh::NTuple{3,Int}=(25, 25, 25))
    out = ahc_fermiscan(bm; fermi_energies=[fermi_energy], kmesh=kmesh)
    return SVector(out[1, 1], out[2, 1], out[3, 1])
end
