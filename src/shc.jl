# Spin Hall conductivity σ^{spin γ}_{αβ} by Wannier interpolation, in (ħ/e)·S/cm: the method
# of Qiao, Zhou, Yuan and Zhao, PRB 98, 214402 (2018) [QZYZ18] (`ShcModel`, from `.spn`) and
# that of Ryoo, Park and Souza, PRB 99, 235113 (2019) [RPS19] (`ShcRyooModel`, from
# `.sHu`/`.sIu`); Kubo sums with (adaptive or fixed) pair broadening for Fermi-level and
# frequency scans.

using LinearAlgebra
using StaticArrays

"Per-task matrices of the SHC k-point kernels (Hamiltonian gauge unless noted)."
struct ShcKScratch
    S::Matrix{ComplexF64}      # σ_γ
    T::Matrix{ComplexF64}      # σ_γ H, then its leak δ = σ_γ H − S·diag(E)
    X::Matrix{ComplexF64}      # σ_γ r_α
    Y::Matrix{ComplexF64}      # σ_γ H r_α
    D::Matrix{ComplexF64}      # D_α
    r::Matrix{ComplexF64}      # r_β, or U†A_βU
    j::Matrix{ComplexF64}      # spin current
    tmp::Matrix{ComplexF64}
    wannier::Matrix{ComplexF64}   # Wannier-gauge operator before rotation
    numer::Matrix{Float64}        # pair numerators
    width::Matrix{Float64}        # pair broadening
end
ShcKScratch(nw::Int) = ShcKScratch(ntuple(_ -> zeros(ComplexF64, nw, nw), 9)..., zeros(nw, nw),
                                   zeros(nw, nw))

"""
    read_spn(path; num_bands, num_kpts) -> spn

Read a formatted `.spn`: `spn[n, m, ik, s] = ⟨ψ_n|σ_s|ψ_m⟩` (s = x,y,z), stored lower-triangular
(n ≤ m) with Hermitian completion.
"""
function read_spn(path::AbstractString; num_bands::Int, num_kpts::Int)
    open(path, "r") do io
        readline(io)
        nb, nk = parse.(Int, split(readline(io)))
        (nb == num_bands && nk == num_kpts) ||
            error(".spn dims ($nb,$nk) ≠ model ($num_bands,$num_kpts)")
        spn = Array{ComplexF64,4}(undef, nb, nb, nk, 3)
        for ik in 1:nk, m in 1:nb, n in 1:m
            for s in 1:3
                t = split(readline(io))
                spn[n, m, ik, s] = complex(parse(Float64, t[1]), parse(Float64, t[2]))
                spn[m, n, ik, s] = conj(spn[n, m, ik, s])
            end
        end
        return spn
    end
end

"""
    ShcModel

`BerryModel` plus the QZYZ operators: SS(R) (σ, 3 comps), SH(R) (σH), SR(R) (σ(r−R)_α) and
SHR(R) (σH(r−R)_α), each for the chosen spin component γ built on demand — here all three γ
are stored (γ, α indices: [.,.,R,γ] and [.,.,R,γ,α]).
"""
struct ShcModel
    bm::BerryModel
    SSr::Array{ComplexF64,4}       # (nw, nw, nr, 3)
    SHr::Array{ComplexF64,4}       # (nw, nw, nr, 3)
    SRr::Array{ComplexF64,5}       # (nw, nw, nr, 3, 3)   [γ, α]
    SHRr::Array{ComplexF64,5}
end

Base.show(io::IO, ::MIME"text/plain", m::ShcModel) =
    print(io, "ShcModel: ", num_wann(m.bm), " WF, ", length(m.bm.irvec), " R-vectors (H, A, S, SH, SR, SHR)")

"""
    ShcModel(seedname; scissors_shift=0.0, num_valence_bands=0) -> ShcModel

Assemble from `seedname.{win,mmn,eig,chk,spn}` (Qiao method: no `.uHu` needed). A nonzero
`scissors_shift` (eV) rigidly shifts the ab-initio bands above `num_valence_bands` before
H(R) and σH are built (scissors correction; Qiao method only).
"""
function ShcModel(seedname::AbstractString; scissors_shift::Float64=0.0,
                  num_valence_bands::Int=0)
    win = read_win(seedname * ".win")
    chk = isfile(seedname * ".chk") ? read_chk(seedname * ".chk") :
          read_chk_fmt(seedname * ".chk.fmt")
    eig = read_eig(seedname * ".eig")
    scissors_shift != 0.0 && (eig[num_valence_bands+1:end, :] .+= scissors_shift)
    M, kpb, gpb, nb, nk, nntot = read_mmn(seedname * ".mmn")
    lattice = Lattice(win.unit_cell)
    kgrid = KGrid(win.kpoints, win.mp_grid)
    bv = build_bvectors(kgrid, lattice, kpb, gpb; kmesh_tol=win.kmesh_tol)
    bm = BerryModel(chk, eig, bv, kgrid, lattice; use_ws_distance=win.use_ws_distance)
    spn = read_spn(seedname * ".spn"; num_bands=nb, num_kpts=nk)

    nw = num_wann(chk)
    vs, winidx = gauge_v_windows(chk, nb)

    # QZYZ18 operators at the ab initio points. The products σ·ε and σ·M run over all bands
    # and only then are restricted to the windows of q (rows) and of q or q+b (columns):
    #   S = V†σV,  SH = V†σεV,  SR_α = Σ_b w_b b_α V†(q) σ M(q,b) V(q+b),  SHR_α likewise with σε.
    # The factor i is applied after the Fourier transform; Σ_b w_b b = 0 removes the terms
    # in S(q) and SH(q) of the finite-difference formula.
    SSq = zeros(ComplexF64, nw, nw, nk, 3)
    SHq = zeros(ComplexF64, nw, nw, nk, 3)
    SRq = zeros(ComplexF64, nw, nw, nk, 3, 3)
    SHRq = zeros(ComplexF64, nw, nw, nk, 3, 3)
    for q in 1:nk, γ in 1:3
        Vq, wq = vs[q], winidx[q]
        σ = spn[wq, :, q, γ]
        σε = σ * Diagonal(@view eig[:, q])
        SSq[:, :, q, γ] = Vq' * σ[:, wq] * Vq
        SHq[:, :, q, γ] = Vq' * σε[:, wq] * Vq
        for b in 1:nntot
            qb = kpb[b, q]
            Mb = M[:, winidx[qb], b, q]
            σM = Vq' * (σ * Mb) * vs[qb]
            σεM = Vq' * (σε * Mb) * vs[qb]
            for α in 1:3
                wb = bv.wb[b, q] * bv.bvec[α, b, q]
                @views SRq[:, :, q, γ, α] .+= wb .* σM
                @views SHRq[:, :, q, γ, α] .+= wb .* σεM
            end
        end
    end

    nr = length(bm.irvec)
    SSr = zeros(ComplexF64, nw, nw, nr, 3)
    SHr = zeros(ComplexF64, nw, nw, nr, 3)
    SRr = zeros(ComplexF64, nw, nw, nr, 3, 3)
    SHRr = zeros(ComplexF64, nw, nw, nr, 3, 3)
    for s in 1:3
        SSr[:, :, :, s] = fourier_q_to_R((@view SSq[:, :, :, s]), kgrid, bm.irvec)
        SHr[:, :, :, s] = fourier_q_to_R((@view SHq[:, :, :, s]), kgrid, bm.irvec)
        for α in 1:3
            SRr[:, :, :, s, α] = im .* fourier_q_to_R((@view SRq[:, :, :, s, α]), kgrid, bm.irvec)
            SHRr[:, :, :, s, α] = im .* fourier_q_to_R((@view SHRq[:, :, :, s, α]), kgrid, bm.irvec)
        end
    end
    return ShcModel(bm, SSr, SHr, SRr, SHRr)
end

"""
    read_shu(path; num_bands, num_kpts, nntot) -> X

Read a Fortran-unformatted `.sHu` or `.sIu` (identical layout):
`X[m, n, s, b, ik] = ⟨u_mk|σ_s H_k|u_n,k+b⟩` (`.sHu`) or `⟨u_mk|σ_s|u_n,k+b⟩` (`.sIu`),
with b running in `.mmn` neighbour order. On disk each record is a ket-fastest nb×nb matrix
and is transposed here.
"""
function read_shu(path::AbstractString; num_bands::Int, num_kpts::Int, nntot::Int)
    open(path, "r") do io
        _frec(io)                                            # header (60 chars)
        dims = Int.(_frec(io, Int32))
        dims == [num_bands, num_kpts, nntot] ||
            error("$(basename(path)) dims $dims ≠ model [$num_bands, $num_kpts, $nntot]")
        X = Array{ComplexF64,5}(undef, num_bands, num_bands, 3, nntot, num_kpts)
        for ik in 1:num_kpts, b in 1:nntot, s in 1:3
            M = reshape(Vector(_frec(io, ComplexF64)), num_bands, num_bands)
            X[:, :, s, b, ik] = transpose(M)
        end
        return X
    end
end

"""
    ShcRyooModel

`BerryModel` plus the Ryoo–Park–Souza operators (RPS19, PRB 99, 235113): S(R) (from `.spn`),
SAA(R) = ⟨0|σ_γ(r−R)_α|R⟩ (from `.sIu`) and SBB(R) = ⟨0|σ_γ H(r−R)_α|R⟩ (from `.sHu`).
"""
struct ShcRyooModel
    bm::BerryModel
    SSr::Array{ComplexF64,4}       # (nw, nw, nr, 3)
    SAAr::Array{ComplexF64,5}      # (nw, nw, nr, 3, 3)   [γ, α]
    SBBr::Array{ComplexF64,5}
end

Base.show(io::IO, ::MIME"text/plain", m::ShcRyooModel) =
    print(io, "ShcRyooModel: ", num_wann(m.bm), " WF, ", length(m.bm.irvec),
          " R-vectors (H, A, S, SAA, SBB)")

"""
    ShcRyooModel(seedname; transl_inv_full=false) -> ShcRyooModel

Assemble from `seedname.{win,mmn,eig,chk,spn,sHu,sIu}`. With `transl_inv_full = true` the
one-shell translation-invariant scheme is used for A(R), SAA(R) and SBB(R) (phases
e^{ib·r₀} and e^{−ib·R/2} with r₀ = (r̄_i+r̄_j)/2, plus the (r₀−R/2)·S / ·σH diagonal
corrections).

Each spin component γ has its own operators SAA and SBB. The stored benchmark results of this
method are for γ = x only; γ = y and z have no external check.
"""
function ShcRyooModel(seedname::AbstractString; transl_inv_full::Bool=false)
    win = read_win(seedname * ".win")
    chk = isfile(seedname * ".chk") ? read_chk(seedname * ".chk") :
          read_chk_fmt(seedname * ".chk.fmt")
    eig = read_eig(seedname * ".eig")
    M, kpb, gpb, nb, nk, nntot = read_mmn(seedname * ".mmn")
    spn = read_spn(seedname * ".spn"; num_bands=nb, num_kpts=nk)
    shu = read_shu(seedname * ".sHu"; num_bands=nb, num_kpts=nk, nntot=nntot)
    siu = read_shu(seedname * ".sIu"; num_bands=nb, num_kpts=nk, nntot=nntot)
    return ShcRyooModel(win, chk, eig, kpb, gpb, spn, shu, siu; transl_inv_full)
end

"As above, from data already in memory (`spn`, `shu`, `siu` as returned by the readers)."
function ShcRyooModel(win, chk::Checkpoint, eig::Matrix{Float64}, kpb::Matrix{Int},
                      gpb::Array{Int,3}, spn::Array{ComplexF64,4}, shu::Array{ComplexF64,5},
                      siu::Array{ComplexF64,5}; transl_inv_full::Bool=false)
    nb, nk = size(eig)
    lattice = Lattice(win.unit_cell)
    kgrid = KGrid(win.kpoints, win.mp_grid)
    bv = build_bvectors(kgrid, lattice, kpb, gpb; kmesh_tol=win.kmesh_tol)
    bm = BerryModel(chk, eig, bv, kgrid, lattice; use_ws_distance=win.use_ws_distance,
                    transl_inv_full=transl_inv_full)

    nw = num_wann(chk)
    vs, winidx = gauge_v_windows(chk, nb)

    # Original WS set (bm.irvec is the EXPANDED set when transl_inv_full && use_ws_distance)
    irvec, ndegen = wigner_seitz(lattice, kgrid.mp_grid)
    ws0 = win.use_ws_distance ?
          ws_translate_dist(irvec, chk.centres, lattice, kgrid.mp_grid) : nothing

    # S(q) and σH(q) (σH needed for the transl_inv_full correction of SBB)
    SSq = zeros(ComplexF64, nw, nw, nk, 3)
    SHq = zeros(ComplexF64, nw, nw, nk, 3)
    for q in 1:nk, s in 1:3
        σ = @view spn[:, :, q, s]
        σH = σ * Diagonal(@view eig[:, q])
        SSq[:, :, q, s] = vs[q]' * σ[winidx[q], winidx[q]] * vs[q]
        SHq[:, :, q, s] = vs[q]' * σH[winidx[q], winidx[q]] * vs[q]
    end
    nr = length(bm.irvec)
    SSr = zeros(ComplexF64, nw, nw, nr, 3)
    SHr = zeros(ComplexF64, nw, nw, nr, 3)
    if !transl_inv_full
        for s in 1:3
            SSr[:, :, :, s] = fourier_q_to_R((@view SSq[:, :, :, s]), kgrid, bm.irvec)
            SHr[:, :, :, s] = fourier_q_to_R((@view SHq[:, :, :, s]), kgrid, bm.irvec)
        end
    else
        # bm lives on the expanded set — scatter S/σH onto it (pre-divided convention)
        irvec_expanded, slot_of = _expanded_rset(irvec, ws0)
        @assert irvec_expanded == bm.irvec
        for s in 1:3
            SSr[:, :, :, s] = _scatter_ws(fourier_q_to_R((@view SSq[:, :, :, s]), kgrid, irvec),
                                          irvec, ndegen, ws0, slot_of, nr)
            SHr[:, :, :, s] = _scatter_ws(fourier_q_to_R((@view SHq[:, :, :, s]), kgrid, irvec),
                                          irvec, ndegen, ws0, slot_of, nr)
        end
    end

    SAAr = _shu_to_R(siu, SSr, vs, winidx, bv, kpb, kgrid, bm, chk,
                     irvec, ndegen, ws0, transl_inv_full)
    SBBr = _shu_to_R(shu, SHr, vs, winidx, bv, kpb, kgrid, bm, chk,
                     irvec, ndegen, ws0, transl_inv_full)
    return ShcRyooModel(bm, SSr, SAAr, SBBr)
end

# ⟨0|σ_γ O (r−R)_α|R⟩ from the raw `.sIu` (O = 1) or `.sHu` (O = H) matrices: rotate to the Wannier
# gauge on the windows of q and q+b, sum i·w_b·b_α over b, and transform q → R. With
# `transl_inv_full` the translation-equivariant form below is used instead.
function _shu_to_R(X::Array{ComplexF64,5}, partner_R::Array{ComplexF64,4},
                   vs, winidx, bv::BVectors, kpb::Matrix{Int}, kgrid::KGrid,
                   bm::BerryModel, chk::Checkpoint, irvec::Vector{NTuple{3,Int}},
                   ndegen::Vector{Int}, ws0, transl_inv_full::Bool)
    nw = size(partner_R, 1)
    nk = nkpt(kgrid)
    nr = length(bm.irvec)
    nntot = size(X, 4)
    out = zeros(ComplexF64, nw, nw, nr, 3, 3)
    if !transl_inv_full
        SXq = zeros(ComplexF64, nw, nw, nk, 3, 3)
        for q in 1:nk, b in 1:nntot
            qb = kpb[b, q]
            w = bv.wb[b, q]
            for s in 1:3
                core = vs[q]' * X[winidx[q], winidx[qb], s, b, q] * vs[qb]
                for a in 1:3
                    @views SXq[:, :, q, s, a] .+= (im * w * bv.bvec[a, b, q]) .* core
                end
            end
        end
        for s in 1:3, a in 1:3
            out[:, :, :, s, a] = fourier_q_to_R((@view SXq[:, :, :, s, a]), kgrid, bm.irvec)
        end
        return out
    end
    return _shu_to_R_equivariant(X, partner_R, vs, winidx, bv, kpb, kgrid, bm, chk,
                                 irvec, ndegen, ws0)
end

# Translation-equivariant form (Lihm et al., PRB 114, 225121): with s_ij(R) = (c_i + c_j − R)/2
# and R the minimal-image vector of the pair,
#   B_a[ij](R) = (i/N) Σ_{q,b} w_b b_a e^{ib·s_ij(R)} e^{−iq·R} X_W[ij](q,b) + s_ij,a(R) O_ij(R),
# O being the partner operator (σ or σH) on the same expanded lattice set as `bm`.
function _shu_to_R_equivariant(X, partner_R, vs, winidx, bv::BVectors, kpb, kgrid::KGrid,
                               bm::BerryModel, chk::Checkpoint, irvec, ndegen, ws0)
    nw = size(partner_R, 1)
    nk = nkpt(kgrid)
    nntot = size(X, 4)
    slot = _bvec_canonical_slots(bv)          # the same b has the same slot at every q
    index = Dict(R => ir for (ir, R) in enumerate(bm.irvec))
    centres = chk.centres
    out = zeros(ComplexF64, nw, nw, length(bm.irvec), 3, 3)
    Xq = zeros(ComplexF64, nw, nw, nk)
    for γ in 1:3, b0 in 1:nntot
        # Wannier-gauge matrix of this b at every q, then q → R on the Wigner–Seitz set
        for q in 1:nk
            b = findfirst(==(b0), @view slot[:, q])
            qb = kpb[b, q]
            Xq[:, :, q] = vs[q]' * X[winidx[q], winidx[qb], γ, b, q] * vs[qb]
        end
        XR = fourier_q_to_R(Xq, kgrid, irvec)
        bvec = SVector{3,Float64}(bv.bvec[1, b0, 1], bv.bvec[2, b0, 1], bv.bvec[3, b0, 1])
        wb = bv.wb[b0, 1]
        for ir in eachindex(irvec), j in 1:nw, i in 1:nw
            images = ws0 === nothing ? (irvec[ir],) : ws0[i, j, ir]
            share = XR[i, j, ir] / (ndegen[ir] * length(images))
            for R in images
                ir2 = index[R]
                s = _pair_offset(centres, i, j, bm.Rcart[ir2])
                term = (im * wb * cis(dot(bvec, s))) * share
                for a in 1:3
                    out[i, j, ir2, γ, a] += bvec[a] * term
                end
            end
        end
    end
    for a in 1:3, γ in 1:3, ir in eachindex(bm.irvec), j in 1:nw, i in 1:nw
        s = _pair_offset(centres, i, j, bm.Rcart[ir])
        out[i, j, ir, γ, a] += s[a] * partner_R[i, j, ir, γ]
    end
    return out
end

"s_ij(R) = (c_i + c_j − R)/2 (Cartesian, Å)."
@inline _pair_offset(centres, i::Int, j::Int, R::SVector{3,Float64}) =
    SVector{3,Float64}(ntuple(a -> (centres[a, i] + centres[a, j] - R[a]) / 2, 3))

"Canonical b-slot map: slot[b,q] = index b₀ with bvec(:,b₀,1) == bvec(:,b,q) (tol 1e-7)."
function _bvec_canonical_slots(bv::BVectors)
    nntot, nk = size(bv.wb, 1), size(bv.wb, 2)
    slot = Matrix{Int}(undef, nntot, nk)
    for q in 1:nk, b in 1:nntot
        found = 0
        for b0 in 1:nntot
            if abs(bv.bvec[1, b0, 1] - bv.bvec[1, b, q]) < 1e-7 &&
               abs(bv.bvec[2, b0, 1] - bv.bvec[2, b, q]) < 1e-7 &&
               abs(bv.bvec[3, b0, 1] - bv.bvec[3, b, q]) < 1e-7
                found = b0
                break
            end
        end
        found == 0 && error("no canonical b-vector slot for b=$b at q=$q")
        slot[b, q] = found
    end
    return slot
end

"""
    shc_fermiscan(sm; fermi_energies, kmesh, γ=3, α=1, β=2, adaptive=true,
                  adpt_fac=√2, adpt_max=1.0, smr_width=0.0, eigval_max=Inf)
        -> Vector (per Fermi energy, (ħ/e)·S/cm)

Static spin Hall conductivity σ^{spin γ}_{αβ} for each Fermi level (T = 0 occupations; a band
exactly at the Fermi level counts as empty). `sm` is an `ShcModel` (Qiao) or `ShcRyooModel`.

The energy denominators are (ΔE)² + η². By default η follows the mesh spacing, so a quantised value
is reached only on dense meshes; `adaptive=false` with `smr_width=0` leaves η out.
"""
function shc_fermiscan(sm::Union{ShcModel,ShcRyooModel}; fermi_energies::Vector{Float64},
                       kmesh::NTuple{3,Int}=(25, 25, 25), γ::Int=3, α::Int=1, β::Int=2,
                       adaptive::Bool=true, adpt_fac::Float64=sqrt(2.0), adpt_max::Float64=1.0,
                       smr_width::Float64=0.0, eigval_max::Float64=Inf)
    bm = sm.bm
    nw = num_wann(bm)
    nf = length(fermi_energies)
    nktot = prod(kmesh)
    Δk = kmesh_spacing(bm.lattice, kmesh)
    kl = [SVector(i / kmesh[1], j / kmesh[2], k / kmesh[3])
          for i in 0:kmesh[1]-1 for j in 0:kmesh[2]-1 for k in 0:kmesh[3]-1]
    states = threaded_ksum(
        (st, idx) -> _shc_kpoint!(st.acc, sm, kl[idx], fermi_energies, Δk, γ, α, β,
                                  adaptive, adpt_fac, adpt_max, smr_width, eigval_max,
                                  st.work, st.scratch),
        () -> (work=BerryKWork(nw), scratch=ShcKScratch(nw), acc=zeros(nf)),
        nktot)
    fac = 1.0e8 * ELEM_CHARGE_SI^2 / (HBAR_SI * cell_volume(bm.lattice)) / 2.0
    return (fac / nktot) .* sum(st.acc for st in states)
end

# Per-k body of shc_fermiscan: the occupied-empty sum at ω = 0 for every Fermi level.
function _shc_kpoint!(acc::Vector{Float64}, sm, kf::SVector{3,Float64},
                      efs::Vector{Float64}, Δk::Float64,
                      γ::Int, α::Int, β::Int, adaptive::Bool, adpt_fac::Float64,
                      adpt_max::Float64, smr_width::Float64, eigval_max::Float64,
                      w::BerryKWork, scr::ShcKScratch)
    E, numer, width = _shc_k_pairs(sm, kf, Δk, γ, α, β, adaptive, adpt_fac, adpt_max,
                                   smr_width, eigval_max, w, scr)
    for (ife, ef) in enumerate(efs)
        acc[ife] += real(_shc_occupied_empty_sum(E, numer, width, ef, 0.0))
    end
    return nothing
end

"O(k) of a real-space operator, rotated to the Hamiltonian gauge: `out = U† O(k) U`."
function _hgauge_op!(out::Matrix{ComplexF64}, scr::ShcKScratch, bm::BerryModel, Or, kd, kf)
    _ft_op!(scr.wannier, bm, Or, kf)
    mul!(scr.tmp, kd.U', scr.wannier)
    return mul!(out, scr.tmp, kd.U)
end

"G ← (G + G†)/2 in place."
function _hermitian_part!(G::Matrix{ComplexF64})
    @inbounds for m in axes(G, 2), n in 1:m
        a = (G[n, m] + conj(G[m, n])) / 2
        G[n, m] = a
        G[m, n] = conj(a)
    end
    return G
end

"D_c[n,m] = V_c[n,m]/(E_m − E_n), zero on the diagonal and between degenerate bands."
function _interband_d!(D::Matrix{ComplexF64}, V::Matrix{ComplexF64}, E::Vector{Float64})
    @inbounds for m in eachindex(E), n in eachindex(E)
        gap = E[m] - E[n]
        D[n, m] = abs(gap) > DEGENERATE_GAP ? V[n, m] / gap : zero(ComplexF64)
    end
    return D
end

"""
    _shc_k_setup(sm, kf, γ, α, β[, work, scratch]) -> (E, dE, r_β, j)

Per-k data of the Kubo sums: band energies, band velocities `dE[c, n]`, the interband
position matrix r_β and the spin-current matrix `j[n, m]` (σ_γ along α). `r_β` and `j` alias
`scratch`.
"""
function _shc_k_setup(sm, kf::SVector{3,Float64}, γ::Int, α::Int, β::Int,
                      work::BerryKWork=BerryKWork(num_wann(sm.bm)),
                      scr::ShcKScratch=ShcKScratch(num_wann(sm.bm)))
    kd = _berry_kdata!(work, sm.bm, kf)
    E = kd.E
    dE = [real(kd.dHh[c][n, n]) for c in 1:3, n in eachindex(E)]
    _interband_d!(scr.D, kd.dHh[α], E)
    j = _shc_js(sm, kd, kf, γ, α, scr.D, scr)
    _interband_position!(scr.r, kd, β, scr.tmp)
    return E, dE, scr.r, j
end

# Spin current of the Qiao method (QZYZ18): j = (G + G†)/2 with
#   G[n,m] = ⟨n|σ_γ ∂_αH|m⟩ = v_{α,m} S[n,m] + ⟨n|σ_γ (E_m − H)|∂_α m⟩,
#   |∂_α m⟩ = Σ_p |p⟩ D_α[p,m] + (derivative of the Wannier-gauge states, which gives X and Y).
# With T = ⟨σ_γ H⟩ = S·diag(E) + δ the sum over p splits into
#   Σ_p (E_m S − T)[n,p] D_α[p,m] = Σ_{p≠m} S[n,p] V_α[p,m] − (δ D_α)[n,m] ,
# so that G = S V_α − i (E_m X − Y) − δ D_α: the spin current of the RPS19 form below minus
# a leak term. δ is zero where the interpolated σ_γH equals σ_γ times the interpolated H; in
# general it is an interpolation error that does not vanish when two bands meet.
#
# Pairs (p, m) closer than DEGENERATE_GAP have D_α = 0, which removes them from both terms:
# from S V_α, where nothing is lost for a Kramers pair (V_α between the partners vanishes by
# symmetry, and is about 1e-5 of the result in the interpolated model), and from the leak
# term, which is the only one with 1/(E_m − E_p). The result depends on the threshold where
# bands nearly touch because of the leak term alone (see the note at the constant).
function _shc_js(sm::ShcModel, kd, kf::SVector{3,Float64}, γ::Int, α::Int,
                 Dα::Matrix{ComplexF64}, scr::ShcKScratch=ShcKScratch(length(kd.E)))
    E = kd.E
    G = _rps_current_matrix!(sm, kd, kf, γ, α, scr)        # V_α S − i (E_m X − Y)
    S, Vα = scr.S, kd.dHh[α]
    # take the degenerate pairs out of V_α S (equivalent to S V_α under the Hermitian part)
    @inbounds for p in eachindex(E), n in eachindex(E)
        (n != p && abs(E[p] - E[n]) <= DEGENERATE_GAP) || continue
        for m in eachindex(E)
            G[n, m] -= Vα[n, p] * S[p, m]
        end
    end
    δ = _hgauge_op!(scr.T, scr, sm.bm, (@view sm.SHr[:, :, :, γ]), kd, kf)
    @inbounds for p in eachindex(E), n in eachindex(E)
        δ[n, p] -= S[n, p] * E[p]
    end
    G .-= mul!(scr.tmp, δ, Dα)
    return _hermitian_part!(G)
end

_shc_js(sm::ShcRyooModel, kd, kf::SVector{3,Float64}, γ::Int, α::Int, Dα,
        scr::ShcKScratch=ShcKScratch(length(kd.E))) =
    _shc_js_rps(sm, kd, kf, γ, α, scr)

_rps_operators(sm::ShcModel) = (sm.SRr, sm.SHRr)
_rps_operators(sm::ShcRyooModel) = (sm.SAAr, sm.SBBr)

# Spin current of Ryoo, Park and Souza (RPS19): j = (V_α S + S V_α + Q + Q†)/2,
# Q[n,m] = −i (E_m X[n,m] − Y[n,m]), with X = ⟨σ_γ r_α⟩ and Y = ⟨σ_γ H r_α⟩. No D matrix.
_shc_js_rps(sm, kd, kf::SVector{3,Float64}, γ::Int, α::Int, scr::ShcKScratch) =
    _hermitian_part!(_rps_current_matrix!(sm, kd, kf, γ, α, scr))

"V_α S + Q in `scr.j` (its Hermitian part is the RPS19 current); leaves S in `scr.S`."
function _rps_current_matrix!(sm, kd, kf::SVector{3,Float64}, γ::Int, α::Int,
                              scr::ShcKScratch)
    bm, E = sm.bm, kd.E
    Xr, Yr = _rps_operators(sm)
    S = _hgauge_op!(scr.S, scr, bm, (@view sm.SSr[:, :, :, γ]), kd, kf)
    X = _hgauge_op!(scr.X, scr, bm, (@view Xr[:, :, :, γ, α]), kd, kf)
    Y = _hgauge_op!(scr.Y, scr, bm, (@view Yr[:, :, :, γ, α]), kd, kf)
    G = mul!(scr.j, kd.dHh[α], S)                 # (V_α S)† = S V_α
    @inbounds for m in eachindex(E), n in eachindex(E)
        G[n, m] -= im * (E[m] * X[n, m] - Y[n, m])
    end
    return G
end

"""
    shc_numerators!(scratch, sm, kf, γ, α, β, work) -> (E, J)

Integrand of the tetrahedron method at one k: `J[n,m] = Im(j_nm v_mn)` with the RPS19 spin
current (for both model types) and the velocity v_mn = V_β[m,n] + i (E_m − E_n) Ā_β[m,n].
"""
function shc_numerators!(scr::ShcKScratch, sm, kf::SVector{3,Float64}, γ::Int, α::Int,
                         β::Int, work::BerryKWork)
    kd = _berry_kdata!(work, sm.bm, kf)
    E, Vβ = kd.E, kd.dHh[β]
    j = _shc_js_rps(sm, kd, kf, γ, α, scr)
    mul!(scr.tmp, kd.U', kd.A[β])
    Āβ = mul!(scr.r, scr.tmp, kd.U)
    J = scr.numer
    @inbounds for m in eachindex(E), n in eachindex(E)
        J[n, m] = imag(j[n, m] * (Vβ[m, n] + im * (E[m] - E[n]) * Āβ[m, n]))
    end
    return E, J
end

"""
    _shc_k_pairs(sm, kf, Δk, γ, α, β, adaptive, adpt_fac, adpt_max, smr_width, eigval_max,
                 work, scratch) -> (E, numer, width)

Pair terms of the Kubo sums at one k: `numer[n,m] = −2 Im[j_nm i(E_m − E_n) r_β[m,n]]` and the
broadening `width[n,m]` = η_nm. Pairs that are degenerate (|E_m − E_n| ≤ `DEGENERATE_GAP`) or
have a band above `eigval_max` get zero. Both matrices alias `scratch`.
"""
function _shc_k_pairs(sm, kf::SVector{3,Float64}, Δk::Float64, γ::Int, α::Int, β::Int,
                      adaptive::Bool, adpt_fac::Float64, adpt_max::Float64,
                      smr_width::Float64, eigval_max::Float64, work::BerryKWork,
                      scr::ShcKScratch)
    E, dE, rβ, j = _shc_k_setup(sm, kf, γ, α, β, work, scr)
    numer, width = scr.numer, scr.width
    @inbounds for m in eachindex(E), n in eachindex(E)
        gap = E[m] - E[n]
        keep = abs(gap) > DEGENERATE_GAP && E[n] <= eigval_max && E[m] <= eigval_max
        numer[n, m] = keep ? -2 * imag(j[n, m] * im * gap * rβ[m, n]) : 0.0
        width[n, m] = _pair_width(dE, n, m, Δk, adaptive, adpt_fac, adpt_max, smr_width)
    end
    return E, numer, width
end

# Σ over pairs with E_n < E_F ≤ E_m of numer/((E_m − E_n)² − (ω + iη)²): the one occupation
# rule of the Fermi and the frequency scan (a band exactly at E_F counts as empty). Pairs with
# both bands occupied cancel, the numerator being antisymmetric.
@inline function _shc_occupied_empty_sum(E::Vector{Float64}, numer::Matrix{Float64},
                                         width::Matrix{Float64}, ef::Float64, ω::Float64)
    total = zero(ComplexF64)
    @inbounds for m in eachindex(E), n in eachindex(E)
        (E[n] < ef <= E[m] && numer[n, m] != 0) || continue
        total += numer[n, m] / ((E[m] - E[n])^2 - complex(ω, width[n, m])^2)
    end
    return total
end

"""
Band-resolved term (Å², no occupations): ω_n = Σ_{m≠n} numer[n,m] / ((E_m − E_n)² + η_nm²)
with the pair terms of [`_shc_k_pairs`](@ref). For path and slice plots.
"""
function _shc_k_band(sm, kf::SVector{3,Float64}, Δk::Float64, γ::Int, α::Int, β::Int,
                     adaptive::Bool, adpt_fac::Float64, adpt_max::Float64,
                     smr_width::Float64, eigval_max::Float64,
                     work::BerryKWork=BerryKWork(num_wann(sm.bm)),
                     scr::ShcKScratch=ShcKScratch(num_wann(sm.bm)))
    E, numer, width = _shc_k_pairs(sm, kf, Δk, γ, α, β, adaptive, adpt_fac, adpt_max,
                                   smr_width, eigval_max, work, scr)
    ω = zeros(length(E))
    for n in eachindex(E), m in eachindex(E)
        numer[n, m] == 0 || (ω[n] += numer[n, m] / ((E[m] - E[n])^2 + width[n, m]^2))
    end
    return E, ω
end

"""
    shc_imjv(sm, kf; γ=3, α=1, β=2) -> (E, imjv)

Band energies and the raw SHC integrand matrix `imjv[n,m] = Im[j^{spin γ}_{α,nm}·v_{β,mn}]`
(no energy denominator, no smearing) at one k: the per-pair numerator of
[`shc_fermiscan`](@ref) and [`shc_freqscan`](@ref).
"""
function shc_imjv(sm::Union{ShcModel,ShcRyooModel}, kf::SVector{3,Float64};
                  γ::Int=3, α::Int=1, β::Int=2)
    E, dE, r_β, js = _shc_k_setup(sm, kf, γ, α, β)
    nw = length(E)
    imjv = zeros(nw, nw)
    for m in 1:nw, n in 1:nw
        n == m && continue
        imjv[n, m] = imag(js[n, m] * im * (E[m] - E[n]) * r_β[m, n])
    end
    return E, imjv
end

"""
    shc_freqscan(sm; freqs, fermi_energy, kmesh, γ=3, α=1, β=2, adaptive=true,
                 adpt_fac=√2, adpt_max=1.0, smr_width=0.0, eigval_max=Inf)
        -> Vector{ComplexF64} (per frequency, (ħ/e)·S/cm)

ac spin Hall conductivity σ^{spin γ}_{αβ}(ω) on a frequency list (eV), with T = 0
occupations at the single `fermi_energy`. `sm` is an `ShcModel` (Qiao) or `ShcRyooModel`.
"""
function shc_freqscan(sm::Union{ShcModel,ShcRyooModel}; freqs::Vector{Float64},
                      fermi_energy::Float64, kmesh::NTuple{3,Int}=(25, 25, 25),
                      γ::Int=3, α::Int=1, β::Int=2,
                      adaptive::Bool=true, adpt_fac::Float64=sqrt(2.0), adpt_max::Float64=1.0,
                      smr_width::Float64=0.0, eigval_max::Float64=Inf)
    bm = sm.bm
    nw = num_wann(bm)
    nktot = prod(kmesh)
    Δk = kmesh_spacing(bm.lattice, kmesh)
    kl = [SVector(i / kmesh[1], j / kmesh[2], k / kmesh[3])
          for i in 0:kmesh[1]-1 for j in 0:kmesh[2]-1 for k in 0:kmesh[3]-1]
    states = threaded_ksum(
        (st, idx) -> _shc_k_freq!(st.acc, sm, kl[idx], freqs, fermi_energy, Δk, γ, α, β,
                                  adaptive, adpt_fac, adpt_max, smr_width, eigval_max,
                                  st.work, st.scratch),
        () -> (work=BerryKWork(nw), scratch=ShcKScratch(nw),
               acc=zeros(ComplexF64, length(freqs))),
        nktot)
    fac = 1.0e8 * ELEM_CHARGE_SI^2 / (HBAR_SI * cell_volume(bm.lattice)) / 2.0
    return (fac / nktot) .* sum(st.acc for st in states)
end

# Per-k body of shc_freqscan: adds the occupied-empty sum for every frequency.
function _shc_k_freq!(acc::Vector{ComplexF64}, sm, kf::SVector{3,Float64},
                      freqs::Vector{Float64}, ef::Float64, Δk::Float64, γ::Int, α::Int, β::Int,
                      adaptive::Bool, adpt_fac::Float64, adpt_max::Float64,
                      smr_width::Float64, eigval_max::Float64, work::BerryKWork,
                      scr::ShcKScratch=ShcKScratch(num_wann(sm.bm)))
    E, numer, width = _shc_k_pairs(sm, kf, Δk, γ, α, β, adaptive, adpt_fac, adpt_max,
                                   smr_width, eigval_max, work, scr)
    for (iw, ω) in enumerate(freqs)
        acc[iw] += _shc_occupied_empty_sum(E, numer, width, ef, ω)
    end
    return nothing
end

"""
    write_shc(path, x, shc; freq_scan=false) -> path

Write a postw90 `-shc-fermiscan.dat` (real `shc`) or `-shc-freqscan.dat`
(`freq_scan = true`, complex `shc`) file in the layout of those files.
"""
function write_shc(path::AbstractString, x::Vector{Float64}, shc::Vector; freq_scan::Bool=false)
    open(path, "w") do io
        if freq_scan
            println(io, "#No.   Frequency(eV)   Re(sigma)((hbar/e)*S/cm)   Im(sigma)((hbar/e)*S/cm)")
            for i in 1:length(x)
                @printf(io, "%4d %12.6f  %s %s \n", i, x[i],
                        strip(fortran_e(real(shc[i]), 17, 8)), strip(fortran_e(imag(shc[i]), 17, 8)))
            end
        else
            println(io, "#No.   Fermi energy(eV)   SHC((hbar/e)*S/cm)")
            for i in 1:length(x)
                @printf(io, "%4d %12.6f %s\n", i, x[i], strip(fortran_e(real(shc[i]), 17, 8)))
            end
        end
    end
    return path
end
