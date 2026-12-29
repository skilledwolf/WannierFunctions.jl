# Orbital magnetisation, following Lopez–Vanderbilt–Thonhauser–Souza, PRB 85, 014435 (2012)
# [LVTS12].
#
# Needs two operators beyond the AHC set, built from the ab-initio matrix elements:
#   B_a(R)  = <0n|H(r−R)_a|Rm> :  B_a(q) = i Σ_b w_b b_a  V(q)† diag(ε_q) M(q,b) V(q+b)
#   C_ab(R) = <0n|r_a H (r−R)_b|Rm> :
#             C_ab(q) = Σ_{b1,b2} w_b1 b1_a w_b2 b2_b  V(q+b1)† uHu(q;b1,b2) V(q+b2)
# with uHu(m,n) = <u_{m,q+b1}|H_q|u_{n,q+b2}> from the .uHu file. With the traces F, G, Hh of
# `_morb_terms_occ`, M_orb = −(eV_au/bohr²)·<G + Hh − 2 E_F F> in μ_B/cell.

using LinearAlgebra
using StaticArrays

"""
    read_uhu(path; num_bands, num_kpts, nntot) -> uHu

Read a `.uHu` file: `uHu[m, n, b1, b2, q] = <u_{m,q+b1}|H_q|u_{n,q+b2}>`
(the transpose applied on read, as the reference does for pw2wannier90's ordering).
Formatted and Fortran-unformatted files are distinguished automatically.
"""
function read_uhu(path::AbstractString; num_bands::Int, num_kpts::Int, nntot::Int)
    # Sniff Fortran unformatted (pw2wannier90's default): the file starts with a 4-byte
    # little-endian record marker containing NUL bytes; a formatted file starts with text.
    isbinary = open(io -> any(==(0x00), read(io, 4)), path, "r")
    isbinary && return _read_uhu_unformatted(path, num_bands, num_kpts, nntot)
    open(path, "r") do io
        readline(io)                                    # header
        nb, nk, nn = parse.(Int, split(readline(io)))
        (nb == num_bands && nk == num_kpts && nn == nntot) ||
            error(".uHu dims ($nb,$nk,$nn) don't match model ($num_bands,$num_kpts,$nntot)")
        u = Array{ComplexF64,5}(undef, nb, nb, nntot, nntot, nk)
        for q in 1:nk, b2 in 1:nntot, b1 in 1:nntot
            # file stores Ho(n,m) with n inner; transpose ⇒ row m ↔ bra at q+b1
            for m in 1:nb, n in 1:nb
                t = split(readline(io))
                u[m, n, b1, b2, q] = complex(parse(Float64, t[1]), parse(Float64, t[2]))
            end
        end
        return u
    end
end

"Read a Fortran-unformatted `.uHu` (sequential records, 4-byte length markers)."
function _read_uhu_unformatted(path::AbstractString, num_bands::Int, num_kpts::Int, nntot::Int)
    open(path, "r") do io
        record() = begin
            len = read(io, Int32)
            data = read(io, Int(len))
            read(io, Int32) == len || error("corrupt Fortran record in $path")
            data
        end
        record()                                        # header string
        dims = reinterpret(Int32, record())
        nb, nk, nn = Int(dims[1]), Int(dims[2]), Int(dims[3])
        (nb == num_bands && nk == num_kpts && nn == nntot) ||
            error(".uHu dims ($nb,$nk,$nn) don't match model ($num_bands,$num_kpts,$nntot)")
        u = Array{ComplexF64,5}(undef, nb, nb, nntot, nntot, nk)
        for q in 1:nk, b2 in 1:nntot, b1 in 1:nntot
            blk = reinterpret(ComplexF64, record())     # Ho(n,m), n inner — one record per block
            length(blk) == nb * nb || error("unexpected .uHu record size in $path")
            idx = 0
            for m in 1:nb, n in 1:nb
                idx += 1
                u[m, n, b1, b2, q] = blk[idx]
            end
        end
        return u
    end
end

"""
    MorbModel

`BerryModel` plus the two H-weighted position operators B(R) (3 components) and C(R)
(3×3 components) needed for the orbital magnetisation.
"""
struct MorbModel
    bm::BerryModel
    Br::Array{ComplexF64,4}          # (nw, nw, nr, 3)
    Cr::Array{ComplexF64,5}          # (nw, nw, nr, 3, 3)
end

Base.show(io::IO, ::MIME"text/plain", m::MorbModel) =
    print(io, "MorbModel: ", num_wann(m.bm), " WF, ", length(m.bm.irvec), " R-vectors (H, A, B, C)")

"""
    MorbModel(seedname; transl_inv_full=false) -> MorbModel

Assemble from `seedname.{win,mmn,eig,chk,uHu}`. With `transl_inv_full = true`, A(R), B(R)
and C(R) use the translation-equivariant finite differences of Lihm et al. (PRB 114, 225121):
pair-midpoint phases on the expanded minimal-image R-set plus the matching correction terms,
so that the result does not depend on the choice of origin.
"""
function MorbModel(seedname::AbstractString; transl_inv_full::Bool=false)
    win = read_win(seedname * ".win")
    chk = isfile(seedname * ".chk") ? read_chk(seedname * ".chk") :
          read_chk_fmt(seedname * ".chk.fmt")
    eig = read_eig(seedname * ".eig")
    M, kpb, gpb, nb, nk, nntot = read_mmn(seedname * ".mmn")
    lattice = Lattice(win.unit_cell)
    kgrid = KGrid(win.kpoints, win.mp_grid)
    bv = build_bvectors(kgrid, lattice, kpb, gpb; kmesh_tol=win.kmesh_tol)
    uhu = read_uhu(seedname * ".uHu"; num_bands=nb, num_kpts=nk, nntot=nntot)
    return MorbModel(chk, eig, M, uhu, bv, kgrid, lattice;
                     use_ws_distance=win.use_ws_distance, transl_inv_full=transl_inv_full)
end

"""
    MorbModel(chk, eig, M, uhu, bv, kgrid, lattice; use_ws_distance=false, transl_inv_full=false)

As above from data in memory: checkpoint, band energies, raw overlaps `M[m,n,b,q]` and
`uhu[m,n,b1,b2,q]` (b in the neighbour order of `bv`).
"""
function MorbModel(chk::Checkpoint, eig::Matrix{Float64}, M::Array{ComplexF64,4},
                   uhu::Array{ComplexF64,5}, bv::BVectors, kgrid::KGrid, lattice::Lattice;
                   use_ws_distance::Bool=false, transl_inv_full::Bool=false)
    bm = BerryModel(chk, eig, bv, kgrid, lattice; use_ws_distance, transl_inv_full)
    nk, nntot = nkpt(kgrid), bv.nntot
    raw = _MorbRaw(M, uhu, eig, bv.kpb, gauge_v_windows(chk, size(M, 1))...)

    if transl_inv_full
        irvec, ndegen = wigner_seitz(lattice, kgrid.mp_grid)
        ws = use_ws_distance ?
             ws_translate_dist(irvec, chk.centres, lattice, kgrid.mp_grid) : nothing
        geo = _equivariant_geometry(chk, bv, lattice, irvec, ndegen, ws)
        @assert geo.list == bm.irvec
        return MorbModel(bm, _equivariant_BC(raw, bm, kgrid, geo)...)
    end

    nw = num_wann(chk)
    Bq = zeros(ComplexF64, nw, nw, nk, 3)
    Cq = zeros(ComplexF64, nw, nw, nk, 3, 3)
    @maybe_threads (nk >= 8) for q in 1:nk
        for b in 1:nntot
            core = _eM_wannier(raw, q, b)
            for a in 1:3
                @views Bq[:, :, q, a] .+= (im * bv.wb[b, q] * bv.bvec[a, b, q]) .* core
            end
        end
        for b2 in 1:nntot, b1 in 1:nntot
            core = _uHu_wannier(raw, q, b1, b2)
            w12 = bv.wb[b1, q] * bv.wb[b2, q]
            for c in 1:3, a in 1:3
                @views Cq[:, :, q, a, c] .+= (w12 * bv.bvec[a, b1, q] * bv.bvec[c, b2, q]) .* core
            end
        end
    end

    # q → R on the Wigner–Seitz set
    nr = length(bm.irvec)
    Br = zeros(ComplexF64, nw, nw, nr, 3)
    Cr = zeros(ComplexF64, nw, nw, nr, 3, 3)
    for a in 1:3
        Br[:, :, :, a] = fourier_q_to_R((@view Bq[:, :, :, a]), kgrid, bm.irvec)
        for b in 1:3
            Cr[:, :, :, a, b] = fourier_q_to_R((@view Cq[:, :, :, a, b]), kgrid, bm.irvec)
        end
    end
    return MorbModel(bm, Br, Cr)
end

"Ab-initio input of the B and C operators, with the gauge matrices V(q) and window lists."
struct _MorbRaw
    M::Array{ComplexF64,4}
    uhu::Array{ComplexF64,5}
    eig::Matrix{Float64}
    kpb::Matrix{Int}
    V::Vector{Matrix{ComplexF64}}
    window::Vector{Vector{Int}}
end

"⟨u_q| H_q |u_{q+b}⟩ = V(q)† ε(q) M(q,b) V(q+b) in the Wannier gauge (b: position at q)."
function _eM_wannier(raw::_MorbRaw, q::Int, b::Int)
    qb = raw.kpb[b, q]
    rows = raw.window[q]
    εM = Diagonal(raw.eig[rows, q]) * raw.M[rows, raw.window[qb], b, q]
    return raw.V[q]' * εM * raw.V[qb]
end

"⟨u_{q+b1}| H_q |u_{q+b2}⟩ in the Wannier gauge (b1, b2: positions at q)."
function _uHu_wannier(raw::_MorbRaw, q::Int, b1::Int, b2::Int)
    q1, q2 = raw.kpb[b1, q], raw.kpb[b2, q]
    return raw.V[q1]' * raw.uhu[raw.window[q1], raw.window[q2], b1, b2, q] * raw.V[q2]
end

"""
B(R) and C(R) of the equivariant scheme on the expanded set (Lihm et al., Eqs. 69a, 69b).
With r̄ the midpoint of the pair (0i|Rj) and s = r̄ − R, the two position operators are
expanded about r̄: r = r̄ + δ on the left of H, r − R = s + δ on its right, δ being the
finite difference. Hence

    B_a  = ⟨H δ_a⟩ + s_a H                      (r − R to the right of H)
    L_a  = ⟨δ_a H⟩ + r̄_a H                      (r to the left of H)
    C_ab = ⟨δ_a H δ_b⟩ + r̄_a B_b + L_a s_b − r̄_a s_b H

where L_a[ij](R) = conj(B_a[ji](−R)).
"""
function _equivariant_BC(raw::_MorbRaw, bm::BerryModel, kgrid::KGrid, geo)
    nw, nR, nk = num_wann(bm), length(geo.list), nkpt(kgrid)
    eM!(Xq, b0) = @maybe_threads (nk >= 8) for q in 1:nk
        Xq[:, :, q] = _eM_wannier(raw, q, geo.at[b0, q])
    end
    Me!(Xq, b0) = @maybe_threads (nk >= 8) for q in 1:nk
        Xq[:, :, q] = _eM_wannier(raw, q, geo.at[b0, q])'
    end
    Br = _equivariant_fd(eM!, nw, kgrid, geo)
    Lr = _equivariant_fd_left(Me!, nw, kgrid, geo)
    Cr = _equivariant_fd2(raw, nw, kgrid, geo)
    for R in 1:nR, j in 1:nw, i in 1:nw
        mid, rel = _pair_midpoint(geo.centres, i, j, geo.Rcart[R])
        h = bm.Hr[i, j, R]
        for a in 1:3
            Br[i, j, R, a] += rel[a] * h
            Lr[i, j, R, a] += mid[a] * h
        end
        for b in 1:3, a in 1:3
            Cr[i, j, R, a, b] += mid[a] * Br[i, j, R, b] + Lr[i, j, R, a] * rel[b] -
                                 mid[a] * rel[b] * h
        end
    end
    return Br, Cr
end

"""
Finite-difference part of ⟨0i| r_a O |Rj⟩:
`−(i/N) Σ_{q,b} w_b b_a e^{−ib·r̄_ij(R)} e^{−iq·R} raw(q,b)†`, with `adj!(Xq, b0)` filling
the adjoints ⟨u_{q+b}| O |u_q⟩ of the matrices used by `_equivariant_fd`.
"""
function _equivariant_fd_left(adj!::F, nw::Int, kgrid::KGrid, geo) where {F}
    out = zeros(ComplexF64, nw, nw, length(geo.list), 3)
    Xq = Array{ComplexF64,3}(undef, nw, nw, nkpt(kgrid))
    for b0 in eachindex(geo.bcart)
        adj!(Xq, b0)
        b = geo.bcart[b0]
        _add_images!(out, fourier_q_to_R(Xq, kgrid, geo.irvec), geo.images,
                     (-im * geo.wb[b0]) * b, zero(b), -b)
    end
    return out
end

"""
Double finite difference ⟨0i| δ_a H δ_b |Rj⟩ =
`(1/N) Σ_{q,b1,b2} w_b1 w_b2 b1_a b2_b e^{−ib1·r̄} e^{ib2·s} e^{−iq·R} uHu_W(q,b1,b2)`.
"""
function _equivariant_fd2(raw::_MorbRaw, nw::Int, kgrid::KGrid, geo)
    nk = nkpt(kgrid)
    out = zeros(ComplexF64, nw, nw, length(geo.list), 3, 3)
    Xq = Array{ComplexF64,3}(undef, nw, nw, nk)
    for b2 in eachindex(geo.bcart), b1 in eachindex(geo.bcart)
        @maybe_threads (nk >= 8) for q in 1:nk
            Xq[:, :, q] = _uHu_wannier(raw, q, geo.at[b1, q], geo.at[b2, q])
        end
        Xr = fourier_q_to_R(Xq, kgrid, geo.irvec)
        v1, v2 = geo.wb[b1] * geo.bcart[b1], geo.wb[b2] * geo.bcart[b2]
        for a in 1:3
            _add_images!(view(out, :, :, :, a, :), Xr, geo.images, complex(v1[a] * v2),
                         geo.bcart[b2], -geo.bcart[b1])
        end
    end
    return out
end

"""
    orbital_magnetisation(mm; fermi_energy, kmesh) -> SVector{3,Float64}

Orbital magnetisation (μ_B per cell, x/y/z) from the LVTS12 trace formulas on a uniform k-mesh
(no adaptive refinement, matching postw90).
"""
function orbital_magnetisation(mm::MorbModel; fermi_energy::Float64,
                               kmesh::NTuple{3,Int}=(25, 25, 25))
    nktot = prod(kmesh)
    nw = num_wann(mm.bm)
    kl = [SVector(i / kmesh[1], j / kmesh[2], k / kmesh[3])
          for i in 0:kmesh[1]-1 for j in 0:kmesh[2]-1 for k in 0:kmesh[3]-1]
    # NB: the k-point body lives in its own top-level function (_morb_kdata) rather than inline
    # in this loop — a large inlined threaded body with many captured locals produced
    # nondeterministic results on Julia 1.12 (closure boxing), while the factored form is
    # deterministic and matches the reference. Keep it factored.
    states = threaded_ksum(
        (st, idx) -> (st.acc .+= _morb_kdata(mm, kl[idx], fermi_energy, st.work)),
        () -> (work=BerryKWork(nw), acc=MVector{3,Float64}(0, 0, 0)),
        nktot)
    fac = -EV_AU / BOHR^2
    return (fac / nktot) .* SVector(sum(st.acc for st in states))
end

"Per-k morb integrand: img + imh − 2E_F·imf (J0+J1+J2 summed), Wannier-gauge traces."
function _morb_kdata(mm::MorbModel, kf::SVector{3,Float64}, ef::Float64,
                     w::BerryKWork=BerryKWork(num_wann(mm.bm)))
    imf, img, imh = _morb_terms_kdata(mm, kf, ef, w)
    return SVector((img .+ imh .- 2.0 * ef .* imf)...)
end

"Per-k LVTS12 trace triple (imf, img, imh), each the J0+J1+J2 sum per axial component."
function _morb_terms_kdata(mm::MorbModel, kf::SVector{3,Float64}, ef::Float64,
                      w::BerryKWork=BerryKWork(num_wann(mm.bm)))
    kd, H, B, C = _morb_terms_setup(mm, kf, w)
    map!(e -> Float64(e < ef), w.occ, kd.E)
    return _morb_terms_occ(kd, H, B, C, w.occ, w)
end

"Interpolate everything the traces F, G, Hh need at one k (shared across occupation choices)."
function _morb_terms_setup(mm::MorbModel, kf::SVector{3,Float64},
                           w::BerryKWork=BerryKWork(num_wann(mm.bm)))
    bm = mm.bm
    kd = _berry_kdata!(w, bm, kf)
    w.tmp .= kd.U .* kd.E'                  # U · diag(E)
    H = mul!(w.Hh, w.tmp, kd.U')            # H in the Hamiltonian gauge
    # `_ft_op` applies the Wigner–Seitz weights or, with use_ws_distance, the minimal-image
    # phases of each pair. All nine components C_ab are stored and interpolated; none is
    # obtained from another one by Hermitian conjugation.
    B = [_ft_op(bm, (@view mm.Br[:, :, :, a]), kf) for a in 1:3]
    C = [_ft_op(bm, (@view mm.Cr[:, :, :, a, b]), kf) for a in 1:3, b in 1:3]
    return kd, H, B, C
end

"""
Occupation-independent part of the orbital traces, after `_hgauge_connection!`:
`w.Bh[c] = U† B_c U` and the band diagonal of Λ_i = i (C_ab − C_ab†),
`w.Λd[n,i] = −2 Im (U† C_ab U)[n,n]`.
"""
function _hgauge_orbital!(w::BerryKWork, kd, B, C)
    for i in 1:3
        _rotate!(w.Bh[i], B[i], kd.U, w.tmp)
        mul!(w.tmp, C[ALPHA_A[i], BETA_A[i]], kd.U)
        for n in eachindex(kd.E)
            w.Λd[n, i] = -2 * imag(dot(view(kd.U, :, n), view(w.tmp, :, n)))
        end
    end
    return w
end

"""
    _morb_terms_sum(w, kd, occ) -> (F, G, Hh)

The three traces of LVTS12 (Eqs. 51, 66, 56) for the occupation `occ` (0/1 per band), after
`_hgauge_connection!` and `_hgauge_orbital!`. In the Hamiltonian gauge H and the projector
P are diagonal and X_c[n,m] = i V_c[n,m]/(E_m − E_n) couples an empty band n to an occupied
band m. With Z_i = 2 Im Tr[P H A_a P A_b] and sums over such pairs (n,m):

    F_i  = Σ_m Ω̄_i[m,m]         − 2 Im Σ ( A_a[m,n] X_b[n,m] + X_a* A_b[n,m] + X_a* X_b )
    G_i  = Σ_m Λ_i[m,m] − Z_i    − 2 Im Σ ( X_a* B_b[n,m] − X_b* B_a[n,m] + E_n X_a* X_b )
    Hh_i = Σ_m E_m Ω̄_i[m,m] + Z_i − 2 Im Σ E_m ( A_a[m,n] X_b[n,m] + X_a* A_b[n,m] + X_a* X_b )
"""
function _morb_terms_sum(w::BerryKWork, kd, occ::AbstractVector{Float64})
    E = kd.E
    nw = length(E)
    F, G, Hh = zero(MVector{3,Float64}), zero(MVector{3,Float64}), zero(MVector{3,Float64})
    for i in 1:3
        a, b = ALPHA_A[i], BETA_A[i]
        Aa, Ab, Ba, Bb, Va, Vb = w.Ah[a], w.Ah[b], w.Bh[a], w.Bh[b], kd.dHh[a], kd.dHh[b]
        for m in 1:nw
            occ[m] == 0 && continue
            F[i] += w.Ωd[m, i]
            G[i] += w.Λd[m, i]
            Hh[i] += E[m] * w.Ωd[m, i]
            for n in 1:nw
                if occ[n] != 0                 # both occupied: the term Z_i
                    Z = 2 * E[m] * imag(Aa[m, n] * Ab[n, m])
                    G[i] -= Z
                    Hh[i] += Z
                    continue
                end
                gap = E[m] - E[n]
                abs(gap) < DEGENERATE_GAP && continue
                Xa, Xb = im * Va[n, m] / gap, im * Vb[n, m] / gap
                AX = -2 * imag(Aa[m, n] * Xb + conj(Xa) * Ab[n, m])
                XX = -2 * imag(conj(Xa) * Xb)
                F[i] += AX + XX
                G[i] += -2 * imag(conj(Xa) * Bb[n, m] - conj(Xb) * Ba[n, m]) + E[n] * XX
                Hh[i] += E[m] * (AX + XX)
            end
        end
    end
    return SVector(F), SVector(G), SVector(Hh)
end

"""
    _morb_terms_occ(kd, H, B, C, occ, work) -> (F, G, Hh)

Curvature and orbital-moment traces (F in Å²; G, Hh in eV·Å²; axial components) for the
bands with `occ == 1`. `B[a]`, `C[a,b]` are the k-space operators in the Wannier gauge;
`H = U diag(E) U†` is implied by `kd` and not used.
"""
function _morb_terms_occ(kd, H, B, C, occ::AbstractVector{Float64}, w::BerryKWork)
    _hgauge_connection!(w, kd)
    _hgauge_orbital!(w, kd, B, C)
    return _morb_terms_sum(w, kd, occ)
end
