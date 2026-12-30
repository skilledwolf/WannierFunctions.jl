# Shift current σ_abc(0; ω, −ω) by Wannier interpolation (the `berry_task = sc` of postw90 input files;
# Ibañez-Azpiroz–Tsirkin–Souza PRB 97, 245143 (2018) [IATS18], with the finite-η correction of
# PRB 103, 247101 (2021).
#
# Per k and ordered band pair (n,m): I_nm(a,bc) = Im[r_mn(b)·r^gen_nm(c;a) + (b↔c)], deposited
# on the frequency grid with Gaussian deltas δ(E_nm ∓ ω); the generalised derivative r^gen is
# built from A, ∂A, ∂H, ∂²H, the η-regularised (principal-value) and bare D matrices, and
# band velocities. Result in A/V².

using LinearAlgebra
using StaticArrays
using Printf

# (b,c) packing of the 6 symmetric polarisation pairs: xx yy zz xy xz yz
const ALPHA_SC = (1, 2, 3, 1, 1, 2)
const BETA_SC = (1, 2, 3, 2, 3, 3)

"""
    shift_current(bm, centres; fermi_energy, freqs, kmesh, phase_conv=1, sc_eta=0.04,
                  w_thr=5.0, eta_corr=true, adaptive=true, adpt_fac=√2, adpt_max=1.0,
                  smr_width=0.0, eigval_max=Inf) -> (; freqs, sc)

Shift-current tensor at the frequencies `freqs` (eV, any list). `centres` is the 3×nw matrix of Wannier centres (Å, from the checkpoint) —
used by the tight-binding phase convention (`phase_conv = 1`); `phase_conv = 2` is the plain
Wannier90 convention. `sc` is 3×6×nfreq: `sc[a, bc, :]` = σ_abc with a the current direction
and bc packing (xx, yy, zz, xy, xz, yz), in A/V².

Sign and spin: the result is Eq. 8 of IATS18 evaluated with a positive charge e = +|e| and
summed over the bands of the model as they are, which is what the `-sc_*.dat` files of postw90
contain. The formula is odd in the charge of the carriers, so that the photocurrent of
electrons (charge −|e|), j_a = 2σ_abc E_b(ω)E_c(−ω), is **minus** the returned tensor: two
orbitals at x₁ and x₂ with dipole element ρ and gap Δ give σ_xxx = +π|e|³(x₂ − x₁)ρ²δ(Δ − ħω)/(ħV)
here, while each absorbed photon moves an electron by x₂ − x₁. `injection_current`
has the sign for electrons. For a model without spin (one Wannier function for both spins)
multiply by 2.

At finite `sc_eta` the generalised derivative is the sum over states with the energy
denominators of the intermediate bands replaced by ω/(ω² + η²); with `eta_corr` it is the
same for both phase conventions (PRB 103, 247101), without it only for η → 0.
With adaptive broadening a pair of bands with equal velocities gets no weight.
"""
function shift_current(bm::BerryModel, centres::AbstractMatrix;
                       fermi_energy::Float64, freqs::Vector{Float64},
                       kmesh::NTuple{3,Int}=(25, 25, 25), phase_conv::Int=1,
                       sc_eta::Float64=0.04, w_thr::Float64=5.0, eta_corr::Bool=true,
                       adaptive::Bool=true, adpt_fac::Float64=sqrt(2.0),
                       adpt_max::Float64=1.0, smr_width::Float64=0.0,
                       eigval_max::Float64=Inf)
    phase_conv in (1, 2) || error("shift_current: phase_conv must be 1 or 2")
    size(bm.Ar, 4) == 3 || error("shift_current: the BerryModel needs A(R) (.mmn)")
    adaptive || smr_width > 0 ||
        error("shift_current: adaptive = false needs a positive smr_width")
    ops = _sc_ops(bm, centres, phase_conv)
    nfreq = length(freqs)
    Δk = kmesh_spacing(bm.lattice, kmesh)
    nktot = prod(kmesh)
    kl = [SVector(i / kmesh[1], j / kmesh[2], k / kmesh[3])
          for i in 0:kmesh[1]-1 for j in 0:kmesh[2]-1 for k in 0:kmesh[3]-1]
    states = threaded_ksum(
        (st, idx) -> _sc_kpoint!(st.acc, ops, kl[idx], freqs, fermi_energy, Δk, sc_eta,
                                 w_thr, eta_corr, adaptive, adpt_fac, adpt_max, smr_width,
                                 eigval_max),
        () -> (acc=zeros(3, 6, nfreq),),
        nktot)
    fac = EV_SECONDS * pi * ELEM_CHARGE_SI^3 /
          (4.0 * HBAR_SI^2 * cell_volume(bm.lattice)) / nktot
    return (; freqs, sc=fac .* sum(st.acc for st in states))
end

"""
    shift_current(seedname; kwargs...) -> (; freqs, sc)

Convenience: assemble the `BerryModel` and centres from `seedname.{win,mmn,eig,chk}`.
"""
function shift_current(seedname::AbstractString; kwargs...)
    chk = isfile(seedname * ".chk") ? read_chk(seedname * ".chk") :
          read_chk_fmt(seedname * ".chk.fmt")
    return shift_current(BerryModel(seedname), chk.centres; kwargs...)
end

# Effective R-space operators for the sc interpolation: with use_ws_distance H(R) and A(R)
# are moved onto the expanded minimal-image set (`_scatter_ws`), with the weights already
# divided out, so that R-derivatives carry the vector of each image; TB convention (1) removes each WF's own centre from the R = 0 diagonal of A(R)
# and carries τ in the phases, convention (2) sets τ = 0.
struct _ScOps
    lattice::Lattice
    irvec::Vector{NTuple{3,Int}}
    Rcart::Vector{SVector{3,Float64}}
    Hr::Array{ComplexF64,3}
    Ar::Array{ComplexF64,4}
    τc::Matrix{Float64}       # 3×nw Cartesian (zero for phase_conv = 2)
    τf::Matrix{Float64}       # 3×nw fractional
end

function _sc_ops(bm::BerryModel, centres::AbstractMatrix, phase_conv::Int)
    nw = num_wann(bm)
    if bm.wsdist === nothing
        irvec = bm.irvec
        Hr = similar(bm.Hr)
        Ar = similar(bm.Ar)
        for ir in 1:length(irvec)
            @views Hr[:, :, ir] .= bm.Hr[:, :, ir] ./ bm.ndegen[ir]
            @views Ar[:, :, ir, :] .= bm.Ar[:, :, ir, :] ./ bm.ndegen[ir]
        end
    else
        irvec_expanded, slot_of = _expanded_rset(bm.irvec, bm.wsdist)
        irvec = irvec_expanded
        Hr = _scatter_ws(bm.Hr, bm.irvec, bm.ndegen, bm.wsdist, slot_of, length(irvec_expanded))
        Ar = zeros(ComplexF64, nw, nw, length(irvec_expanded), 3)
        for c in 1:3
            Ar[:, :, :, c] = _scatter_ws((@view bm.Ar[:, :, :, c]), bm.irvec, bm.ndegen,
                                         bm.wsdist, slot_of, length(irvec_expanded))
        end
    end
    Rcart = [bm.lattice.A * SVector{3,Float64}(r...) for r in irvec]
    τc = phase_conv == 1 ? Matrix{Float64}(centres) : zeros(3, nw)
    τf = phase_conv == 1 ? Matrix{Float64}(bm.lattice.A \ centres) : zeros(3, nw)
    if phase_conv == 1
        ir0 = findfirst(==((0, 0, 0)), irvec)
        for c in 1:3, i in 1:nw
            Ar[i, i, ir0, c] -= τc[c, i]
        end
    end
    return _ScOps(bm.lattice, irvec, Rcart, Hr, Ar, τc, τf)
end

# Gather all W-gauge k-matrices with the per-pair TB phases: H, ∂H, ∂²H, A, ∂A.
function _sc_gather(ops::_ScOps, kf::SVector{3,Float64})
    nw = size(ops.Hr, 1)
    H_w = zeros(ComplexF64, nw, nw)
    dH_w = zeros(ComplexF64, nw, nw, 3)
    d2H_w = zeros(ComplexF64, nw, nw, 3, 3)
    A_w = zeros(ComplexF64, nw, nw, 3)
    dA_w = zeros(ComplexF64, nw, nw, 3, 3)
    for ir in 1:length(ops.irvec)
        R = SVector{3,Float64}(ops.irvec[ir]...)
        Rc = ops.Rcart[ir]
        for j in 1:nw, i in 1:nw
            ph = cis(TWOPI * (dot(kf, R) +
                              kf[1] * (ops.τf[1, j] - ops.τf[1, i]) +
                              kf[2] * (ops.τf[2, j] - ops.τf[2, i]) +
                              kf[3] * (ops.τf[3, j] - ops.τf[3, i])))
            h = ph * ops.Hr[i, j, ir]
            H_w[i, j] += h
            rc = SVector(Rc[1] + ops.τc[1, j] - ops.τc[1, i],
                         Rc[2] + ops.τc[2, j] - ops.τc[2, i],
                         Rc[3] + ops.τc[3, j] - ops.τc[3, i])
            for a in 1:3
                dH_w[i, j, a] += im * rc[a] * h
                for c in 1:3
                    d2H_w[i, j, c, a] -= rc[c] * rc[a] * h
                end
            end
            for c in 1:3
                av = ph * ops.Ar[i, j, ir, c]
                A_w[i, j, c] += av
                for a in 1:3
                    dA_w[i, j, c, a] += im * rc[a] * av
                end
            end
        end
    end
    return H_w, dH_w, d2H_w, A_w, dA_w
end

# Hamiltonian-gauge matrices at one k for the generalised derivative, direction by direction.
struct _ScKData
    E::Vector{Float64}
    V::Vector{Matrix{ComplexF64}}        # V_a = U†∂_aH U
    Ā::Vector{Matrix{ComplexF64}}        # U†A_aU
    D::Vector{Matrix{ComplexF64}}        # bare D_a
    Dpv::Vector{Matrix{ComplexF64}}      # principal-value D_a (sum over intermediate bands)
    r::Vector{Matrix{ComplexF64}}        # r_a = Ā_a + i D_a
end

function _sc_kdata(E, U, dH_w, A_w, sc_eta::Float64)
    V = [U' * (@view dH_w[:, :, a]) * U for a in 1:3]
    Ā = [U' * (@view A_w[:, :, a]) * U for a in 1:3]
    D = [_interband_d!(similar(V[a]), V[a], E) for a in 1:3]
    Dpv = [[n == m ? zero(ComplexF64) :
            V[a][n, m] * (E[m] - E[n]) / ((E[m] - E[n])^2 + sc_eta^2)
            for n in eachindex(E), m in eachindex(E)] for a in 1:3]
    return _ScKData(E, V, Ā, D, Dpv, [Ā[a] .+ im .* D[a] for a in 1:3])
end

# ∂_a(U†OU) = U†(∂_aO)U + Ō D_a − D_a Ō. In the two sums over the intermediate band p the
# principal-value D is used for p ∉ {n, m} and the bare D for p = n or m, i.e.
#   [Ō D_a − D_a Ō]_nm = [Ō Dpv − Dpv Ō]_nm + (Ō_nn − Ō_mm)(D_a − Dpv)_nm .
function _sc_rotated_derivative(dO::Matrix{ComplexF64}, Ō::Matrix{ComplexF64},
                                D::Matrix{ComplexF64}, Dpv::Matrix{ComplexF64})
    out = dO .+ Ō * Dpv .- Dpv * Ō
    @inbounds for m in axes(out, 2), n in axes(out, 1)
        out[n, m] += (Ō[n, n] - Ō[m, m]) * (D[n, m] - Dpv[n, m])
    end
    return out
end

# Generalised derivative R_ca[n,m] = ∂_a r_c[n,m] − i (Ā_a[n,n] − Ā_a[m,m]) r_c[n,m], n ≠ m, with
#   ∂_a r_c = ∂_a Ā_c + i ∂_a D_c,
#   ∂_a D_c[n,m] = { [∂_a V_c]_nm + D_c[n,m] (v_{a,n} − v_{a,m}) } / (E_m − E_n).
function _sc_gen_derivative(kd::_ScKData, dAca::Matrix{ComplexF64}, dVca::Matrix{ComplexF64},
                            c::Int, a::Int)
    E = kd.E
    dĀ = _sc_rotated_derivative(dAca, kd.Ā[c], kd.D[a], kd.Dpv[a])
    dV = _sc_rotated_derivative(dVca, kd.V[c], kd.D[a], kd.Dpv[a])
    R = zeros(ComplexF64, length(E), length(E))
    @inbounds for m in eachindex(E), n in eachindex(E)
        gap = E[m] - E[n]
        abs(gap) > DEGENERATE_GAP || continue
        dD = (dV[n, m] + kd.D[c][n, m] * real(kd.V[a][n, n] - kd.V[a][m, m])) / gap
        R[n, m] = dĀ[n, m] + im * dD - im * (kd.Ā[a][n, n] - kd.Ā[a][m, m]) * kd.r[c][n, m]
    end
    return R
end

# Finite-η correction (PRB 103, 247101): with W_c[x,y] = V_c[x,y] − i (E_y − E_x) Ā_c[x,y] and
# L(g) = η²/(g² + η²), add to R_ca[n,m]
#   (1/E_nm) Σ_{p ≠ n,m} { L(E_n − E_p) (V_a[n,p] Ā_c[p,m] − Ā_a[n,p] W_c[p,m])
#                        − L(E_p − E_m) (Ā_c[n,p] V_a[p,m] − W_c[n,p] Ā_a[p,m]) } .
function _sc_add_eta_correction!(R::Matrix{ComplexF64}, kd::_ScKData, c::Int, a::Int,
                                 sc_eta::Float64)
    E = kd.E
    lorentz(n, m) = sc_eta^2 / ((E[n] - E[m])^2 + sc_eta^2)
    offdiag(n, m) = n == m ? 0.0 : lorentz(n, m)
    W = [kd.V[c][n, m] - im * (E[m] - E[n]) * kd.Ā[c][n, m] for n in eachindex(E), m in eachindex(E)]
    VL = [offdiag(n, m) * kd.V[a][n, m] for n in eachindex(E), m in eachindex(E)]
    ĀL = [offdiag(n, m) * kd.Ā[a][n, m] for n in eachindex(E), m in eachindex(E)]
    # all intermediate bands p; the zero diagonal of VL, ĀL removes p = n (first) and p = m (second)
    S = VL * kd.Ā[c] .- ĀL * W .- kd.Ā[c] * VL .+ W * ĀL
    @inbounds for m in eachindex(E), n in eachindex(E)
        abs(E[n] - E[m]) > DEGENERATE_GAP || continue
        # remaining excluded terms: p = m in the first sum, p = n in the second
        first_m = VL[n, m] * kd.Ā[c][m, m] - ĀL[n, m] * W[m, m]
        second_n = kd.Ā[c][n, n] * VL[n, m] - W[n, n] * ĀL[n, m]
        R[n, m] += (S[n, m] - first_m + second_n) / (E[n] - E[m])
    end
    return R
end

"""
    _sc_k_matrices(ops, kf, sc_eta, eta_corr) -> (; E, dE, r, R, U)

Hamiltonian-gauge matrices at one k: energies, band velocities `dE[c, n]`, interband position
`r[c]`, generalised derivative `R[c, a]` and the eigenvectors `U` they refer to.
"""
function _sc_k_matrices(ops::_ScOps, kf::SVector{3,Float64}, sc_eta::Float64, eta_corr::Bool)
    H_w, dH_w, d2H_w, A_w, dA_w = _sc_gather(ops, kf)
    F = eigen!(Hermitian((H_w .+ H_w') ./ 2))
    E, U = F.values, F.vectors
    kd = _sc_kdata(E, U, dH_w, A_w, sc_eta)
    dE = [real(kd.V[c][n, n]) for c in 1:3, n in eachindex(E)]
    R = Matrix{Matrix{ComplexF64}}(undef, 3, 3)
    for a in 1:3, c in 1:3
        R[c, a] = _sc_gen_derivative(kd, U' * (@view dA_w[:, :, c, a]) * U,
                                     U' * (@view d2H_w[:, :, c, a]) * U, c, a)
        eta_corr && _sc_add_eta_correction!(R[c, a], kd, c, a, sc_eta)
    end
    return (; E, dE, r=kd.r, R, U)
end

"""
Per-k body of [`shift_current`](@ref): for band pairs with f_n ≠ f_m, E_nm = E_n − E_m,

    out[a, bc, ω] += (f_n − f_m) Im[r_b[m,n] R_ca[n,m] + r_c[m,n] R_ba[n,m]] [δ(ω − E_nm) + δ(ω + E_nm)]

(IATS18), δ a Gaussian of the pair width; terms further than `w_thr` widths from a grid
frequency are dropped.
"""
function _sc_kpoint!(out::Array{Float64,3}, ops::_ScOps, kf::SVector{3,Float64},
                     ω::Vector{Float64}, ef::Float64, Δk::Float64, sc_eta::Float64,
                     w_thr::Float64, eta_corr::Bool, adaptive::Bool, adpt_fac::Float64,
                     adpt_max::Float64, smr_width::Float64, eigval_max::Float64)
    E, dE, r, R = _sc_k_matrices(ops, kf, sc_eta, eta_corr)
    for m in eachindex(E), n in eachindex(E)
        occ = (E[n] < ef) - (E[m] < ef)
        (occ != 0 && E[n] <= eigval_max && E[m] <= eigval_max) || continue
        η = _pair_width(dE, n, m, Δk, adaptive, adpt_fac, adpt_max, smr_width)
        η > 0 || continue
        _sc_add_pair!(out, r, R, n, m, occ, E[n] - E[m], η, w_thr, ω)
    end
    return nothing
end

function _sc_add_pair!(out::Array{Float64,3}, r, R, n::Int, m::Int, occ::Int, Enm::Float64,
                       η::Float64, w_thr::Float64, ω::Vector{Float64})
    for (iw, w) in enumerate(ω)
        (abs(w - Enm) < w_thr * η || abs(w + Enm) < w_thr * η) || continue
        δs = _gauss_delta(w - Enm, η) + _gauss_delta(w + Enm, η)
        for bc in 1:6, a in 1:3
            b, c = ALPHA_SC[bc], BETA_SC[bc]
            out[a, bc, iw] += occ * δs *
                              imag(r[b][m, n] * R[c, a][n, m] + r[c][m, n] * R[b, a][n, m])
        end
    end
    return nothing
end

"""
    write_shift_current(seedname, freqs, sc) -> seedname

Write the 18 `seedname-sc_<abc>.dat` files (a = current direction, bc the symmetric pair),
`(2E18.8E3)` rows of ω [eV] and σ_abc [A/V²].
"""
function write_shift_current(seedname::AbstractString, freqs::Vector{Float64},
                             sc::Array{Float64,3})
    dirs = ("x", "y", "z")
    for a in 1:3, bc in 1:6
        name = seedname * "-sc_" * dirs[a] * dirs[ALPHA_SC[bc]] * dirs[BETA_SC[bc]] * ".dat"
        open(name, "w") do io
            for i in 1:length(freqs)
                println(io, fortran_e(freqs[i], 18, 8; edigits=3),
                        fortran_e(sc[a, bc, i], 18, 8; edigits=3))
            end
        end
    end
    return seedname
end
