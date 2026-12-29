# Kubo–Greenwood optical conductivity and joint density of states, Wannier-interpolated
# (the `berry_task = kubo` of postw90 input files). Method: Wang, Yates, Souza and Vanderbilt,
# PRB 74, 195118 (2006) [WYSV]; Yates, Wang, Vanderbilt and Souza, PRB 75, 195121 (2007) [YWVS].
#
# Interband, per k and band pair n≠m (T = 0 occupations f at the Fermi energy):
#   σ^H_ij(ω)  += −π (f_m−f_n)(ε_m−ε_n) δ_η(ε_m−ε_n−ω) A_nm,i A_mn,j     (Hermitian part)
#   σ^AH_ij(ω) += i (f_m−f_n)(ε_m−ε_n)/(ε_m−ε_n−ω_c) A_nm,i A_mn,j       (anti-Hermitian)
#   jdos(ω)    += f_n (1−f_m) δ_η(ε_m−ε_n−ω)
# with A = U†A_W U + i D_h (WYSV Eq. 25), D_h(n,m) = (U†∂HU)_nm/(ε_m−ε_n), Gaussian δ, and
# per-pair adaptive width η = min(fac·|∇ε_m−∇ε_n|·Δk, η_max). σ scaled by 10⁸e²/(ħV) → S/cm.

using LinearAlgebra
using StaticArrays

"Gaussian delta representation: w0gauss(x, 0) = e^{−x²}/√π."
_w0gauss(x::Float64) = abs(x) > 6.0 ? 0.0 : exp(-x^2) / sqrt(π)

"Largest reciprocal-mesh spacing max_i |b_i|/N_i."
function kmesh_spacing(lattice::Lattice, mesh::NTuple{3,Int})
    return maximum(norm(lattice.B[:, i]) / mesh[i] for i in 1:3)
end

"""
    KuboResult

Frequency grid (eV), Hermitian and anti-Hermitian conductivity tensors (3×3×nfreq, S/cm), and
the joint density of states (states/eV, unscaled).
"""
struct KuboResult
    freqs::Vector{Float64}
    H::Array{ComplexF64,3}
    AH::Array{ComplexF64,3}
    jdos::Vector{Float64}
end

"σ_S(i,j,ω) = Re[(H_ij+H_ji)/2] + i·Im[(AH_ij+AH_ji)/2] — the symmetric output combination."
kubo_S(r::KuboResult, i, j, f) = complex(real(r.H[i, j, f] + r.H[j, i, f]) / 2,
                                         imag(r.AH[i, j, f] + r.AH[j, i, f]) / 2)
"σ_A(i,j,ω) = Re[(AH_ij−AH_ji)/2] + i·Im[(H_ij−H_ji)/2] — the antisymmetric combination."
kubo_A(r::KuboResult, i, j, f) = complex(real(r.AH[i, j, f] - r.AH[j, i, f]) / 2,
                                         imag(r.H[i, j, f] - r.H[j, i, f]) / 2)

"""
    optical_conductivity(bm; fermi_energy, kmesh, freqs=0.0:0.01:..., eigval_max=Inf,
                         adaptive=true, adpt_fac=√2, adpt_max=1.0, smr_width=0.0,
                         ) -> KuboResult

Interband optical conductivity σ(ħω) and JDOS on a uniform k-mesh with Gaussian broadening:
per-pair adaptive width from the band-velocity difference, or the fixed `smr_width` (eV, must
be positive) with `adaptive = false`. The model must have the Berry connection A(R).
"""
function optical_conductivity(bm::BerryModel; fermi_energy::Float64,
                              kmesh::NTuple{3,Int}=(25, 25, 25),
                              freqs::AbstractVector{<:Real}=0.0:0.01:7.0,
                              eigval_max::Float64=Inf,
                              adaptive::Bool=true, adpt_fac::Float64=sqrt(2.0),
                              adpt_max::Float64=1.0, smr_width::Float64=0.0)
    _require_connection(bm, "optical_conductivity")
    adaptive || smr_width > 0 ||
        error("optical_conductivity: adaptive = false needs a positive smr_width")
    nf = length(freqs)
    ωs = collect(Float64, freqs)
    nktot = prod(kmesh)
    Δk = kmesh_spacing(bm.lattice, kmesh)
    nw = num_wann(bm)

    kl = [SVector(i / kmesh[1], j / kmesh[2], k / kmesh[3])
          for i in 0:kmesh[1]-1 for j in 0:kmesh[2]-1 for k in 0:kmesh[3]-1]
    states = threaded_ksum(
        (st, idx) -> _kubo_kpoint!(st, bm, kl[idx], fermi_energy, ωs, Δk, eigval_max,
                                   adaptive, adpt_fac, adpt_max, smr_width),
        () -> (work=BerryKWork(nw), H=zeros(ComplexF64, 3, 3, nf),
               AH=zeros(ComplexF64, 3, 3, nf), J=zeros(nf),
               r=[zeros(ComplexF64, nw, nw) for _ in 1:3], tmp=zeros(ComplexF64, nw, nw),
               dE=zeros(3, nw)),
        nktot)
    fac = 1.0e8 * ELEM_CHARGE_SI^2 / (HBAR_SI * cell_volume(bm.lattice))
    Hs = sum(st.H for st in states) .* (fac / nktot)
    AHs = sum(st.AH for st in states) .* (fac / nktot)
    Js = sum(st.J for st in states) ./ nktot
    return KuboResult(ωs, Hs, AHs, Js)
end

"Gaussian δ(x) of width η; a pair with η = 0 (equal band velocities) is given no weight."
@inline _gauss_delta(x::Float64, η::Float64) = η > 0 ? _w0gauss(x / η) / η : 0.0

"Pair broadening: adaptive η = min(fac·|v_n − v_m|·Δk, max) (YWVS07) or the fixed width."
@inline function _pair_width(dE::Matrix{Float64}, n::Int, m::Int, Δk::Float64,
                             adaptive::Bool, adpt_fac::Float64, adpt_max::Float64,
                             smr_width::Float64)
    adaptive || return smr_width
    dv2 = abs2(dE[1, n] - dE[1, m]) + abs2(dE[2, n] - dE[2, m]) + abs2(dE[3, n] - dE[3, m])
    return min(adpt_fac * sqrt(dv2) * Δk, adpt_max)
end

"""
Interband position matrix in the Hamiltonian gauge, r_c = U†A_cU + i D_c (WYSV06),
D_c[n,m] = (U†∂_cH U)[n,m]/(E_m − E_n) and zero between degenerate bands. `tmp` is scratch.
"""
function _interband_position!(r::Matrix{ComplexF64}, kd, c::Int, tmp::Matrix{ComplexF64})
    mul!(tmp, kd.U', kd.A[c])
    mul!(r, tmp, kd.U)
    E, V = kd.E, kd.dHh[c]
    @inbounds for m in eachindex(E), n in eachindex(E)
        gap = E[m] - E[n]
        abs(gap) > DEGENERATE_GAP && (r[n, m] += im * V[n, m] / gap)
    end
    return r
end

# Per-k body of optical_conductivity. For an occupied band n and an empty band m with gap
# g = E_m − E_n and T_ij = r_i[n,m] r_j[m,n], the ordered pairs (n,m) and (m,n) add
#   σ^H_ij  += π g [δ(g − ω) T_ij + δ(g + ω) T_ji]
#   σ^AH_ij += −i g T_ij/(g − ω − iη) + i g T_ji/(g + ω + iη)
#   jdos    += δ(g − ω)
# (WYSV; adaptive widths after YWVS).
function _kubo_kpoint!(st, bm::BerryModel, kf::SVector{3,Float64}, fermi_energy::Float64,
                       ωs::Vector{Float64}, Δk::Float64, eigval_max::Float64, adaptive::Bool,
                       adpt_fac::Float64, adpt_max::Float64, smr_width::Float64)
    kd = _berry_kdata!(st.work, bm, kf)
    E = kd.E
    r, dE = st.r, st.dE                     # dE[c, n] = band velocity
    for c in 1:3
        _interband_position!(r[c], kd, c, st.tmp)
        for n in eachindex(E)
            dE[c, n] = real(kd.dHh[c][n, n])
        end
    end
    for n in eachindex(E), m in eachindex(E)
        (E[n] < fermi_energy && E[m] >= fermi_energy && E[m] <= eigval_max) || continue
        g = E[m] - E[n]
        η = _pair_width(dE, n, m, Δk, adaptive, adpt_fac, adpt_max, smr_width)
        T = SMatrix{3,3,ComplexF64}(ntuple(q -> r[(q-1)%3+1][n, m] * r[(q-1)÷3+1][m, n], 9))
        _kubo_add_pair!(st.H, st.AH, st.J, ωs, g, η, T)
    end
    return nothing
end

function _kubo_add_pair!(H, AH, J, ωs::Vector{Float64}, g::Float64, η::Float64,
                         T::SMatrix{3,3,ComplexF64,9})
    Tt = transpose(T)
    @inbounds for (iw, ω) in enumerate(ωs)
        absorb, emit = _gauss_delta(g - ω, η), _gauss_delta(g + ω, η)
        J[iw] += absorb
        hermitian = (π * g) * (absorb * T + emit * Tt)
        antiherm = (im * g) * (Tt / (g + ω + im * η) - T / (g - ω - im * η))
        for q in 1:9
            H[q+9*(iw-1)] += hermitian[q]
            AH[q+9*(iw-1)] += antiherm[q]
        end
    end
    return nothing
end
