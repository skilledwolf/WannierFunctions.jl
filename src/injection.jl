# Injection current (Sipe & Shkrebtii, PRB 61, 5337 (2000); Lihm & Park, PRB 105, 045201
# (2022); de Juan et al., Nat. Commun. 8, 15995 (2017)).
#
# Light E(t) = E(ω) e^{−iωt} + c.c. excites carriers from band n to band m at the golden-rule
# rate (2π/ħ) |e E_b r^b_mn|² δ(E_mn − ħω), and each transition changes the current by
# −e (v_m − v_n). The current therefore grows at the rate dJ_a/dt = 2 η_abc E_b(ω) E_c(−ω) with
#
#   η_abc(ω) = −(π e³/ħ²) ∫ d³k/(2π)³ Σ_{m≠n} (f_n − f_m) (v^a_m − v^a_n) r^b_mn r^c_nm δ(E_m − E_n − ω)
#
# where ħ v^a_n = ∂_a E_n, f is the T = 0 occupation, and r^b_mn (m ≠ n) is the interband
# Berry connection [U†A^W_b U]_mn + i (U†∂_bH U)_mn/(E_n − E_m). Since r^b_mn r^c_nm turns
# into its complex conjugate when b and c are exchanged, η_acb = η_abc*:
#   Re η_abc, symmetric in (b,c):      injection by linearly polarised light; it needs broken
#                                      time-reversal symmetry;
#   Im η_abc, antisymmetric in (b,c):  circular photogalvanic effect; in the notation of
#                                      de Juan et al., dJ_a/dt = β_aj [E(ω) × E*(ω)]_j with
#                                      β_aj = i Σ_bc ε_jbc Im η_abc.
# Both vanish with inversion symmetry. For two bands Σ_bc ε_jbc r^b_mn r^c_nm = i Ω_n,j, so the
# trace of β is a Berry flux through the surface E_mn = ħω: −i (π e³/h²) times the Chern
# number of the occupied band on that surface (the quantised effect of de Juan et al.).

using LinearAlgebra
using StaticArrays

"−π e³/ħ² in A V⁻² fs⁻¹, for energies in eV and lengths in Å (the integrand is then in SI)."
const INJ_FACTOR = -π * ELEM_CHARGE_SI^3 / HBAR_SI^2 * 1.0e-15

"""
    injection_current(bm; freqs, fermi_energy, kmesh, smr_width=0.1) -> Array{ComplexF64,4}

Injection-current tensor η_abc(ω), `[a, b, c, iω]`, in A V⁻² fs⁻¹ (10¹⁵ A V⁻² s⁻¹), on a
Γ-centred `kmesh` with a Gaussian of width `smr_width` (eV) for the energy conservation.
The current grows as dJ_a/dt = 2 η_abc E_b(ω) E_c(−ω) for E(t) = E(ω) e^{−iωt} + c.c.

`real(η)` is symmetric in (b,c) and describes injection by linearly polarised light (zero
with time-reversal symmetry); `imag(η)` is antisymmetric in (b,c) and is the circular
photogalvanic effect, β_aj = i Σ_bc ε_jbc Im η_abc. Needs a `BerryModel` with the Berry
connection A(R) (from `.mmn` or a `_tb.dat`).

The sign is that of electrons (charge −|e|, prefactor −π|e|³/ħ²). The sum runs over the bands
of the model as they are: for a model without spin multiply by 2.
"""
function injection_current(bm::BerryModel; freqs::Vector{Float64}, fermi_energy::Float64,
                           kmesh::NTuple{3,Int}=(12, 12, 12), smr_width::Float64=0.1)
    size(bm.Ar, 4) == 3 || error("injection_current needs A(R) (.mmn or _tb.dat r(R))")
    nfreq = length(freqs)
    nktot = prod(kmesh)
    kl = [SVector(i / kmesh[1], j / kmesh[2], k / kmesh[3])
          for i in 0:kmesh[1]-1 for j in 0:kmesh[2]-1 for k in 0:kmesh[3]-1]
    states = threaded_ksum(
        (st, idx) -> _inj_kpoint!(st.acc, st.work, bm, kl[idx], freqs, fermi_energy,
                                  smr_width),
        () -> (work=BerryKWork(num_wann(bm)), acc=zeros(ComplexF64, 3, 3, 3, nfreq)),
        nktot)
    η = sum(st.acc for st in states)
    η .*= INJ_FACTOR / (nktot * cell_volume(bm.lattice))
    return η
end

"Adds Σ_{m≠n} (f_n − f_m) (v^a_m − v^a_n) r^b_mn r^c_nm δ(E_m − E_n − ω) at one k to `out`."
function _inj_kpoint!(out::Array{ComplexF64,4}, kw::BerryKWork, bm::BerryModel,
                      kf::SVector{3,Float64}, freqs::Vector{Float64},
                      ef::Float64, w::Float64)
    kd = _berry_kdata!(kw, bm, kf)
    E, U, V = kd.E, kd.U, kd.dHh
    nw = length(E)
    Ah = ntuple(b -> U' * kd.A[b] * U, 3)          # A^W in the Hamiltonian gauge
    for m in 1:nw, n in 1:nw
        occupied_n, occupied_m = E[n] < ef, E[m] < ef
        occupied_n == occupied_m && continue
        gap = E[m] - E[n]
        sign = occupied_n ? 1 : -1                  # f_n − f_m
        Δ = SVector(ntuple(a -> real(V[a][m, m] - V[a][n, n]), 3))
        r_mn = SVector(ntuple(b -> Ah[b][m, n] - im * V[b][m, n] / gap, 3))
        r_nm = SVector(ntuple(b -> Ah[b][n, m] + im * V[b][n, m] / gap, 3))
        for (iω, ω) in enumerate(freqs)
            δ = _w0gauss((gap - ω) / w) / w
            δ == 0 && continue
            for c in 1:3, b in 1:3, a in 1:3
                out[a, b, c, iω] += (sign * δ * Δ[a]) * r_mn[b] * r_nm[c]
            end
        end
    end
    return out
end
