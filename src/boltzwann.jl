# Boltzmann transport in the relaxation-time approximation on Wannier-interpolated bands
# (Pizzi, Volja, Kozinsky, Fornari & Marzari, Comput. Phys. Commun. 185, 422 (2014)).
#
#   TDF_ij(ε) = τ/(V N_k) Σ_{n,k} g_s v_i v_j δ(ε − ε_nk)   [1/ħ² · eV·fs/Å; g_s = 2 non-spinor]
#   σ_ij(μ,T)      =  e³/ħ²·10⁻⁵ · Σ_ε TDF_ij (−∂f/∂ε) Δε              [1/Ω/m]
#   (σS)_ij(μ,T)   =  e³/ħ²·10⁻⁵ · Σ_ε TDF_ij (−∂f/∂ε)(ε−μ) Δε / T    [A/m/K]
#   S              =  −σ⁻¹·(σS)                                        [V/K]
#   K_ij(μ,T)      =  e³/ħ²·10⁻⁵ · Σ_ε TDF_ij (−∂f/∂ε)(ε−μ)² Δε / T   [W/m/K]
# δ is broadened exactly as in the DOS (`_level_bins`, `_level_height` in dos.jl).

using LinearAlgebra
using StaticArrays

"Symmetric-tensor packing order used by BoltzWann files: xx, xy, yy, xz, yz, zz."
const TDF_PAIRS = ((1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (3, 3))

"""
    BoltzWannResult

TDF energy grid + tensor (6 × nE), and per (μ, T): electrical conductivity σ (1/Ω/m),
σ·S (A/m/K), Seebeck S (V/K), and K (W/m/K), each 3×3 stored as `[iμ, iT]` matrices.
"""
struct BoltzWannResult
    energies::Vector{Float64}
    tdf::Matrix{Float64}
    mus::Vector{Float64}
    temps::Vector{Float64}
    elcond::Array{Float64,4}       # 3×3×nμ×nT
    sigmas::Array{Float64,4}
    seebeck::Array{Float64,4}
    kappa::Array{Float64,4}
end

"""
    minus_fermi_derivative(E, mu, KT) -> Float64

`−∂f/∂E` (1/eV) of the Fermi function at energy `E`, chemical potential `mu` and `KT > 0` (eV).
Written as `sech²(x/2)/(4 KT)`, which is even in `E − mu` and underflows smoothly to 0.
"""
minus_fermi_derivative(E::Float64, mu::Float64, KT::Float64) =
    sech((E - mu) / (2 * KT))^2 / (4 * KT)

# Uniform energy grid over the band window, widened on both sides by three widths of the broadened
# levels, at least 0.2 eV. The margin is a convention: it fixes the rows of `_tdf.dat`, which can
# then be compared one by one with those of postw90.
function _tdf_energies(win::Tuple{Float64,Float64}, step::Float64, smr_width::Float64)
    step > 0 || error("boltzwann: tdf_energy_step must be positive (got $step)")
    lo, hi = win
    hi >= lo || error("boltzwann: empty energy window $win")
    margin = max(3 * smr_width, 0.2)
    start = lo - margin
    nsteps = floor(Int, (hi + margin - start) / step + 1e-8)
    return [start + i * step for i in 0:max(nsteps, 1)]
end

# Seebeck tensor from σ·S. Without carriers σ is singular and S is undefined; report zero.
# A layered (2D) model does not conduct along its normal `dir_2d`, so σ is singular although S
# is defined in the plane: only the in-plane 2×2 block is then inverted (the keyword
# `boltz_2d_dir` of the user guide), the other components are zero.
function _seebeck(σ::Matrix{Float64}, σS::Matrix{Float64}, dir_2d::Int=0)
    plane = filter(!=(dir_2d), 1:3)
    S = zeros(3, 3)
    cond(σ[plane, plane]) < 1e14 && (S[plane, plane] = -(σ[plane, plane] \ σS[plane, plane]))
    return S
end

"""
    boltzwann(bm; kmesh, relax_time, mus, temps, tdf_energy_step=0.001,
              tdf_smr_width=0.0, win=nothing, elec_per_state=2, dir_2d=0) -> BoltzWannResult

Transport distribution function and RTA transport tensors. `relax_time` in fs, `mus` in eV,
`temps` in K. `win` is the required (emin, emax) band-energy window in eV, usually the
disentanglement window; the TDF grid covers it plus a margin of three smearing widths (at least
0.2 eV) on each side. With `tdf_smr_width` below two energy steps each level is put in the
nearest energy bin, which leaves a relative noise of about `tdf_energy_step`/(k_B T) divided by
the square root of the number of levels within k_B T of μ.

The Seebeck tensor is −σ⁻¹(σS); it is reported as zero where σ is singular. For a layered model
pass the normal of the layers as `dir_2d` (1, 2 or 3): σ is then inverted in the plane only.
σ, σS and K of such a model refer to the volume of the cell, vacuum included.
"""
function boltzwann(bm::BerryModel; kmesh::NTuple{3,Int}=(25, 25, 25), relax_time::Float64=10.0,
                   mus::Vector{Float64}, temps::Vector{Float64},
                   tdf_energy_step::Float64=0.001, tdf_smr_width::Float64=0.0,
                   win::Union{Nothing,Tuple{Float64,Float64}}=nothing,
                   elec_per_state::Int=2, dir_2d::Int=0)
    dir_2d in 0:3 || error("boltzwann: dir_2d must be 0 (bulk) or the layer normal 1, 2 or 3")
    all(>(0), temps) || error("boltzwann: temperatures must be positive (got $temps)")
    win === nothing &&
        error("boltzwann: pass the energy window of the bands, e.g. win = extrema(eig)")
    es = _tdf_energies(win, tdf_energy_step, tdf_smr_width)
    nE = length(es)

    nktot = prod(kmesh)
    kl = [SVector(i / kmesh[1], j / kmesh[2], k / kmesh[3])
          for i in 0:kmesh[1]-1 for j in 0:kmesh[2]-1 for k in 0:kmesh[3]-1]
    states = threaded_ksum(
        (st, idx) -> _tdf_kpoint!(st.acc, st.work, bm, kl[idx], es, tdf_smr_width,
                                  elec_per_state),
        () -> (work=BerryKWork(num_wann(bm)), acc=zeros(6, nE)),
        nktot)
    tdf = sum(st.acc for st in states) .* (relax_time / (nktot * cell_volume(bm.lattice)))

    # transport integrals per (μ, T)
    nμ, nT = length(mus), length(temps)
    elcond = zeros(3, 3, nμ, nT); sigmas = zeros(3, 3, nμ, nT)
    seebeck = zeros(3, 3, nμ, nT); kappa = zeros(3, 3, nμ, nT)
    unit = ELEM_CHARGE_SI^3 / HBAR_SI^2 * 1e-5
    for iT in 1:nT, iμ in 1:nμ
        KT = temps[iT] * KB_SI / ELEM_CHARGE_SI
        w = [minus_fermi_derivative(es[ie], mus[iμ], KT) for ie in 1:nE]
        c0 = zeros(6); c1 = zeros(6); c2 = zeros(6)
        for ie in 1:nE
            dμ = es[ie] - mus[iμ]
            for c in 1:6
                t = tdf[c, ie] * w[ie]
                c0[c] += t
                c1[c] += t * dμ
                c2[c] += t * dμ^2
            end
        end
        σ = zeros(3, 3); σS = zeros(3, 3); K = zeros(3, 3)
        for (c, (i, j)) in enumerate(TDF_PAIRS)
            σ[i, j] = σ[j, i] = c0[c] * tdf_energy_step * unit
            σS[i, j] = σS[j, i] = c1[c] * tdf_energy_step / temps[iT] * unit
            K[i, j] = K[j, i] = c2[c] * tdf_energy_step / temps[iT] * unit
        end
        elcond[:, :, iμ, iT] = σ
        sigmas[:, :, iμ, iT] = σS
        kappa[:, :, iμ, iT] = K
        seebeck[:, :, iμ, iT] = _seebeck(σ, σS, dir_2d)
    end
    return BoltzWannResult(es, tdf, mus, temps, elcond, sigmas, seebeck, kappa)
end

# Contribution of one k-point to g_s Σ_n v_ni v_nj δ(ε − ε_n), added to `out[pair, energy]`.
function _tdf_kpoint!(out::Matrix{Float64}, kwork::BerryKWork, bm::BerryModel,
                      kf::SVector{3,Float64}, es::Vector{Float64}, smr_width::Float64,
                      elec_per_state::Int)
    E, v, _ = eig_deleig_vec!(kwork, bm, kf; deriv=true)
    h = es[2] - es[1]
    for (n, level) in enumerate(E)
        vv = SVector(ntuple(c -> v[TDF_PAIRS[c][1], n] * v[TDF_PAIRS[c][2], n], Val(6)))
        for i in _level_bins(es, h, level, smr_width)
            d = elec_per_state * _level_height(es[i] - level, h, smr_width)
            for c in 1:6
                out[c, i] += d * vv[c]
            end
        end
    end
    return out
end
