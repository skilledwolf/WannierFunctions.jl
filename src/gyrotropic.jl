# Gyrotropic responses (Tsirkin–Aguado-Puente–Souza, PRB 97, 035158 (2018) [TAS17]):
# Berry-curvature dipole D and its frequency-dependent generalisation tildeD(ω), the C tensor,
# the kinetic magnetoelectric K tensor (orbital and spin parts), natural optical activity
# γ_abc (orbital and spin), and the Fermi-level DOS — all as integrals over a (possibly
# reduced) k-box.

using LinearAlgebra
using StaticArrays
using Printf

"""
    gyrotropic(m; tasks, fermi_energies, freqs=[0.0], kmesh, smr_width,
               box=I, box_corner=zeros(3), smr_max_arg=5.0, degen_thresh=0.0,
               band_list=nothing, eigval_max=Inf, spin=nothing) -> NamedTuple

Gyrotropic responses on a uniform grid over the fractional box spanned by the rows of `box`
from `box_corner`. `tasks` ⊆ `(:D0, :Dw, :C, :K, :NOA, :dos)`; `:K` needs a `MorbModel`
(`.uHu`), the others a `BerryModel`; a `SpinModel` in `spin` adds the spin parts of K and NOA.
Frequencies are broadened internally as ω + i·`smr_width` (the same η that smears the
Fermi-surface delta — Gaussian, as postw90's default smearing type). Returns
`(; fermi_energies, freqs, D, Dw, C, K_orb, K_spn, NOA_orb, NOA_spn, dos)` in the reference
units (D/tildeD dimensionless, C A/cm, K A, NOA Å, DOS eV⁻¹Å⁻³); tensors are indexed
`[velocity_dir, quantity_dir, ifermi(, ifreq)]`, NOA as `[ab_axial, c, ifermi, ifreq]`.
"""
function gyrotropic(m::Union{BerryModel,MorbModel};
                    tasks=(:D0, :Dw, :C, :K, :NOA, :dos),
                    fermi_energies::Vector{Float64}, freqs::Vector{Float64}=[0.0],
                    kmesh::NTuple{3,Int}=(25, 25, 25), smr_width::Float64,
                    box::AbstractMatrix=Matrix{Float64}(LinearAlgebra.I, 3, 3),
                    box_corner::AbstractVector=[0.0, 0.0, 0.0],
                    smr_max_arg::Float64=5.0, degen_thresh::Float64=0.0,
                    band_list::Union{Nothing,Vector{Int}}=nothing,
                    eigval_max::Float64=Inf,
                    spin::Union{Nothing,SpinModel}=nothing)
    bm = m isa BerryModel ? m : m.bm
    all(t -> t in (:D0, :Dw, :C, :K, :NOA, :dos), tasks) ||
        error("gyrotropic: tasks must be a subset of (:D0, :Dw, :C, :K, :NOA, :dos)")
    :K in tasks && !(m isa MorbModel) && error("gyrotropic: the K tensor needs a MorbModel (.uHu)")
    any(t -> t in (:D0, :Dw, :K, :NOA), tasks) && _require_connection(bm, "gyrotropic")
    nw = num_wann(bm)
    bl = band_list === nothing ? collect(1:nw) : band_list
    bx = SMatrix{3,3,Float64}(box)
    corner = SVector{3,Float64}(box_corner...)
    ωc = ComplexF64.(freqs) .+ im * smr_width
    nf, nω = length(fermi_energies), length(freqs)

    nktot = prod(kmesh)
    kweight = det(bx) / nktot
    kl = Vector{SVector{3,Float64}}(undef, nktot)
    idx = 0
    for lx in 0:kmesh[1]-1, ly in 0:kmesh[2]-1, lz in 0:kmesh[3]-1
        f = SVector(lx / kmesh[1], ly / kmesh[2], lz / kmesh[3])
        kl[idx += 1] = corner + bx' * f          # k_j = corner_j + Σ_i f_i box[i,j]
    end

    states = threaded_ksum(
        (st, ik) -> _gyro_kpoint!(st.acc, m, bm, kl[ik], kweight, tasks, fermi_energies, ωc,
                                  smr_width, smr_max_arg, degen_thresh, bl, eigval_max, spin,
                                  st.work, st.occ),
        () -> (acc=_gyro_acc(nf, nω), work=BerryKWork(nw), occ=zeros(nw)),
        nktot)
    tot = states[1].acc
    for ic in 2:length(states), fld in 1:length(tot)
        tot[fld] .+= states[ic].acc[fld]
    end
    D, Dw, C, Korb, Kspn, dos, NOAorb, NOAspn = tot

    V = cell_volume(bm.lattice)
    D ./= V
    Dw ./= V
    C .*= 1.0e8 * ELEM_CHARGE_SI^2 / (TWOPI * HBAR_SI * V)
    Korb .*= ELEM_CHARGE_SI^2 / (2.0 * HBAR_SI * V)
    Kspn .*= -1.0e20 * ELEM_CHARGE_SI * HBAR_SI / (2.0 * ELEC_MASS_SI * V)
    NOAorb .*= 1.0e10 * ELEM_CHARGE_SI / (V * EPS0_SI)
    NOAspn .*= 1.0e30 * HBAR_SI^2 / (V * EPS0_SI * ELEC_MASS_SI)
    dos ./= V
    return (; fermi_energies, freqs, D, Dw, C, K_orb=Korb, K_spn=Kspn,
            NOA_orb=NOAorb, NOA_spn=NOAspn, dos)
end

_gyro_acc(nf::Int, nω::Int) = (zeros(3, 3, nf), zeros(3, 3, nf, nω), zeros(3, 3, nf),
                               zeros(3, 3, nf), zeros(3, 3, nf), zeros(nf),
                               zeros(3, 3, nf, nω), zeros(3, 3, nf, nω))

"Pauli expectation matrices S_h[j] = U†S_j(k)U (full matrices, j = x,y,z)."
function _spin_S3(sp::SpinModel, kf::SVector{3,Float64}, U::AbstractMatrix)
    return [U' * _ft_op(sp.bm, (@view sp.SSr[:, :, :, j]), kf) * U for j in 1:3]
end

# Top-level per-k body (closure-boxing hazard in large @threads bodies on Julia 1.12).
function _gyro_kpoint!(out, m, bm::BerryModel, kf::SVector{3,Float64}, kweight::Float64,
                       tasks, efs::Vector{Float64}, ωc::Vector{ComplexF64}, η::Float64,
                       max_arg::Float64, degen_thresh::Float64, bl::Vector{Int},
                       eigval_max::Float64, spin,
                       w::BerryKWork=BerryKWork(num_wann(bm)),
                       occ::Vector{Float64}=zeros(num_wann(bm)))
    D, Dw, C, Korb, Kspn, dos, NOAorb, NOAspn = out
    # With :K the kdata is (re)built inside _morb_terms_setup on the same workspace — the
    # aliased kd fields are identical either way.
    setup = :K in tasks ? _morb_terms_setup(m, kf, w) : nothing
    kd = setup === nothing ? _berry_kdata!(w, bm, kf) : setup[1]
    E, U = kd.E, kd.U
    nw = length(E)
    dE = [real(kd.dHh[c][n, n]) for c in 1:3, n in 1:nw]

    A_h = nothing
    if :Dw in tasks || :NOA in tasks
        Dh = [zeros(ComplexF64, nw, nw) for _ in 1:3]
        for c in 1:3, mm in 1:nw, n in 1:nw
            (n != mm && abs(E[mm] - E[n]) > DEGENERATE_GAP) &&
                (Dh[c][n, mm] = kd.dHh[c][n, mm] / (E[mm] - E[n]))
        end
        A_h = [U' * kd.A[c] * U .+ im .* Dh[c] for c in 1:3]
    end
    S3 = spin === nothing ? nothing : _spin_S3(spin, kf, U)

    wantD, wantK = :D0 in tasks || :K in tasks, :K in tasks
    rotated = false                      # Hamiltonian-gauge trace input, built on demand
    for n in bl
        _gyro_on_surface(E, n, efs, η, max_arg, degen_thresh) || continue
        v = SVector(dE[1, n], dE[2, n], dE[3, n])
        curv = orb = zero(v)
        if wantD
            if !rotated
                _hgauge_connection!(w, kd)
                wantK && _hgauge_orbital!(w, kd, setup[3], setup[4])
                rotated = true
            end
            fill!(occ, 0)
            occ[n] = 1                   # band n alone: its own curvature and moment
            if wantK
                curv, G, Hh = _morb_terms_sum(w, kd, occ)
                orb = Hh - G
            else
                curv = _curvature_sum(w, kd, occ)
            end
        end
        spn = (wantK && S3 !== nothing) ? SVector(ntuple(j -> real(S3[j][n, n]), 3)) : zero(v)
        curvω = :Dw in tasks ? _gyro_curv_w(E, A_h, n, bl, ωc) : nothing
        for (f, ef) in enumerate(efs)
            x = (E[n] - ef) / η
            abs(x) > max_arg && continue
            s = kweight * _w0gauss(x) / η            # Gaussian δ(E_n − E_F)
            :dos in tasks && (dos[f] += s)
            for b in 1:3, a in 1:3
                :C in tasks && (C[a, b, f] += s * v[a] * v[b])
                wantD && (D[a, b, f] += s * v[a] * curv[b])
                if wantK
                    Korb[a, b, f] += s * v[a] * orb[b]
                    Kspn[a, b, f] += s * v[a] * spn[b]
                end
                if curvω !== nothing
                    for iω in eachindex(ωc)
                        Dw[a, b, f, iω] += s * v[a] * curvω[iω, b]
                    end
                end
            end
        end
    end
    :NOA in tasks && _gyro_noa!(NOAorb, NOAspn, E, dE, A_h, bl, efs, ωc, kweight, eigval_max, S3)
    return out
end

"""
Does band `n` contribute to a Fermi-surface integral? Not if it is further than
`max_arg·η` from every Fermi energy, nor if its gap to the next band below or above is
within `degen_thresh` (its curvature and moment are then ill-defined).
"""
function _gyro_on_surface(E::Vector{Float64}, n::Int, efs::Vector{Float64}, η::Float64,
                          max_arg::Float64, degen_thresh::Float64)
    n > 1 && E[n] - E[n-1] <= degen_thresh && return false
    n < length(E) && E[n+1] - E[n] <= degen_thresh && return false
    return any(ef -> abs(E[n] - ef) <= max_arg * η, efs)
end

"""
    _gyro_curv_w(E, r, n, bands, ωc) -> Matrix [iω, i]

Finite-frequency Berry curvature of band `n`, which replaces the curvature in the tensor
D̃(ω) of TAS17 Eq. 12. With g = E_m − E_n:
Ω̃_i(ω) = −2 Σ_{m ∈ bands, m ≠ n} Im(r_a[n,m] r_b[m,n]) Re[g²/(g² − ω_c²)].
"""
function _gyro_curv_w(E::Vector{Float64}, r, n::Int, bands::Vector{Int},
                      ωc::Vector{ComplexF64})
    Ω = zeros(length(ωc), 3)
    for m in bands
        m == n && continue
        g2 = (E[m] - E[n])^2
        for i in 1:3
            a, b = ALPHA_A[i], BETA_A[i]
            pair = -2 * imag(r[a][n, m] * r[b][m, n])
            for iω in eachindex(ωc)
                Ω[iω, i] += pair * real(g2 / (g2 - ωc[iω]^2))
            end
        end
    end
    return Ω
end

"""
Orbital part of the matrix B^{ac}_{nl} of the optical-activity formula (TAS17 Eq. C14),
⟨u_n|∂_a H|∂_c u_l⟩ − ⟨∂_c u_n|∂_a H|u_l⟩, written as a sum over the selected bands with
⟨u_n|∂_a H|u_p⟩ = δ_np v_a,n + i (E_n − E_p) r_a[n,p]:

    B_ac = −i (v_a,n + v_a,l) r_c[n,l] + Σ_p [ (E_n − E_p) r_a[n,p] r_c[p,l] − (E_l − E_p) r_c[n,p] r_a[p,l] ]
"""
function _noa_B_orb(E::Vector{Float64}, dE::Matrix{Float64}, r, bands::Vector{Int},
                    n::Int, l::Int)
    return SMatrix{3,3,ComplexF64}(ntuple(9) do ac
        a, c = (ac - 1) % 3 + 1, (ac - 1) ÷ 3 + 1
        B = -im * (dE[a, n] + dE[a, l]) * r[c][n, l]
        for p in bands
            B += (E[n] - E[p]) * r[a][n, p] * r[c][p, l] - (E[l] - E[p]) * r[c][n, p] * r[a][p, l]
        end
        B
    end)
end

"""
Spin part of B^{ac}_{nl} (TAS17 Eq. C15) in units of ħ²/m_e: −i Σ_j ε_{ajc} σ_j[n,l]. It is
the q_c-derivative of the spin-magnetisation current ∇×m_s, m_s ∝ σ, hence antisymmetric
in (a,c): each spin direction fills two elements of opposite sign.
"""
function _noa_B_spin(S3, n::Int, l::Int)
    σ = SVector(S3[1][n, l], S3[2][n, l], S3[3][n, l])
    return -im * SMatrix{3,3,ComplexF64}(0, σ[3], -σ[2], -σ[3], 0, σ[1], σ[2], -σ[1], 0)
end

"`Re(r_b[l,n] B_ac − r_a[l,n] B_bc)` for the axial pairs i = (a,b), as a matrix [i, c]."
function _noa_contract(r, B::SMatrix{3,3,ComplexF64}, n::Int, l::Int)
    return SMatrix{3,3,Float64}(ntuple(9) do ic
        i, c = (ic - 1) % 3 + 1, (ic - 1) ÷ 3 + 1
        a, b = ALPHA_A[i], BETA_A[i]
        real(r[b][l, n] * B[a, c] - r[a][l, n] * B[b, c])
    end)
end

"""
    _gyro_noa!(orb, spn, E, dE, r, bands, efs, ωc, kweight, eigval_max, S3)

Natural optical activity γ_abc at one k (TAS17 Eq. C12), added to `orb`/`spn`
[i, c, ifermi, iω] with i the axial pair (a,b). For an occupied band n and an empty band l
(E_F ≤ E_l < `eigval_max`), with g = E_l − E_n and z = 1/(g² − ω_c²):

    Re z · Re(r_b[l,n] B_ac − r_a[l,n] B_bc) − Re[z (2g²z + 1)] (v_c,n + v_c,l) Im(r_a[n,l] r_b[l,n])

The second term has no spin counterpart. `S3` holds the Pauli matrices in the Hamiltonian
gauge (or `nothing`: orbital part only).
"""
function _gyro_noa!(orb::Array{Float64,4}, spn::Array{Float64,4}, E::Vector{Float64},
                    dE::Matrix{Float64}, r, bands::Vector{Int}, efs::Vector{Float64},
                    ωc::Vector{ComplexF64}, kweight::Float64, eigval_max::Float64, S3)
    for n in bands, l in bands
        # the pair counts for the Fermi energies with E_n < E_F ≤ E_l
        (E[n] < E[l] < eigval_max && any(ef -> E[n] < ef <= E[l], efs)) || continue
        g2 = (E[l] - E[n])^2
        Porb = _noa_contract(r, _noa_B_orb(E, dE, r, bands, n, l), n, l)
        Pspn = S3 === nothing ? nothing : _noa_contract(r, _noa_B_spin(S3, n, l), n, l)
        # (v_c,n + v_c,l) Im(r_a[n,l] r_b[l,n]) as [i, c]
        Q = SMatrix{3,3,Float64}(ntuple(9) do ic
            i, c = (ic - 1) % 3 + 1, (ic - 1) ÷ 3 + 1
            (dE[c, n] + dE[c, l]) * imag(r[ALPHA_A[i]][n, l] * r[BETA_A[i]][l, n])
        end)
        for iω in eachindex(ωc)
            z = 1 / (g2 - ωc[iω]^2)
            add_orb = kweight .* (real(z) .* Porb .- real(z * (2 * g2 * z + 1)) .* Q)
            for (f, ef) in enumerate(efs)
                E[n] < ef <= E[l] || continue
                @views orb[:, :, f, iω] .+= add_orb
                Pspn === nothing || (@views spn[:, :, f, iω] .+= (kweight * real(z)) .* Pspn)
            end
        end
    end
    return orb, spn
end

const _GYRO_SYMHDR = "#                             |                                      symmetric part                                     ||              asymmetric part              |"
const _GYRO_COLHDR = "   # EFERMI(eV)      omega(eV)             xx             yy             zz             xy             xz             yz              x              y              z"
const _GYRO_NOAHDR = "   # EFERMI(eV)      omega(eV)            yzx            zxy            xyz            yzy            yzz            zxz            xyy            xyx            zxx"

"""
    write_gyrotropic(seedname, res; tasks=...) -> seedname

Write the postw90 `seedname-gyrotropic-*.dat` files for the quantities in `res` (from
[`gyrotropic`](@ref)): symmetrised 11-column blocks for D/tildeD/C/K, raw γ_abc columns for
NOA, and the 2-column DOS — exact reference headers and E15.6 formats.
"""
function write_gyrotropic(seedname::AbstractString, res;
                          tasks=(:D0, :Dw, :C, :K, :NOA, :dos), spin::Bool=false)
    efs, ωs = res.fermi_energies, res.freqs
    e15(x) = fortran_e(x, 15, 6)
    sym3(io, T, fi, ω) = begin
        print(io, e15(efs[fi]), e15(ω))
        print(io, e15(T[1, 1]), e15(T[2, 2]), e15(T[3, 3]),
              e15((T[1, 2] + T[2, 1]) / 2), e15((T[1, 3] + T[3, 1]) / 2),
              e15((T[2, 3] + T[3, 2]) / 2), e15((T[2, 3] - T[3, 2]) / 2),
              e15((T[3, 1] - T[1, 3]) / 2), e15((T[1, 2] - T[2, 1]) / 2))
        println(io)
    end
    function write_sym(name, comment, units, blocks)  # blocks: [(ω, T(:,:,fi))]
        open("$seedname-gyrotropic-$name.dat", "w") do io
            println(io, " #", comment)
            println(io, " # in units of [ ", units, " ] ")
            for (ω, Tf) in blocks
                println(io, _GYRO_SYMHDR)
                println(io, _GYRO_COLHDR)
                for fi in 1:length(efs)
                    sym3(io, view(Tf, :, :, fi), fi, ω)
                end
                println(io)
                println(io)
            end
        end
    end
    :D0 in tasks && write_sym("D", "the D tensor -- Eq. 2 of TAS17", "dimensionless",
                              [(0.0, res.D)])
    :Dw in tasks && write_sym("tildeD", "the tildeD tensor -- Eq. 12 of TAS17", "dimensionless",
                              [(ωs[iw], view(res.Dw, :, :, :, iw)) for iw in 1:length(ωs)])
    :C in tasks && write_sym("C", "the C tensor -- Eq. B6 of TAS17", "Ampere/cm", [(0.0, res.C)])
    :K in tasks && write_sym("K_orb", "orbital part of the K tensor -- Eq. 3 of TAS17",
                             "Ampere", [(0.0, res.K_orb)])
    :K in tasks && spin && write_sym("K_spin", "spin part of the K tensor -- Eq. 3 of TAS17",
                                     "Ampere", [(0.0, res.K_spn)])
    noa_order = ((1, 1), (2, 2), (3, 3), (1, 2), (1, 3), (2, 3), (3, 2), (3, 1), (2, 1))
    function write_noa(name, comment, T)
        open("$seedname-gyrotropic-$name.dat", "w") do io
            println(io, " #", comment)
            println(io, " # in units of [ Ang ] ")
            for iw in 1:length(ωs)
                println(io, _GYRO_NOAHDR)
                for fi in 1:length(efs)
                    print(io, e15(efs[fi]), e15(ωs[iw]))
                    for (ab, c) in noa_order
                        print(io, e15(T[ab, c, fi, iw]))
                    end
                    println(io)
                end
                println(io)
                println(io)
            end
        end
    end
    :NOA in tasks && write_noa("NOA_orb", "the tensor \$gamma_{abc}^{orb}\$ (Eq. C12,C14 of TAS17)",
                               res.NOA_orb)
    :NOA in tasks && spin && write_noa("NOA_spin",
                                       "the tensor \$gamma_{abc}^{spin}\$ (Eq. C12,C15 of TAS17)",
                                       res.NOA_spn)
    if :dos in tasks
        open("$seedname-gyrotropic-DOS.dat", "w") do io
            println(io, " #density of states")
            println(io, " # in units of [ eV^{-1}.Ang^{-3} ] ")
            println(io, "  # EFERMI(eV) ")
            for fi in 1:length(efs)
                println(io, e15(efs[fi]), e15(res.dos[fi]))
            end
            println(io)
            println(io)
        end
    end
    return seedname
end
