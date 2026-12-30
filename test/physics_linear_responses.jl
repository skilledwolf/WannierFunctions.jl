# Physics checks of the linear-response functions that do not rest on stored reference output:
# exact results (quantised Hall and spin Hall conductivity), exact identities (Streda formula,
# sum rules, Kramers–Kronig, gauge covariance) and brute-force sums over states written from
# the textbook formulas by a different route than the package's (Bloch Hamiltonian with
# orbital-position phases and analytic velocity matrices; Peierls substitution on a magnetic
# supercell; finite-q Kubo response). All models are tight-binding models built in memory.
module LinearResponsePhysics

using Test
using LinearAlgebra
using StaticArrays
using Random
using WannierFunctions
const WF = WannierFunctions

# ---------------------------------------------------------------------------------------------
# Reference model: orbitals at positions τ, position operator diagonal ("native gauge")
# ---------------------------------------------------------------------------------------------

struct TightBinding
    lattice::WF.Lattice
    τ::Vector{SVector{3,Float64}}
    Rs::Vector{NTuple{3,Int}}
    H::Array{ComplexF64,3}            # H[i,j,ir] = ⟨0 i|H|R j⟩
    S::Array{ComplexF64,4}            # S[i,j,ir,γ]: three more Hermitian operators ("spin")
end
num_orbitals(tb::TightBinding) = size(tb.H, 1)

"Random Hermitian model with generic complex hoppings on the R-box (2rmax+1)^dims."
function random_model(rng, nw; A, dims=3, hop, onsite)
    lattice = WF.Lattice(A)
    Rs = dims == 3 ? vec([(i, j, l) for i in -1:1, j in -1:1, l in -1:1]) :
         vec([(i, j, 0) for i in -1:1, j in -1:1])
    index = Dict(R => n for (n, R) in enumerate(Rs))
    H = zeros(ComplexF64, nw, nw, length(Rs))
    S = zeros(ComplexF64, nw, nw, length(Rs), 3)
    for (ir, R) in enumerate(Rs)
        jr = index[.-R]
        jr < ir && continue
        decay = exp(-norm(collect(R)))
        X = hop * decay .* randn(rng, ComplexF64, nw, nw)
        ir == jr && (X = (X + X') / 2 + Diagonal(onsite))
        H[:, :, ir] = X
        H[:, :, jr] = X'
        for γ in 1:3
            Y = 0.3 * decay .* randn(rng, ComplexF64, nw, nw)
            ir == jr && (Y = (Y + Y') / 2 + Diagonal(randn(rng, nw)))
            S[:, :, ir, γ] = Y
            S[:, :, jr, γ] = Y'
        end
    end
    τ = [SVector{3}(lattice.A * SVector{3}(rand(rng, 3) .- 0.5)) for _ in 1:nw]
    dims == 2 && (τ = [SVector(t[1], t[2], 0.0) for t in τ])
    return TightBinding(lattice, τ, Rs, H, S)
end

"""
Chern insulator without any symmetry: the Qi–Wu–Zhang model on orbitals 1 and 2 (mass m,
|C| = 1 for 0 < |m| < 2) plus a third orbital and random hoppings; rectangular lattice a × b
stacked along c, orbitals at generic positions.
"""
function chern_model(rng; A=[3.0 0 0; 0 2.6 0; 0 0 4.0], m=1.0)
    tb = random_model(rng, 3; A, dims=2, hop=0.15, onsite=[0.0, 0.0, 6.0])
    σx, σy, σz = ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1]
    add(R, X) = (tb.H[1:2, 1:2, findfirst(==(R), tb.Rs)] .+= X)
    add((0, 0, 0), m * σz)
    add((1, 0, 0), σx / 2im + σz / 2)
    add((-1, 0, 0), -σx / 2im + σz / 2)
    add((0, 1, 0), σy / 2im + σz / 2)
    add((0, -1, 0), -σy / 2im + σz / 2)
    return tb
end

"Time-reversal-symmetric doubling with conserved s_z: H = H↑ ⊕ H↑*, S = Pauli matrices."
function spinful_model(up::TightBinding)
    nw, nr = num_orbitals(up), length(up.Rs)
    H = zeros(ComplexF64, 2nw, 2nw, nr)
    S = zeros(ComplexF64, 2nw, 2nw, nr, 3)
    H[1:nw, 1:nw, :] = up.H
    H[nw+1:end, nw+1:end, :] = conj(up.H)
    home = findfirst(==((0, 0, 0)), up.Rs)
    for i in 1:nw
        S[i, nw+i, home, 1] = S[nw+i, i, home, 1] = 1
        S[i, nw+i, home, 2] = -im
        S[nw+i, i, home, 2] = im
        S[i, i, home, 3] = 1
        S[nw+i, nw+i, home, 3] = -1
    end
    return TightBinding(up.lattice, vcat(up.τ, up.τ), up.Rs, H, S)
end

"Bloch matrices with the phases e^{ik·(R+τ_j−τ_i)}: H, ∂_aH, ∂_a∂_bH and S at Cartesian k."
function bloch_matrices(tb::TightBinding, k::SVector{3,Float64})
    nw = num_orbitals(tb)
    H = zeros(ComplexF64, nw, nw)
    dH = [zeros(ComplexF64, nw, nw) for _ in 1:3]
    d2H = [zeros(ComplexF64, nw, nw) for _ in 1:3, _ in 1:3]
    S = [zeros(ComplexF64, nw, nw) for _ in 1:3]
    for (ir, R) in enumerate(tb.Rs), j in 1:nw, i in 1:nw
        d = tb.lattice.A * SVector{3,Float64}(R) + tb.τ[j] - tb.τ[i]
        phase = cis(dot(k, d))
        h = phase * tb.H[i, j, ir]
        H[i, j] += h
        for a in 1:3
            dH[a][i, j] += im * d[a] * h
            for b in 1:3
                d2H[a, b][i, j] -= d[a] * d[b] * h
            end
        end
        for γ in 1:3
            S[γ][i, j] += phase * tb.S[i, j, ir, γ]
        end
    end
    return H, dH, d2H, S
end

"Eigenvalues and the matrices V_a = U†∂_aH U, W_ab = U†∂_a∂_bH U, S_γ = U†S_γU at fractional k."
function band_data(tb::TightBinding, kfrac)
    H, dH, d2H, S = bloch_matrices(tb, tb.lattice.B * SVector{3,Float64}(kfrac...))
    F = eigen(Hermitian(H))
    U = F.vectors
    return (; E=F.values, V=[U' * d * U for d in dH], W=[U' * d * U for d in d2H],
            S=[U' * s * U for s in S])
end

const AXIAL = ((2, 3), (3, 1), (1, 2))

"Berry curvature of band n, Ω_i = −2 Im Σ_{m≠n} V_a[n,m] V_b[m,n]/(E_n − E_m)² (Å²)."
function curvature(bd, n::Int)
    return SVector{3,Float64}(ntuple(3) do i
        a, b = AXIAL[i]
        -2 * imag(sum(bd.V[a][n, m] * bd.V[b][m, n] / (bd.E[n] - bd.E[m])^2
                      for m in eachindex(bd.E) if m != n))
    end)
end

"Im⟨∂u_n| × (H + E_n − 2μ) |∂u_n⟩ (eV·Å²), with |∂u_n⟩ from first-order perturbation theory."
function orbital_integrand(bd, n::Int, μ::Float64)
    return SVector{3,Float64}(ntuple(3) do i
        a, b = AXIAL[i]
        2 * imag(sum(bd.V[a][n, m] * bd.V[b][m, n] * (bd.E[m] + bd.E[n] - 2μ) /
                     (bd.E[n] - bd.E[m])^2 for m in eachindex(bd.E) if m != n))
    end)
end

"Spin Hall sum Σ_{n occ, m empty} −2 Im[j_nm V_β,mn]/(g² − (ω + iη)²), j = {S_γ, V_α}/2."
function spin_hall_sum(bd, μ, γ, α, β; η=0.0, ω=0.0)
    j = (bd.S[γ] * bd.V[α] + bd.V[α] * bd.S[γ]) / 2
    total = 0.0im
    for n in eachindex(bd.E), m in eachindex(bd.E)
        (bd.E[n] < μ <= bd.E[m]) || continue
        total += -2 * imag(j[n, m] * bd.V[β][m, n]) / ((bd.E[m] - bd.E[n])^2 - (ω + im * η)^2)
    end
    return total
end

mesh_points(mesh) = [SVector(i / mesh[1], j / mesh[2], l / mesh[3])
                     for i in 0:mesh[1]-1 for j in 0:mesh[2]-1 for l in 0:mesh[3]-1]
mesh_average(f, mesh) = sum(f, mesh_points(mesh)) / prod(mesh)

const E2_OVER_HBAR = WF.ELEM_CHARGE_SI^2 / WF.HBAR_SI       # e²/ħ (S)

# ---------------------------------------------------------------------------------------------
# The same model as input of the package. In the tight-binding space every operator that the
# package wants is a matrix product: B_a = H A_a, C_ab = A_a H A_b, ⟨σ r_a⟩ = S A_a, …
# ---------------------------------------------------------------------------------------------

"R-space operators in the native gauge: A = diag(τ) at R = 0; products are convolutions."
function native_operators(tb::TightBinding)
    nw = num_orbitals(tb)
    τmat(a) = Diagonal(ComplexF64[t[a] for t in tb.τ])
    SH = Dict{NTuple{3,Int},Vector{Matrix{ComplexF64}}}()
    for (i1, R1) in enumerate(tb.Rs), (i2, R2) in enumerate(tb.Rs)
        v = get!(() -> [zeros(ComplexF64, nw, nw) for _ in 1:3], SH, R1 .+ R2)
        for γ in 1:3
            v[γ] .+= tb.S[:, :, i1, γ] * tb.H[:, :, i2]
        end
    end
    Rs = sort!(collect(keys(SH)))
    slot = Dict(R => n for (n, R) in enumerate(Rs))
    O = Dict(name => zeros(ComplexF64, nw, nw, length(Rs), nc) for (name, nc) in
             ((:H, 1), (:A, 3), (:B, 3), (:C, 9), (:S, 3), (:SH, 3), (:SA, 9), (:SHA, 9)))
    for a in 1:3
        O[:A][:, :, slot[(0, 0, 0)], a] = τmat(a)
    end
    for (ir, R) in enumerate(tb.Rs)
        n = slot[R]
        O[:H][:, :, n, 1] = tb.H[:, :, ir]
        for a in 1:3
            O[:S][:, :, n, a] = tb.S[:, :, ir, a]
            O[:B][:, :, n, a] = tb.H[:, :, ir] * τmat(a)
            for b in 1:3
                O[:C][:, :, n, a+3(b-1)] = τmat(a) * tb.H[:, :, ir] * τmat(b)
                O[:SA][:, :, n, a+3(b-1)] = tb.S[:, :, ir, a] * τmat(b)
            end
        end
    end
    for (n, R) in enumerate(Rs), γ in 1:3
        O[:SH][:, :, n, γ] = SH[R][γ]
        for b in 1:3
            O[:SHA][:, :, n, γ+3(b-1)] = SH[R][γ] * τmat(b)
        end
    end
    return Rs, O
end

"""
The model in a k-dependent Wannier gauge W(k) = e^{iθ₁(k)P₁} e^{iθ₂(k)P₂} (2D models): the
position matrix A' = W†AW + iW†∂W then has elements between different orbitals and cells.
Sampled on an N² q-grid and Fourier-transformed to the box |R_i| ≤ (N−1)/2; the neglected
tail is below 1e-11 for the amplitude used.
"""
function rotated_operators(tb::TightBinding, rng; N=15, amplitude=0.05)
    nw = num_orbitals(tb)
    unit_hermitian() = (X = randn(rng, ComplexF64, nw, nw); X = (X + X') / 2; X / opnorm(X))
    P = (unit_hermitian(), unit_hermitian())
    waves = (((1, 0, 0), (0, 1, 0)), ((1, -1, 0), (1, 1, 0)))
    strength = ((amplitude, 0.6amplitude), (0.8amplitude, 0.5amplitude))
    function angle_and_gradient(j, q)       # θ_j(q) and its gradient in Cartesian k
        n1, n2 = SVector{3,Float64}(waves[j][1]), SVector{3,Float64}(waves[j][2])
        φ1, φ2 = 2π * dot(q, n1), 2π * dot(q, n2)
        return strength[j][1] * cos(φ1) + strength[j][2] * sin(φ2),
               -strength[j][1] * sin(φ1) * (tb.lattice.A * n1) +
               strength[j][2] * cos(φ2) * (tb.lattice.A * n2)
    end
    function expi(M, t)
        F = eigen(Hermitian(M))
        return F.vectors * Diagonal(cis.(t .* F.values)) * F.vectors'
    end
    half = (N - 1) ÷ 2
    Rs = vec([(i, j, 0) for i in -half:half, j in -half:half])
    qs = vec([SVector(i / N, j / N, 0.0) for i in 0:N-1, j in 0:N-1])
    Oq = Dict(name => zeros(ComplexF64, nw, nw, length(qs), nc) for (name, nc) in
              ((:H, 1), (:A, 3), (:B, 3), (:C, 9), (:S, 3), (:SH, 3), (:SA, 9), (:SHA, 9)))
    for (iq, q) in enumerate(qs)
        H = zeros(ComplexF64, nw, nw)
        S = [zeros(ComplexF64, nw, nw) for _ in 1:3]
        for (ir, R) in enumerate(tb.Rs)
            phase = cis(2π * dot(q, SVector{3,Float64}(R)))
            @views H .+= phase .* tb.H[:, :, ir]
            for γ in 1:3
                @views S[γ] .+= phase .* tb.S[:, :, ir, γ]
            end
        end
        (θ1, g1), (θ2, g2) = angle_and_gradient(1, q), angle_and_gradient(2, q)
        W2 = expi(P[2], θ2)
        W = expi(P[1], θ1) * W2
        Hw = W' * H * W
        # i W†∂_aW = −∂_aθ₁ W₂†P₁W₂ − ∂_aθ₂ P₂
        Aw = [W' * Diagonal([t[a] for t in tb.τ]) * W - g1[a] * (W2' * P[1] * W2) - g2[a] * P[2]
              for a in 1:3]
        Sw = [W' * S[γ] * W for γ in 1:3]
        Oq[:H][:, :, iq, 1] = Hw
        for a in 1:3
            Oq[:A][:, :, iq, a] = Aw[a]
            Oq[:B][:, :, iq, a] = Hw * Aw[a]
            Oq[:S][:, :, iq, a] = Sw[a]
            Oq[:SH][:, :, iq, a] = Sw[a] * Hw
            for b in 1:3
                Oq[:C][:, :, iq, a+3(b-1)] = Aw[a] * Hw * Aw[b]
                Oq[:SA][:, :, iq, a+3(b-1)] = Sw[a] * Aw[b]
                Oq[:SHA][:, :, iq, a+3(b-1)] = Sw[a] * Hw * Aw[b]
            end
        end
    end
    phase = [cis(-2π * dot(q, SVector{3,Float64}(R))) / length(qs) for q in qs, R in Rs]
    O = Dict{Symbol,Array{ComplexF64,4}}()
    for (name, X) in Oq
        Y = zeros(ComplexF64, nw, nw, length(Rs), size(X, 4))
        for c in axes(X, 4), ir in eachindex(Rs), iq in eachindex(qs)
            @views Y[:, :, ir, c] .+= phase[iq, ir] .* X[:, :, iq, c]
        end
        O[name] = Y
    end
    return Rs, O
end

"The package's models from R-space operators (all degeneracies 1)."
function package_models(lattice, Rs, O)
    nw, nr = size(O[:H], 1), length(Rs)
    berry = BerryModel(lattice, Rs, ones(Int, nr), O[:H][:, :, :, 1]; pos=O[:A])
    pairs(X) = reshape(X, nw, nw, nr, 3, 3)
    return (; berry, morb=MorbModel(berry, O[:B], pairs(O[:C])),
            qiao=ShcModel(berry, O[:S], O[:SH], pairs(O[:SA]), pairs(O[:SHA])),
            ryoo=ShcRyooModel(berry, O[:S], pairs(O[:SA]), pairs(O[:SHA])),
            spin=SpinModel(berry, O[:S]))
end
package_models(tb::TightBinding) = package_models(tb.lattice, native_operators(tb)...)

# ---------------------------------------------------------------------------------------------
# From ab initio matrix elements to operators: the input files of a run (.mmn, .eig, .chk, .spn,
# .uHu, .sHu, .sIu) written for a spin-orbit tight-binding model, read back by the package.
# ---------------------------------------------------------------------------------------------

"Spin-orbit model without symmetry: pairs (up, down) of point-like orbitals, S = Pauli matrices."
function spin_orbit_model(τ, onsite; A=[3.1 0.4 0.2; 0.3 2.7 -0.5; -0.2 0.6 3.4], hop=0.35)
    np = length(onsite)
    # fixed numbers, the same for every Julia version
    fixed(i...) = sin(12.9898 * sum(i .* (1.0, 7.31, 3.77, 5.13)) + 4.1) +
                  cos(78.233 * sum(i .* (0.37, 1.91, 2.63, 0.71)))
    half = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (1, -1, 0), (0, 1, 1)]
    Rs = [half; [.-R for R in half[2:end]]]
    H = zeros(ComplexF64, 2np, 2np, length(Rs))
    S = zeros(ComplexF64, 2np, 2np, length(Rs), 3)
    for (ir, R) in enumerate(half)
        X = [hop * complex(fixed(i, j, ir, 1), fixed(i, j, ir, 2)) for i in 1:2np, j in 1:2np]
        ir == 1 && (X = (X + X') / 2 + Diagonal(repeat(onsite, inner=2)))
        H[:, :, ir] = X
        ir > 1 && (H[:, :, length(half)+ir-1] = X')
    end
    for (γ, σ) in enumerate((ComplexF64[0 1; 1 0], ComplexF64[0 -im; im 0], ComplexF64[1 0; 0 -1]))
        S[:, :, 1, γ] = kron(Matrix(I, np, np), σ)
    end
    lattice = WF.Lattice(A)
    return TightBinding(lattice, repeat([lattice.A * SVector{3}(t) for t in τ], inner=2), Rs, H, S)
end

fortran_record(io, x) = (b = reinterpret(UInt8, vec(x)); write(io, Int32(length(b)), b, Int32(length(b))))

"""
Input files `seed.*` for the lowest `nb` bands on the mesh `N`, with Wannier functions that are the
Löwdin-orthonormalised projections of the first `nw` orbitals. `keywords` go into the .win file.
"""
function write_ab_initio(seed, tb::TightBinding, N; nb, nw, keywords="")
    A, no = tb.lattice.A, num_orbitals(tb)
    ks = [SVector(i / N[1], j / N[2], l / N[3]) for i in 0:N[1]-1 for j in 0:N[2]-1 for l in 0:N[3]-1]
    nk = length(ks)
    kpb, gpb, _ = WF.mesh_neighbours(ks, tb.lattice, N)
    nn = size(kpb, 1)
    σ = [tb.S[:, :, 1, γ] for γ in 1:3]
    H = [sum(cispi(2 * dot(k, SVector(R))) * tb.H[:, :, ir] for (ir, R) in enumerate(tb.Rs)) for k in ks]
    F = eigen.(Hermitian.(H))
    C = [f.vectors[:, 1:nb] for f in F]
    # e^{−ib·r} |u_{k+b}⟩ in the orbital basis
    b(n, k) = tb.lattice.B * (ks[kpb[n, k]] + SVector{3}(gpb[:, n, k]) - ks[k])
    Cb = [Diagonal([cis(-dot(b(n, k), t)) for t in tb.τ]) * C[kpb[n, k]] for n in 1:nn, k in 1:nk]
    M = stack(C[k]' * Cb[n, k] for n in 1:nn, k in 1:nk)
    V = [(f = svd(c[1:nw, :]'); f.U * f.Vt) for c in C]

    write(seed * ".win", """
        num_bands = $nb
        num_wann = $nw
        spinors = true
        spn_formatted = true
        begin unit_cell_cart
        ang
        $(join((join(A[:, i], " ") for i in 1:3), "\n"))
        end unit_cell_cart
        begin atoms_frac
        H 0 0 0
        end atoms_frac
        mp_grid = $(join(N, " "))
        begin kpoints
        $(join((join(k, " ") for k in ks), "\n"))
        end kpoints
        $keywords
        """)
    write(seed * ".eig", join("$n $k $(F[k].values[n])\n" for k in 1:nk for n in 1:nb))
    pairs(X) = join("$(real(z)) $(imag(z))\n" for z in X)
    write(seed * ".mmn", "overlaps\n$nb $nk $nn\n" *
          join("$k $(kpb[n, k]) $(join(gpb[:, n, k], " "))\n" * pairs(M[:, :, n, k])
               for k in 1:nk for n in 1:nn))
    s = [C[k]' * σ[γ] * C[k] for γ in 1:3, k in 1:nk]
    write(seed * ".spn", "spin\n$nb $nk\n" *
          join(pairs(s[γ, k][n, m] for γ in 1:3) for k in 1:nk for m in 1:nb for n in 1:m))
    header = Vector{UInt8}(rpad("matrix elements", 60))
    open(seed * ".uHu", "w") do io
        fortran_record(io, header)
        fortran_record(io, Int32[nb, nk, nn])
        for k in 1:nk, b2 in 1:nn, b1 in 1:nn
            fortran_record(io, permutedims(Cb[b1, k]' * H[k] * Cb[b2, k]))
        end
    end
    for (name, O) in ((".sHu", H), (".sIu", fill(Matrix{ComplexF64}(I, no, no), nk)))
        open(seed * name, "w") do io
            fortran_record(io, header)
            fortran_record(io, Int32[nb, nk, nn])
            for k in 1:nk, n in 1:nn, γ in 1:3
                fortran_record(io, permutedims(C[k]' * σ[γ] * O[k] * Cb[n, k]))
            end
        end
    end

    U = stack(V)
    bv = WF.build_bvectors(KGrid(ks, N), tb.lattice, kpb, gpb)
    Mrot = rotate_overlaps(M, U, kpb)
    spread = compute_spread(Mrot, bv)
    full = nb == nw
    write_chk(seed * ".chk", Checkpoint(rpad("test", 33), Int[], Matrix(A), Matrix(tb.lattice.B),
        reduce(hcat, ks), N, nn, "postwann", !full, full ? NaN : spread.ΩI,
        full ? nothing : trues(nb, nk) |> Matrix, full ? nothing : fill(nb, nk), full ? nothing : U,
        full ? U : stack(fill(Matrix{ComplexF64}(I, nw, nw), nk)), Mrot, spread.centres, spread.spreads))
    return seed
end

# ---------------------------------------------------------------------------------------------
# Peierls substitution on a magnetic supercell (2D rectangular models): thermodynamic ground
# truth for the Hall conductivity (Streda) and the orbital magnetisation. Electron charge −e.
# ---------------------------------------------------------------------------------------------

"""
Hamiltonian of a supercell of L cells along x in the field β = −eB/ħ = 2πp/(L a b), gauge
A = B x ŷ. Each hopping gets the phase β (x_i + x_j)/2 (y_i − y_j); a hop that leaves the
supercell is brought back by a magnetic translation, which adds β s L a y_j.
"""
function peierls_hamiltonian(tb::TightBinding, L::Int, p::Int, kx::Float64, ky::Float64)
    a, b = tb.lattice.A[1, 1], tb.lattice.A[2, 2]
    β = 2π * p / (L * a * b)
    nw = num_orbitals(tb)
    H = zeros(ComplexF64, L * nw, L * nw)
    for n in 0:L-1, (ir, R) in enumerate(tb.Rs), j in 1:nw, i in 1:nw
        cell = n + R[1]
        s = fld(cell, L)
        xi, yi = n * a + tb.τ[i][1], tb.τ[i][2]
        xj, yj = cell * a + tb.τ[j][1], R[2] * b + tb.τ[j][2]
        φ = β * (xi + xj) / 2 * (yi - yj) + β * s * L * a * yj + kx * s * L * a + ky * R[2] * b
        H[n*nw+i, mod(cell, L)*nw+j] += tb.H[i, j, ir] * cis(φ)
    end
    return H
end

"All eigenvalues of the supercell in the field of p flux quanta, on an nkx × nky mesh."
function peierls_spectrum(tb::TightBinding, L::Int, p::Int; nkx=4, nky=24)
    a, b = tb.lattice.A[1, 1], tb.lattice.A[2, 2]
    return reduce(vcat, [eigvals(Hermitian(peierls_hamiltonian(tb, L, p, 2π * ix / (nkx * L * a),
                                                              2π * iy / (nky * b))))
                         for ix in 0:nkx-1 for iy in 0:nky-1]) , nkx * nky * L
end

# ---------------------------------------------------------------------------------------------

@testset "Hall conductivity of a Chern insulator: quantised value and sign (Streda)" begin
    # Exact fact: in a gap, σ_xy = −e ∂n/∂B_z (Streda), and the number of states below the gap
    # of a lattice model in a commensurate field changes by an integer per flux quantum. The
    # count needs no Berry phase, so it fixes σ_xy = j_x/E_y including its sign: (e²/ħ)/V times
    # ∂N_cell/∂β with β = −eB/ħ. Classical limit of the sign: electrons in B ∥ +z have σ_xy < 0.
    tb = chern_model(MersenneTwister(3))
    a, b, c = 3.0, 2.6, 4.0
    quantum = 1e8 * E2_OVER_HBAR / (2π * c)                 # e²/(h c) in S/cm
    berry = package_models(tb).berry
    L = 12
    count_below(p, μ) = ((E, ncells) = peierls_spectrum(tb, L, p; nky=8); count(<(μ), E) / ncells)
    for (μ, chern) in ((0.0, 1), (4.5, 0))
        dNdβ = (count_below(1, μ) - count_below(-1, μ)) / (2 * 2π / (L * a * b))
        streda = 1e8 * E2_OVER_HBAR / (a * b * c) * dNdβ
        @test streda ≈ chern * quantum atol = 1e-9 * quantum
        σ = anomalous_hall(berry; fermi_energy=μ, kmesh=(24, 24, 1))
        @test σ[3] ≈ streda atol = 1e-6 * quantum
        @test abs(σ[1]) + abs(σ[2]) < 1e-9 * quantum
    end
    # the Fermi scan gives the same numbers; a metallic Fermi level gives a non-quantised one
    scan = ahc_fermiscan(berry; fermi_energies=[0.0, 2.0, 4.5], kmesh=(24, 24, 1))
    @test scan[3, 1] ≈ quantum rtol = 1e-6
    @test 0.02 < abs(scan[3, 2] / quantum) < 0.98
    # refining every mesh point n-fold (odd n) is the n-fold finer mesh; a huge threshold
    # refines nothing
    coarse = ahc_fermiscan(berry; fermi_energies=[0.0, 2.0], kmesh=(6, 6, 1))
    refined = ahc_fermiscan(berry; fermi_energies=[0.0, 2.0], kmesh=(6, 6, 1), adpt_kmesh=3,
                            adpt_thresh=0.0)
    @test refined ≈ ahc_fermiscan(berry; fermi_energies=[0.0, 2.0], kmesh=(18, 18, 3)) rtol = 1e-10
    @test maximum(abs, refined - coarse) > 1.0
    @test coarse == ahc_fermiscan(berry; fermi_energies=[0.0, 2.0], kmesh=(6, 6, 1),
                                  adpt_kmesh=3, adpt_thresh=1e9)
end

@testset "Orbital magnetisation: M = −∂Ω/∂B on a magnetic supercell, and dM/dμ" begin
    # Exact fact: M_z = −∂Ω/∂B_z of the grand potential at T = 0. Ω(B) comes from the Peierls
    # spectrum; the central difference at ±1 and ±2 flux quanta is extrapolated to B = 0.
    # With β = −eB/ħ: M = (e/ħ) ∂Ω/∂β, i.e. 2 ∂Ω/∂β in units of μ_B when Ω is in Hartree and
    # β in bohr⁻².
    tb = chern_model(MersenneTwister(3))
    a, b, c = 3.0, 2.6, 4.0
    morb = package_models(tb).morb
    L = 24
    spectra = Dict(p => peierls_spectrum(tb, L, p) for p in (-2, -1, 1, 2))
    Ω(p, μ) = ((E, ncells) = spectra[p]; sum(e - μ for e in E if e < μ) / ncells)
    function peierls_magnetisation(μ)
        slope(p) = (Ω(p, μ) - Ω(-p, μ)) / (2 * 2π * p / (L * a * b))
        return 2 * (4 * slope(1) - slope(2)) / 3 * WF.EV_AU / WF.BOHR^2
    end
    M = Dict(μ => orbital_magnetisation(morb; fermi_energy=μ, kmesh=(40, 40, 1))
             for μ in (-0.4, 0.4, 4.5))
    for μ in (-0.4, 0.4, 4.5)               # two levels in the Chern gap, one in the trivial gap
        # finite-field error of the supercell: 3e-4 at most for L = 24, falls as L^-4
        @test M[μ][3] ≈ peierls_magnetisation(μ) rtol = 1e-3
        @test abs(M[μ][1]) + abs(M[μ][2]) < 1e-10
    end
    @test abs(M[-0.4][3]) > 0.1 && abs(M[4.5][3]) > 1e-4       # not a comparison of zeros
    # Streda: ∂M/∂μ = ∂n/∂B = −σ_xy/e inside a gap, here in SI units per cell
    σ = anomalous_hall(package_models(tb).berry; fermi_energy=0.0, kmesh=(40, 40, 1))[3]
    bohr_magneton = WF.ELEM_CHARGE_SI * WF.HBAR_SI / (2 * WF.ELEC_MASS_SI)
    dMdμ = (M[0.4][3] - M[-0.4][3]) / 0.8                      # μ_B/eV per cell
    @test dMdμ ≈ -σ * 100 * (a * b * c * 1e-30) / bohr_magneton rtol = 2e-6
    # a rigid shift of all orbital positions (choice of origin) changes nothing
    shifted = TightBinding(tb.lattice, tb.τ .+ Ref(SVector(0.7, -1.3, 0.4)), tb.Rs, tb.H, tb.S)
    @test orbital_magnetisation(package_models(shifted).morb; fermi_energy=0.4,
                                kmesh=(40, 40, 1)) ≈ M[0.4] rtol = 1e-9
end

@testset "Wannier gauge with off-diagonal position matrix elements" begin
    # Exact fact: curvature, orbital moment, optical and spin Hall matrix elements do not depend
    # on the Wannier gauge. The package gets the model in a k-dependent gauge (r(R) with
    # elements between orbitals and cells, a few 0.01 Å); the reference is the sum over
    # states of the native model.
    rng = MersenneTwister(4)
    tb = spinful_model(chern_model(rng))
    rotated = package_models(tb.lattice, rotated_operators(tb, rng)...)
    @test maximum(abs, rotated.berry.Ar[1, 2, :, :]) > 0.01
    for kf in (SVector(0.13, 0.27, 0.0), SVector(-0.41, 0.08, 0.0))
        bd = band_data(tb, kf)
        occupied = 1:2
        μ = (bd.E[2] + bd.E[3]) / 2
        @test WF.eig_deleig(rotated.berry, kf)[1] ≈ bd.E atol = 1e-8
        @test berry_curvature_k(rotated.berry, kf, μ) ≈ sum(curvature(bd, n) for n in occupied) atol = 1e-7
        # LVTS12 integrand: G + H − 2μF = −Im⟨∂u|×(H + E − 2μ)|∂u⟩
        @test WF._morb_kdata(rotated.morb, kf, μ) ≈
              -sum(orbital_integrand(bd, n, μ) for n in occupied) atol = 1e-7
        for model in (rotated.qiao, rotated.ryoo), (γ, α, β) in ((3, 1, 2), (1, 2, 1), (2, 2, 3))
            j = (bd.S[γ] * bd.V[α] + bd.V[α] * bd.S[γ]) / 2
            E, imjv = shc_imjv(model, kf; γ, α, β)
            @test imjv ≈ [n == m ? 0.0 : imag(j[n, m] * bd.V[β][m, n]) for n in 1:6, m in 1:6] atol = 1e-7
        end
        E, spin = spin_expectation(rotated.spin, kf; polar=37.0, azimuth=110.0)
        axis = (sind(37) * cosd(110), sind(37) * sind(110), cosd(37))
        @test spin ≈ real(diag(sum(axis[i] * bd.S[i] for i in 1:3))) atol = 1e-8
    end
    # integrated responses: rotated gauge against native gauge
    native = package_models(tb)
    mesh = (10, 10, 1)
    @test orbital_magnetisation(rotated.morb; fermi_energy=0.3, kmesh=mesh) ≈
          orbital_magnetisation(native.morb; fermi_energy=0.3, kmesh=mesh) atol = 1e-8
    kubo(m) = optical_conductivity(m.berry; fermi_energy=0.0, kmesh=mesh, freqs=1.0:0.5:6.0,
                                   adaptive=false, smr_width=0.2)
    @test kubo(rotated).H ≈ kubo(native).H rtol = 1e-7
    @test kubo(rotated).AH ≈ kubo(native).AH rtol = 1e-7
end

@testset "Optical conductivity: sum rules, static limit, Kramers–Kronig" begin
    tb = chern_model(MersenneTwister(3))
    berry = package_models(tb).berry
    scale = 1e8 * E2_OVER_HBAR / WF.cell_volume(tb.lattice)
    mesh, μ, η = (20, 20, 1), 0.0, 0.02
    ωs = collect(0.0:0.01:14.0)
    dω = 0.01
    res = optical_conductivity(berry; fermi_energy=μ, kmesh=mesh, freqs=ωs, adaptive=false,
                               smr_width=η)
    # f-sum rule of an insulator: ∫₀^∞ Re σ_ab dω = (π/2)(e²/ħV) ⟨Σ_occ ⟨u|∂_a∂_bH|u⟩⟩, from
    # the effective-mass theorem. The right side needs second derivatives of H only.
    curvature_of_H = mesh_average(mesh) do kf
        bd = band_data(tb, kf)
        [real(bd.W[a, b][1, 1]) for a in 1:3, b in 1:3]
    end
    for (a, b) in ((1, 1), (2, 2), (1, 2))
        @test sum(real(kubo_S(res, a, b, f)) for f in eachindex(ωs)) * dω ≈
              π / 2 * scale * curvature_of_H[a, b] rtol = 2e-6
    end
    @test real(kubo_S(res, 1, 1, 400)) > 0                     # absorption is positive
    # the absorptive part itself: π Σ V_a[n,m] V_b[m,n]/g δ(g − ω), Gaussian δ of width η
    absorptive = mesh_average(mesh) do kf
        bd = band_data(tb, kf)
        sum(π * bd.V[1][1, m] * bd.V[2][m, 1] / (bd.E[m] - bd.E[1]) *
            exp(-((bd.E[m] - bd.E[1] - 2.5) / η)^2) / (sqrt(π) * η) for m in 2:3)
    end
    @test res.H[1, 2, 251] ≈ scale * absorptive rtol = 1e-9
    @test res.jdos[251] ≈ mesh_average(mesh) do kf
        bd = band_data(tb, kf)
        sum(exp(-((bd.E[m] - bd.E[1] - 2.5) / η)^2) / (sqrt(π) * η) for m in 2:3)
    end rtol = 1e-9
    # ω → 0: the antisymmetric part is the anomalous Hall conductivity (same mesh; the
    # Lorentzian η of the reactive part enters as η²/g²)
    ahc = anomalous_hall(berry; fermi_energy=μ, kmesh=mesh)
    @test real(kubo_A(res, 1, 2, 1)) ≈ ahc[3] rtol = 2e-4
    @test real(kubo_A(res, 2, 1, 1)) ≈ -ahc[3] rtol = 2e-4
    # dichroic sum rule (Kramers–Kronig at ω = 0): σ_xy(0) = (2/π) ∫₀^∞ Im σ_xy(ω)/ω dω
    @test 2 / π * sum(imag(kubo_A(res, 1, 2, f)) / ωs[f] for f in 2:length(ωs)) * dω ≈ ahc[3] rtol = 2e-4
    # Kramers–Kronig at a frequency inside the gap, where nothing is singular:
    #   Im σ_S(ω) = −(2ω/π) ∫ Re σ_S(ω')/(ω'² − ω²) dω',  Re σ_A(ω) = (2/π) ∫ ω' Im σ_A(ω')/(ω'² − ω²) dω'
    # (exact up to the different line shapes of the two parts, O(η²/(g − ω)²)).
    f0 = 81                                                      # ω = 0.8 eV, gap 1.6 eV
    ω0 = ωs[f0]
    for (a, b) in ((1, 1), (1, 2))
        from_real = -(2ω0 / π) * sum(real(kubo_S(res, a, b, f)) / (ωs[f]^2 - ω0^2)
                                     for f in eachindex(ωs) if f != f0) * dω
        @test imag(kubo_S(res, a, b, f0)) ≈ from_real rtol = 2e-3
    end
    from_imag = 2 / π * sum(ωs[f] * imag(kubo_A(res, 1, 2, f)) / (ωs[f]^2 - ω0^2)
                            for f in eachindex(ωs) if f != f0) * dω
    @test real(kubo_A(res, 1, 2, f0)) ≈ from_imag rtol = 2e-3
end

@testset "Spin Hall conductivity with conserved s_z: quantised, sign and unit" begin
    # Exact fact: H = H↑ ⊕ H↑* with Chern numbers ±1. The spin current is (ħ/2)(j↑ − j↓)/(−e),
    # so σ^{z}_{xy} = −(ħ/e)(σ↑_xy − σ↓_xy)/2 = −(ħ/e) σ↑_xy: one quantum e²/(h c) in the
    # documented unit (ħ/e)·S/cm, i.e. e/2π per layer.
    up = chern_model(MersenneTwister(3))
    tb = spinful_model(up)
    models = package_models(tb)
    quantum = 1e8 * E2_OVER_HBAR / (2π * 4.0)
    mesh = (24, 24, 1)                    # contains the time-reversal invariant points
    σup = anomalous_hall(package_models(up).berry; fermi_energy=0.0, kmesh=mesh)[3]
    @test σup ≈ quantum rtol = 1e-6
    for model in (models.qiao, models.ryoo)
        shc(; kw...) = shc_fermiscan(model; fermi_energies=[0.0], kmesh=mesh, adaptive=false,
                                     smr_width=1e-9, kw...)[1]
        @test shc() ≈ -σup rtol = 1e-10
        @test shc(; α=2, β=1) ≈ σup rtol = 1e-10              # antisymmetric in the plane
        @test abs(shc(; γ=1)) < 1e-9 * quantum
        @test shc_freqscan(model; freqs=[0.0], fermi_energy=0.0, kmesh=mesh, adaptive=false,
                           smr_width=1e-9)[1] ≈ -σup rtol = 1e-10
        # tetrahedron method: same integral, O(h²) interpolation error left at this mesh
        @test shc_tetra(model; kmesh=mesh, fermi_energies=[0.0])[1] ≈ -quantum rtol = 2e-3
    end
    # the default adaptive broadening enters the static denominators as g² + η²: with one
    # k-point along z the mesh spacing, and with it η, is large and the plateau is lost
    @test abs(shc_fermiscan(models.ryoo; fermi_energies=[0.0], kmesh=mesh)[1]) < 0.9 * quantum
end

@testset "Spin Hall conductivity of a generic metal: all components, both methods" begin
    # Brute force: Σ_{n occ, m empty} −2 Im[⟨n|{S_γ, v_α}/2|m⟩⟨m|v_β|n⟩]/(g² − (ω+iη)²) with
    # analytic velocity matrices; S_γ are random Hermitian operators (no spin symmetry),
    # prefactor (e²/ħV)/2 in (ħ/e)·S/cm.
    A = [3.1 0.4 0.2; 0.3 2.7 -0.5; -0.2 0.6 3.4]
    tb = random_model(MersenneTwister(5), 4; A, hop=1.0, onsite=[0.0, 0.5, 1.0, 1.5])
    models = package_models(tb)
    scale = 1e8 * E2_OVER_HBAR / WF.cell_volume(tb.lattice) / 2
    mesh, η, levels = (4, 4, 4), 0.05, [0.0, 0.8, 1.6]
    data = [band_data(tb, kf) for kf in mesh_points(mesh)]
    largest = 0.0
    for γ in 1:3, α in 1:3, β in 1:3
        ref = [scale * real(sum(spin_hall_sum(bd, μ, γ, α, β; η) for bd in data)) / length(data)
               for μ in levels]
        largest = max(largest, maximum(abs, ref))
        for model in (models.qiao, models.ryoo)
            @test shc_fermiscan(model; fermi_energies=levels, kmesh=mesh, γ, α, β,
                                adaptive=false, smr_width=η) ≈ ref atol = 1e-8
        end
    end
    @test largest > 100
    ωs = [0.0, 0.5, 2.0]
    ref = [scale * sum(spin_hall_sum(bd, 0.8, 3, 1, 2; η, ω) for bd in data) / length(data)
           for ω in ωs]
    @test shc_freqscan(models.ryoo; freqs=ωs, fermi_energy=0.8, kmesh=mesh, adaptive=false,
                       smr_width=η) ≈ ref atol = 1e-8
    # spin moment −Σ_occ ⟨σ⟩ (μ_B per cell)
    moment = spin_moment(models.spin; fermi_energy=0.8, kmesh=mesh).moment
    @test moment ≈ [-sum(sum(real(bd.S[i][n, n]) for n in 1:4 if bd.E[n] < 0.8; init=0.0)
                         for bd in data) / length(data) for i in 1:3] atol = 1e-10
end

@testset "Gyrotropic tensors against sums over states" begin
    # Fermi-surface integrals with the Gaussian δ(E − E_F) of width η (TAS17 Eqs. 2, 3, 12, B6):
    #   D_ab = ∫[dk] v_a Ω_b δ,  C_ab = (e/h) ∫[dk] v_a v_b δ,  K_ab = ∫[dk] v_a m_b δ,
    # m = (e/2ħ) Im⟨∂u|×(H − E)|∂u⟩ (orbital) and −μ_B σ (spin), [dk] = d³k/(2π)³.
    A = [3.1 0.4 0.2; 0.3 2.7 -0.5; -0.2 0.6 3.4]
    tb = random_model(MersenneTwister(5), 4; A, hop=1.0, onsite=[0.0, 0.5, 1.0, 1.5])
    models = package_models(tb)
    V = WF.cell_volume(tb.lattice)
    e, ħ, mₑ = WF.ELEM_CHARGE_SI, WF.HBAR_SI, WF.ELEC_MASS_SI
    mesh, η, levels, ωs = (6, 6, 6), 0.15, [0.3, 1.1], [0.0, 0.7]
    D, C, Korb, Kspin = (zeros(3, 3, 2) for _ in 1:4)
    Dω = zeros(3, 3, 2, 2)
    dos = zeros(2)
    for kf in mesh_points(mesh)
        bd = band_data(tb, kf)
        for n in 1:4, (f, μ) in enumerate(levels)
            δ = exp(-((bd.E[n] - μ) / η)^2) / (sqrt(π) * η)
            v = [real(bd.V[a][n, n]) for a in 1:3]
            dos[f] += δ
            D[:, :, f] .+= δ .* v * curvature(bd, n)'
            C[:, :, f] .+= δ .* v * v'
            Korb[:, :, f] .+= δ .* v * orbital_integrand(bd, n, bd.E[n])'
            Kspin[:, :, f] .+= δ .* v * [real(bd.S[a][n, n]) for a in 1:3]'
            for (iω, ω) in enumerate(ωs)          # Ω̃_n(ω): each pair weighted by g²/(g² − ω²)
                Ωω = [-2 * sum(imag(bd.V[a][n, m] * bd.V[b][m, n]) / (bd.E[m] - bd.E[n])^2 *
                               real((bd.E[m] - bd.E[n])^2 / ((bd.E[m] - bd.E[n])^2 - (ω + im * η)^2))
                               for m in 1:4 if m != n) for (a, b) in AXIAL]
                Dω[:, :, f, iω] .+= δ .* v * Ωω'
            end
        end
    end
    nk = prod(mesh)
    res = gyrotropic(models.morb; tasks=(:D0, :Dw, :C, :K, :dos), fermi_energies=levels,
                     freqs=ωs, kmesh=mesh, smr_width=η, spin=models.spin)
    @test res.D ≈ D ./ (nk * V) rtol = 1e-9
    @test res.Dw ≈ Dω ./ (nk * V) rtol = 1e-9
    @test res.dos ≈ dos ./ (nk * V) rtol = 1e-9
    @test res.C ≈ C .* (1e8 * e^2 / (2π * ħ * V * nk)) rtol = 1e-9
    @test res.K_orb ≈ Korb .* (e^2 / (2ħ * V * nk)) rtol = 1e-9
    @test res.K_spn ≈ Kspin .* (-1e20 * e * ħ / (2mₑ * V * nk)) rtol = 1e-9
    @test maximum(abs, res.D) > 0.05 && maximum(abs, res.K_orb) > 1e-6
end

@testset "Berry curvature dipole is traceless" begin
    # Exact fact: tr D = −∫[dk] Σ_n ∇f(E_n)·Ω_n = ∫[dk] Σ_n f ∇·Ω_n = 0 for a band without
    # degeneracies. With a smooth δ the mesh sum converges fast (8e-4 of |D| left here).
    A = [3.1 0.4 0.2; 0.3 2.7 -0.5; -0.2 0.6 3.4]
    tb = random_model(MersenneTwister(6), 3; A, hop=0.7, onsite=[0.0, 8.0, 15.0])
    res = gyrotropic(package_models(tb).berry; tasks=(:D0,), fermi_energies=[0.2],
                     kmesh=(16, 16, 16), smr_width=0.5)
    Dmat = res.D[:, :, 1]
    @test minimum(abs, diag(Dmat)) > 0.05 * norm(Dmat) > 1e-5
    @test abs(tr(Dmat)) < 2e-3 * norm(Dmat)
end

@testset "Natural optical activity against the finite-q Kubo response" begin
    # Independent route: ε_ab(q,ω) = ε_ab(ω) + i γ_abc q_c with ε = 1 + iσ/(ε₀ω) for fields
    # e^{i(q·r − ωt)} (TAS17 Eqs. A1, C5, C9). For a tight-binding model coupled by Peierls phases the
    # current vertex between k − q/2 and k + q/2 is (e/ħ) ∂_aH(k) up to O(q²). The Zeeman coupling
    # μ_B σ·B (electrons, g = 2) adds i(ħ²/2m) Σ_jc ε_jca q_c σ_j to ∂_aH. Hence
    #   γ_abc = (e²/ε₀)(i/ω²) ∂/∂q_c ⟨Σ_nm (f_n − f_m) M^a_mn* M^b_mn/(E_n(k−q/2) − E_m(k+q/2) + ω)⟩/V,
    # M^a_mn = ⟨u_m,k+q/2|vertex_a|u_n,k−q/2⟩; the q-derivative is a central difference. The
    # package returns the part antisymmetric in (a,b), TAS17 Eq. C12 (insulator, ω in the gap).
    tb = spin_orbit_model(([0.05, -0.08, 0.3], [-0.27, 0.11, 0.03]), [0.0, 8.0]; hop=0.15)
    mesh, μ, ω, δq = (12, 12, 12), 4.0, 2.0, 2e-3
    zeeman = 1e20 * WF.HBAR_SI^2 / (2 * WF.ELEC_MASS_SI * WF.ELEM_CHARGE_SI)            # eV·Å²
    ε(i, j, l) = (i - j) * (j - l) * (l - i) / 2
    function response(q, spin)
        return mesh_average(mesh) do kf
            k = tb.lattice.B * kf
            _, dH, _, S = bloch_matrices(tb, k)
            vertex = [dH[a] + spin * zeeman * im * sum(ε(j, c, a) * q[c] * S[j] for j in 1:3, c in 1:3)
                      for a in 1:3]
            lower = eigen(Hermitian(bloch_matrices(tb, k - q / 2)[1]))
            upper = eigen(Hermitian(bloch_matrices(tb, k + q / 2)[1]))
            M = [upper.vectors' * v * lower.vectors for v in vertex]
            out = zeros(ComplexF64, 3, 3)
            for n in 1:4, m in 1:4
                df = (n <= 2) - (m <= 2)
                df == 0 && continue
                weight = df / (lower.values[n] - upper.values[m] + ω)
                out .+= weight .* [conj(M[a][m, n]) * M[b][m, n] for a in 1:3, b in 1:3]
            end
            out
        end
    end
    scale = 1e10 * WF.ELEM_CHARGE_SI / (WF.cell_volume(tb.lattice) * WF.EPS0_SI)     # Å
    function finite_q(spin)
        γ = zeros(ComplexF64, 3, 3, 3)
        for c in 1:3
            q = SVector{3,Float64}(ntuple(i -> i == c ? δq : 0.0, 3))
            γ[:, :, c] = scale * im / ω^2 .* (response(q, spin) - response(-q, spin)) ./ (2δq)
        end
        return [(γ[a, b, c] - γ[b, a, c]) / 2 for (a, b) in AXIAL, c in 1:3]
    end
    orbital = finite_q(false)
    spin = finite_q(true) - orbital
    @test maximum(abs, imag.(orbital)) < 1e-12
    models = package_models(tb)
    levels = [band_data(tb, kf).E for kf in mesh_points((6, 6, 6))]
    @test minimum(E -> E[3] - E[2], levels) > 1.2ω && all(E -> E[2] < μ < E[3], levels)
    res = gyrotropic(models.berry; tasks=(:NOA,), fermi_energies=[μ], freqs=[ω], kmesh=mesh,
                     smr_width=1e-9, spin=models.spin)
    @test res.NOA_orb[:, :, 1, 1] ≈ real.(orbital) atol = 1e-3 * maximum(abs, orbital)
    @test res.NOA_spn[:, :, 1, 1] ≈ real.(spin) atol = 3e-3 * maximum(abs, spin)
    @test maximum(abs, spin) > 0.05 * maximum(abs, orbital)
end

@testset "Tetrahedron weights against closed forms" begin
    # ∫_T λ_i g(Δ) d³k/|det t| for linear Δ. References: Gauss–Legendre quadrature where the
    # integrand is regular; for δ(Δ) the triangle cut out by the plane Δ = 0 (one corner on
    # one side) and the exact energy moments; for PV 1/Δ the Hilbert transform of the δ
    # weights (cubic polynomials between corner energies); 1/Δ² as its energy derivative.
    function gauss_legendre(n)
        F = eigen(SymTridiagonal(zeros(n), [k / sqrt(4k^2 - 1) for k in 1:n-1]))
        return (F.values .+ 1) ./ 2, F.vectors[1, :] .^ 2
    end
    x30, w30 = gauss_legendre(30)
    x8, w8 = gauss_legendre(8)
    function simplex_integral(f, x, w)            # Duffy map of the unit cube
        return sum(wu * wv * wt * (1 - u)^2 * (1 - v) *
                   f(SVector(1 - u - (1 - u) * v - (1 - u) * (1 - v) * t, u, (1 - u) * v,
                             (1 - u) * (1 - v) * t))
                   for (u, wu) in zip(x, w), (v, wv) in zip(x, w), (t, wt) in zip(x, w))
    end
    weights(K, Δ) = WF.tetra_weights(K, SVector{4,Float64}(Δ))
    rng = MersenneTwister(7)
    PV, FP, DK = WF.PrincipalValueKernel(), WF.InverseSquareKernel(), WF.DeltaKernel()
    for trial in 1:8                              # Δ > 0: spread-out, clustered, repeated nodes
        Δ = 0.3 .+ rand(rng, 4) .* (trial <= 4 ? 2.0 : 0.05)
        trial == 2 && (Δ[2] = Δ[1])
        trial == 3 && (Δ[2] = Δ[3] = Δ[1])
        trial == 4 && (Δ .= Δ[1])
        for (K, g) in ((PV, x -> 1 / x), (FP, x -> 1 / x^2), (WF.UnitKernel(), x -> 1.0))
            ref = [simplex_integral(λ -> λ[i] * g(dot(λ, Δ)), x30, w30) for i in 1:4]
            @test weights(K, Δ) ≈ ref rtol = 1e-9
        end
    end
    for trial in 1:6
        e = sort(randn(rng, 4))
        # one corner below the level: triangle with corners on the edges 1–j at t_j
        level = e[1] + (0.1 + 0.8 * rand(rng)) * (e[2] - e[1])
        area = (level - e[1])^2 / (2 * (e[2] - e[1]) * (e[3] - e[1]) * (e[4] - e[1]))
        t = [(level - e[1]) / (e[j] - e[1]) for j in 2:4]
        ref = area .* [1 - sum(t) / 3, t[1] / 3, t[2] / 3, t[3] / 3]
        p = randperm(rng, 4)
        @test weights(DK, (e .- level)[p]) ≈ ref[p] rtol = 1e-9
        @test weights(DK, -(e .- level)[p]) ≈ ref[p] rtol = 1e-9          # three corners below
        # every level: ∫dE E^q ∫_T λ_i δ(Δ − E) = ∫_T λ_i Δ^q
        for q in 0:3
            moment = sum(w * (e[s+1] - e[s]) * (e[s] + x * (e[s+1] - e[s]))^q .*
                         weights(DK, e .- (e[s] + x * (e[s+1] - e[s])))
                         for s in 1:3 for (x, w) in zip(x8, w8))
            @test moment ≈ [simplex_integral(λ -> λ[i] * dot(λ, e)^q, x8, w8) for i in 1:4] atol = 1e-12
        end
        # sign change of Δ: PV∫_T λ_i/(Δ − E) = PV∫ dE' w^δ_i(E')/(E' − E)
        E = e[1] + (0.05 + 0.9 * rand(rng)) * (e[4] - e[1])
        hilbert = zeros(4)
        for s in 1:3
            lo, hi = e[s], e[s+1]
            nodes = lo .+ (hi - lo) .* (0.1, 0.35, 0.65, 0.9)
            values = [weights(DK, e .- node) for node in nodes]
            cubic(y) = sum(values[i] * prod((y - nodes[j]) / (nodes[i] - nodes[j]) for j in 1:4 if j != i)
                           for i in 1:4)
            hilbert .+= sum(w * (hi - lo) .* (cubic(lo + x * (hi - lo)) .- cubic(E)) ./
                            (lo + x * (hi - lo) - E) for (x, w) in zip(x8, w8))
            hilbert .+= cubic(E) .* log(abs((hi - E) / (lo - E)))
        end
        @test weights(PV, e .- E) ≈ hilbert rtol = 1e-9
        h = 1e-3                                   # 1/Δ² (finite part) = d/dE PV 1/(Δ − E)
        derivative = (8 .* (weights(PV, e .- (E + h)) - weights(PV, e .- (E - h))) -
                      (weights(PV, e .- (E + 2h)) - weights(PV, e .- (E - 2h)))) ./ 12h
        @test weights(FP, e .- E) ≈ derivative rtol = 1e-6
        # occupied fraction of the tetrahedron for 1, 2 and 3 corners below the level
        level = e[1] + rand(rng) * (e[4] - e[1])
        fraction = (
            (level - e[1])^3 / ((e[2] - e[1]) * (e[3] - e[1]) * (e[4] - e[1])),
            ((e[2] - e[1])^2 + 3 * (e[2] - e[1]) * (level - e[2]) + 3 * (level - e[2])^2 -
             ((e[3] - e[1]) + (e[4] - e[2])) / ((e[3] - e[2]) * (e[4] - e[2])) * (level - e[2])^3) /
            ((e[3] - e[1]) * (e[4] - e[1])),
            1 - (e[4] - level)^3 / ((e[4] - e[1]) * (e[4] - e[2]) * (e[4] - e[3])))[count(<(level), e)]
        F = randn(rng, 4)
        for variant in 1:2
            n, pieces = WF.cut_below(SVector{4}(e[p]), level; variant)
            @test sum(abs(det(pieces[q])) for q in 1:n) ≈ fraction rtol = 1e-10
            # partially occupied tetrahedron: below + above = whole, for a linear integrand
            m, above = WF.cut_below(-SVector{4}(e[p]), -level; variant, inclusive=true)
            parts = sum(abs(det(pieces[q])) * sum(pieces[q]' * F) for q in 1:n) +
                    sum(abs(det(above[q])) * sum(above[q]' * F) for q in 1:m)
            @test parts ≈ sum(F) rtol = 1e-10
        end
    end
end

@testset "Tetrahedron spin Hall conductivity: Kramers–Kronig and direct sum" begin
    # Exact for the tetrahedron interpolant at any mesh: Re σ(ω₀) = (2/π) PV∫ ω Im σ(ω)/(ω² − ω₀²) dω
    # links the δ weights to the principal-value and 1/Δ² weights through the whole pipeline
    # (cuts at the Fermi level included). Midpoint rule in ω: the Im part is piecewise smooth.
    A = [3.1 0.4 0.2; 0.3 2.7 -0.5; -0.2 0.6 3.4]
    tb = random_model(MersenneTwister(8), 3; A, hop=0.45, onsite=[0.0, 1.2, 2.4])
    model = package_models(tb).ryoo
    μ, mesh = 0.3, (8, 8, 8)
    ωs = collect(0.01:0.02:6.5)
    absorptive = imag.(shc_tetra(model; kmesh=mesh, freqs=ωs, fermi_energy=μ))
    for ω0 in (0.0, 8.0)                      # static limit and above all transitions
        direct = real(shc_tetra(model; kmesh=mesh, freqs=[ω0], fermi_energy=μ)[1])
        @test 2 / π * sum(ωs .* absorptive ./ (ωs .^ 2 .- ω0^2)) * 0.02 ≈ direct rtol = 5e-3
    end
    @test shc_tetra(model; kmesh=mesh, fermi_energies=[μ])[1] ≈
          real(shc_tetra(model; kmesh=mesh, freqs=[0.0], fermi_energy=μ)[1]) rtol = 1e-12
    # against the plain sum without broadening on a much finer mesh (a metal: slow convergence,
    # and the random model, so the size of the result, depends on the Julia version)
    dense = shc_fermiscan(model; fermi_energies=[μ], kmesh=(40, 40, 40), adaptive=false,
                          smr_width=1e-6)[1]
    @test shc_tetra(model; kmesh=(18, 18, 18), fermi_energies=[μ])[1] ≈ dense atol = 1.2
end

@testset "Path and slice quantities; symmetry reduction" begin
    tb = spinful_model(chern_model(MersenneTwister(3)))
    models = package_models(tb)
    μ, η = 0.0, 0.03
    reference(kf) = (bd = band_data(tb, kf); occupied = findall(<(μ), bd.E);
                     (; bd.E, curv=-sum(curvature(bd, n) for n in occupied),
                      morb=sum(orbital_integrand(bd, n, μ) for n in occupied) / 2,
                      shc=real(spin_hall_sum(bd, μ, 3, 1, 2; η))))
    # documented conventions: curv = −ΣΩ, morb = +Im⟨∂u|×(H + E − 2μ)|∂u⟩/2, shc = Σ_occ Ω^spin
    segments = [(SVector(0.1, 0.2, 0.0), SVector(0.4, 0.3, 0.0))]
    path = kpath(models.morb; segments, num_points=4, tasks=(:bands, :curv, :morb), fermi_energy=μ)
    path_shc = kpath(models.ryoo; segments, num_points=4, tasks=(:shc,), fermi_energy=μ, smr_width=η)
    slice = kslice(models.morb; corner=[0.1, 0.0, 0.0], b1=[0.5, 0.1, 0.0], b2=[0.0, 0.7, 0.0],
                   mesh=(2, 2), fermi_energy=μ, tasks=(:bands, :curv, :morb))
    slice_shc = kslice(models.qiao; corner=[0.1, 0.0, 0.0], b1=[0.5, 0.1, 0.0], b2=[0.0, 0.7, 0.0],
                       mesh=(2, 2), fermi_energy=μ, tasks=(:shc,), smr_width=η)
    path_curv = kpath(models.berry; segments, num_points=4, tasks=(:curv,), fermi_energy=μ,
                      curv_unit=:bohr2)
    @test path_curv.curv ≈ path.curv ./ WF.BOHR^2 rtol = 1e-12
    @test kslice(models.berry; corner=[0.1, 0.0, 0.0], b1=[0.5, 0.1, 0.0], b2=[0.0, 0.7, 0.0],
                 mesh=(2, 2), fermi_energy=μ, tasks=(:curv,)).curv ≈ slice.curv rtol = 1e-12
    for (out, shc) in ((path, path_shc), (slice, slice_shc)), (p, kf) in enumerate(out.kpts)
        ref = reference(kf)
        @test out.bands[:, p] ≈ ref.E atol = 1e-10
        @test out.curv[:, p] ≈ ref.curv atol = 1e-9
        @test out.morb[:, p] ≈ ref.morb atol = 1e-9
        @test shc.shc[p] ≈ ref.shc rtol = 1e-9
    end
    @test path.xvals[end] ≈ norm(tb.lattice.B * (segments[1][2] - segments[1][1])) rtol = 1e-12
    # in-plane coordinates of k itself: x along b1, and distances are those of reciprocal space
    @test slice.coords[2][1] - slice.coords[1][1] ≈
          norm(tb.lattice.B * (slice.kpts[2] - slice.kpts[1])) rtol = 1e-12
    @test slice.coords[1][1] ≈
          dot(tb.lattice.B * slice.kpts[1], normalize(tb.lattice.B * SVector(0.5, 0.1, 0.0))) rtol = 1e-12

    # Symmetry reduction. Orbitals at the origin with angular momenta 0, 1, 2 about z and
    # H(gR) = D(g) H(R) D(g)† for the fourfold rotations: the curvature is a pseudovector
    # field, and the sum over the irreducible wedge must equal the full sum.
    A = [3.0 0 0; 0 3.0 0; 0 0 4.2]
    base = random_model(MersenneTwister(11), 3; A, hop=0.8, onsite=[0.0, 0.6, 1.2])
    index = Dict(R => n for (n, R) in enumerate(base.Rs))
    Dg = Diagonal(ComplexF64[1, im, -1])
    H = zero(base.H)
    for (ir, R) in enumerate(base.Rs)
        Rg, D = R, Diagonal(ComplexF64[1, 1, 1])
        for _ in 1:4
            H[:, :, ir] .+= D' * base.H[:, :, index[Rg]] * D ./ 4
            Rg, D = (-Rg[2], Rg[1], Rg[3]), Dg * D
        end
    end
    symmetric = TightBinding(base.lattice, [zero(SVector{3,Float64}) for _ in 1:3], base.Rs, H, base.S)
    berry = package_models(symmetric).berry
    rotations = [SMatrix{3,3,Float64}([c -s 0; s c 0; 0 0 1]) for (c, s) in ((1, 0), (0, 1), (-1, 0), (0, -1))]
    group = SymmetryOps(rotations, [zero(SVector{3,Float64}) for _ in rotations])
    kf = SVector(0.11, 0.23, 0.31)
    @test berry_curvature_k(berry, SVector(-kf[2], kf[1], kf[3]), 0.3) ≈
          rotations[2] * berry_curvature_k(berry, kf, 0.3) rtol = 1e-10
    full = anomalous_hall(berry; fermi_energy=0.3, kmesh=(8, 8, 6))
    reduced, (nirr, nfull) = anomalous_hall_sym(berry, group; fermi_energy=0.3, kmesh=(8, 8, 6))
    @test abs(full[3]) > 100
    @test reduced ≈ full atol = 1e-9
    @test (nirr, nfull) == (108, 384)
    # a mesh that the rotations do not map onto itself cannot be reduced: refused, where the
    # images used to be rounded to the nearest mesh point (−1517.7 instead of −991.2 S/cm here)
    @test_throws ErrorException anomalous_hall_sym(berry, group; fermi_energy=0.3, kmesh=(8, 6, 6))
    # of the 48 cubic operations only these four leave the pseudovector field invariant
    @test nsym(WF._pseudovector_subgroup(berry, cubic_point_group(), (4, 4, 4), 0.3)) == 4
end

@testset "Operators from .spn, .uHu, .sHu, .sIu files against the exact ones" begin
    # Exact fact: if the bands span the whole orbital space, the Wannier functions are the point-like
    # orbitals and every operator is known in closed form (`package_models`). The operators
    # assembled from files differ only by the finite difference in b, an error of O(1/N²).
    tb = spin_orbit_model(([0.05, -0.08, 0.1], [-0.07, 0.11, 0.03]), [0.0, 1.0])
    exact = package_models(tb)
    levels, mesh = [0.0, 0.4, 0.8, 1.2], (5, 5, 5)
    spin_hall(m, (γ, α, β)) = shc_fermiscan(m; fermi_energies=levels, kmesh=mesh, γ, α, β,
                                            adaptive=false, smr_width=0.1)
    components = ((1, 2, 3), (2, 1, 3), (3, 1, 2))      # every spin direction has its own operators
    moment(m) = reduce(hcat, [orbital_magnetisation(m; fermi_energy=μ, kmesh=mesh) for μ in levels])
    deviations = map((4, 6)) do N
        seed = write_ab_initio(joinpath(mktempdir(), "X"), tb, (N, N, N); nb=4, nw=4,
                               keywords="use_ws_distance = true")
        models = (ShcModel(seed), ShcRyooModel(seed), ShcRyooModel(seed; transl_inv_full=true))
        dev = Dict{Any,Float64}()
        for (n, m) in enumerate(models), c in components
            ref = spin_hall(exact.ryoo, c)
            dev[(n, c)] = maximum(abs, spin_hall(m, c) - ref) / maximum(abs, ref)
        end
        for full in (false, true)
            dev[(:morb, full)] = maximum(abs, moment(MorbModel(seed; transl_inv_full=full)) - moment(exact.morb))
        end
        S = SpinModel(seed)
        @test spin_moment(S; fermi_energy=0.4, kmesh=mesh).moment ≈
              spin_moment(exact.spin; fermi_energy=0.4, kmesh=mesh).moment atol = 1e-10
        dev
    end
    for (key, coarse) in deviations[1]
        # the translation-invariant scheme has a larger error of the same order
        invariant = key[1] == 3 || key == (:morb, true)
        @test deviations[2][key] < (invariant ? 0.1 : 0.01)
        @test 1.8 < coarse / deviations[2][key] < 3.0                 # (6/4)² = 2.25
    end
end

@testset "Operators of a disentangled subspace: spin parts, leak term, postw90 driver" begin
    # Here the Wannier functions span part of the bands only, so σH is not σ times H inside the
    # Wannier space, and the leak term of the Qiao method counts. Reference: postw90.x 4.0.4 run on these
    # files. The driver must give what the functions give (spin parts of K and NOA included).
    tb = spin_orbit_model(([0.1, -0.2, 0.25], [-0.2, 0.15, 0.05], [0.3, 0.1, -0.1], [-0.1, -0.3, 0.2]),
                          [0.0, 0.6, 3.0, 5.0])
    seed = write_ab_initio(joinpath(mktempdir(), "X"), tb, (4, 4, 4); nb=6, nw=4, keywords="""
        use_ws_distance = false
        fermi_energy = 0.6
        berry = true
        berry_task = sc-shc
        berry_kmesh = 6 6 6
        kubo_freq_max = 2.0
        kubo_freq_step = 0.5
        kubo_adpt_smr = false
        kubo_smr_fixed_en_width = 0.1
        shc_method = qiao
        shc_gamma = 2
        shc_alpha = 1
        shc_beta = 3
        gyrotropic = true
        gyrotropic_task = -K-NOA-spin
        gyrotropic_kmesh = 6 6 6
        gyrotropic_freq_max = 0.2
        gyrotropic_freq_step = 0.1
        gyrotropic_smr_fixed_en_width = 0.1
        """)
    postw90_main(seed; verbose=false)
    numbers(name) = [parse.(Float64, split(l)) for l in readlines(seed * name)
                     if !isempty(strip(l)) && !startswith(strip(l), "#")]
    @test numbers("-shc-fermiscan.dat")[1][3] ≈ 59.829468 rtol = 1e-6
    @test [row[2] for row in numbers("-sc_xyz.dat")[2:end]] ≈
          [0.76116507e-5, -0.14935249e-4, 0.89871650e-5, 0.28044163e-5] rtol = 1e-6
    @test numbers("-gyrotropic-K_spin.dat")[1][3:end] ≈
          [0.411926e-5, -0.215693e-5, -0.570297e-5, -0.329323e-5, 0.421101e-5, -0.135608e-5,
           -0.120506e-5, 0.334176e-5, -0.200142e-5] rtol = 1e-5
    @test numbers("-gyrotropic-NOA_orb.dat")[2][3:end] ≈
          [3.47192, -9.01999, -13.1742, -34.4236, -6.20109, 13.8794, 18.8089, 4.30792, -5.79377] rtol = 1e-5
    # The spin part of NOA has no such reference (postw90.x leaves out half of the spin matrix), but the
    # test against the finite-q response above.
    res = gyrotropic(MorbModel(seed); tasks=(:NOA,), fermi_energies=[0.6],
                     freqs=[0.1], kmesh=(6, 6, 6), smr_width=0.1, spin=SpinModel(seed))
    @test numbers("-gyrotropic-NOA_spin.dat")[2][5] ≈ res.NOA_spn[3, 3, 1, 1] rtol = 1e-5
    @test abs(res.NOA_spn[3, 3, 1, 1]) > 1e-3
end

end # module
