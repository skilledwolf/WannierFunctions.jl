# Physics checks of the nonlinear optical responses, Boltzmann transport, DOS, k·p expansion and
# band velocities that do not rely on stored output of other codes: closed forms in SI units,
# exact identities, and brute-force evaluations by a different route (finite differences of
# eigenvectors in a parallel-transport gauge, direct k-sums) on random tight-binding models with
# position matrix elements and no symmetry. Each testset names the fact it uses.

module PhysicsNonlinearTransport

using Test
using LinearAlgebra
using StaticArrays
using Random
using WannierFunctions

const WF = WannierFunctions

# CODATA 2006, typed in independently of src/constants.jl
const e_SI = 1.602176487e-19      # C
const ħ_SI = 1.054571628e-34      # J s
const kB_SI = 1.3806504e-23       # J/K

const CELLS = vec([(i, j, k) for i in -1:1, j in -1:1, k in -1:1])
const HOME = findfirst(==((0, 0, 0)), CELLS)
const TRICLINIC = Lattice([3.1 0.4 0.2; 0.0 2.7 0.5; 0.3 0.0 3.4])

cell_index(cells, R) = findfirst(==(R), cells)

tb(lattice, Hr, Ar; cells = CELLS) =
    BerryModel(lattice, cells, ones(Int, length(cells)),
               [lattice.A * SVector{3,Float64}(R) for R in cells], Hr, Ar)

"Random model on the 27 nearest cells with H(−R) = H(R)† and r(−R) = r(R)†."
function random_model(rng, nw; T = ComplexF64, hop = 0.4, pos = 0.2, onsite = zeros(nw),
                      lattice = TRICLINIC)
    Hr = zeros(ComplexF64, nw, nw, 27)
    Ar = zeros(ComplexF64, nw, nw, 27, 3)
    for (n, R) in enumerate(CELLS)
        m = cell_index(CELLS, .-R)
        m < n && continue
        h = hop .* randn(rng, T, nw, nw)
        a = [pos .* randn(rng, T, nw, nw) for _ in 1:3]
        if m == n
            h = (h + h') / 2 + Diagonal(onsite)
            a = [(x + x') / 2 for x in a]
        end
        Hr[:, :, n], Hr[:, :, m] = h, h'
        for c in 1:3
            Ar[:, :, n, c], Ar[:, :, m, c] = a[c], a[c]'
        end
    end
    return tb(lattice, Hr, Ar)
end

"Nearest-neighbour chain along x: ε(k) = −2t cos(k a)."
function chain(t, a; b = 4.0, c = 5.0)
    Hr = zeros(ComplexF64, 1, 1, 27)
    Hr[1, 1, cell_index(CELLS, (1, 0, 0))] = Hr[1, 1, cell_index(CELLS, (-1, 0, 0))] = -t
    return tb(Lattice(Diagonal([a, b, c])), Hr, zeros(ComplexF64, 1, 1, 27, 3))
end

"Wannier-gauge H(k) and A_c(k) at a Cartesian k (Å⁻¹), by a plain sum over R."
function wannier_gauge(bm, k)
    nw = size(bm.Hr, 1)
    H = zeros(ComplexF64, nw, nw)
    A = [zeros(ComplexF64, nw, nw) for _ in 1:3]
    for (n, R) in enumerate(bm.irvec)
        phase = cis(dot(k, bm.lattice.A * SVector{3,Float64}(R))) / bm.ndegen[n]
        H .+= phase .* bm.Hr[:, :, n]
        for c in 1:3
            A[c] .+= phase .* bm.Ar[:, :, n, c]
        end
    end
    return Hermitian((H + H') / 2), A
end

unit_vector(c, δ) = SVector(ntuple(i -> i == c ? δ : 0.0, 3))
gauss(x, w) = exp(-(x / w)^2) / (w * sqrt(π))
diagonal_positions(bm) = [real(bm.Ar[i, i, cell_index(bm.irvec, (0, 0, 0)), c])
                          for c in 1:3, i in 1:size(bm.Hr, 1)]
relative(x, ref) = maximum(abs, x .- ref) / maximum(abs, ref)

"Image of a model under inversion about the origin: H(R) → H(−R), r(R) → −r(−R)."
function inverted(bm)
    Hr, Ar = similar(bm.Hr), similar(bm.Ar)
    for (n, R) in enumerate(bm.irvec)
        m = cell_index(bm.irvec, .-R)
        Hr[:, :, n] = bm.Hr[:, :, m]
        Ar[:, :, n, :] = -bm.Ar[:, :, m, :]
    end
    return tb(bm.lattice, Hr, Ar; cells = bm.irvec)
end

"The same model in the Wannier basis rotated by the constant unitary W."
function rotated(bm, W)
    Hr, Ar = similar(bm.Hr), similar(bm.Ar)
    for n in axes(Hr, 3)
        Hr[:, :, n] = W' * bm.Hr[:, :, n] * W
        for c in 1:3
            Ar[:, :, n, c] = W' * bm.Ar[:, :, n, c] * W
        end
    end
    return tb(bm.lattice, Hr, Ar; cells = bm.irvec)
end

"The same model with the origin moved by −d: every Wannier centre is shifted by d."
function shifted_origin(bm, d)
    Ar = copy(bm.Ar)
    for c in 1:3, i in axes(Ar, 1)
        Ar[i, i, cell_index(bm.irvec, (0, 0, 0)), c] += d[c]
    end
    return tb(bm.lattice, bm.Hr, Ar; cells = bm.irvec)
end

"The same model with Wannier function j assigned to the cell `shifts[j]` instead of the home cell."
function other_cell_choice(bm, shifts)
    nw = size(bm.Hr, 1)
    cells = vec([(i, j, k) for i in -3:3, j in -3:3, k in -3:3])
    Hr = zeros(ComplexF64, nw, nw, length(cells))
    Ar = zeros(ComplexF64, nw, nw, length(cells), 3)
    for (n, R) in enumerate(cells), i in 1:nw, j in 1:nw
        m = cell_index(bm.irvec, R .+ shifts[j] .- shifts[i])
        m === nothing && continue
        Hr[i, j, n] = bm.Hr[i, j, m]
        Ar[i, j, n, :] = bm.Ar[i, j, m, :]
        if i == j && R == (0, 0, 0)
            Ar[i, i, n, :] += bm.lattice.A * SVector{3,Float64}(shifts[i])
        end
    end
    return tb(bm.lattice, Hr, Ar; cells = cells)
end

# ---------------------------------------------------------------------------------------------
# Shift current
# ---------------------------------------------------------------------------------------------

# Eigenvectors near a reference point k₀ in the gauge in which the Berry connection of every
# band vanishes at k₀: arg⟨u_n(k₀)|u_n(k)⟩ = (k − k₀)·Ā_nn(k₀). There the generalised derivative
# r^{c;a}_nm = ∂_a r^c_nm − i(A^a_nn − A^a_mm) r^c_nm is the plain derivative of r^c_nm.
struct TransportGauge
    k::SVector{3,Float64}
    U::Matrix{ComplexF64}
    centre::Matrix{Float64}        # Ā_nn(k₀), [c, n]
end

function TransportGauge(bm, k)
    H, A = wannier_gauge(bm, k)
    U = eigvecs(H)
    return TransportGauge(k, U, [real(U[:, n]' * A[c] * U[:, n]) for c in 1:3, n in axes(U, 2)])
end

function eigenvectors(bm, gauge::TransportGauge, k)
    H, A = wannier_gauge(bm, k)
    U = Matrix(eigvecs(H))
    for n in axes(U, 2)
        overlap = gauge.U[:, n]' * U[:, n]
        U[:, n] .*= cis(dot(k - gauge.k, gauge.centre[:, n])) * conj(overlap) / abs(overlap)
    end
    return U, A
end

"r_c = U†A_cU + i U†∂_cU at k, the derivative by central differences."
function position_matrix(bm, gauge, k, c, δ)
    U, A = eigenvectors(bm, gauge, k)
    Uplus, _ = eigenvectors(bm, gauge, k + unit_vector(c, δ))
    Uminus, _ = eigenvectors(bm, gauge, k - unit_vector(c, δ))
    return U' * A[c] * U + im * U' * (Uplus - Uminus) / (2δ)
end

# σ_abc = (π e³/4ħ²) ∫d³k/(2π)³ Σ_nm f_nm Im[r^b_mn r^{c;a}_nm + r^c_mn r^{b;a}_nm]
#         × [δ(ω_mn − ω) + δ(ω_nm − ω)]     (Sipe & Shkrebtii 2000; IATS18 Eq. 8), with e > 0.
function shift_current_by_differences(bm; fermi_energy, freqs, kmesh, width, δ = 4e-4)
    σ = zeros(3, 3, 3, length(freqs))
    for i in 0:kmesh[1]-1, j in 0:kmesh[2]-1, l in 0:kmesh[3]-1
        k = bm.lattice.B * SVector(i / kmesh[1], j / kmesh[2], l / kmesh[3])
        gauge = TransportGauge(bm, k)
        E = eigvals(wannier_gauge(bm, k)[1])
        r = [position_matrix(bm, gauge, k, c, δ) for c in 1:3]
        dr = [(position_matrix(bm, gauge, k + unit_vector(a, δ), c, δ) -
               position_matrix(bm, gauge, k - unit_vector(a, δ), c, δ)) / (2δ)
              for c in 1:3, a in 1:3]
        for n in eachindex(E), m in eachindex(E)
            f = (E[n] < fermi_energy) - (E[m] < fermi_energy)
            (n == m || f == 0) && continue
            for (iω, ω) in enumerate(freqs), a in 1:3, b in 1:3, c in 1:3
                σ[a, b, c, iω] += f * (gauss(E[m] - E[n] - ω, width) + gauss(E[n] - E[m] - ω, width)) *
                                  imag(r[b][m, n] * dr[c, a][n, m] + r[c][m, n] * dr[b, a][n, m])
            end
        end
    end
    volume = abs(det(bm.lattice.A))
    # δ(ω) = ħ δ(E) and energies in eV: a factor ħ/e
    return σ .* (π * e_SI^3 / (4 * ħ_SI^2) * (ħ_SI / e_SI) / (volume * prod(kmesh)))
end

packed(σ) = [σ[a, WF.ALPHA_SC[bc], WF.BETA_SC[bc], iω] for a in 1:3, bc in 1:6, iω in axes(σ, 4)]

@testset "shift current: two localised orbitals (prefactor and sign in SI units)" begin
    # Orbitals at x₁ < x₂ with energies 0 and Δ, dipole element ρ, no hopping. Fermi's golden
    # rule gives the rate 2π|eE(ω)ρ|²δ(Δ − ħω)/ħ per cell, and each transition moves one
    # electron by d = x₂ − x₁: j_x = −|e| d × rate/V = 2σ_xxx|E(ω)|², σ_xxx = −π|e|³dρ²δ(Δ − ħω)/(ħV).
    # The package returns the formula with e = +|e| (documented), i.e. the opposite sign.
    lattice = Lattice([4.0 0.3 0.0; 0.0 5.0 0.2; 0.1 0.0 6.0])
    x1, x2, ρ, Δ, width = 0.3, 1.5, 0.7, 2.0, 0.1
    Hr = zeros(ComplexF64, 2, 2, 27)
    Ar = zeros(ComplexF64, 2, 2, 27, 3)
    Hr[:, :, HOME] = [0 0; 0 Δ]
    Ar[:, :, HOME, 1] = [x1 ρ; ρ x2]
    freqs = [1.9, 2.0, 2.05]
    for phase_conv in (1, 2)
        σ = shift_current(tb(lattice, Hr, Ar), [x1 x2; 0 0; 0 0]; fermi_energy = 1.0, freqs,
                          kmesh = (2, 2, 2), adaptive = false, smr_width = width, phase_conv).sc
        # δ(Δ − ħω) in 1/J is the Gaussian in 1/eV divided by e; ρ²d/V in 1/m... is 1 (Å³/Å³)
        electrons = [-π * e_SI^2 / ħ_SI * (x2 - x1) * ρ^2 * gauss(ω - Δ, width) / abs(det(lattice.A))
                     for ω in freqs]
        @test σ[1, 1, :] ≈ -electrons rtol = 1e-12
        @test all(iszero, σ[2:3, :, :]) && all(iszero, σ[1, 2:6, :])
    end
    # a width of zero is refused instead of giving σ = 0
    @test_throws ErrorException shift_current(tb(lattice, Hr, Ar), zeros(3, 2); fermi_energy = 1.0,
                                              freqs, kmesh = (2, 2, 2), adaptive = false)
end

@testset "shift current: covariant derivative by finite differences" begin
    # Independent route: r_nm and its generalised derivative from finite differences of the
    # eigenvectors in a parallel-transport gauge, instead of the sum over states with ∂²H.
    bm = random_model(MersenneTwister(1), 3; onsite = [-2.0, 0.0, 2.5])
    freqs = [1.0, 2.0, 3.0, 4.5]
    kw = (; fermi_energy = -1.0, freqs, kmesh = (3, 3, 3))
    # central differences with steps δ and 2δ, extrapolated to δ → 0 (error δ⁴)
    differences(δ) = packed(shift_current_by_differences(bm; kw..., width = 0.3, δ))
    reference = (4 * differences(4e-4) - differences(8e-4)) / 3
    for phase_conv in (1, 2), eta_corr in (false, true)
        σ = shift_current(bm, diagonal_positions(bm); kw..., adaptive = false, smr_width = 0.3,
                          w_thr = 100.0, sc_eta = 1e-8, phase_conv, eta_corr).sc
        @test relative(σ, reference) < 1e-7
    end
end

@testset "shift current: gauge, origin, cell and inversion" begin
    rng = MersenneTwister(7)
    bm = random_model(rng, 3; onsite = [-2.0, 0.0, 2.5])
    kw = (; fermi_energy = -1.0, freqs = [1.0, 2.0, 3.0, 4.5], kmesh = (4, 4, 4),
          adaptive = false, smr_width = 0.3)
    sc(model; centres = diagonal_positions(model), options...) =
        shift_current(model, centres; kw..., options...).sc
    σ = sc(bm)
    @test maximum(abs, σ) > 1e-6
    # The two Bloch-sum conventions differ by the k-dependent diagonal gauge e^{ik·τ}: an exact
    # symmetry at any η with the correction of PRB 103, 247101, whatever τ is used.
    @test relative(sc(bm; phase_conv = 2), σ) < 1e-12
    @test relative(sc(bm; centres = randn(rng, 3, 3)), σ) < 1e-12
    # ... and broken at finite η without it (the point of that paper)
    without = relative(sc(bm; phase_conv = 2, eta_corr = false, sc_eta = 0.3),
                       sc(bm; eta_corr = false, sc_eta = 0.3))
    @test 1e-5 < without < 1e-2
    @test relative(sc(bm; phase_conv = 2, sc_eta = 0.3), sc(bm; sc_eta = 0.3)) < 1e-12
    # constant unitary rotation of the Wannier functions
    W = Matrix(qr(randn(rng, ComplexF64, 3, 3)).Q)
    @test relative(sc(rotated(bm, W); phase_conv = 2), σ) < 1e-11
    @test relative(sc(rotated(bm, W)), σ) < 1e-11
    # choice of origin and of the home cell of each Wannier function
    @test relative(sc(shifted_origin(bm, [0.7, -1.3, 2.1])), σ) < 1e-11
    moved = other_cell_choice(bm, [(0, 0, 0), (1, 0, -1), (-1, 1, 0)])
    @test relative(sc(moved), σ) < 1e-11
    @test relative(sc(moved; phase_conv = 2), σ) < 1e-11
    # a polar tensor of rank three: odd under inversion, zero with inversion symmetry
    mirror = inverted(bm)
    @test relative(sc(mirror), -σ) < 1e-11
    symmetric = tb(bm.lattice, (bm.Hr + mirror.Hr) / 2, (bm.Ar + mirror.Ar) / 2)
    @test maximum(abs, sc(symmetric)) < 1e-12 * maximum(abs, σ)
end

@testset "shift current: finite η is the regularised sum over states" begin
    # PRB 103, 247101: with the correction, the generalised derivative at finite η equals the
    # one at η = 0 plus (i/ω_nm) Σ_{p≠n,m} { [P(ω_pm) − 1/ω_pm] v^c_np v^a_pm − [P(ω_np) − 1/ω_np] v^a_np v^c_pm },
    # P(ω) = ω/(ω² + η²), with the full velocity v_nm = (U†∂H U)_nm + iω_nm Ā_nm.
    bm = random_model(MersenneTwister(1), 4; onsite = [-2.0, 0.0, 2.5, 2.6])
    kfrac = SVector(0.13, 0.27, -0.41)
    ops = WF._sc_ops(bm, diagonal_positions(bm), 2)
    limit = WF._sc_k_matrices(ops, kfrac, 1e-10, false)
    E, U = limit.E, limit.U
    k = bm.lattice.B * kfrac
    _, A = wannier_gauge(bm, k)
    v = map(1:3) do c                       # velocity from finite differences of H(k)
        dH = (wannier_gauge(bm, k + unit_vector(c, 1e-5))[1] -
              wannier_gauge(bm, k - unit_vector(c, 1e-5))[1]) / 2e-5
        [(U'*dH*U)[n, m] + im * (E[n] - E[m]) * (U'*A[c]*U)[n, m] for n in 1:4, m in 1:4]
    end
    for η in (0.04, 0.3)
        change(ω) = ω / (ω^2 + η^2) - 1 / ω
        corrected = WF._sc_k_matrices(ops, kfrac, η, true)
        plain = WF._sc_k_matrices(ops, kfrac, η, false)
        deviation = deviation_plain = moved = 0.0
        for c in 1:3, a in 1:3, n in 1:4, m in 1:4
            n == m && continue
            others = filter(p -> p != n && p != m, 1:4)
            sum_over_states = sum(change(E[p] - E[m]) * v[c][n, p] * v[a][p, m] -
                                  change(E[n] - E[p]) * v[a][n, p] * v[c][p, m] for p in others)
            target = limit.R[c, a][n, m] + im / (E[n] - E[m]) * sum_over_states
            deviation = max(deviation, abs(corrected.R[c, a][n, m] - target))
            deviation_plain = max(deviation_plain, abs(plain.R[c, a][n, m] - target))
            moved = max(moved, abs(target - limit.R[c, a][n, m]))
        end
        @test deviation < 1e-8 * moved
        @test deviation_plain > 1e-2 * moved      # the uncorrected formula is something else
    end
end

# ---------------------------------------------------------------------------------------------
# Injection current
# ---------------------------------------------------------------------------------------------

# η_abc = −(π e³/ħ²) ∫d³k/(2π)³ Σ_{m≠n} f_nm (v^a_m − v^a_n) r^b_mn r^c_nm δ(ω_mn − ω), with
# velocities from differences of the energies and r from differences of the eigenvectors.
function injection_by_differences(bm; fermi_energy, freqs, kmesh, width, δ = 1e-5)
    nw = size(bm.Hr, 1)
    η = zeros(ComplexF64, 3, 3, 3, length(freqs))
    for i in 0:kmesh[1]-1, j in 0:kmesh[2]-1, l in 0:kmesh[3]-1
        k = bm.lattice.B * SVector(i / kmesh[1], j / kmesh[2], l / kmesh[3])
        H, A = wannier_gauge(bm, k)
        E, U = eigen(H)
        r = Vector{Matrix{ComplexF64}}(undef, 3)
        v = zeros(3, nw)
        for c in 1:3
            plus = eigen(wannier_gauge(bm, k + unit_vector(c, δ))[1])
            minus = eigen(wannier_gauge(bm, k - unit_vector(c, δ))[1])
            aligned(F) = F.vectors * Diagonal([conj(sign(U[:, n]' * F.vectors[:, n])) for n in 1:nw])
            r[c] = U' * A[c] * U + im * U' * (aligned(plus) - aligned(minus)) / (2δ)
            v[c, :] = (plus.values - minus.values) / (2δ)
        end
        for n in 1:nw, m in 1:nw
            f = (E[n] < fermi_energy) - (E[m] < fermi_energy)
            (n == m || f == 0) && continue
            for (iω, ω) in enumerate(freqs), a in 1:3, b in 1:3, c in 1:3
                η[a, b, c, iω] += f * (v[a, m] - v[a, n]) * r[b][m, n] * r[c][n, m] *
                                  gauss(E[m] - E[n] - ω, width)
            end
        end
    end
    # v = ∂E/ħ∂k in eV Å/ħ, r r/V in 1/Å, δ(ω) = ħδ(E): (e 10⁻¹⁰/ħ)(10¹⁰)(ħ/e) = 1; per fs
    return η .* (-π * e_SI^3 / ħ_SI^2 * 1e-15 / (abs(det(bm.lattice.A)) * prod(kmesh)))
end

@testset "injection current: brute force and symmetries" begin
    rng = MersenneTwister(21)
    bm = random_model(rng, 3; onsite = [-2.0, 0.0, 2.5])
    kw = (; freqs = [1.5, 2.5, 4.0], fermi_energy = -1.0, kmesh = (4, 4, 4))
    inj(model) = injection_current(model; kw..., smr_width = 0.25)
    η = inj(bm)
    @test relative(η, injection_by_differences(bm; kw..., width = 0.25)) < 1e-7
    @test minimum(maximum(abs, part(η)) for part in (real, imag)) > 1e-6
    @test relative(inj(shifted_origin(bm, [0.7, -1.3, 2.1])), η) < 1e-12
    @test relative(inj(rotated(bm, Matrix(qr(randn(rng, ComplexF64, 3, 3)).Q))), η) < 1e-11
    @test relative(inj(other_cell_choice(bm, [(0, 0, 0), (1, 0, -1), (-1, 1, 0)])), η) < 1e-11
    @test relative(inj(inverted(bm)), -η) < 1e-11
    # time reversal (complex conjugation of H(R) and r(R)): the linear part is odd, the
    # circular part even
    reversed = inj(tb(bm.lattice, conj(bm.Hr), conj(bm.Ar)))
    @test relative(reversed, -conj(η)) < 1e-11
end

# Chern number of the lower band on a small cube around k₀ (outward flux of ∇×A, A = i⟨u|∇u⟩,
# over 2π), from the phases of link products around plaquettes.
function chern_number(lower_band, k0; side = 0.6, n = 12)
    flux = 0.0
    for axis in 1:3, s in (-1, 1)
        u, v = mod1(axis + 1, 3), mod1(axis + 2, 3)
        point(i, j) = k0 + unit_vector(axis, s * side / 2) + unit_vector(u, side * (i / n - 0.5)) +
                      unit_vector(v, side * (j / n - 0.5))
        for i in 0:n-1, j in 0:n-1
            a, b, c, d = lower_band.((point(i, j), point(i + 1, j), point(i + 1, j + 1), point(i, j + 1)))
            flux -= s * angle((a' * b) * (b' * c) * (c' * d) * (d' * a))
        end
    end
    return flux / 2π
end

@testset "injection current: quantised circular effect follows the Chern numbers" begin
    # H = sin k·σ + t₀ Σ_i cos k_i: eight Weyl nodes at k_i ∈ {0, π} with energy t₀ Σ_i cos k_i.
    # With E_F at the energy of a group of nodes only those are not Pauli blocked, and
    # tr β = −i (π e³/h²) Σ C (de Juan et al. 2017), C the Chern number of the lower band, which
    # is computed here from plaquettes. E_F = ±t₀ selects nodes of opposite C.
    σ = ([0 1; 1 0], [0 -im; im 0], [1 0; 0 -1])
    lower_band(k) = eigvecs(Hermitian(sum(sin(k[c]) * σ[c] for c in 1:3)))[:, 1]
    t0, a = 0.8, 2.3
    Hr = zeros(ComplexF64, 2, 2, 27)
    for c in 1:3
        e = ntuple(i -> Int(i == c), 3)
        Hr[:, :, cell_index(CELLS, e)] = σ[c] / 2im + t0 / 2 * I
        Hr[:, :, cell_index(CELLS, .-e)] = -σ[c] / 2im + t0 / 2 * I
    end
    weyl = tb(Lattice(a * Matrix(1.0I, 3, 3)), Hr, zeros(ComplexF64, 2, 2, 27, 3))
    nodes = vec([SVector(x, y, z) for x in (0, π), y in (0, π), z in (0, π)])
    levi_civita(j, b, c) = (j - b) * (b - c) * (c - j) / 2
    quantum = π * e_SI^3 / (2π * ħ_SI)^2 * 1e-15            # π e³/h² in A V⁻² fs⁻¹
    for fermi_energy in (t0, -t0)
        active = filter(k -> sum(cos, k) * t0 ≈ fermi_energy, nodes)
        charge = sum(chern_number(lower_band, k) for k in active)
        @test abs(charge) ≈ 3 atol = 1e-8
        η = injection_current(weyl; freqs = [1.1], fermi_energy, kmesh = (40, 40, 40),
                              smr_width = 0.15)
        trβ = im * sum(levi_civita(j, b, c) * imag(η[j, b, c, 1]) for j in 1:3, b in 1:3, c in 1:3)
        @test trβ / (-im * quantum) ≈ charge rtol = 1e-2
    end
end

# ---------------------------------------------------------------------------------------------
# Boltzmann transport
# ---------------------------------------------------------------------------------------------

minus_df(ε, μ, kT) = 1 / (4kT * cosh((ε - μ) / (2kT))^2)

"∫dε g_w(ε − ε₀) (−∂f/∂ε) (ε − μ)^p: the Fermi window seen through a Gaussian of width w."
function smeared_window(ε0, μ, kT, w, p)
    xs = range(-7w, 7w; length = 141)
    return sum(gauss(x, w) * minus_df(ε0 + x, μ, kT) * (ε0 + x - μ)^p for x in xs) * step(xs)
end

@testset "BoltzWann: chain with the analytic TDF, SI units" begin
    # ε = −2t cos ka in a cell a×b×c: Σ(ε) = g_s τ a² √(4t² − ε²)/(π V ħ²), hence
    # σ = e² ∫Σ(−f′)dε, σS = (e/T) ∫Σ(−f′)(ε − μ)dε, K = (1/T) ∫Σ(−f′)(ε − μ)²dε.
    t, a, b, c, τ = 1.0, 3.0, 4.0, 5.0, 7.0
    bm = chain(t, a; b, c)
    volume = a * b * c
    # in SI, ε in eV: [1/(J m s²)] × J → the integrals over ε in eV carry one more factor e
    Σ(ε) = 2 * (τ * 1e-15) * (a * 1e-10)^2 * sqrt(4t^2 - ε^2) * e_SI /
           (π * volume * 1e-30 * ħ_SI^2)
    T, μ, width, step = 580.0, 0.3, 0.004, 0.001
    kT = kB_SI * T / e_SI
    # the TDF is broadened by a Gaussian of width `width`: Σ ⊛ g_w, exactly computable
    θs = range(0, π; length = 4001)[1:end-1] .+ π / 8000        # ε = −2t cos θ
    moment(p) = sum(Σ(-2t * cos(θ)) * 2t * sin(θ) * smeared_window(-2t * cos(θ), μ, kT, width, p)
                    for θ in θs) * π / 4000
    σ, σS, K = e_SI^2 * moment(0), e_SI^2 * moment(1) / T, e_SI^2 * moment(2) / T
    r = boltzwann(bm; kmesh = (8000, 1, 1), relax_time = τ, mus = [μ], temps = [T],
                  tdf_energy_step = step, tdf_smr_width = width, win = (-2t, 2t))
    @test r.elcond[1, 1, 1, 1] ≈ σ rtol = 1e-9
    @test r.sigmas[1, 1, 1, 1] ≈ σS rtol = 1e-9
    @test r.kappa[1, 1, 1, 1] ≈ K rtol = 1e-9
    @test σS < 0 && abs(σS) > 1e-3 * σ * kB_SI / e_SI     # hole-like above half filling
    @test count(!iszero, r.elcond) == 1 && all(iszero, r.seebeck)     # only xx conducts
    # TDF itself, in eV fs/(ħ² Å)
    i = argmin(abs.(r.energies .- 0.4))
    exact = sum(2τ * a^2 * (2t * sin(θ))^2 / (π * volume) * gauss(r.energies[i] + 2t * cos(θ), width)
                for θ in θs) * π / 4000
    @test r.tdf[1, i] ≈ exact rtol = 1e-10
    # unbroadened levels in bins of 0.2 meV: the same numbers up to the noise of the binning
    binned = boltzwann(bm; kmesh = (4000, 1, 1), relax_time = τ, mus = [μ], temps = [T],
                       tdf_energy_step = 2e-4, win = (-2t, 2t))
    bare(p) = sum(Σ(-2t * cos(θ)) * 2t * sin(θ) * minus_df(-2t * cos(θ), μ, kT) * (-2t * cos(θ) - μ)^p
                  for θ in θs) * π / 4000
    @test binned.elcond[1, 1, 1, 1] ≈ e_SI^2 * bare(0) rtol = 2e-4
    @test binned.kappa[1, 1, 1, 1] ≈ e_SI^2 * bare(2) / T rtol = 2e-4
    # degenerate limit: Sommerfeld σ = e²Σ(μ), Wiedemann–Franz K/σT = (π²/3)(k_B/e)², and the
    # Mott formula S = −(π²/3)(k_B²T/e) Σ′(μ)/Σ(μ); corrections are of order (k_BT/t)²
    T, μ = 100.0, 1.0
    options = (; kmesh = (40000, 1, 1), relax_time = τ, mus = [μ], temps = [T],
               tdf_energy_step = 1e-4, tdf_smr_width = 1e-3, win = (-2t, 2t))
    cold = boltzwann(bm; options...)
    plane = boltzwann(bm; options..., dir_2d = 2)
    @test cold.elcond[1, 1, 1, 1] ≈ e_SI^2 * Σ(μ) rtol = 1e-4
    # ... with the first Sommerfeld correction (π k_BT)²Σ″/6Σ, Σ″/Σ = −4/(4t² − μ²)²
    @test cold.elcond[1, 1, 1, 1] ≈
          e_SI^2 * Σ(μ) * (1 - (π * kB_SI * T / e_SI)^2 / 6 * 4 / (4t^2 - μ^2)^2) rtol = 1e-6
    @test cold.kappa[1, 1, 1, 1] / (cold.elcond[1, 1, 1, 1] * T) ≈ π^2 / 3 * (kB_SI / e_SI)^2 rtol = 1e-3
    mott = -π^2 / 3 * (kB_SI / e_SI) * (kB_SI * T / e_SI) * (-μ / (4t^2 - μ^2))
    @test -cold.sigmas[1, 1, 1, 1] / cold.elcond[1, 1, 1, 1] ≈ mott rtol = 1e-3
    @test all(iszero, plane.seebeck)          # the x–z block is singular as well
    @test_throws ErrorException boltzwann(bm; mus = [μ], temps = [0.0], win = (-2t, 2t))
end

@testset "BoltzWann: layer and bulk models against direct k-sums" begin
    rng = MersenneTwister(5)
    τ, T, μ, width, step = 10.0, 1500.0, 0.1, 0.01, 0.004
    kT = kB_SI * T / e_SI
    unit = e_SI^3 / ħ_SI^2 * 1e-5         # e² × [eV fs/(ħ² Å)] in S/m
    function direct(bm, kmesh, elec_per_state)
        L = [zeros(3, 3) for _ in 1:3]
        for i in 0:kmesh[1]-1, j in 0:kmesh[2]-1, l in 0:kmesh[3]-1
            E, v = eig_deleig(bm, SVector(i / kmesh[1], j / kmesh[2], l / kmesh[3]))
            for n in eachindex(E), p in 0:2
                L[p+1] .+= smeared_window(E[n], μ, kT, width, p) .* (v[:, n] * v[:, n]')
            end
        end
        return L .* (unit * elec_per_state * τ / (prod(kmesh) * abs(det(bm.lattice.A))))
    end
    # a layer: three bands hopping in the x–y plane only
    bulk = random_model(rng, 3; hop = 0.15, onsite = [-0.5, 0.0, 0.6])
    Hr = copy(bulk.Hr)
    for (n, R) in enumerate(CELLS)
        R[3] == 0 || (Hr[:, :, n] .= 0)
    end
    layer = tb(Lattice([3.1 0.4 0.0; 0.0 2.7 0.0; 0.0 0.0 12.0]), Hr, bulk.Ar)
    options = (; relax_time = τ, mus = [μ], temps = [T], tdf_energy_step = step,
               tdf_smr_width = width, win = (-3.0, 3.0))
    r = boltzwann(layer; kmesh = (12, 12, 1), dir_2d = 3, elec_per_state = 1, options...)
    L = direct(layer, (12, 12, 1), 1)
    @test r.elcond[:, :, 1, 1] ≈ L[1] rtol = 1e-9
    @test r.sigmas[:, :, 1, 1] ≈ L[2] / T rtol = 1e-9
    @test r.kappa[:, :, 1, 1] ≈ L[3] / T rtol = 1e-9
    # j = σE − (σS)∇T: S = σ⁻¹(σS) with the sign of the carriers, in the plane only
    S = -L[1][1:2, 1:2] \ (L[2][1:2, 1:2] / T)
    @test r.seebeck[1:2, 1:2, 1, 1] ≈ S rtol = 1e-8
    @test norm(S - S') > 1e-3 * norm(S)                    # S is not a symmetric tensor
    @test all(iszero, r.seebeck[3, :, 1, 1]) && all(iszero, r.seebeck[:, 3, 1, 1])
    @test all(iszero, boltzwann(layer; kmesh = (12, 12, 1), options...).seebeck)   # singular σ
    @test WF._pw_2d_dir.(("no", "x", " Y", "z")) == (0, 1, 2, 3)
    # bulk: all nine components, and the spin factor
    r = boltzwann(bulk; kmesh = (6, 6, 6), options...)
    L = direct(bulk, (6, 6, 6), 2)
    @test r.elcond[:, :, 1, 1] ≈ L[1] rtol = 1e-9
    @test r.seebeck[:, :, 1, 1] ≈ -L[1] \ (L[2] / T) rtol = 1e-8
    # sum rule: ∫TDF_ij dε = g_s τ ⟨Σ_n v_i v_j⟩/V, exact for binned levels
    r = boltzwann(bulk; kmesh = (6, 6, 6), relax_time = τ, mus = [μ], temps = [T],
                  win = (-8.0, 8.0))
    vv = zeros(6)
    for i in 0:5, j in 0:5, l in 0:5
        _, v = eig_deleig(bulk, SVector(i, j, l) / 6)
        vv .+= [sum(v[x, :] .* v[y, :]) for (x, y) in WF.TDF_PAIRS]
    end
    @test vec(sum(r.tdf; dims = 2)) * 0.001 ≈ vv * 2τ / (216 * abs(det(bulk.lattice.A))) rtol = 1e-11
end

@testset "BoltzWann: sign of the Seebeck coefficient" begin
    # Simple cubic band ε = −2t Σ_i cos k_i a: electrons near the bottom give S < 0, holes near
    # the top S > 0, and since Σ(ε) = Σ(−ε) the two are exactly opposite; σ and K are equal.
    Hr = zeros(ComplexF64, 1, 1, 27)
    for c in 1:3, s in (-1, 1)
        Hr[1, 1, cell_index(CELLS, ntuple(i -> s * Int(i == c), 3))] = -0.5
    end
    cubic = tb(Lattice(3.0 * Matrix(1.0I, 3, 3)), Hr, zeros(ComplexF64, 1, 1, 27, 3))
    r = boltzwann(cubic; kmesh = (8, 8, 8), mus = [-2.0, 2.0], temps = [1500.0],
                  tdf_energy_step = 0.005, tdf_smr_width = 0.02, win = (-3.0, 3.0))
    S = r.seebeck[1, 1, :, 1]
    @test S[1] < -1e-5
    @test S[1] ≈ -S[2] rtol = 1e-9
    @test r.seebeck[:, :, 1, 1] ≈ S[1] * I rtol = 1e-9
    @test r.elcond[:, :, 1, 1] ≈ r.elcond[:, :, 2, 1] rtol = 1e-9
    @test r.kappa[:, :, 1, 1] ≈ r.kappa[:, :, 2, 1] rtol = 1e-9
end

@testset "BoltzWann: σ from the inverse effective mass (integration by parts)" begin
    # One band: ⟨v_i v_j (−F′(ε))⟩ = ⟨F(ε) ∂_i∂_j ε⟩/ħ² over the Brillouin zone, the general
    # form of σ = n e² τ/m. F is the Fermi function seen through the Gaussian of the TDF.
    bm = random_model(MersenneTwister(5), 1; T = Float64, hop = 0.04)
    τ, T, μ, width, N = 10.0, 4000.0, 0.05, 0.01, 16
    kT = kB_SI * T / e_SI
    xs = range(-7width, 7width; length = 141)
    occupation(ε) = sum(gauss(x, width) / (exp((ε + x - μ) / kT) + 1) for x in xs) * step(xs)
    inverse_mass = zeros(3, 3)
    for i in 0:N-1, j in 0:N-1, l in 0:N-1
        kfrac = SVector(i, j, l) / N
        ε, curvature = 0.0, zeros(3, 3)
        for (n, R) in enumerate(CELLS)
            Rc = bm.lattice.A * SVector{3,Float64}(R)
            term = real(bm.Hr[1, 1, n]) * cospi(2 * dot(kfrac, SVector{3,Float64}(R)))
            ε += term
            curvature .-= term .* (Rc * Rc')
        end
        inverse_mass .+= occupation(ε) .* curvature ./ N^3
    end
    # e² τ g_s/(V ħ²) ⟨F ∂∂ε⟩ in SI: eV Å² → e × 10⁻²⁰ J m²
    σ = e_SI^2 * (τ * 1e-15) * 2 / (abs(det(bm.lattice.A)) * 1e-30 * ħ_SI^2) * e_SI * 1e-20 .*
        inverse_mass
    r = boltzwann(bm; kmesh = (N, N, N), relax_time = τ, mus = [μ], temps = [T],
                  tdf_energy_step = 0.004, tdf_smr_width = width, win = (-1.5, 1.5))
    @test r.elcond[:, :, 1, 1] ≈ σ rtol = 1e-7
    @test minimum(abs, σ) > 1e-3 * maximum(abs, σ)         # all components are tested
end

# ---------------------------------------------------------------------------------------------
# Density of states and smearing
# ---------------------------------------------------------------------------------------------

@testset "DOS: normalisation, analytic chain, projections and spin" begin
    rng = MersenneTwister(9)
    bm = random_model(rng, 4; hop = 0.2)
    energies = collect(-14.0:0.01:14.0)       # the adaptive width can reach 1 eV
    dos(model = bm; options...) = density_of_states(model; energies, kmesh = (5, 5, 5), options...)[2]
    # every level has unit weight: ∫DOS = g_s × number of bands, in all three broadening modes
    @test sum(dos()) * 0.01 ≈ 8 rtol = 1e-10
    @test sum(dos(; adaptive = false, smr_width = 0.05)) * 0.01 ≈ 8 rtol = 1e-12
    @test sum(dos(; adaptive = false)) * 0.01 ≈ 8 rtol = 1e-12
    @test sum(dos(; elec_per_state = 1)) * 0.01 ≈ 4 rtol = 1e-10
    # projections on the Wannier functions add up to the total, each holding one state
    parts = [dos(; elec_per_state = 1, project = [j], adaptive = false, smr_width = 0.05) for j in 1:4]
    @test sum(parts) ≈ dos(; elec_per_state = 1, adaptive = false, smr_width = 0.05) rtol = 1e-12
    @test sum.(parts) .* 0.01 ≈ ones(4) rtol = 1e-12
    # chain: DOS(ε) = g_s/(π√(4t² − ε²)), here convolved with the Gaussian of width w
    t, w = 1.0, 0.03
    grid = collect(-1.0:0.01:1.0)
    θs = range(0, π; length = 20001)[1:end-1] .+ π / 40000
    exact = [2 / π * sum(gauss(ε + 2t * cos(θ), w) for θ in θs) * π / 20000 for ε in grid]
    _, d = density_of_states(chain(t, 3.0); energies = grid, kmesh = (4000, 1, 1),
                             adaptive = false, smr_width = w)
    @test d ≈ exact rtol = 1e-10
    # adaptive width √2|∂ε/∂k|Δk (a long cell in y, z makes Δk the spacing along the chain):
    # 1.4 level spacings, which resolves the bare DOS up to a bias of the order (width)² ∝ 1/N²
    _, d = density_of_states(chain(t, 3.0; b = 1e6, c = 1e6); energies = collect(-1.0:1e-4:1.0),
                             kmesh = (4000, 1, 1))
    @test d ≈ [2 / (π * sqrt(4t^2 - ε^2)) for ε in -1.0:1e-4:1.0] rtol = 5e-6
    # spinor model h(k)⊗1 + b σ_z: the up (down) DOS is that of h shifted by +b (−b)
    orbital = random_model(rng, 2; hop = 0.2)
    pauli = ([0 1; 1 0], [0 -im; im 0], [1 0; 0 -1])
    field = 0.37
    Hr = zeros(ComplexF64, 4, 4, 27)
    Sr = zeros(ComplexF64, 4, 4, 27, 3)
    for n in 1:27
        Hr[:, :, n] = kron(orbital.Hr[:, :, n], Matrix(I, 2, 2))
    end
    Hr[:, :, HOME] += field * kron(Matrix(I, 2, 2), pauli[3])
    for s in 1:3
        Sr[:, :, HOME, s] = kron(Matrix(I, 2, 2), pauli[s])
    end
    spinor = tb(orbital.lattice, Hr, zeros(ComplexF64, 4, 4, 27, 3))
    fixed = (; adaptive = false, smr_width = 0.05, elec_per_state = 1)
    spin_dos(; options...) = density_of_states(spinor; energies, kmesh = (5, 5, 5), fixed...,
                                               spin = SpinModel(spinor, Sr), options...)
    _, total, up, down = spin_dos()
    bare = dos(orbital; fixed...)
    inner = 100:length(energies)-100
    @test up + down ≈ total rtol = 1e-12
    @test up[inner] ≈ circshift(bare, 37)[inner] atol = 1e-12
    @test down[inner] ≈ circshift(bare, -37)[inner] atol = 1e-12
    @test maximum(abs, up - down) > 0.1
    _, _, up_x, down_x = spin_dos(; polar = 90.0)             # axis ⟂ field: unpolarised
    @test up_x ≈ down_x atol = 1e-12
    _, _, up_y, down_y = spin_dos(; polar = 90.0, azimuth = 90.0)
    @test up_y ≈ down_y atol = 1e-12
    _, _, up_reversed, _ = spin_dos(; polar = 180.0)
    @test up_reversed ≈ down atol = 1e-12
end

@testset "smearing functions" begin
    xs = -7:1e-3:7
    @test sum(WF._w0gauss, xs) * 1e-3 ≈ 1 rtol = 1e-12
    @test sum(x -> x^2 * WF._w0gauss(x), xs) * 1e-3 ≈ 0.5 rtol = 1e-10     # exp(−x²): ⟨x²⟩ = ½
    @test WF._gauss_delta(0.3, 0.2) ≈ gauss(0.3, 0.2) rtol = 1e-14
    # −∂f/∂E against the difference quotient of the Fermi function; unit integral
    f(E, μ, kT) = 1 / (exp((E - μ) / kT) + 1)
    for E in (-0.3, 0.07, 0.11, 0.6)
        @test WF.minus_fermi_derivative(E, 0.1, 0.03) ≈
              -(f(E + 1e-4, 0.1, 0.03) - f(E - 1e-4, 0.1, 0.03)) / 2e-4 rtol = 1e-5
        @test WF.minus_fermi_derivative(E, 0.1, 0.03) ≈
              f(E, 0.1, 0.03) * (1 - f(E, 0.1, 0.03)) / 0.03 rtol = 1e-7
    end
    @test sum(E -> WF.minus_fermi_derivative(E, 0.1, 0.03), -2:1e-3:2) * 1e-3 ≈ 1 rtol = 1e-12
    @test WF.minus_fermi_derivative(50.0, 0.1, 1e-3) == 0
    # a broadened level on a grid: unit area with a Gaussian, and when put in one bin
    grid = collect(-1.0:0.01:1.0)
    for width in (0.05, 0.0)
        bins = WF._level_bins(grid, 0.01, 0.1234, width)
        @test sum(WF._level_height(grid[i] - 0.1234, 0.01, width) for i in bins) * 0.01 ≈ 1 rtol = 1e-12
    end
    @test isempty(WF._level_bins(grid, 0.01, 1.2, 0.0))           # off the grid: no weight
end

# ---------------------------------------------------------------------------------------------
# k·p expansion and band velocities
# ---------------------------------------------------------------------------------------------

"Random model on the Wigner–Seitz vectors of a 3×3×3 mesh, with minimal-image vectors per pair."
function ws_model(rng, nw)
    lattice, mesh = TRICLINIC, (3, 3, 3)
    irvec, ndegen = wigner_seitz(lattice, mesh)
    Hr = zeros(ComplexF64, nw, nw, length(irvec))
    for (n, R) in enumerate(irvec)
        m = cell_index(irvec, .-R)
        m < n && continue
        h = 0.3 .* randn(rng, ComplexF64, nw, nw)
        m == n && (h = (h + h') / 2)
        Hr[:, :, n], Hr[:, :, m] = h, h'
    end
    images = ws_translate_dist(irvec, lattice.A * rand(rng, 3, nw), lattice, mesh)
    return BerryModel(lattice, irvec, ndegen, [lattice.A * SVector{3,Float64}(R) for R in irvec],
                      Hr, zeros(ComplexF64, nw, nw, length(irvec), 0), images)
end

@testset "k·p: Löwdin expansion reproduces the bands to third order" begin
    rng = MersenneTwister(11)
    # three nearly degenerate bands (the set A) between two remote ones
    bm = random_model(rng, 5; hop = 0.2, onsite = [-3.0, 0.0, 0.03, 0.06, 3.0])
    k0, bands = [0.11, -0.23, 0.37], [2, 3, 4]
    direction = normalize([0.3, -0.5, 0.8])
    function errors(model, κ)
        kp = kdotp(model; kpoint = k0, bands)
        q = κ * direction
        first_order = kp.T0 + sum(kp.T1[a] * q[a] for a in 1:3)
        second_order = first_order + sum(kp.T2[a, b] * q[a] * q[b] for a in 1:3, b in 1:3)
        exact = eig_deleig(model, k0 + model.lattice.B \ q)[1][bands]
        return (maximum(abs, eigvals(Hermitian(first_order)) - exact),
                maximum(abs, eigvals(Hermitian((second_order + second_order') / 2)) - exact))
    end
    for model in (bm, ws_model(rng, 5))
        kp = kdotp(model; kpoint = k0, bands)
        E, v = eig_deleig(model, k0)
        @test real(diag(kp.T0)) ≈ E[bands] rtol = 1e-13
        @test all(kp.T1[a] ≈ kp.T1[a]' for a in 1:3)
        @test all(kp.T2[a, b] ≈ kp.T2[b, a]' for a in 1:3, b in 1:3)
        @test [real(kp.T1[a][i, i]) for a in 1:3, i in 1:3] ≈ v[:, bands] rtol = 1e-12
        # the error of the eigenvalues is O(κ²) at first and O(κ³) at second order
        (e1, e2), (h1, h2) = errors(model, 0.001), errors(model, 0.0005)
        @test 3.5 < e1 / h1 < 4.5
        @test 7 < e2 / h2 < 9
        @test e2 < 0.05 * e1
    end
    # a single band: T2 is half the Hessian of the band energy (remote bands included)
    kp = kdotp(bm; kpoint = k0, bands = [1])
    energy(q) = eig_deleig(bm, k0 + bm.lattice.B \ q)[1][1]
    δ = 3e-4
    hessian = [(energy(unit_vector(a, δ) + unit_vector(b, δ)) - energy(unit_vector(a, δ) - unit_vector(b, δ)) -
                energy(unit_vector(b, δ) - unit_vector(a, δ)) + energy(-unit_vector(a, δ) - unit_vector(b, δ))) / (4δ^2)
               for a in 1:3, b in 1:3]
    @test [real(kp.T2[a, b][1, 1]) for a in 1:3, b in 1:3] ≈ hessian / 2 rtol = 1e-5
end

@testset "band velocities: finite differences, minimal images, degenerate points" begin
    rng = MersenneTwister(13)
    k0 = SVector(0.11, -0.23, 0.37)
    for model in (random_model(rng, 4), ws_model(rng, 4))
        E, v = eig_deleig(model, k0)
        step(c) = model.lattice.B \ unit_vector(c, 1e-5)
        differences = [(eig_deleig(model, k0 + step(c))[1][n] - eig_deleig(model, k0 - step(c))[1][n]) / 2e-5
                       for c in 1:3, n in 1:4]
        @test v ≈ differences rtol = 1e-7
        @test E ≈ WF._berry_kdata(model, k0).E rtol = 1e-13      # the two interpolation kernels
    end
    # At a Weyl node of H = sin k·σ (a = 2 Å) the bands have slopes ±a in every direction. The
    # diagonal of U†∂H U in an arbitrary basis is not that (documented); its sum over the
    # degenerate pair is, and so is each slope next to the node.
    σ = ([0 1; 1 0], [0 -im; im 0], [1 0; 0 -1])
    Hr = zeros(ComplexF64, 2, 2, 27)
    for c in 1:3
        e = ntuple(i -> Int(i == c), 3)
        Hr[:, :, cell_index(CELLS, e)] = σ[c] / 2im
        Hr[:, :, cell_index(CELLS, .-e)] = -σ[c] / 2im
    end
    weyl = tb(Lattice(2.0 * Matrix(1.0I, 3, 3)), Hr, zeros(ComplexF64, 2, 2, 27, 3))
    _, v = eig_deleig(weyl, [0.0, 0.0, 0.0])
    @test vec(sum(v; dims = 2)) ≈ zeros(3) atol = 1e-12
    _, v = eig_deleig(weyl, [1e-7, 2e-7, -2e-7])
    @test [norm(v[:, n]) for n in 1:2] ≈ [2.0, 2.0] rtol = 1e-10
end

@testset "tight-binding file: H(R) and r(R) survive the round trip" begin
    bm = random_model(MersenneTwister(17), 2; onsite = [-1.0, 1.5])
    path = joinpath(mktempdir(), "model_tb.dat")
    write_tb(path, bm.lattice, 2, bm.irvec, bm.ndegen, bm.Hr; pos = bm.Ar)
    back = tb_model(path)
    @test maximum(abs, back.Hr - bm.Hr) < 1e-7             # eight significant digits in the file
    @test maximum(abs, back.Ar - bm.Ar) < 1e-7
    @test back.lattice.A ≈ bm.lattice.A rtol = 1e-14
    kw = (; freqs = [2.0, 3.0], fermi_energy = 0.0, kmesh = (3, 3, 3), smr_width = 0.3)
    @test injection_current(back; kw...) ≈ injection_current(bm; kw...) rtol = 1e-6
end

end # module
