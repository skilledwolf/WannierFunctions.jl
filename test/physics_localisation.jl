# Physics checks of the localisation and interpolation stack that do not depend on Wannier90 output:
# exact results of solvable tight-binding models, exact identities, and brute-force evaluations by
# a different route. All models are built in memory. Each testset names the fact it relies on.
module PhysicsLocalisation

using Test
using LinearAlgebra
using StaticArrays
using WannierFunctions
const W = WannierFunctions

# ---------------------------------------------------------------------------
# Model building
# ---------------------------------------------------------------------------

"Deterministic numbers in (−1, 1) that depend erratically on the integers `i`."
noise(i...) = sin(12.9898 * sum(i .* (1.0, 7.31, 3.77, 5.13, 2.39)[1:length(i)]) + 4.1)^3 / 1.5 +
              cos(78.233 * sum(i .* (0.37, 1.91, 2.63, 0.71, 1.17)[1:length(i)])) / 3
cnoise(i...) = complex(noise(i..., 1), noise(i..., 2))

"Anti-Hermitian matrices `X[:, :, k]` without any symmetry."
generators(nw, nk, seed) = stack(1:nk) do k
    Y = [cnoise(i, j, k, seed) for i in 1:nw, j in 1:nw]
    (Y - Y') / 2
end

mesh_kpoints(N) = [SVector(i / N[1], j / N[2], l / N[3])
                   for i in 0:N[1]-1 for j in 0:N[2]-1 for l in 0:N[3]-1]

const TRICLINIC = [3.1 0.4 -0.3; 0.2 4.3 0.5; -0.6 0.1 5.2]

"Hoppings `⟨0 i|H|R j⟩` between `norb` orbitals without any symmetry; `onsite` spaces the levels."
function generic_hops(norb; onsite=1.0)
    hops = Dict{NTuple{3,Int},Matrix{ComplexF64}}()
    hops[(0, 0, 0)] = [i == j ? onsite * i : 0.3cnoise(i, j, 1) for i in 1:norb, j in 1:norb]
    for (n, R) in enumerate(((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (0, 1, -1)))
        hops[R] = [0.25cnoise(i, j, n + 1) for i in 1:norb, j in 1:norb]
    end
    return hops
end

"H(k) = Σ_R e^{2πik·R} H(R) with the adjoint hoppings added; `k` is fractional."
function bloch_hamiltonian(hops, k)
    sum(hops) do (R, t)
        R == (0, 0, 0) ? (t + t') / 2 : (z = cispi(2 * dot(k, SVector(R))); z * t + conj(z) * t')
    end
end

"""
Tight-binding model of point-like orbitals at the fractional positions `τ` (3 × norb), evaluated
analytically on the mesh `N`: energies, eigenvectors `C[:, :, k]` and the overlaps
`M(k,b) = C(k)† e^{−ib·r} C(k+b)`, where the position operator r is diagonal in the orbitals.
"""
function tb_data(A, τ, hops, N; order=1, H=k -> bloch_hamiltonian(hops, k))
    lattice = Lattice(A)
    norb = size(τ, 2)
    kfrac = mesh_kpoints(N)
    nk = length(kfrac)
    eig = zeros(norb, nk)
    C = zeros(ComplexF64, norb, norb, nk)
    for k in 1:nk
        eig[:, k], C[:, :, k] = eigen(Hermitian(H(kfrac[k])))
    end
    kpb, gpb, _ = W.mesh_neighbours(kfrac, lattice, N; order)
    M = zeros(ComplexF64, norb, norb, size(kpb, 1), nk)
    for k in 1:nk, b in axes(kpb, 1)
        bfrac = kfrac[kpb[b, k]] + SVector{3}(gpb[:, b, k]) - kfrac[k]
        phases = Diagonal([cispi(-2 * dot(bfrac, τ[:, j])) for j in 1:norb])
        M[:, :, b, k] = C[:, :, k]' * phases * C[:, :, kpb[b, k]]
    end
    return (; A, lattice, kfrac, N, eig, C, M, kpb, gpb, H, τ)
end

"Wannierisation problem for the bands `bands` of `d`, with trial orbitals `G` (norb × num_wann)."
function tb_model(d, bands, G)
    A = stack(k -> d.C[:, bands, k]' * G, eachindex(d.kfrac))
    return wannier_model(; unit_cell=d.A, kpoints=d.kfrac, mp_grid=d.N, num_wann=size(G, 2),
                         M=d.M[bands, bands, :, :], A, kpb=d.kpb, gpb=d.gpb, eig=d.eig[bands, :])
end

"Derivative of `f(s)` at 0 by a fourth-order central difference."
derivative(f; h=1e-4) = (8 * (f(h) - f(-h)) - (f(2h) - f(-2h))) / 12h

# ---------------------------------------------------------------------------
@testset "b-vector weights: completeness and order of accuracy" begin
    # Fact: Σ_b w_b b bᵀ = 1 (MV97 Eq. B1) makes Σ_b w_b b f(k+b) the gradient of f to second order.
    # For the plane wave f = e^{ik·r} the error of Σ_b w_b b sin(b·r) = r is O(h^{2n}) at order n.
    cells = (TRICLINIC, [2.0 1.0 0.0; 0.0 1.7 0.9; 0.3 0.0 2.6],
             [0.0 0.5 0.5; 0.5 0.0 0.5; 0.5 0.5 0.0] .* 4.1, [3.0 0 0; 0 3.0 0; 0 0 9.0])
    r = SVector(0.31, -0.2, 0.27)
    function gradient_error(A, N, order)
        lattice, kfrac = Lattice(A), mesh_kpoints(N)
        kpb, gpb, info = W.mesh_neighbours(kfrac, lattice, N; order)
        bv = W.build_bvectors(KGrid(kfrac, N), lattice, kpb, gpb)
        b(n) = SVector{3}(@view bv.bvec[:, n, 1])
        @test norm(sum(bv.wb[n, 1] * b(n) * b(n)' for n in 1:bv.nntot) - I) < 1e-12
        # The weights found from the shells and those solved from the connectivity agree.
        @test bv.shell_weight[1:length(info.weights)] ≈
              sort(info.weights; by=w -> info.dnn[findfirst(==(w), info.weights)]) .*
              W._higher_order_factor(1, order) rtol = 1e-10
        # All k-points have the same vectors, and −b comes with b.
        @test all(k -> Set(round.(bv.bvec[:, :, k]; digits=9) |> eachcol) ==
                       Set(round.(bv.bvec[:, :, 1]; digits=9) |> eachcol), eachindex(kfrac))
        @test all(n -> any(m -> norm(b(m) + b(n)) < 1e-10, 1:bv.nntot), 1:bv.nntot)
        return norm(sum(bv.wb[n, 1] * b(n) * sin(dot(b(n), r)) for n in 1:bv.nntot) - r)
    end
    for A in cells, order in 1:3
        coarse = gradient_error(A, (4, 4, 4), order)
        fine = gradient_error(A, (8, 8, 8), order)
        @test coarse / fine ≈ 4.0^order rtol = 0.12
    end
end

# ---------------------------------------------------------------------------
# SSH chain along z: orbitals A at 0 and B at d in a cell of length a, hopping t1 inside the cell
# and t2 from B to the A of the next cell.
const SSH_A, SSH_D = 3.0, 0.8
function ssh(t1, t2, nk; order=1)
    hops = Dict((0, 0, 0) => ComplexF64[0 2t1; 0 0], (0, 0, 1) => ComplexF64[0 0; t2 0])
    return tb_data([7.0 0 0; 0 6.0 0; 0 0 SSH_A], [0 0; 0 0; 0 SSH_D / SSH_A], hops, (1, 1, nk);
                   order)
end

@testset "SSH chain: closed-form spread and Zak-phase centres" begin
    a, d = SSH_A, SSH_D
    trial = reshape(ComplexF64[1.0, 0.3im], 2, 1)
    # Fact: for t1 = 0 the lower band is flat and its Wannier function is (|B,0⟩ − |A,1⟩)/√2 with
    # centre (a + d)/2 and spread s²/4, s = a − d. Its overlaps are M(k,b) = e^{−ib(a+d)/2} cos(bs/2),
    # so the finite-difference spread is Σ_b w_b sin²(bs/2) exactly, at every mesh and order.
    for nk in (4, 8, 16), order in 1:2, algorithm in (:rcg, :w90)
        nk > 2order || continue
        res = wannierise(tb_model(ssh(0.0, 1.0, nk; order), 1:1, trial); algorithm)
        Δ, s = 2π / (nk * a), a - d
        Ω = order == 1 ? sin(Δ * s / 2)^2 / Δ^2 :
            (4 / 3 * sin(Δ * s / 2)^2 - sin(Δ * s)^2 / 12) / Δ^2
        @test res.spread.Ω ≈ Ω atol = 1e-10
        @test res.spread.ΩI ≈ Ω atol = 1e-10
        @test mod(res.spread.centres[3, 1], a) ≈ (a + d) / 2 atol = 1e-10
        @test abs(Ω - s^2 / 4) < (order == 1 ? 0.2 : 0.02) * (8 / nk)^(2order)   # continuum limit
    end

    # Fact: inversion about a bond centre quantises the Zak phase; the centre of the lower band is
    # the middle of the stronger bond, d/2 for |t1| > |t2| and (a + d)/2 otherwise. In one dimension
    # the maximally localised gauge has equal link phases, so Ω = Ω_I and the centre is that of the
    # Wilson loop, both evaluated here from the analytic eigenvector.
    nk = 12
    Δ = 2π / (nk * a)
    for (t1, t2) in ((1.0, 0.4), (0.4, 1.0), (0.7, -1.3), (-1.1, 0.9))
        res = wannierise(tb_model(ssh(t1, t2, nk), 1:1, trial))
        @test mod(res.spread.centres[3, 1], a) ≈ (abs(t1) > abs(t2) ? d / 2 : (a + d) / 2) atol = 1e-9
        u(k) = (h = t1 + t2 * cis(-k * a); [1, -conj(h) / abs(h)] / sqrt(2))
        link(k) = dot(u(k), Diagonal([1, cis(-Δ * d)]), u(k + Δ))
        links = [link(j * Δ) for j in 0:nk-1]
        @test cis(-2π * res.spread.centres[3, 1] / a) ≈ prod(links) / abs(prod(links)) atol = 1e-9
        @test res.spread.ΩI ≈ sum(z -> 1 - abs2(z), links) / (nk * Δ^2) atol = 1e-10
        @test res.spread.Ω ≈ res.spread.ΩI atol = 1e-9
        @test res.spread.ΩD < 1e-12 && abs(res.spread.ΩOD) < 1e-12
    end
end

# ---------------------------------------------------------------------------
@testset "spread functionals: gradients, decomposition, invariances" begin
    # Facts: (1) dΩ/ds along U exp(sX/4W) equals −Re⟨G, X⟩/4W for each functional, checked by finite
    # differences; (2) Ω = Ω_I + Ω_OD + Ω_D; (3) Ω_I is gauge invariant and equals
    # Σ_b w_b [N_w − tr(P_k e^{−ib·r} P_{k+b} e^{ib·r})]/N_k in terms of band projectors;
    # (4) moving the origin by t moves the centres by t and changes no spread.
    norb, nw = 5, 3
    τ = [0.5 * noise(i, j, 77) for i in 1:3, j in 1:norb]
    hops = generic_hops(norb; onsite=3.0)
    trial = [cnoise(i, j, 9) for i in 1:norb, j in 1:nw]
    for (order, N) in ((1, (3, 4, 2)), (2, (5, 5, 5)))
        d = tb_data(TRICLINIC, τ, hops, N; order)
        @test minimum(d.eig[nw+1, :]) - maximum(d.eig[nw, :]) > 1          # isolated group
        m = tb_model(d, 1:nw, trial)
        bv, nk = m.bvectors, length(d.kfrac)
        order == 2 && @test minimum(bv.wb) < 0
        U = initial_gauge(m.A)
        Mrot = rotate_overlaps(m.M, U, bv.kpb)
        W.apply_rotation!(U, Mrot, bv.kpb, W.expm_all(0.3 .* generators(nw, nk, 1)))
        X = generators(nw, nk, 2)
        fourw = 4 * sum(@view bv.wb[:, 1])
        function check(Ω, G)
            along(s) = (Ms = copy(Mrot);
                        W.apply_rotation!(copy(U), Ms, bv.kpb, W.expm_all(X .* (s / fourw))); Ω(Ms))
            @test -real(dot(G, X)) / fourw ≈ derivative(along) rtol = 1e-6
            @test all(k -> G[:, :, k] ≈ -G[:, :, k]', 1:nk)
        end
        sr = compute_spread(Mrot, bv)
        check(M -> compute_spread(M, bv).Ω, W.omega_gradient(Mrot, bv, sr.centres))
        # Guides one period of the shortest b-vector away select another branch of the logarithm.
        guides = sr.centres .+ [2π / minimum(norm, eachcol(bv.bvec[:, :, 1])) * (i == 1)
                                for i in 1:3, n in 1:nw]
        guided = compute_spread(Mrot, bv; guides)
        @test norm(guided.centres - sr.centres) > 1
        check(M -> compute_spread(M, bv; guides).Ω,
              W.omega_gradient(Mrot, bv, guided.centres; guides))
        for constrain in (false, true)
            sl = SLWF(2, 0.7, constrain, sr.centres[:, 1:2] .+ 0.4)
            check(M -> slwf_omega(M, bv, sl).ΩC, slwf_gradient(Mrot, bv, sl))
        end
        ssd = W.ss_data(bv)
        check(M -> W.ss_spread(M, bv, ssd).Ω, W.ss_gradient(Mrot, bv, ssd))

        @test sr.Ω ≈ sr.ΩI + sr.ΩOD + sr.ΩD atol = 1e-12
        @test sr.Ω ≈ sum(sr.spreads) atol = 1e-12
        M2 = copy(Mrot)
        W.apply_rotation!(copy(U), M2, bv.kpb, W.expm_all(generators(nw, nk, 3)))
        @test compute_spread(M2, bv).ΩI ≈ sr.ΩI atol = 1e-11
        P = [d.C[:, 1:nw, k] * d.C[:, 1:nw, k]' for k in 1:nk]
        ΩI = sum(1:nk) do k
            sum(1:bv.nntot) do b
                D = Diagonal([cis(-dot(bv.bvec[:, b, k], TRICLINIC * τ[:, j])) for j in 1:norb])
                bv.wb[b, k] * (nw - real(tr(P[k] * D * P[bv.kpb[b, k]] * D'))) / nk
            end
        end
        @test sr.ΩI ≈ ΩI atol = 1e-11

        t = SVector(0.21, -0.13, 0.17)
        shifted = tb_model(tb_data(TRICLINIC, τ .+ TRICLINIC \ t, hops, N; order), 1:nw, trial)
        s0 = compute_spread(rotate_overlaps(m.M, U, bv.kpb), bv)
        s1 = compute_spread(rotate_overlaps(shifted.M, U, bv.kpb), bv)
        @test s1.centres ≈ s0.centres .+ t atol = 1e-12
        @test s1.spreads ≈ s0.spreads atol = 1e-11
        @test [s1.ΩI, s1.ΩOD, s1.ΩD] ≈ [s0.ΩI, s0.ΩOD, s0.ΩD] atol = 1e-11

        # Both minimisers stop at a stationary point of the same value; Ω_I does not move.
        order == 1 || continue
        rcg = wannierise(m)
        w90 = wannierise(m; algorithm=:w90, num_iter=400)
        @test rcg.converged && issorted(rcg.omega_trace; rev=true)
        @test rcg.spread.Ω ≈ w90.spread.Ω atol = 1e-9
        @test rcg.spread.Ω < sr.Ω - 1
        @test norm(W.omega_gradient(w90.Mrot, bv, w90.spread.centres)) < 1e-6
        @test rcg.spread.ΩI ≈ sr.ΩI atol = 1e-11
        @test all(k -> rcg.U[:, :, k]' * rcg.U[:, :, k] ≈ I, 1:nk)
        @test rcg.Mrot ≈ rotate_overlaps(m.M, rcg.U, bv.kpb) atol = 1e-11
    end
end

# ---------------------------------------------------------------------------
@testset "default optimiser: leaves the points where a diagonal overlap vanishes" begin
    # Fact: when all bands of a model of point orbitals are taken, the orbitals themselves are the
    # maximally localised functions and Ω = 0. A pure descent from random gauges often stops far
    # above, at a zero of an M_nn, where the phase winds and Ω is not smooth. Rounding decides which
    # way such a point is left, so only the statistics over 12 starts are the same on all machines.
    N, norb = (4, 4, 1), 2
    d = tb_data(TRICLINIC, [0.13 -0.2; 0.05 0.27; 0.1 -0.15], generic_hops(norb), N)
    bv = tb_model(d, 1:norb, Matrix{ComplexF64}(I, norb, norb)).bvectors
    runs = map(1:12) do seed
        U = stack(X -> W.expm_antiherm(2X), eachslice(generators(norb, prod(N), seed); dims=3))
        localize(U, rotate_overlaps(d.M, U, d.kpb), bv)
    end
    # Every run that reports convergence is at a stationary point.
    gradient(r) = norm(W.omega_gradient(r.Mrot, bv, r.spread.centres))
    @test count(r -> r.converged, runs) >= 9
    @test all(r -> gradient(r) < 1e-2, filter(r -> r.converged, runs))
    # The runs that met a singular point (Ω rises only in the step away from it) end lower.
    rise(r) = findfirst(>(1e-9), diff(r.omega_trace))
    escaped = filter(r -> rise(r) !== nothing, runs)
    @test length(escaped) >= 2
    @test all(r -> r.spread.Ω <= minimum(r.omega_trace) + 1e-9, runs)
    @test count(r -> r.spread.Ω < r.omega_trace[rise(r)] - 1, escaped) >= length(escaped) / 2
    @test count(r -> abs(r.spread.Ω) < 1e-7, runs) >= 9
end

# ---------------------------------------------------------------------------
@testset "tight-binding model: its own H(R), centres, bands and r(R) come back" begin
    # Fact: point-like orbitals are Wannier functions of zero spread, the global minimum. From any
    # trial orbitals the minimiser must return Ω = 0, the orbital positions, and an H(R) that is the
    # model's, so that the interpolated bands are exact at every k. ⟨0m|r|Rn⟩ = δ_R0 δ_mn τ_n.
    norb = 4
    τ = [0.45 * noise(i, j, 77) for i in 1:3, j in 1:norb]
    hops = generic_hops(norb)
    d = tb_data(TRICLINIC, τ, hops, (3, 4, 3))
    kpath = [SVector(0.137, 0.291, -0.413), SVector(0.5, 0.25, 0.1), SVector(-0.31, 0.77, 0.05)]
    exact = stack(k -> eigvals(Hermitian(d.H(k))), kpath)
    centres = TRICLINIC * τ

    m = tb_model(d, 1:norb, Matrix{ComplexF64}(I, norb, norb))
    res = run_wannier(m)
    @test abs(res.spread.Ω) < 1e-12
    @test res.spread.centres ≈ centres atol = 1e-12
    H = hamiltonian_operator(m, res)
    for (ir, R) in enumerate(H.irvec)
        model = R == (0, 0, 0) ? (hops[R] + hops[R]') / 2 : haskey(hops, R) ? hops[R] :
                haskey(hops, .-R) ? Matrix(hops[.-R]') : zeros(norb, norb)
        @test H.data[:, :, ir, 1] / H.ndegen[ir] ≈ model atol = 1e-12
    end
    r = position_operator(m, res)
    for (ir, R) in enumerate(r.irvec), c in 1:3
        @test r.data[:, :, ir, c] ≈ (R == (0, 0, 0) ? Diagonal(centres[c, :]) : zeros(norb, norb)) atol = 1e-12
    end

    random = tb_model(d, 1:norb, [cnoise(i, j, 21) for i in 1:norb, j in 1:norb])
    @test compute_spread(rotate_overlaps(random.M, initial_gauge(random.A), d.kpb),
                         random.bvectors).Ω > 0.5
    # Ω = 0 fixes every function only up to a lattice vector (which one depends on rounding), so
    # functions are first moved back to the home cell: w_n(r) → w_n(r + s) is U_kn → e^{2πik·s} U_kn.
    nearest(centre) = argmin(j -> norm(mod.(TRICLINIC \ centre - τ[:, j] .+ 0.5, 1) .- 0.5), 1:norb)
    phases(shift) = [cispi(2 * dot(k, shift[:, n])) for _ in 1:1, n in 1:norb, k in d.kfrac]
    recentred(U) = compute_spread(rotate_overlaps(random.M, U, d.kpb), random.bvectors).centres
    away = [1 0 0 0; 0 0 -1 0; 0 0 1 0]                             # a deliberate shift, undone below
    for algorithm in (:rcg, :w90), displaced in (false, true)
        res = run_wannier(random; algorithm, num_iter=2000)
        @test abs(res.spread.Ω) < 1e-9
        displaced && (res.U .*= conj.(phases(away)))
        moved = recentred(res.U)
        found = [nearest(moved[:, n]) for n in 1:norb]
        @test sort(found) == 1:norb
        shift = round.(TRICLINIC \ moved - τ[:, found])
        @test moved ≈ centres[:, found] + TRICLINIC * shift atol = 1e-6
        @test interpolate(random, res, d.kfrac) ≈ d.eig atol = 1e-10       # any gauge, on the mesh
        res.U .*= phases(shift)
        @test recentred(res.U) ≈ centres[:, found] atol = 1e-6
        @test interpolate(random, res, kpath) ≈ exact atol = 1e-6
    end
end

# ---------------------------------------------------------------------------
@testset "position operator: sign, prefactor and order of convergence" begin
    # Fact: Wannier functions w_n = Σ_j φ_j O_jn, a constant unitary mixture of point-like orbitals,
    # have ⟨0m|r|0n⟩ = Σ_j conj(O_jm) τ_j O_jn and no element for R ≠ 0. The finite-difference Berry
    # connection reproduces the Hermitian off-diagonal part up to O(h^{2n}) at order n.
    norb = 3
    τ = [0.45 * noise(i, j, 77) for i in 1:3, j in 1:norb]
    O = W.expm_antiherm(generators(norb, 1, 5)[:, :, 1])
    exact = [O' * Diagonal((TRICLINIC * τ)[c, :]) * O for c in 1:3]
    @test maximum(abs, exact[1] - Diagonal(exact[1])) > 0.1
    errors = map(1:3) do order
        m = tb_model(tb_data(TRICLINIC, τ, generic_hops(norb), (7, 7, 7); order), 1:norb, O)
        U = initial_gauge(m.A)
        Mrot = rotate_overlaps(m.M, U, m.bvectors.kpb)
        sr = compute_spread(Mrot, m.bvectors)
        res = W.WannierResult(U, Mrot, m.eig, sr, false, sr.ΩI, 0, true, nothing)
        r = position_operator(m, res)
        home = findfirst(==((0, 0, 0)), r.irvec)
        @test all(ir -> ir == home || maximum(abs, r.data[:, :, ir, :]) < 1e-12, eachindex(r.irvec))
        maximum(c -> maximum(abs, r.data[:, :, home, c] - exact[c]), 1:3)
    end
    @test errors[1] < 0.03 && errors[2] < 1e-3 && errors[3] < 1e-4
    @test errors[1] > 10 * errors[2] > 100 * errors[3]
end

# ---------------------------------------------------------------------------
@testset "Wigner–Seitz vectors by brute force; minimal-distance images" begin
    # Fact: R belongs to the set iff no supercell translation shortens it; its degeneracy is the
    # number of images of the same length. Checked against a search over a much larger box.
    for (A, N) in ((TRICLINIC, (3, 4, 5)), ([2.0 1.9 0.0; 0.0 0.7 0.9; 0.3 0.0 2.6], (4, 2, 3)),
                   ([1.0 0.5 0; 0 sqrt(3)/2 0; 0 0 3.0], (6, 6, 1)))
        lattice = Lattice(A)
        irvec, ndegen = wigner_seitz(lattice, N)
        translations = [SVector(i, j, l) .* SVector(N) for i in -4:4 for j in -4:4 for l in -4:4]
        brute = Dict{NTuple{3,Int},Int}()
        for r1 in -2N[1]:2N[1], r2 in -2N[2]:2N[2], r3 in -2N[3]:2N[3]
            R = SVector(r1, r2, r3)
            lengths = [norm(lattice.A * (R + T)) for T in translations]
            norm(lattice.A * R) <= minimum(lengths) + 1e-7 &&
                (brute[Tuple(R)] = count(<=(norm(lattice.A * R) + 1e-7), lengths))
        end
        @test Dict(zip(irvec, ndegen)) == brute
        @test sum(1 ./ ndegen) ≈ prod(N)
    end

    # Fact: a hopping from orbital 1 to orbital 2 two cells to the left on a 4-point mesh, with the
    # orbitals at 0.05a and 0.95a, spans 1.1a. The lattice vectors ±2 are equally long, so the plain
    # Wigner–Seitz sum splits it between both images; the minimal-distance rule (Pizzi et al. 2020)
    # keeps the right one and makes the interpolation exact.
    # A real hopping of orbital 1 to itself two cells away is a true tie: half at each image.
    hops = Dict((0, 0, 0) => ComplexF64[0.2 0; 0 -0.4], (-2, 0, 0) => ComplexF64[0.15 0.8+0.3im; 0 0],
                (1, 0, 0) => ComplexF64[0.3 0; 0 -0.2], (-1, 0, 0) => ComplexF64[0 0.5; 0 0])
    d = tb_data([2.5 0 0; 0 6.0 0; 0 0 7.0], [0.05 0.95; 0 0; 0 0], hops, (4, 1, 1))
    m = tb_model(d, 1:2, Matrix{ComplexF64}(I, 2, 2))
    res = run_wannier(m)
    kpath = [SVector(x, 0.0, 0.0) for x in (0.11, 0.37, -0.43, 0.125)]
    exact = stack(k -> eigvals(Hermitian(d.H(k))), kpath)
    @test interpolate(m, res, kpath; use_ws_distance=true) ≈ exact atol = 1e-12
    @test maximum(abs, interpolate(m, res, kpath) - exact) > 0.1
    @test interpolate(m, res, d.kfrac; use_ws_distance=true) ≈ d.eig atol = 1e-12
    @test interpolate(m, res, d.kfrac) ≈ d.eig atol = 1e-12
end

# ---------------------------------------------------------------------------
@testset "disentanglement: exact subspace, frozen bands, stationarity" begin
    norb, nw = 5, 3
    τ = [0.5 * noise(i, j, 77) for i in 1:3, j in 1:norb]
    d = tb_data(TRICLINIC, τ, generic_hops(norb), (3, 4, 2))
    nk = length(d.kfrac)
    orbitals = Matrix{ComplexF64}(I, norb, norb)[:, 1:nw]
    m = tb_model(d, 1:norb, orbitals .+ 0.4 .* [cnoise(i, j, 9) for i in 1:norb, j in 1:nw])
    bv = m.bvectors
    @test maximum(d.eig[1, :]) > minimum(d.eig[2, :]) && maximum(d.eig[2, :]) > minimum(d.eig[3, :])
    projector(dis, k) = dis.Uopt[k] * dis.Uopt[k]'
    "Ω_I of the subspaces `V`, straight from its definition."
    omega_I(V) = sum(bv.wb[b, k] * (nw - sum(abs2, V[k]' * m.M[:, :, b, k] * V[bv.kpb[b, k]])) / nk
                     for k in 1:nk, b in 1:bv.nntot)

    # Fact: the span of nw point-like orbitals does not depend on k, so its Ω_I = 0, the lower bound.
    # Without frozen bands the iteration must find it from a different trial subspace, and Ω_I must
    # decrease monotonically without mixing.
    dis = disentangle(m; num_iter=2000, mix_ratio=1.0, conv_tol=1e-13)
    @test abs(dis.omega_I) < 1e-10
    @test all(k -> norm(projector(dis, k) - d.C[:, :, k]' * orbitals * orbitals' * d.C[:, :, k]) < 1e-6, 1:nk)
    trace = [step[3] for step in dis.omega_I_trace]
    @test trace[1] > 0.5 && all(diff(trace) .< 1e-12)
    # The subspace bands are those of the nw × nw orbital block of H(k).
    @test dis.eigval_opt ≈ stack(k -> eigvals(Hermitian(d.H(k)[1:nw, 1:nw])), d.kfrac) atol = 1e-6

    # Facts with a frozen window (SMV01 Sec. III.G): the frozen states lie in the subspace and keep
    # their energies; Ω_I is the value of its definition and of the spread decomposition; at
    # convergence the free part of V(k) is an eigenspace of Z(k), which makes Ω_I stationary and
    # minimal under variations of the free part; Ω_I cannot be lower than without the constraint.
    froz_max = 1.6
    dis = disentangle(m; froz_max, num_iter=3000, conv_tol=1e-13)
    wd = dis.window_data
    @test extrema(wd.num_frozen) == (1, 2)
    frozen = [(n, k) for k in 1:nk for n in 1:norb if d.eig[n, k] <= froz_max]
    @test all(((n, k),) -> norm((I - projector(dis, k))[:, n]) < 1e-12, frozen)
    @test all(((n, k),) -> minimum(abs, dis.eigval_opt[:, k] .- d.eig[n, k]) < 1e-12, frozen)
    @test dis.omega_I ≈ omega_I(dis.Uopt) atol = 1e-11
    @test dis.omega_I ≈ compute_spread(dis.Mrot0, bv).ΩI atol = 1e-11
    @test dis.omega_I > 0.5
    trace = [step[3] for step in dis.omega_I_trace]
    @test all(diff(trace) .< 1e-12)
    Z = W.zmatrix([[m.M[:, :, b, k] for b in 1:bv.nntot] for k in 1:nk], dis.Uopt, bv.kpb, bv.wb)
    for k in 1:nk
        free = wd.free_rows[k]
        Pfree = dis.Uopt[k][free, :] * dis.Uopt[k][free, :]'
        @test norm((I - Pfree) * Z[k][free, free] * Pfree) < 1e-9
    end
    # Trial orbitals whose span already holds the frozen states keep that span.
    @test all(k -> (V = W.trial_subspaces(copy.(dis.Uopt), wd, nw)[k]; V * V' ≈ projector(dis, k)), 1:nk)
    function perturbed(ε)
        map(1:nk) do k
            free, f = wd.free_rows[k], wd.num_frozen[k]
            δ = zeros(ComplexF64, norb, nw)
            δ[free, f+1:end] = [cnoise(i, j, k, 3) for i in free, j in f+1:nw]
            Matrix(qr(dis.Uopt[k] + ε * δ).Q)[:, 1:nw]
        end
    end
    rise = [omega_I(perturbed(ε)) - dis.omega_I for ε in (1e-2, -1e-2, 1e-3, -1e-3)]
    @test all(>(0), rise)
    @test rise[1] ≈ rise[2] rtol = 0.01                     # no first-order term
    @test rise[1] / rise[3] ≈ 100 rtol = 0.01               # second order

    # Fact: the result depends on the trial orbitals only through their span, and not on the phases
    # of the Bloch states.
    rotations = W.expm_all(generators(nw, nk, 4))
    rotated = deepcopy(m)
    phases = [cis(3 * noise(n, k, 8)) for n in 1:norb, k in 1:nk]
    rephased = deepcopy(m)
    for k in 1:nk
        rotated.A[:, :, k] = m.A[:, :, k] * rotations[:, :, k]
        rephased.A[:, :, k] = Diagonal(conj(phases[:, k])) * m.A[:, :, k]
        for b in 1:bv.nntot
            rephased.M[:, :, b, k] = Diagonal(conj(phases[:, k])) * m.M[:, :, b, k] *
                                     Diagonal(phases[:, bv.kpb[b, k]])
        end
    end
    dis_rotated = disentangle(rotated; froz_max, num_iter=3000, conv_tol=1e-13)
    dis_rephased = disentangle(rephased; froz_max, num_iter=3000, conv_tol=1e-13)
    @test dis_rotated.omega_I ≈ dis.omega_I atol = 1e-11
    @test dis_rephased.omega_I ≈ dis.omega_I atol = 1e-11
    for k in 1:nk
        @test projector(dis_rotated, k) ≈ projector(dis, k) atol = 1e-9
        @test Diagonal(phases[:, k]) * projector(dis_rephased, k) * Diagonal(conj(phases[:, k])) ≈
              projector(dis, k) atol = 1e-9
    end

    # The whole pipeline keeps Ω_I and the frozen energies at the mesh points.
    res = run_wannier(m; froz_max, dis_num_iter=3000)
    @test res.spread.ΩI ≈ dis.omega_I atol = 1e-9
    bands = interpolate(m, res, d.kfrac)
    @test all(((n, k),) -> minimum(abs, bands[:, k] .- d.eig[n, k]) < 1e-10, frozen)
end

# ---------------------------------------------------------------------------
@testset "Γ-point supercell against the k-mesh" begin
    # Fact: N_k k-points are one k-point of the N_k-fold supercell, whose Wannier functions are
    # |R n⟩ with ⟨R m|e^{−ib·r}|R' n⟩ = (1/N_k) Σ_k e^{ik·R − i(k+b)·R'} M_mn(k,b). The change of
    # basis is unitary, so Ω_I(supercell) = N_k Ω_I. The diagonal overlaps are e^{−ib·R} times the
    # k-average of M_nn(k,b): the supercell centres are those of the Stengel–Spaldin functional,
    # and its spreads are the Stengel–Spaldin ones plus the phase term Σ_b w_b φ_b² − |r̄|².
    norb, nw, N = 4, 2, (3, 2, 2)
    τ = [0.3 * noise(i, j, 77) for i in 1:3, j in 1:norb]
    d = tb_data(TRICLINIC, τ, generic_hops(norb; onsite=3.0), N)
    m = tb_model(d, 1:nw, [cnoise(i, j, 9) for i in 1:norb, j in 1:nw])
    bv, nk = m.bvectors, length(d.kfrac)
    Mrot = wannierise(m).Mrot

    Γ = [SVector(0.0, 0.0, 0.0)]
    supercell = Lattice(TRICLINIC * Diagonal(collect(N)))
    kpb, gpb, _ = W.mesh_neighbours(Γ, supercell, (1, 1, 1))
    bvs = W.build_bvectors(KGrid(Γ, (1, 1, 1)), supercell, kpb, gpb)
    @test bvs.nntot == bv.nntot
    cells = [k .* SVector(N) for k in mesh_kpoints(N)]
    Ms = zeros(ComplexF64, nw * nk, nw * nk, bvs.nntot, 1)
    for s in 1:bvs.nntot, k in 1:nk
        b = findfirst(b -> norm(bv.bvec[:, b, k] - bvs.bvec[:, s, 1]) < 1e-8, 1:bv.nntot)
        kb = d.kfrac[k] + d.lattice.B \ SVector{3}(bvs.bvec[:, s, 1])
        for (i, R) in enumerate(cells), (j, R′) in enumerate(cells)
            phase = cispi(2 * dot(d.kfrac[k], R) - 2 * dot(kb, R′)) / nk
            Ms[(i-1)*nw.+(1:nw), (j-1)*nw.+(1:nw), s, 1] .+= phase .* Mrot[:, :, b, k]
        end
    end
    sup = compute_spread(Ms, bvs)
    mesh = compute_spread(Mrot, bv)
    ssd = W.ss_data(bv)
    ss = W.ss_spread(Mrot, bv, ssd)
    @test sup.ΩI ≈ nk * mesh.ΩI atol = 1e-11
    @test sup.centres[:, 1:nw] ≈ ss.centres atol = 1e-12
    mean = W._mean_diagonal_overlaps(Mrot, ssd)
    phase_term = [sum(bv.wb[b, 1] * angle(mean[n, b])^2 for b in 1:bv.nntot) -
                  sum(abs2, ss.centres[:, n]) for n in 1:nw]
    @test sup.spreads[1:nw] ≈ ss.spreads .+ phase_term atol = 1e-12
    # The copies in the other cells are the same functions at r̄ + R. Far from the origin the
    # principal branch of Im ln M_nn fails; guiding centres at r̄ + R select the right one.
    guides = hcat((ss.centres .+ TRICLINIC * R for R in cells)...)
    guided = compute_spread(Ms, bvs; guides)
    @test guided.centres ≈ guides atol = 1e-11
    @test guided.spreads ≈ repeat(sup.spreads[1:nw], nk) atol = 1e-11
    @test maximum(sup.spreads) > 10 * maximum(guided.spreads)
    @test norm(mesh.centres - ss.centres) < 1e-3            # the two functionals differ at O(b²)
end

# ---------------------------------------------------------------------------
@testset "Γ-only Jacobi sweeps" begin
    # Fact: for real orbitals the sweeps maximise Σ_b w_b Σ_n |M_nn(b)|² over real rotations
    # (Gygi et al. 2003), i.e. they minimise Ω_I + Ω_OD. At convergence the gradient of that
    # objective along every real rotation vanishes; Ω_D is not part of it.
    supercell = Lattice([9.3 0.8 -0.6; 0.6 8.6 1.0; -1.8 0.2 10.4])
    Γ = [SVector(0.0, 0.0, 0.0)]
    half_kpb, half_gpb, _ = W.mesh_neighbours(Γ, supercell, (1, 1, 1); gamma_only=true)
    half = size(half_kpb, 1)
    kpb = ones(Int, 2half, 1)
    bv = W.build_bvectors(KGrid(Γ, (1, 1, 1)), supercell, kpb, cat(half_gpb, -half_gpb; dims=2))
    nw, npoints = 4, 9
    points = [supercell.A * SVector(noise(p, 1, 3), noise(p, 2, 3), noise(p, 3, 3)) .* 0.15
              for p in 1:npoints]
    Φ = Matrix(qr([noise(p, n, 4) for p in 1:npoints, n in 1:nw]).Q)[:, 1:nw]     # real orbitals
    M = stack(b -> Φ' * Diagonal([cis(-dot(bv.bvec[:, b, 1], r)) for r in points]) * Φ,
              1:bv.nntot)
    M = reshape(M, nw, nw, bv.nntot, 1)
    U0 = reshape(Matrix{ComplexF64}(I, nw, nw), nw, nw, 1)
    res = localize(U0, M, bv; algorithm=:gamma, num_iter=200)
    @test iszero(imag(res.U)) && res.U[:, :, 1]' * res.U[:, :, 1] ≈ I
    @test res.Mrot ≈ rotate_overlaps(M, res.U, kpb) atol = 1e-12
    @test res.spread.ΩOD < 0.5 * compute_spread(M, bv).ΩOD
    modulus_gradient = W._column_gradient((mnn, n, b, k) -> bv.wb[b, k] * conj(mnn), res.Mrot)
    @test norm(real(modulus_gradient)) < 1e-10
    # The unitary minimiser of the full spread ends lower, but only by the small Ω_D left over.
    full = localize(U0, M, bv; algorithm=:rcg)
    @test 0 <= res.spread.Ω - full.spread.Ω < 1e-3
end

# ---------------------------------------------------------------------------
@testset "SCDM projections" begin
    # Fact: if the bands span all functions on the real-space grid, the selected columns of the
    # density matrix are the grid points themselves: Ω = 0 and every centre is a distinct grid point.
    # This fixes the phase e^{−ik·r} of A_mn(k) = conj(ψ_mk(r_n)) and the order of the grid index.
    lattice = Lattice(TRICLINIC)
    ng, N = (3, 2, 2), (3, 4, 3)
    npts = prod(ng)
    kfrac = mesh_kpoints(N)
    nk = length(kfrac)
    kpb, gpb, _ = W.mesh_neighbours(kfrac, lattice, N)
    grid = [SVector(i / ng[1], j / ng[2], l / ng[3]) for l in 0:ng[3]-1 for j in 0:ng[2]-1 for i in 0:ng[1]-1]
    orthonormal(k, seed) = Matrix(qr([cnoise(p, n, k, seed) for p in 1:npts, n in 1:npts]).Q)
    "Overlaps of periodic parts; at the zone boundary u_{k+G}(r) = e^{−iG·r} u_k(r)."
    overlaps(u) = stack(Iterators.product(axes(kpb, 1), 1:nk)) do (b, k)
        phase = [cispi(-2 * dot(SVector{3}(gpb[:, b, k]), r)) for r in grid]
        u[k]' * Diagonal(repeat(phase, size(u[k], 1) ÷ npts)) * u[kpb[b, k]]     # spinors: up, down
    end
    spread(u, nb) = begin
        A = scdm_amn(k -> u[k], ng, kfrac, nb, nb)
        m = wannier_model(; unit_cell=TRICLINIC, kpoints=kfrac, mp_grid=N, num_wann=nb,
                          M=overlaps(u), A, kpb, gpb)
        compute_spread(rotate_overlaps(m.M, initial_gauge(m.A), kpb), m.bvectors)
    end
    u = [orthonormal(k, 31) for k in 1:nk]
    sr = spread(u, npts)
    @test abs(sr.Ω) < 1e-10
    onto(c) = findfirst(r -> norm(mod.(lattice.A \ c - r .+ 0.5, 1) .- 0.5) < 1e-9, grid)
    @test sort([onto(c) for c in eachcol(sr.centres)]) == 1:npts
    # The home cell is the one around the origin, where b·r stays away from the branch cut at ±π.
    @test all(abs.(lattice.A \ sr.centres) .< 0.5 + 1e-9)

    # Fact: the density matrix does not depend on the gauge of the bands, so neither do the
    # Wannier functions obtained from its columns.
    nb = 5
    u = [orthonormal(k, 31)[:, 1:nb] for k in 1:nk]
    v = [u[k] * W.expm_antiherm(generators(nb, 1, 40 + k)[:, :, 1]) for k in 1:nk]
    su, sv = spread(u, nb), spread(v, nb)
    @test su.ΩI > 1
    @test sv.Ω ≈ su.Ω atol = 1e-10
    @test sv.centres ≈ su.centres atol = 1e-10

    # Fact, spinors: all functions on the grid with two spin components give every grid point twice.
    # Without spin-orbit coupling the spinor bands are (u, 0) and (0, u) in any mixture, and the
    # spinor Wannier functions are the scalar ones, once for each spin.
    w = [Matrix(qr([cnoise(p, n, k, 32) for p in 1:2npts, n in 1:2npts]).Q) for k in 1:nk]
    sw = spread(w, 2npts)
    @test abs(sw.Ω) < 1e-10
    @test sort([onto(c) for c in eachcol(sw.centres)]) == repeat(1:npts, inner=2)
    w = [kron([1 0; 0 1], u[k]) * W.expm_antiherm(generators(2nb, 1, 50 + k)[:, :, 1]) for k in 1:nk]
    sw = spread(w, 2nb)
    @test sw.Ω ≈ 2su.Ω atol = 1e-10
    @test sort(sw.spreads) ≈ repeat(sort(su.spreads), inner=2) atol = 1e-10
    @test_throws ErrorException scdm_amn(k -> w[k][1:end-1, :], ng, kfrac, 2nb, 2nb)

    @test W.erfc_(0.5) ≈ 0.4795001221869535 atol = 1e-15
    @test W.erfc_(2.5) ≈ 4.069520174449589e-4 atol = 1e-18
    @test W.erfc_(-1.0) ≈ 1.842700792949715 atol = 1e-15
end

# ---------------------------------------------------------------------------
@testset "symmetry-adapted Wannier functions under inversion" begin
    # Model with inversion symmetry: orbital 1 (even) at the origin, orbital 2 (odd) at a₁/2 and an
    # even pair at ±τ. Inversion maps the Bloch sum of orbital j at k to p_j e^{ik·S_j} times that of
    # orbital π(j) at −k, where −τ_j = τ_π(j) + S_j. These matrices D(k) are the Wannier
    # representation, and d(k) = C(−k)† D(k) C(k) the band representation (Sakuma 2013).
    norb, N = 4, (3, 2, 2)
    τ3 = SVector(0.21, 0.13, -0.17)
    τ = hcat(SVector(0.0, 0, 0), SVector(0.5, 0, 0), τ3, -τ3)
    partner, parity = [1, 2, 4, 3], [1, -1, 1, 1]
    shift = [SVector(0, 0, 0), SVector(-1, 0, 0), SVector(0, 0, 0), SVector(0, 0, 0)]
    D(k) = [i == partner[j] ? parity[j] * cispi(2 * dot(k, shift[j])) : 0.0im for i in 1:norb, j in 1:norb]
    hops = generic_hops(norb)
    generic(k) = bloch_hamiltonian(hops, k)
    d = tb_data(TRICLINIC, τ, hops, N; H=k -> (generic(k) + D(-k) * generic(-k) * D(-k)') / 2)
    nk = length(d.kfrac)
    index(k) = findfirst(q -> norm(mod.(q - k .+ 0.5, 1) .- 0.5) < 1e-9, d.kfrac)
    minus = [index(-k) for k in d.kfrac]
    ir2ik = [k for k in 1:nk if k <= minus[k]]
    ik2ir = [findfirst(==(min(k, minus[k])), ir2ik) for k in 1:nk]
    kptsym = [g == 1 ? k : minus[k] for g in 1:2, k in ir2ik]
    d_wann = stack(Iterators.product(1:2, ir2ik)) do (g, k)
        g == 1 ? Matrix{ComplexF64}(I, norb, norb) : D(d.kfrac[k])
    end
    d_band = stack(Iterators.product(1:2, ir2ik)) do (g, k)
        g == 1 ? Matrix{ComplexF64}(I, norb, norb) : d.C[:, :, minus[k]]' * D(d.kfrac[k]) * d.C[:, :, k]
    end
    sym = Sitesym(2, length(ir2ik), ik2ir, ir2ik, kptsym, d_wann, d_band)
    @test all(ir -> d_band[:, :, 2, ir]' * d_band[:, :, 2, ir] ≈ I, eachindex(ir2ik))
    violation(U) = maximum(eachindex(ir2ik)) do ir
        norm(U[:, :, kptsym[2, ir]] - d_band[:, :, 2, ir] * U[:, :, ir2ik[ir]] * d_wann[:, :, 2, ir]')
    end

    # Fact: the orbitals themselves are symmetry-adapted, so their gauge C(k)† is left alone.
    orbital_gauge = stack(k -> Matrix(d.C[:, :, k]'), 1:nk)
    @test symmetrize_u!(copy(orbital_gauge), sym, d_band, d_wann) ≈ orbital_gauge atol = 1e-12

    m = tb_model(d, 1:norb, [cnoise(i, j, 21) for i in 1:norb, j in 1:norb])
    bv = m.bvectors
    U = symmetrize_u!(initial_gauge(m.A), sym, d_band, d_wann)
    @test violation(U) < 1e-12 && all(k -> U[:, :, k]' * U[:, :, k] ≈ I, 1:nk)

    # Fact: along a symmetric generator X(−k) = D X(k) D† the gauge stays symmetric, and the slope
    # of Ω is given by the gradient collected at the representatives alone.
    Mrot = rotate_overlaps(m.M, U, bv.kpb)
    G = W.omega_gradient(Mrot, bv, compute_spread(Mrot, bv).centres)
    X = generators(norb, nk, 5)
    for (ir, k) in enumerate(ir2ik)
        minus[k] == k || continue
        X[:, :, k] = (X[:, :, k] + d_wann[:, :, 2, ir]' * X[:, :, k] * d_wann[:, :, 2, ir]) / 2
    end
    W.symmetrize_rotation!(X, sym)
    fourw = 4 * sum(@view bv.wb[:, 1])
    function moved(s)
        Us, Ms = copy(U), copy(Mrot)
        W.apply_rotation!(Us, Ms, bv.kpb, W.expm_all(X .* (s / fourw)))
        return Us, Ms
    end
    @test violation(moved(0.3)[1]) < 1e-12
    slope = derivative(s -> compute_spread(moved(s)[2], bv).Ω)
    @test abs(slope) > 1e-3
    @test -real(dot(G, X)) / fourw ≈ slope rtol = 1e-6
    @test -real(dot(symmetrize_gradient!(copy(G), sym), X)) / fourw ≈ slope rtol = 1e-6

    # Fact: the global minimum (the orbitals, Ω = 0) is symmetric, so the constrained minimisation
    # must reach it.
    res = wannierise(m; sitesym=sym)
    @test abs(res.spread.Ω) < 1e-8
    @test violation(res.U) < 1e-10
end

# ---------------------------------------------------------------------------
# Symmetry-adapted functions for general space groups {W|t}: x → W x + t in fractional coordinates.

"All operations generated by `generators`, modulo lattice translations."
function space_group(generators)
    key(W3, t) = (W3, mod.(round.(Int, 24t), 24))
    ops = [(SMatrix{3,3,Int}(I), SVector(0.0, 0.0, 0.0))]
    seen = Set([key(ops[1]...)])
    for (W1, t1) in ops, (W2, t2) in generators           # `ops` grows while the loop runs
        g = (W2 * W1, W2 * t1 + t2)
        key(g...) in seen || (push!(seen, key(g...)); push!(ops, g))
    end
    return ops
end

"""
Model with the symmetry of `ops`: s and p orbitals at `sites = [(τ, :s or :p, energy), ...]`, a set of
sites that the group permutes. The generic hoppings are averaged, H(k) = avg_g D_g(g⁻¹k) H(g⁻¹k)
D_g(g⁻¹k)†, where g|j,k⟩ = Σ_i |i,gk⟩ D_g(k)_ij. An operation that moves site n to site n' + S gives
the phase e^{−2πi (gk)·S}, times the Cartesian rotation for p orbitals.
"""
function space_group_model(A, sites, ops, N; hop)
    dims = [kind == :p ? 3 : 1 for (_, kind, _) in sites]
    offset = cumsum([0; dims])
    norb = offset[end]
    τ = reduce(hcat, [repeat(collect(s[1]), 1, m) for (s, m) in zip(sites, dims)])
    onsite = reduce(vcat, [fill(s[3], m) for (s, m) in zip(sites, dims)])
    rotated(g, k) = inv(SMatrix{3,3,Float64}(g[1]))' * k
    function D((W3, t), k)
        out = zeros(ComplexF64, norb, norb)
        for (n, (x, kind, _)) in enumerate(sites)
            image = W3 * x + t
            n2 = findfirst(s -> s[2] == kind && norm(image - s[1] - round.(image - s[1])) < 1e-6, sites)
            phase = cispi(-2 * dot(rotated((W3, t), k), round.(image - sites[n2][1])))
            block = kind == :p ? A * W3 * inv(A) : ones(1, 1)
            out[offset[n2]+1:offset[n2+1], offset[n]+1:offset[n+1]] = phase * block
        end
        return out
    end
    hops = Dict(R => hop / 0.3 * t for (R, t) in generic_hops(norb; onsite=0.0))
    hops[(0, 0, 0)] += Diagonal(onsite)
    H(k) = sum(ops) do g
        q = SMatrix{3,3,Float64}(g[1])' * k                                     # g⁻¹k
        Dg = D(g, q)
        Dg * bloch_hamiltonian(hops, q) * Dg'
    end / length(ops)
    d = tb_data(A, τ, hops, N; H)

    index(k) = findfirst(q -> norm(mod.(q - k .+ 0.5, 1) .- 0.5) < 1e-7, d.kfrac)
    ik2ir, ir2ik = zeros(Int, length(d.kfrac)), Int[]
    for k in eachindex(d.kfrac)
        ik2ir[k] > 0 && continue
        push!(ir2ik, k)
        foreach(g -> ik2ir[index(rotated(g, d.kfrac[k]))] = length(ir2ik), ops)
    end
    kptsym = [index(rotated(g, d.kfrac[k])) for g in ops, k in ir2ik]
    d_wann = stack(D(g, d.kfrac[k]) for g in ops, k in ir2ik)
    d_band = stack(d.C[:, :, kptsym[g, i]]' * d_wann[:, :, g, i] * d.C[:, :, ir2ik[i]]
                   for g in eachindex(ops), i in eachindex(ir2ik))
    symmetry(bands, orbitals) = Sitesym(length(ops), length(ir2ik), ik2ir, ir2ik, kptsym,
                                        d_wann[orbitals, orbitals, :, :], d_band[bands, bands, :, :], 1e-9)
    return (; d, symmetry, norb)
end

symmetry_violation(U, s) = maximum(
    norm(U[:, :, s.kptsym[g, i]] - s.d_band[:, :, g, i] * U[:, :, s.ir2ik[i]] * s.d_wann[:, :, g, i]')
    for g in 1:s.nsym, i in 1:s.nkptirr)

@testset "symmetry-adapted Wannier functions: cubic group and screw axis" begin
    x(a, b, c) = SVector{3,Float64}(a, b, c)
    # Cubic rotation group O (24 operations): p orbitals at the body centre are mixed by the
    # rotations, and the three edge centres are permuted.
    cubic = space_group([(SMatrix{3,3}([0 -1 0; 1 0 0; 0 0 1]), x(0, 0, 0)),
                         (SMatrix{3,3}([0 0 1; 1 0 0; 0 1 0]), x(0, 0, 0))])
    cubic_sites = [(x(0, 0, 0), :s, 1.0), (x(1/2, 1/2, 1/2), :p, 0.0),
                   (x(1/2, 0, 0), :s, 9.0), (x(0, 1/2, 0), :s, 9.0), (x(0, 0, 1/2), :s, 9.0)]
    # P3₁21, the group of tellurium: threefold screw axis and twofold axes across it.
    screw = space_group([(SMatrix{3,3}([0 -1 0; 1 -1 0; 0 0 1]), x(0, 0, 1/3)),
                         (SMatrix{3,3}([0 1 0; 1 0 0; 0 0 -1]), x(0, 0, 0))])
    orbit(u) = (x(u, 0, 1/3), x(0, u, 2/3), x(-u, -u, 0))
    screw_sites = [[(s, :s, 0.0) for s in orbit(0.27)]; [(s, :p, 1.2) for s in orbit(0.27)];
                   [(s, :s, 10.0) for s in orbit(0.55)]]
    @test length(cubic) == 24 && length(screw) == 6

    # Wannier functions for a subset of the orbitals out of more bands. `reference`: Ω_I and Ω of
    # wannier90.x 4.0.4 with site_symmetry = .true. for the same matrix elements.
    cases = ((; A=Matrix(3.9I(3)), sites=cubic_sites, ops=cubic, N=(4, 4, 4), hop=0.6, bands=1:4,
              orbitals=2:4, reference=(0.117485211, 0.117586437)),
             (; A=[4.4 -2.2 0; 0 2.2*sqrt(3) 0; 0 0 5.9], sites=screw_sites, ops=screw, N=(3, 3, 3),
              hop=0.45, bands=1:12, orbitals=1:3, reference=(0.177111941, 0.177296491)))
    for c in cases
        model = space_group_model(c.A, c.sites, c.ops, c.N; c.hop)
        d, nk = model.d, length(model.d.kfrac)
        full = model.symmetry(1:model.norb, 1:model.norb)

        # Fact: the band representation is unitary, and the gauge of the orbitals is symmetric.
        @test all(D -> D' * D ≈ I, eachslice(full.d_band; dims=(3, 4)))
        orbital_gauge = stack(k -> Matrix(d.C[:, :, k]'), 1:nk)
        @test symmetry_violation(orbital_gauge, full) < 1e-11
        @test symmetrize_u!(copy(orbital_gauge), full, full.d_band, full.d_wann) ≈ orbital_gauge atol = 1e-10

        # Fact: a gauge without symmetry becomes symmetric.
        generic = initial_gauge(stack(k -> [cnoise(i, j, k) for i in 1:model.norb, j in 1:model.norb], 1:nk))
        @test symmetry_violation(generic, full) > 0.1
        @test symmetry_violation(symmetrize_u!(generic, full, full.d_band, full.d_wann), full) < 1e-10

        sym = model.symmetry(c.bands, c.orbitals)
        G = Matrix{ComplexF64}(I, model.norb, model.norb)[:, c.orbitals]
        m = tb_model(d, c.bands, G)
        dis = disentangle(m; sitesym=sym, num_iter=800, mix_ratio=1.0, conv_tol=1e-13)
        res = localize(dis.U0, dis.Mrot0, m.bvectors; sitesym=W.wannier_only(sym))
        gauge = stack(k -> dis.Uopt[k] * res.U[:, :, k], 1:nk)
        @test res.spread.ΩI ≈ c.reference[1] atol = 1e-6
        @test res.spread.Ω ≈ c.reference[2] atol = 1e-6
        # The functions keep the site symmetry: equal spreads, centres that the operations permute.
        @test symmetry_violation(gauge, sym) < 1e-10
        @test maximum(res.spread.spreads) - minimum(res.spread.spreads) < 1e-9
        centres = [d.lattice.A \ SVector{3}(r) for r in eachcol(res.spread.centres)]
        same(a, b) = norm(mod.(a - b .+ 0.5, 1) .- 0.5) < 1e-7
        @test all(g -> all(r -> any(s -> same(g[1] * r + g[2], s), centres), centres), c.ops)
    end
end

# ---------------------------------------------------------------------------
@testset "ballistic transport: Green functions by recursion, channel counting" begin
    H00 = [0.1 0.4 0.0; 0.4 -0.3 0.2; 0.0 0.2 0.5]
    H01 = [0.6 0.1 0.0; 0.0 0.3 0.2; 0.1 0.0 0.0]
    Hk(k) = H00 + H01 * cis(k) + H01' * cis(-k)

    # Fact: the surface Green function of a half-chain obeys g = (z − H00 − V g V†)⁻¹, V the coupling
    # to the next layer; iterating it adds one layer at a time. The lead self-energies H01 T and
    # H01† T̄ of the decimation must equal V g V†. The Green function of the infinite chain is the
    # Brillouin-zone average of (z − H(k))⁻¹.
    z = 0.2 + 0.05im
    T, Tbar = tran_transfer(H00, H01, z)
    function surface(V)
        g = inv(z * I - H00)
        for _ in 1:3000
            g = inv(z * I - H00 - V * g * V')
        end
        return g
    end
    @test H01 * T ≈ H01 * surface(H01) * H01' atol = 1e-12
    @test H01' * Tbar ≈ H01' * surface(Matrix(H01')) * H01 atol = 1e-12
    nkk = 2000
    @test inv(z * I - H00 - H01 * T - H01' * Tbar) ≈
          sum(inv(z * I - Hk(2π * j / nkk)) for j in 1:nkk) / nkk atol = 1e-12

    # Fact (Landauer): the conductance of a perfect chain in units of 2e²/h is the number of
    # right-moving Bloch states at E, and the density of states per layer is Σ 1/(2π|dε/dk|) over
    # the crossings. Both are found here from the bands on a fine k-mesh. The energies stay 0.05 eV
    # away from the band edges, where the lead broadening of 0.5 meV matters.
    ks = range(0, 2π; length=20001)
    bands = stack(k -> eigvals(Hermitian(Hk(k))), ks)
    edges = [bands[n, i] for n in 1:3, i in 2:length(ks)-1
             if (bands[n, i] - bands[n, i-1]) * (bands[n, i+1] - bands[n, i]) < 0]
    append!(edges, bands[:, 1])
    energies, qc, dos = transport_bulk(H00, H01; win_min=-2.0, win_max=2.0, energy_step=0.0625)
    seen = Set{Int}()
    for (E, q, ρ) in zip(energies, qc, dos)
        minimum(abs, edges .- E) > 0.05 || continue
        crossings = [(n, i) for n in 1:3, i in 1:length(ks)-1 if (bands[n, i] - E) * (bands[n, i+1] - E) < 0]
        push!(seen, length(crossings) ÷ 2)
        @test q ≈ length(crossings) / 2 atol = 2e-3
        exact = sum(((n, i),) -> step(ks) / (2π * abs(bands[n, i+1] - bands[n, i])), crossings; init=0.0)
        @test ρ ≈ exact atol = 5e-3 rtol = 1e-2
    end
    @test seen == Set(0:2)

    # Fact: a two-leg ladder with rung hopping t′ has the bands ±t′ + 2t cos k: the conductance
    # counts the open ones and the density of states is the sum of two chain densities.
    t, t′ = -0.7, 0.45
    energies, qc, dos = transport_bulk([0 t′; t′ 0], [t 0; 0 t]; win_min=-2.0, win_max=2.0, energy_step=0.0625)
    inside(E, s) = 4t^2 - (E - s * t′)^2
    for (E, q, ρ) in zip(energies, qc, dos)
        minimum(abs(E - s * t′ - e) for s in (1, -1), e in (2t, -2t)) > 0.05 || continue
        @test q ≈ (inside(E, 1) > 0) + (inside(E, -1) > 0) atol = 1e-3
        @test ρ ≈ sum(inside(E, s) > 0 ? 1 / (π * sqrt(inside(E, s))) : 0.0 for s in (1, -1)) atol = 5e-3 rtol = 1e-2
    end
end

@testset "ballistic transport: principal layers of a Wannierised chain" begin
    # Fact: the layers cut from H(R) of a chain with hoppings to first and second neighbours carry
    # the bands ε0 + 2t cos k + 2t₂ cos 2k of the model.
    a, ε0, t, t2 = 2.0, 0.1, -0.7, 0.2
    hops = Dict((0, 0, 0) => fill(ε0 + 0im, 1, 1), (0, 0, 1) => fill(t + 0im, 1, 1),
                (0, 0, 2) => fill(t2 + 0im, 1, 1))
    band(k) = ε0 + 2t * cos(k) + 2t2 * cos(2k)
    ks = range(0, 2π; length=101)
    function chain_bands(nk)
        m = tb_model(tb_data([6.0 0 0; 0 6.0 0; 0 0 a], zeros(3, 1), hops, (1, 1, nk)), 1:1,
                     ones(ComplexF64, 1, 1))
        res = run_wannier(m)
        H = hamiltonian_operator(m, res)
        H00, H01, P = transport_from_tb(m.lattice, H.irvec, H.data[:, :, :, 1], res.spread.centres,
                                        (1, 1, nk); fermi_energy=0.0)
        return [minimum(abs, eigvals(Hermitian(H00 + H01 * cis(k * P) + H01' * cis(-k * P))) .- band(k))
                for k in ks]
    end
    @test maximum(chain_bands(5)) < 1e-12
    @test maximum(chain_bands(7)) < 1e-12
    # Fact: H00 holds ⟨0 i|H|0 j⟩ and H01 the coupling ⟨0 i|H|P j⟩ to the next layer along +z.
    onsite, forward = [0.2 0.1; 0.1 -0.4], [0.3 0.5; 0.0 -0.2]
    two = tb_data([6.0 0 0; 0 6.0 0; 0 0 a], [0 0; 0 0; 0.1 0.6],
                  Dict((0, 0, 0) => complex(onsite), (0, 0, 1) => complex(forward)), (1, 1, 5))
    m = tb_model(two, 1:2, Matrix{ComplexF64}(I, 2, 2))
    res = run_wannier(m)
    H = hamiltonian_operator(m, res)
    H00, H01, P = transport_from_tb(m.lattice, H.irvec, H.data[:, :, :, 1], res.spread.centres,
                                    (1, 1, 5); fermi_energy=0.25, hr_cutoff=1e-10)
    @test P == 1
    @test H00 ≈ onsite - 0.25I atol = 1e-12
    @test H01 ≈ forward atol = 1e-12

    # On an even mesh the second-neighbour element lies half a supercell away; the images ±N/2 share
    # it (taking it whole at both would add 2t₂ cos 2k to the band).
    @test maximum(chain_bands(4)) < 1e-12

    # A complex hopping t e^{iφ} has the band 2|t| cos(k + φ), with one open channel for |E| < 2|t|
    # whatever the phase.
    lattice = Lattice([5.0 0 0; 0 5.0 0; 0 0 1.0])
    hop = 0.7 * cis(1.0)
    Hr = zeros(ComplexF64, 1, 1, 7)
    Hr[1, 1, 5], Hr[1, 1, 3] = hop, conj(hop)
    H00, H01, _ = transport_from_tb(lattice, [(0, 0, n) for n in -3:3], Hr, zeros(3, 1), (1, 1, 7);
                                    fermi_energy=0.0)
    @test H01[1, 1] ≈ hop
    _, qc, _ = transport_bulk(H00, H01; win_min=-1.0, win_max=1.0, energy_step=1.0)
    @test qc ≈ ones(3) atol = 1e-5
end

end # module
