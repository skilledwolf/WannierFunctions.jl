# Split from the original monolithic runtests.jl — included by runtests.jl (common.jl
# provides REFROOT/DATAROOT, the shared GaAs/diamond models, and helpers).
@testset "Wannier90 test suite" begin

# =========================================================================
# (1) UNIT TESTS
# =========================================================================
@testset "Unit tests" begin

    # ---- .amn / .mmn / .eig parse dimensions ----
    @testset "I/O parse dimensions" begin
        if has_gaas()
            A, nb_a, nk_a, nw_a = read_amn(GAAS_SEED * ".amn")
            @test size(A) == (nb_a, nw_a, nk_a)
            @test (nb_a, nw_a, nk_a) == (4, 4, 8)      # GaAs 4 bands / 4 WF / 2×2×2

            M, kpb, gpb, nb_m, nk_m, nntot = read_mmn(GAAS_SEED * ".mmn")
            @test size(M) == (nb_m, nb_m, nntot, nk_m)
            @test size(kpb) == (nntot, nk_m)
            @test size(gpb) == (3, nntot, nk_m)
            @test nb_m == nb_a
            @test nk_m == nk_a

            # GaAs ships no .eig
            @test !isfile(GAAS_SEED * ".eig")
        else
            @info "GaAs reference inputs missing; skipping GaAs I/O dimension tests" GAAS_SEED
            @test_skip false
        end

        if has_diamond()
            A, nb_a, nk_a, nw_a = read_amn(DIAMOND_SEED * ".amn")
            @test size(A) == (nb_a, nw_a, nk_a)
            @test (nb_a, nw_a, nk_a) == (4, 4, 64)     # diamond 4/4, 4×4×4

            M, kpb, gpb, nb_m, nk_m, nntot = read_mmn(DIAMOND_SEED * ".mmn")
            @test size(M) == (nb_m, nb_m, nntot, nk_m)
            @test nk_m == nk_a
            @test nb_m == nb_a

            eig = read_eig(DIAMOND_SEED * ".eig")
            @test size(eig) == (nb_a, nk_a)            # (num_bands × num_kpts)
        else
            @info "diamond reference inputs missing; skipping diamond I/O dimension tests" DIAMOND_SEED
            @test_skip false
        end
    end

    # ---- kmesh B1 completeness: Σ_b w_b b⊗b ≈ I (per k-point) ----
    @testset "kmesh B1 completeness" begin
        for (name, model) in (("GaAs", GAAS_MODEL), ("diamond", DIAMOND_MODEL))
            if model === nothing
                @info "$name reference missing; skipping B1 completeness" name
                @test_skip false
                continue
            end
            bv = model.bvectors
            nk = WannierFunctions.nkpt(model.kgrid)
            # Completeness is a PER-K relation; check every k-point.
            for k in 1:nk
                @test b1_matrix(bv, k) ≈ Matrix(I, 3, 3) atol = 1e-8
            end
        end
    end

    # ---- Löwdin gauge unitarity: U_k† U_k ≈ I ----
    @testset "Löwdin gauge unitarity" begin
        for (name, model) in (("GaAs", GAAS_MODEL), ("diamond", DIAMOND_MODEL))
            if model === nothing
                @info "$name reference missing; skipping Löwdin unitarity" name
                @test_skip false
                continue
            end
            U = initial_gauge(model.A)
            nw = model.num_wann
            for k in 1:size(U, 3)
                Uk = U[:, :, k]
                @test Uk' * Uk ≈ Matrix(I, nw, nw) atol = 1e-10
            end
        end
    end

    # ---- Wigner–Seitz sum rule: Σ 1/ndegen == ∏ mp_grid ----
    @testset "Wigner–Seitz sum rule" begin
        for (name, model) in (("GaAs", GAAS_MODEL), ("diamond", DIAMOND_MODEL))
            if model === nothing
                @info "$name reference missing; skipping WS sum rule" name
                @test_skip false
                continue
            end
            irvec, ndegen = wigner_seitz(model.lattice, model.kgrid.mp_grid)
            @test length(irvec) == length(ndegen)
            @test all(>(0), ndegen)
            @test sum(1.0 / d for d in ndegen) ≈ prod(model.kgrid.mp_grid) atol = 1e-8
        end
    end

    # ---- both R sets against an exhaustive search, on a skewed cell with short-range images ----
    @testset "Shortest images on a skewed cell" begin
        lat = Lattice([3.0 2.9 1.1; 0.0 1.2 0.7; 0.0 0.0 4.0])
        mp = (3, 2, 2)
        shifts = [mp .* t for t in Iterators.product(-7:7, -7:7, -7:7)]
        len(R) = norm(lat.A * SVector(R))
        irvec, ndegen = wigner_seitz(lat, mp)
        expected = Dict{NTuple{3,Int},Int}()
        for R in Iterators.product(-9:9, -9:9, -9:9)
            d = [len(R .- T) for T in shifts]
            len(R) < minimum(d) + 1e-9 && (expected[R] = count(<(len(R) + 1e-9), d))
        end
        @test issorted(irvec)
        @test Dict(zip(irvec, ndegen)) == expected

        centres = [0.1 5.3 -7.0; 0.2 1.7 0.4; 0.0 0.3 13.2]      # two outside the home cell
        closest = ws_translate_dist(irvec, centres, lat, mp)
        @test all(Iterators.product(1:3, 1:3, eachindex(irvec))) do (i, j, ir)
            Rs = sort!(vec([irvec[ir] .+ T for T in shifts]))
            d = [norm(centres[:, j] - centres[:, i] + lat.A * SVector(R)) for R in Rs]
            closest[i, j, ir] == Rs[d .< minimum(d) + 1e-5]
        end
    end

    # Images that differ by rounding only: each member of a class counts the same images.
    @testset "Wigner–Seitz set of an almost regular cell" begin
        a = 3.0
        lat = Lattice([a a/2 2e-12; 0.0 a*sqrt(3)/2 0.0; 0.0 0.0 10.0])
        regular = Lattice([a a/2 0.0; 0.0 a*sqrt(3)/2 0.0; 0.0 0.0 10.0])
        sheared = Lattice([a a/2+2e-12 0.0; 0.0 a*sqrt(3)/2 0.0; 0.0 0.0 10.0])
        for cell in (lat, sheared)
            @test wigner_seitz(cell, (3, 3, 1)) == wigner_seitz(regular, (3, 3, 1))
        end
        # The same for a shear whose squared distances differ by about tol².
        for shear in (1e-11, 3e-11, 1e-10)
            irvec, ndegen = wigner_seitz(Lattice([a a/2+shear 0; 0 a*sqrt(3)/2 0; 0 0 10.0]), (3, 3, 1))
            @test sum(inv, ndegen) ≈ 9
        end
    end

    # ---- central differences: Σ_m m^{2p} f(m,N) = δ_{p1} ----
    @testset "Higher-order weight factors" begin
        for N in 1:5, p in 1:N
            moment = sum(m^(2p) * WannierFunctions._higher_order_factor(m, N) for m in 1:N)
            @test moment ≈ (p == 1) atol = 1e-9
        end
    end

    # ---- outer/frozen windows, spheres and projectability ----
    @testset "Disentanglement windows" begin
        eig = [0.0 0.0; 1.0 1.0; 2.0 2.0; 3.0 3.0]
        lat = Lattice(Matrix(2π * I(3)))                          # b_i = 1 Å⁻¹
        wd = WannierFunctions.energy_windows(eig, 2; win_min = 0.5, froz_max = 1.0,
                 spheres = [((0.9, 0.0, 0.0), 0.2)], recip = lat.B,
                 kfrac = [SVector(0.0, 0.0, 0.0), SVector(0.5, 0.0, 0.0)])
        @test wd.winbands == [[2, 3, 4], [1, 2]]                  # inside a periodic image / outside
        @test wd.is_frozen == [[true, false, false], [true, true]]
        @test_throws ErrorException WannierFunctions.energy_windows(eig, 2; win_min = 2.5)
        @test_throws ErrorException WannierFunctions.energy_windows(eig, 2; froz_max = 2.0)

        A = zeros(ComplexF64, 4, 2, 1)
        A[1, 1] = 1; A[3, 2] = 0.8; A[2, 1] = 0.1; A[4, 2] = 0.6
        wd = WannierFunctions.projectability_windows(eig[:, 1:1], A, 2; proj_min = 0.2, proj_max = 0.9)
        @test wd.winbands == [[1, 3, 4]]                          # band 2 leaves a gap
        @test wd.frozen_rows == [[1]] && wd.free_rows == [[2, 3]] && wd.has_frozen
    end

    # ---- spread self-consistency: Ω ≈ ΩI+ΩOD+ΩD ≈ Σ spreads ----
    @testset "spread self-consistency" begin
        for (name, model) in (("GaAs", GAAS_MODEL), ("diamond", DIAMOND_MODEL))
            if model === nothing
                @info "$name reference missing; skipping spread self-consistency" name
                @test_skip false
                continue
            end
            sr = initial_spread(model)
            # The load-bearing check: decomposition sums to the total.
            @test sr.Ω ≈ sr.ΩI + sr.ΩOD + sr.ΩD atol = 1e-10
            # Ω is assembled as sum(spreads) in compute_spread — machine-exact,
            # but assert it anyway as a guard against future refactors.
            @test sr.Ω ≈ sum(sr.spreads) atol = 1e-12
        end
    end
end

# =========================================================================
# (2) VALIDATION TESTS — exact reference numbers, test-suite tolerances.
#
#   omegaI / omegaOD / omegaTotal : abs 1e-6
#   omegaD                        : rel 5e-6 (abs 1e-6)
#   centres                       : abs 1e-5
#   spreads                       : abs 3e-6
# =========================================================================
@testset "Validation vs reference benchmarks" begin

    # ---- GaAs testw90_example01 ----
    @testset "GaAs example01" begin
        if GAAS_MODEL === nothing
            @info "GaAs reference missing; skipping validation" GAAS_SEED
            @test_skip false
        else
            # The GaAs .win cell is in BOHR; converting to Å introduces a
            # ~4e-8 constant offset in the Ω components relative to the golden
            # .wout. That is well inside the 1e-6 relative tolerance, but to
            # stay on the safe side of the strict "< abs" comparison we give a
            # tiny 2e-6 absolute margin on the Ω components (still tighter than
            # the reference rel tol at these magnitudes).
            ω_abs = 2e-6

            # -- Initial state --
            sr0 = initial_spread(GAAS_MODEL)
            @test sr0.Ω  ≈ 4.4688121 atol = ω_abs   # initial Omega_Total
            @test sr0.ΩD ≈ 0.0083198 atol = 1e-6    # Iter 0 O_D (7-digit ref)
            @test sr0.ΩOD ≈ 0.5036294 atol = 1e-6   # Iter 0 O_OD

            # -- Final state after 20 iterations --
            res = wannierise(GAAS_MODEL; num_iter = 20)
            sf = res.spread
            @test sf.Ω   ≈ 4.466880976 atol = ω_abs
            @test sf.ΩI  ≈ 3.956862958 atol = ω_abs
            @test sf.ΩD  ≈ 0.008030049 atol = ω_abs
            @test sf.ΩD  ≈ 0.008030049 rtol = 5e-6   # omegaD relative tol
            @test sf.ΩOD ≈ 0.501987969 atol = ω_abs

            # Per-WF spreads: all four equal 1.11672024 (abs 3e-6).
            for n in 1:GAAS_MODEL.num_wann
                @test sf.spreads[n] ≈ 1.11672024 atol = 3e-6
            end

            # Centres (Å, abs 1e-5). Reference final-state WF centres.
            ref_centres = [
                -0.866253  1.973841  1.973841;
                -0.866253  0.866253  0.866253;
                -1.973841  1.973841  0.866253;
                -1.973841  0.866253  1.973841;
            ]  # rows = WF, cols = x,y,z
            # centres in SpreadResult are (3 × nw): compare as a set (WF order
            # from Löwdin need not match the .wout print order), so match each
            # reference centre to the nearest computed centre.
            computed = [SVector{3,Float64}(sf.centres[:, n]) for n in 1:GAAS_MODEL.num_wann]
            for r in 1:size(ref_centres, 1)
                rc = SVector{3,Float64}(ref_centres[r, :])
                dmin = minimum(norm(c - rc) for c in computed)
                @test dmin ≤ 1e-5
            end
        end
    end

    # ---- diamond testw90_example05 ----
    @testset "diamond example05" begin
        if DIAMOND_MODEL === nothing
            @info "diamond reference missing; skipping validation" DIAMOND_SEED
            @test_skip false
        else
            res = wannierise(DIAMOND_MODEL; num_iter = 20)
            sf = res.spread
            @test sf.ΩI  ≈ 1.954619860 atol = 1e-6
            @test sf.ΩD  ≈ 0.0          atol = 1e-9   # exactly zero by symmetry
            @test sf.ΩOD ≈ 0.366285055 atol = 1e-6
            @test sf.Ω   ≈ 2.320904915 atol = 1e-6

            # -- M2 exact-at-grid-points invariant --
            # Interpolated eigenvalues at the mp_grid k-points must equal the
            # sorted input .eig to 1e-8 (H(k) = U†diag(ε)U is unitarily similar
            # to diag(ε); the WS/ndegen set is dual to the k-grid).
            @test DIAMOND_MODEL.eig !== nothing
            irvec, ndegen = wigner_seitz(DIAMOND_MODEL.lattice, DIAMOND_MODEL.kgrid.mp_grid)
            Hr, _ = build_hr(res.U, DIAMOND_MODEL.eig, DIAMOND_MODEL.kgrid, irvec)
            kfrac = DIAMOND_MODEL.kgrid.frac
            interp = interpolate_bands(Hr, irvec, ndegen, kfrac)   # (nw × nk), ascending
            nk = length(kfrac)
            maxerr = 0.0
            for k in 1:nk
                ref = sort(DIAMOND_MODEL.eig[:, k])
                maxerr = max(maxerr, maximum(abs.(interp[:, k] .- ref)))
            end
            @test maxerr ≤ 1e-8
        end
    end
end

end  # top-level testset

# =========================================================================
# (3) DISENTANGLEMENT VALIDATION (M3) — silicon & copper
#     Silicon's overlap file ships bz2-compressed; both cases are staged into
#     a tempdir. Skipped cleanly if the reference tree or `bunzip2` is absent.
# =========================================================================
@testset "Disentanglement validation" begin
    tests_dir = joinpath(@__DIR__, "..", "reference", "wannier90", "test-suite", "tests")

    # -- silicon example03: 12 → 8 WF, outer + frozen window --
    @testset "silicon example03" begin
        si = joinpath(tests_dir, "testw90_example03")
        mmnbz = joinpath(@__DIR__, "..", "reference", "wannier90", "test-suite",
                         "checkpoints", "si_geninterp", "silicon.mmn.bz2")
        staged = false
        seed = ""
        if isfile(joinpath(si, "silicon.win")) && isfile(mmnbz) &&
           Sys.which("bunzip2") !== nothing
            tmp = mktempdir()
            for f in ("silicon.win", "silicon.amn", "silicon.eig")
                cp(joinpath(si, f), joinpath(tmp, f); follow_symlinks = true)
            end
            try
                run(pipeline(`bunzip2 -kc $mmnbz`, stdout = joinpath(tmp, "silicon.mmn")))
                seed = joinpath(tmp, "silicon"); staged = true
            catch
                staged = false
            end
        end
        if staged
            model, win, res = run_wannier(seed)
            @test res.disentangled
            s = res.spread
            @test s.ΩI  ≈ 11.849193709 atol = 1e-6
            @test s.ΩD  ≈ 0.105470244  atol = 1e-6
            @test s.ΩOD ≈ 2.544910550  atol = 1e-6
            @test s.Ω   ≈ 14.499574503 atol = 1e-6
            # Ω_I does not depend on the gauge: the same value from the overlaps handed on
            bv = model.bvectors
            @test res.dis.omega_I ≈ WannierFunctions.compute_spread(res.dis.Mrot0, bv).ΩI atol = 1e-10
            # frozen bands are contained in the optimal subspace
            @test all(eachindex(res.dis.Uopt)) do k
                V, wd = res.dis.Uopt[k], res.dis.window_data
                maximum(abs, V' * V - I) < 1e-12 &&
                    all(m -> abs(sum(abs2, V[m, :]) - 1) < 1e-10, wd.frozen_rows[k])
            end
            # Ω_I convergence trace first row matches the reference exactly.
            @test res.dis.omega_I_trace[1][2] ≈ 12.70775084 atol = 1e-5
        else
            @info "silicon inputs unavailable (need reference tree + bunzip2); skipping"
            @test_skip false
        end
    end

    # -- copper example04: 12 → 7 WF (metal), outer + frozen window --
    @testset "copper example04" begin
        cu = joinpath(tests_dir, "testw90_example04")
        if all(isfile(joinpath(cu, "copper." * e)) for e in ("win", "amn", "mmn", "eig"))
            model, win, res = run_wannier(joinpath(cu, "copper"))
            @test res.disentangled
            s = res.spread
            @test s.ΩI  ≈ 3.662691490 atol = 1e-6
            @test s.ΩOD ≈ 0.363454087 atol = 1e-6
            @test s.Ω   ≈ 4.028040058 atol = 1e-6
        else
            @info "copper inputs missing; skipping" cu
            @test_skip false
        end
    end
end

# =========================================================================
# (4) INTERPOLATION REFINEMENTS — use_ws_distance and k-path generation
# =========================================================================
@testset "Interpolation refinements" begin
    # use_ws_distance interpolation must still satisfy the exact-at-grid-points invariant
    # (the per-pair minimal-image shifts are multiples of mp_grid, so they add no phase at
    # grid k-points), and must run without error.
    @testset "ws_distance grid invariant" begin
        if DIAMOND_MODEL !== nothing
            res = wannierise(DIAMOND_MODEL; num_iter = 20)
            irvec, ndegen = wigner_seitz(DIAMOND_MODEL.lattice, DIAMOND_MODEL.kgrid.mp_grid)
            Hr, _ = build_hr(res.U, DIAMOND_MODEL.eig, DIAMOND_MODEL.kgrid, irvec)
            kfrac = DIAMOND_MODEL.kgrid.frac
            Ews = interpolate_bands_ws(Hr, irvec, ndegen, res.spread.centres,
                                       DIAMOND_MODEL.lattice, DIAMOND_MODEL.kgrid.mp_grid, kfrac)
            maxerr = maximum(maximum(abs.(Ews[:, k] .- sort(DIAMOND_MODEL.eig[:, k])))
                             for k in 1:length(kfrac))
            @test maxerr ≤ 1e-8
        else
            @test_skip false
        end
    end

    # generate_kpath must reprint the endpoint of a discontinuous segment (and its label).
    @testset "k-path discontinuity" begin
        winpath = joinpath(mktempdir(), "disc.win")
        write(winpath, """
        num_wann = 1
        mp_grid : 1 1 1
        begin unit_cell_cart
        1.0 0.0 0.0
        0.0 1.0 0.0
        0.0 0.0 1.0
        end unit_cell_cart
        begin kpoints
        0.0 0.0 0.0
        end kpoints
        begin kpoint_path
        A 0.0 0.0 0.0  B 0.5 0.0 0.0
        B 0.5 0.0 0.0  C 0.5 0.5 0.0
        D 0.0 0.5 0.0  A 0.0 0.0 0.0
        end kpoint_path
        """)
        win = read_win(winpath)
        lat = WannierFunctions.Lattice(win.unit_cell)
        kpts, xvals, labels, lidx = generate_kpath(win, lat; bands_num_points = 10)
        # A, B, C (end of the discontinuous 2nd segment), D (start of 3rd), A → 5 labels
        @test "C" in labels
        @test "D" in labels
        @test length(labels) == 5
        @test issorted(xvals)                       # monotone non-decreasing path coordinate
        @test length(lidx) == length(labels)
    end
end

# =========================================================================
# (5) MULTI-SHELL kmesh — the FCC validation cases are all single-shell, so
#     exercise the 2-shell B1 weight solve on a synthetic tetragonal mesh.
# =========================================================================
@testset "Multi-shell kmesh (tetragonal)" begin
    mp = (2, 2, 2)
    A = SMatrix{3,3,Float64}([1.0 0 0; 0 1.0 0; 0 0 2.0])   # a=a=1, c=2 → two shells needed
    lat = WannierFunctions.Lattice(A)
    kfrac = vec([SVector(x, y, z) for x in (0.0, 0.5), y in (0.0, 0.5), z in (0.0, 0.5)])
    kg = WannierFunctions.KGrid(kfrac, mp)
    dirs = [SVector(0.5,0,0), SVector(-0.5,0,0), SVector(0,0.5,0),
            SVector(0,-0.5,0), SVector(0,0,0.5), SVector(0,0,-0.5)]
    nk = length(kfrac); nntot = length(dirs)
    kpb = Matrix{Int}(undef, nntot, nk); gpb = Array{Int,3}(undef, 3, nntot, nk)
    for k in 1:nk, (b, Δ) in enumerate(dirs)
        target = kfrac[k] + Δ
        kp = findfirst(kp -> norm(round.(target - kfrac[kp]) - (target - kfrac[kp])) < 1e-9, 1:nk)
        gpb[:, b, k] = round.(Int, target - kfrac[kp]); kpb[b, k] = kp
    end
    bv = WannierFunctions.build_bvectors(kg, lat, kpb, gpb)        # errors if B1 not satisfied
    @test length(bv.shells) == 2                            # two distinct shell radii
    @test bv.shell_weight[1] != bv.shell_weight[2]          # genuinely different weights
    # Explicit B1 completeness Σ_b w_b b⊗b = I.
    S = zeros(3, 3)
    for b in 1:bv.nntot
        w = bv.wb[b, 1]
        bb = SVector{3,Float64}(bv.bvec[1,b,1], bv.bvec[2,b,1], bv.bvec[3,b,1])
        S .+= w .* (bb * bb')
    end
    @test norm(S - I) < 1e-10
end

# =========================================================================
# (6) OPTIMIZER PARITY — :rcg (native default) and :w90 (reference-faithful)
#     must find the same spread minimum; :rcg must actually converge.
# =========================================================================
@testset "Optimizer parity (:rcg vs :w90)" begin
    if GAAS_MODEL !== nothing
        r_rcg = wannierise(GAAS_MODEL)                              # :rcg default
        r_w90 = wannierise(GAAS_MODEL; algorithm = :w90, num_iter = 20)
        @test r_rcg.converged
        @test r_rcg.spread.Ω ≈ r_w90.spread.Ω atol = 1e-8           # same minimum
        @test r_rcg.spread.Ω ≈ 4.466880976 atol = 2e-6              # reference value
        # The gauge stays unitary to rounding, also where a generator has nearly equal eigenvalues.
        res = run_wannier(GAAS_MODEL, read_win(GAAS_SEED * ".win"))
        @test all(U -> norm(U'U - I) < 1e-12, eachslice(res.U; dims = 3))
    else
        @test_skip false
    end
    if DIAMOND_MODEL !== nothing
        r = wannierise(DIAMOND_MODEL)
        @test r.converged
        @test r.spread.Ω ≈ 2.320904915 atol = 1e-6
        @test r.spread.ΩD ≈ 0.0 atol = 1e-9

        # The optimal step grows with the number of k-points (64 here). From a scrambled start
        # a step length that does not follow it needs more than 80 iterations.
        U = initial_gauge(DIAMOND_MODEL.A)
        for k in axes(U, 3)
            X = [cis(7.0k^2 + 3.0m + 5.0m * n^2) for m in 1:4, n in 1:4]   # scrambled phases
            U[:, :, k] = U[:, :, k] * exp(0.1 * (X - X'))
        end
        bv = DIAMOND_MODEL.bvectors
        r = localize(U, rotate_overlaps(DIAMOND_MODEL.M, U, bv.kpb), bv)
        @test r.converged
        @test r.niter < 50
        @test r.spread.Ω ≈ 2.320904915 atol = 1e-6
    else
        @test_skip false
    end
    # Entangled GaAs passes close to a saddle point, where a throttled :rcg stalls (Ω ≈ 19.6).
    seed = joinpath(REFROOT, "testpostw90_gaas_kdotp", "gaas")
    if isfile(seed * ".mmn")
        model = read_model(seed)
        dis = disentangle(model, read_win(seed * ".win"))
        r_rcg = localize(dis.U0, dis.Mrot0, model.bvectors)
        r_w90 = localize(dis.U0, dis.Mrot0, model.bvectors; algorithm = :w90, num_iter = 1000,
                         conv_window = 3)
        @test r_rcg.converged && r_w90.converged
        @test r_rcg.spread.Ω ≈ r_w90.spread.Ω atol = 1e-6
        @test issorted(r_rcg.omega_trace; rev = true)
    else
        @test_skip false
    end
end

# =========================================================================
# (6b) GRADIENTS — against central differences of the objectives, in a scrambled gauge on a mesh
#      with four different b-weights (knbo3, higher_order_n = 2).
# =========================================================================
@testset "spread gradients vs finite differences" begin
    seed = joinpath(REFROOT, "testw90_knbo3_higher", "knbo3")
    if isfile(seed * ".mmn")
        W = WannierFunctions
        m = read_model(seed)
        bv = m.bvectors
        nw, nk = m.num_wann, size(m.A, 3)
        @test length(unique(round.(bv.wb; digits = 6))) == 4
        fourw = 4 * sum(@view bv.wb[:, 1])
        antiherm(phase) = stack(1:nk) do k
            Y = [cis(phase * k + 3.0i + 5.0i * j^2) for i in 1:nw, j in 1:nw]
            (Y - Y') / 2
        end
        U = initial_gauge(m.A)
        Mrot = rotate_overlaps(m.M, U, bv.kpb)
        W.apply_rotation!(U, Mrot, bv.kpb, W.expm_all(0.1 .* antiherm(1.7)))
        X = antiherm(0.9)
        function check(Ω, G)
            along(s) = begin
                Ms = copy(Mrot)
                W.apply_rotation!(copy(U), Ms, bv.kpb, W.expm_all(X .* (s / fourw)))
                Ω(Ms)
            end
            h = 1e-6
            @test -real(dot(G, X)) / fourw ≈ (along(h) - along(-h)) / 2h rtol = 1e-4
            @test all(k -> G[:, :, k] ≈ -G[:, :, k]', 1:nk)
        end
        guides = [3.0 * sin(i + 4n) for i in 1:3, n in 1:nw]
        for g in (nothing, guides)
            sr = compute_spread(Mrot, bv; guides = g)
            check(M -> compute_spread(M, bv; guides = g).Ω,
                  W.omega_gradient(Mrot, bv, sr.centres; guides = g))
        end
        for constrain in (true, false)
            sl = SLWF(4, 0.7, constrain, guides[:, 1:4])
            check(M -> slwf_omega(M, bv, sl).ΩC, slwf_gradient(Mrot, bv, sl))
        end
        # Selecting every function without a constraint is the full spread.
        @test slwf_omega(Mrot, bv, SLWF(nw, 1.0, false, zeros(3, nw))).ΩC ≈ compute_spread(Mrot, bv).Ω

        # Without a constraint the target centres are not needed.
        @test slwf_gradient(Mrot, bv, SLWF(2, 0.0, false, zeros(3, 0))) ==
              slwf_gradient(Mrot, bv, SLWF(2, 0.7, false, guides[:, 1:2]))

        # A vanishing diagonal overlap has no phase: the gradient stays finite, and that pair adds
        # nothing, as in the limit of a small modulus with the phase term removed.
        Mzero = copy(Mrot)
        Mzero[1, 1, 1, 1] = 0
        r = compute_spread(Mzero, bv).centres
        G0 = W.omega_gradient(Mzero, bv, r)
        @test all(isfinite, G0)
        Mpair = copy(Mzero)
        Mpair[:, 1, 1, 1] .= 0                     # the whole column of that pair
        @test G0 == W.omega_gradient(Mpair, bv, r)
        @test all(isfinite, slwf_gradient(Mzero, bv, SLWF(4, 0.7, true, guides[:, 1:4])))
        @test all(isfinite, W.ss_gradient(Mzero, bv, W.ss_data(bv)))

        # Preconditioner: the identity for an infinite filter width, otherwise it keeps G
        # anti-Hermitian and a descent direction.
        irvec, ndegen = wigner_seitz(m.lattice, m.kgrid.mp_grid)
        pc = (; kfrac = m.kgrid.frac, irvec, ndegen,
              Rcart = [m.lattice.A * SVector{3,Float64}(R...) for R in irvec])
        sr = compute_spread(Mrot, bv)
        G = W.omega_gradient(Mrot, bv, sr.centres)
        @test W._precond_filter(G, pc, Inf, nw) ≈ G
        Gp = W._precond_filter(G, pc, sr.Ω, nw)
        @test all(k -> Gp[:, :, k] ≈ -Gp[:, :, k]', 1:nk)
        @test 0 < real(dot(Gp, G)) < real(dot(G, G))
    else
        @test_skip false
    end
end

# =========================================================================
# (7) .nnkp GENERATION (-pp mode) — the k-mesh built from the .win alone must
#     reproduce the shells/weights derived from the .mmn connectivity, and the
#     projections block must parse.
# =========================================================================
@testset ".nnkp generation (-pp)" begin
    if GAAS_MODEL !== nothing
        win = read_win(GAAS_SEED * ".win")
        out, info = generate_nnkp(GAAS_SEED; out = joinpath(mktempdir(), "gaas.nnkp"))
        @test isfile(out)
        @test info.nntot == GAAS_MODEL.bvectors.nntot                     # 8 neighbours
        @test length(info.weights) == length(GAAS_MODEL.bvectors.shell_weight)
        @test info.weights[1] ≈ GAAS_MODEL.bvectors.shell_weight[1] atol = 1e-9
        projs = parse_projections(win)
        @test length(projs) == 4                                          # As:sp3 → 4 orbitals
        @test all(p -> p.l == -3, projs)                                  # sp3 code
        @test sort([p.mr for p in projs]) == [1, 2, 3, 4]
        # nnkpts block consistency vs the .mmn-derived connectivity: the b-vector SETS at
        # k=1 must agree (ordering may legitimately differ between the two constructions).
        lines = readlines(out)
        i0 = findfirst(==("begin nnkpts"), lines)
        nn = parse(Int, lines[i0+1])
        mine = Set{NTuple{4,Int}}()
        for j in 1:nn
            t = parse.(Int, split(lines[i0+1+j]))
            push!(mine, (t[2], t[3], t[4], t[5]))
        end
        frommmn = Set{NTuple{4,Int}}()
        for b in 1:GAAS_MODEL.bvectors.nntot
            push!(frommmn, (GAAS_MODEL.bvectors.kpb[b, 1], GAAS_MODEL.bvectors.gpb[1, b, 1],
                            GAAS_MODEL.bvectors.gpb[2, b, 1], GAAS_MODEL.bvectors.gpb[3, b, 1]))
        end
        @test mine == frommmn
    else
        @test_skip false
    end
end

# The order of the neighbours is part of the interface with wannier90.x and pw2wannier90.x: the
# .mmn files of the reference suite list them as wannier90.x -pp did.
@testset "Neighbour order vs .mmn" begin
    for (dir, seed) in (("testw90_example04", "copper"),                # one shell, 64 k-points
                        ("testpostw90_te_gyrotropic", "Te"),            # two shells
                        ("testw90_benzene_gamma_val_hexcell", "benzene"),       # half set at Γ
                        ("testw90_na_chain_gamma", "Na_chain"),         # multiples passed over
                        ("testpostw90_pt_shc_ryoo", "Pt"),
                        ("testw90_disentanglement_sawfs", "H3S"),
                        ("testw90_lavo3_dissphere", "LaVO3"),
                        ("testpostw90_fe_morb_transl_inv_higher", "Fe"))        # b and 2b
        path = joinpath(REFROOT, dir, seed)
        tmp = mktempdir()
        mmn = path * ".mmn"
        if !isfile(mmn) && isfile(mmn * ".bz2") && Sys.which("bunzip2") !== nothing
            mmn = joinpath(tmp, "x.mmn")
            run(pipeline(`bunzip2 -kc $(path * ".mmn.bz2")`, stdout = mmn))
        end
        if !isfile(mmn)
            @test_skip false
            continue
        end
        out, info = generate_nnkp(path; out = joinpath(tmp, "x.nnkp"))
        _, kpb, gpb, _, nk, nntot = read_mmn(mmn)
        lines = readlines(out)
        start = findfirst(==("begin nnkpts"), lines) + 1
        rows = [parse.(Int, split(ln)) for ln in lines[start+1:start+nk*info.nntot]]
        @test rows == [[k, kpb[b, k], gpb[:, b, k]...] for b in 1:nntot, k in 1:nk][:]
    end
end

@testset "Neighbour mesh of difficult cells" begin
    mesh(N...) = vec([SVector((i, j, k) ./ N) for k in 0:N[3]-1, j in 0:N[2]-1, i in 0:N[1]-1])
    completeness(kfrac, lat, kpb, gpb, w) = sum(axes(kpb, 1)) do n
        b = lat.B * (kfrac[kpb[n, 1]] + gpb[:, n, 1] - kfrac[1])
        w(n) * b * b'
    end
    # k-points written with 6 decimals, small Brillouin zone
    lat = Lattice(6.0 * [0 1 1; 1 0 1; 1 1 0])
    kfrac = [round.(k; digits = 6) for k in mesh(3, 3, 3)]
    kpb, gpb, info = WannierFunctions.mesh_neighbours(kfrac, lat, (3, 3, 3))
    @test (kpb, gpb) == WannierFunctions.mesh_neighbours(mesh(3, 3, 3), lat, (3, 3, 3))[1:2]
    @test info.nntot == 8
    @test completeness(kfrac, lat, kpb, gpb, n -> info.weights[1]) ≈ I atol = 1e-5
    bv = WannierFunctions.build_bvectors(WannierFunctions.KGrid(kfrac, (3, 3, 3)), lat, kpb, gpb)
    @test bv.nntot == 8

    # Shell 2 of the c = 2a cell and shell 300 of the long, finely sampled one (first vectors of
    # 0.002 Å⁻¹) hold multiples of the first vectors ±c* next to ±a*, ±b*. They must not replace
    # the nearest neighbours.
    for (a, c, N, nshells) in ((3.0, 6.0, (4, 4, 4), 36), (10.0, 50.0, (1, 1, 60), 400))
        lat = Lattice([a 0 0; 0 a 0; 0 0 c])
        kfrac = mesh(N...)
        kpb, gpb, info = WannierFunctions.mesh_neighbours(kfrac, lat, N; search_shells = nshells)
        shell = reduce(vcat, fill.(eachindex(info.multi), info.multi))
        @test completeness(kfrac, lat, kpb, gpb, n -> info.weights[shell[n]]) ≈ I atol = 1e-6
        @test info.multi[1] == 2 && info.dnn[1] ≈ 2π / (c * N[3])
        @test info.weights[1] * 2 * info.dnn[1]^2 > 0.2      # share of ±c* in the zz component
    end

    @test_throws ErrorException WannierFunctions.mesh_neighbours(mesh(2, 2, 2)[1:7], lat, (2, 2, 2))
end

# =========================================================================
# (8) OPERATOR API — TBOperator invariants
# =========================================================================
