# Split from the original monolithic runtests.jl — included by runtests.jl (common.jl
# provides REFROOT/DATAROOT, the shared GaAs/diamond models, and helpers).
@testset "Berry curvature / AHC" begin
    # Time-reversal-symmetric insulator: AHC must vanish (CI-safe physics invariant).
    if DIAMOND_MODEL !== nothing
        win = read_win(DIAMOND_SEED * ".win")
        res = run_wannier(DIAMOND_MODEL, win)
        chk = Checkpoint(DIAMOND_MODEL, win, res)
        bm = BerryModel(chk, DIAMOND_MODEL.eig, DIAMOND_MODEL.bvectors,
                        DIAMOND_MODEL.kgrid, DIAMOND_MODEL.lattice)
        ahc = anomalous_hall(bm; fermi_energy = 10.0, kmesh = (4, 4, 4))  # gap: 4 bands filled
        # Time reversal ⇒ AHC = 0 exactly only for the full BZ integral; a coarse 4³ sum
        # leaves cancellation residuals of a few µS/cm (vs Fe's ~1222 S/cm signal).
        @test maximum(abs.(ahc)) < 1e-4
    else
        @test_skip false
    end

    # Fe (spinor, disentangled, magnetic): match the postw90 benchmark on its 10³ mesh.
    fed = joinpath(REFROOT, "testpostw90_fe_ahc")
    if isfile(joinpath(fed, "Fe.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("Fe.win", "Fe.eig")
            cp(joinpath(fed, f), joinpath(tmp, f); follow_symlinks = true)
        end
        run(pipeline(`bunzip2 -kc $(joinpath(fed, "Fe.chk.fmt.bz2"))`,
                     stdout = joinpath(tmp, "Fe.chk.fmt")))
        run(pipeline(`bunzip2 -kc $(joinpath(fed, "Fe.mmn.bz2"))`,
                     stdout = joinpath(tmp, "Fe.mmn")))
        bm = BerryModel(joinpath(tmp, "Fe"))
        ahc = anomalous_hall(bm; fermi_energy = 12.6279, kmesh = (10, 10, 10))
        # harness tolerances for AHC: abs 1e-3, rel 2e-3
        @test ahc[1] ≈ 0.0334 atol = 1e-3
        @test ahc[2] ≈ 0.0572 atol = 1e-3
        @test ahc[3] ≈ 1222.1510 rtol = 2e-3
    else
        @test_skip false
    end
end

# =========================================================================
# (14) ADAPTIVE AHC FERMISCAN + GENINTERP
# =========================================================================
@testset "Adaptive fermiscan + geninterp" begin
    fed = joinpath(REFROOT, "testpostw90_fe_ahc_adaptandfermi")
    if isfile(joinpath(fed, "Fe.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("Fe.win", "Fe.eig")
            cp(joinpath(fed, f), joinpath(tmp, f); follow_symlinks = true)
        end
        run(pipeline(`bunzip2 -kc $(joinpath(fed, "Fe.chk.fmt.bz2"))`, stdout = joinpath(tmp, "Fe.chk.fmt")))
        run(pipeline(`bunzip2 -kc $(joinpath(fed, "Fe.mmn.bz2"))`, stdout = joinpath(tmp, "Fe.mmn")))
        bm = BerryModel(joinpath(tmp, "Fe"))
        # two Fermi levels, small mesh, adaptive on: consistency + reproducibility
        out = ahc_fermiscan(bm; fermi_energies = [12.4279, 12.6279], kmesh = (4, 4, 4),
                            adpt_kmesh = 3, adpt_thresh = 10.0)
        @test size(out) == (3, 2)
        @test all(isfinite, out)
        # single-level entry point must agree with the scan's column
        one = anomalous_hall(bm; fermi_energy = 12.6279, kmesh = (4, 4, 4))
        scan = ahc_fermiscan(bm; fermi_energies = [12.6279], kmesh = (4, 4, 4))
        @test maximum(abs.(one .- scan[:, 1])) < 1e-10
    else
        @test_skip false
    end

    gid = joinpath(REFROOT, "testpostw90_si_geninterp")
    if isfile(joinpath(gid, "silicon.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("silicon.win", "silicon.eig", "silicon_geninterp.kpt")
            cp(joinpath(gid, f), joinpath(tmp, f); follow_symlinks = true)
        end
        run(pipeline(`bunzip2 -kc $(joinpath(gid, "silicon.chk.fmt.bz2"))`, stdout = joinpath(tmp, "silicon.chk.fmt")))
        run(pipeline(`bunzip2 -kc $(joinpath(gid, "silicon.mmn.bz2"))`, stdout = joinpath(tmp, "silicon.mmn")))
        bm = BerryModel(joinpath(tmp, "silicon"))
        out = geninterp(bm, joinpath(tmp, "silicon"))
        @test isfile(out)
        rows = [parse.(Float64, split(l)) for l in eachline(out) if !startswith(l, "#")]
        @test length(rows) == 24                              # 3 k-points × 8 bands
        # Time reversal relates E(k) and E(−k); for a complex (not reality-constrained) Wannier
        # gauge the *interpolated* values obey it only to interpolation accuracy off-grid
        # (~1e-5 eV here), exactly on the original grid.
        E1, dE1 = eig_deleig(bm, [0.1, 0.2, 0.3])
        E2, dE2 = eig_deleig(bm, [-0.1, -0.2, -0.3])
        @test maximum(abs.(E1 .- E2)) < 1e-3
        @test maximum(abs.(dE1 .+ dE2)) < 5e-2
    else
        @test_skip false
    end
end

# =========================================================================
# (15) KUBO OPTICAL CONDUCTIVITY + ORBITAL MAGNETISATION (Fe oracle values)
# =========================================================================
@testset "Kubo + orbital magnetisation" begin
    kd = joinpath(REFROOT, "testpostw90_fe_kubo_Axy")
    if isfile(joinpath(kd, "Fe.uHu.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("Fe.win", "Fe.eig")
            cp(joinpath(kd, f), joinpath(tmp, f); follow_symlinks = true)
        end
        for f in ("Fe.chk.fmt", "Fe.mmn", "Fe.uHu")
            run(pipeline(`bunzip2 -kc $(joinpath(kd, f * ".bz2"))`, stdout = joinpath(tmp, f)))
        end
        bm = BerryModel(joinpath(tmp, "Fe"))
        res = optical_conductivity(bm; fermi_energy = 12.6279, kmesh = (10, 10, 10),
                                   freqs = 0.0:0.5:7.0, eigval_max = 30.0 + 2.0 / 3.0)
        # postw90 oracle values (Fe-kubo_A_xy.dat / Fe-jdos.dat, 10³ mesh)
        @test real(kubo_A(res, 1, 2, 1)) ≈ 304.66638 atol = 1e-2      # ω=0, Re σ_A,xy
        @test real(kubo_A(res, 1, 2, 2)) ≈ 119.20666 atol = 1e-2      # ω=0.5
        @test imag(kubo_A(res, 1, 2, 2)) ≈ 156.15522 atol = 1e-2
        @test abs(imag(kubo_A(res, 1, 2, 1))) < 1e-8                   # Im σ_A(ω=0) = 0
        # whole benchmark files (same mesh and frequencies): σ_A,xy, σ_S,zz and the joint DOS
        column(dir, file, c) = [parse(Float64, split(l)[c]) for l in
                                readlines(joinpath(REFROOT, dir, "benchmark", file))]
        close_to(x, ref) = all(isapprox.(x, ref; rtol = 1e-6, atol = 1e-7))
        nf = length(res.freqs)
        @test close_to([real(kubo_A(res, 1, 2, f)) for f in 1:nf],
                       column("testpostw90_fe_kubo_Axy", "Fe-kubo_A_xy.dat", 2))
        @test close_to([imag(kubo_A(res, 1, 2, f)) for f in 1:nf],
                       column("testpostw90_fe_kubo_Axy", "Fe-kubo_A_xy.dat", 3))
        @test close_to([real(kubo_S(res, 3, 3, f)) for f in 1:nf],
                       column("testpostw90_fe_kubo_Szz", "Fe-kubo_S_zz.dat", 2))
        @test close_to([imag(kubo_S(res, 3, 3, f)) for f in 1:nf],
                       column("testpostw90_fe_kubo_Szz", "Fe-kubo_S_zz.dat", 3))
        @test close_to(res.jdos, column("testpostw90_fe_kubo_jdos", "Fe-jdos.dat", 2))
        # structure: σ^H is a Hermitian tensor, absorption Re σ_S,ii ≥ 0, jdos ≥ 0, and the
        # static anti-Hermitian part is real (no dissipation at ω = 0)
        @test maximum(abs, res.H .- conj.(permutedims(res.H, (2, 1, 3)))) < 1e-9
        @test all(real(kubo_S(res, i, i, f)) >= 0 for i in 1:3, f in 1:nf)
        @test all(>=(0), res.jdos)
        @test maximum(abs, imag.(res.AH[:, :, 1] .- transpose(res.AH[:, :, 1]))) < 1e-8
        # misuse is refused instead of answered with zero or with A(R) = 0
        @test_throws ErrorException optical_conductivity(bm; fermi_energy = 12.6279,
                                                         kmesh = (2, 2, 2), adaptive = false)
        seed = joinpath(tmp, "Fe")
        win = read_win(seed * ".win")
        h_only = BerryModel(WannierFunctions.read_chk_fmt(seed * ".chk.fmt"), read_eig(seed * ".eig"),
                            nothing, WannierFunctions.KGrid(win.kpoints, win.mp_grid),
                            WannierFunctions.Lattice(win.unit_cell))
        @test_throws ErrorException optical_conductivity(h_only; fermi_energy = 12.6279,
                                                         kmesh = (2, 2, 2))
        @test_throws ErrorException gyrotropic(h_only; tasks = (:D0,), kmesh = (2, 2, 2),
                                               fermi_energies = [12.6279], smr_width = 0.1)
        @test_throws ErrorException berry_curvature_k(h_only, [0.1, 0.2, 0.3], 12.6279)
        @test_throws ErrorException ahc_fermiscan(h_only; fermi_energies = [12.6279],
                                                  kmesh = (2, 2, 2))
        # what needs no connection still works
        velocity_only = gyrotropic(h_only; tasks = (:C, :dos), kmesh = (2, 2, 2),
                                   fermi_energies = [12.6279], smr_width = 0.1)
        @test all(isfinite, velocity_only.C)
        # morb: same staged data
        mm = MorbModel(joinpath(tmp, "Fe"))
        M = orbital_magnetisation(mm; fermi_energy = 12.6279, kmesh = (10, 10, 10))
        @test abs(M[1]) < 1e-3
        @test abs(M[2]) < 1e-3
        @test M[3] ≈ 0.0431 atol = 1e-3                                # benchmark, μ_B/cell

        # Traces F, G, Hh: the Hamiltonian-gauge pair sums against the Wannier-gauge trace
        # formulas of LVTS12 written with dense matrices, for an occupation that does not
        # follow the energy order; then invariance under a rotation of the Wannier gauge.
        WF = WannierFunctions
        function traces_wannier_gauge(kd, H, B, C, occ)
            U, E, A, Ω = kd.U, kd.E, kd.A, kd.Ω̄
            nw = length(E)
            P = U * Diagonal(occ) * U'
            X = map(1:3) do c            # empty ← occupied: i V_c[n,m]/(E_m − E_n)
                U * [occ[n] == 0 && occ[m] == 1 ? im * kd.dHh[c][n, m] / (E[m] - E[n]) : 0im
                     for n in 1:nw, m in 1:nw] * U'
            end
            F, G, Hh = zeros(3), zeros(3), zeros(3)
            for i in 1:3
                a, b = WF.ALPHA_A[i], WF.BETA_A[i]
                Λ = im * (C[a, b] - C[a, b]')
                Z = 2 * imag(tr(P * H * A[a] * P * A[b]))
                F[i] = real(tr(P * Ω[i])) - 2 * imag(tr(A[a] * X[b] + X[a]' * A[b])) -
                       2 * imag(tr(X[a]' * X[b]))
                G[i] = real(tr(P * Λ)) - Z - 2 * imag(tr(X[a]' * B[b] - X[b]' * B[a])) -
                       2 * imag(tr(X[a]' * H * X[b]))
                Hh[i] = real(tr(P * H * Ω[i])) + Z -
                        2 * imag(tr(H * A[a] * X[b] + H * X[a]' * A[b])) -
                        2 * imag(tr(H * X[a]' * X[b]))
            end
            F, G, Hh
        end
        kf = SVector(0.13, 0.27, -0.41)
        work = WF.BerryKWork(18)
        kd, H, B, C = WF._morb_terms_setup(mm, kf, work)
        occ = Float64.(isodd.(1:18) .| (1:18 .< 4))
        fgh = WF._morb_terms_occ(kd, H, B, C, occ, WF.BerryKWork(18))
        for (ours, dense) in zip(fgh, traces_wannier_gauge(kd, H, B, C, occ))
            @test ours ≈ dense rtol = 1e-10
        end
        @test WF._curvature_occ!(WF.BerryKWork(18), kd, occ) ≈ fgh[1] rtol = 1e-12
        W = Matrix(qr(randn(ComplexF64, 18, 18)).Q)
        turn(O) = W' * O * W
        kdW = (; kd.E, U = W' * kd.U, A = turn.(kd.A), Ω̄ = turn.(kd.Ω̄), kd.dHh)
        fghW = WF._morb_terms_occ(kdW, turn(H), turn.(B), turn.(C), occ, WF.BerryKWork(18))
        for (ours, turned) in zip(fgh, fghW)
            @test ours ≈ turned rtol = 1e-9
        end
        @test maximum(norm(C[a, b] - C[b, a]') for a in 1:3, b in 1:3) < 1e-9 * norm(C[1, 2])

        # Expanded minimal-image set: the scattered operator interpolates with a plain
        # phase sum to the same H(k) as the Wigner–Seitz-distance sum on the original set.
        chk = read_chk_fmt(joinpath(tmp, "Fe.chk.fmt"))
        ws = ws_translate_dist(bm.irvec, chk.centres, bm.lattice, (2, 2, 2))
        bmws = BerryModel(bm.lattice, bm.irvec, bm.ndegen, bm.Rcart, bm.Hr, bm.Ar, ws)
        list, index = WF._expanded_rset(bm.irvec, ws)
        @test any(images -> length(images) > 1, ws)
        Hs = WF._scatter_ws(bm.Hr, bm.irvec, bm.ndegen, ws, index, length(list))
        Hk = sum(cis(2π * dot(kf, R)) .* Hs[:, :, n] for (n, R) in enumerate(list))
        @test Hk ≈ WF._ft_op(bmws, bm.Hr, kf) rtol = 1e-12
        @test allunique(list) && all(index[R] == n for (n, R) in enumerate(list))
        @test WF._expanded_rset(bm.irvec, nothing)[1] == bm.irvec
    else
        @test_skip false
    end
end

# =========================================================================
# (16) DOS, BOLTZWANN, SHC, KSLICE (oracle benchmark values)
# =========================================================================
@testset "DOS + BoltzWann + SHC + kslice" begin
    # DOS: copper (chk+eig only — exercises the H(R)-only BerryModel)
    dd = joinpath(REFROOT, "testpostw90_example04_dos")
    if isfile(joinpath(dd, "copper.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("copper.win", "copper.eig")
            cp(joinpath(dd, f), joinpath(tmp, f); follow_symlinks = true)
        end
        run(pipeline(`bunzip2 -kc $(joinpath(dd, "copper.chk.fmt.bz2"))`, stdout = joinpath(tmp, "copper.chk.fmt")))
        bm = BerryModel(joinpath(tmp, "copper"))
        es, d = density_of_states(bm; energies = 8.0:0.25:10.0, kmesh = (10, 10, 10))
        @test d[6] ≈ 4.7047 atol = 1e-3          # oracle copper-dos.dat at E=9.25 (peak)
        @test d[1] ≈ 1.9268 atol = 1e-3
    else
        @test_skip false
    end

    # BoltzWann: silicon (ws_distance=true path)
    bd = joinpath(REFROOT, "testpostw90_boltzwann")
    if isfile(joinpath(bd, "silicon.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("silicon.win", "silicon.eig")
            cp(joinpath(bd, f), joinpath(tmp, f); follow_symlinks = true)
        end
        for f in ("silicon.chk.fmt", "silicon.mmn")
            run(pipeline(`bunzip2 -kc $(joinpath(bd, f * ".bz2"))`, stdout = joinpath(tmp, f)))
        end
        bm = BerryModel(joinpath(tmp, "silicon"))
        @test bm.wsdist !== nothing               # use_ws_distance honoured
        eig = read_eig(joinpath(tmp, "silicon.eig"))
        res = boltzwann(bm; kmesh = (20, 20, 20), relax_time = 10.0, mus = [5.0],
                        temps = [300.0], win = (minimum(eig), maximum(eig)))
        # oracle silicon_elcond.dat (harness tol: abs 10, rel 1e-4)
        @test res.elcond[1, 1, 1, 1] ≈ 6.504319e6 rtol = 1e-4
        @test res.elcond[3, 3, 1, 1] ≈ res.elcond[1, 1, 1, 1] rtol = 1e-2   # cubic symmetry
    else
        @test_skip false
    end

    # SHC: Pt (spinor, Qiao method, ws_distance default-true)
    sd = joinpath(REFROOT, "testpostw90_pt_shc")
    if isfile(joinpath(sd, "Pt.spn.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("Pt.win", "Pt.eig")
            cp(joinpath(sd, f), joinpath(tmp, f); follow_symlinks = true)
        end
        for f in ("Pt.chk.fmt", "Pt.mmn", "Pt.spn")
            run(pipeline(`bunzip2 -kc $(joinpath(sd, f * ".bz2"))`, stdout = joinpath(tmp, f)))
        end
        sm = ShcModel(joinpath(tmp, "Pt"))
        # 3 spot Fermi energies on a smaller mesh would differ from the benchmark; use the
        # benchmark mesh (15³) at 3 levels only — cheap (per-level reuse of k-data).
        out = shc_fermiscan(sm; fermi_energies = [6.0, 17.9, 26.0], kmesh = (15, 15, 15),
                            eigval_max = 30.0 + 2.0 / 3.0)
        @test abs(out[1]) < 1e-6                   # empty bands → zero
        @test out[2] ≈ 1812.32 rtol = 1e-5         # benchmark fermiscan at E_F=17.9
        @test out[3] ≈ 244.09181 rtol = 1e-5       # at E_F=26.0
        # Even mesh: all 4³ points lie on the ab-initio grid, where the interpolated Kramers
        # pairs are split by 1e-7 eV or less. The spin current must stay bounded there (a
        # threshold below the splitting gives 7.7e4 at 17.9 eV). A few splittings are close to the
        # threshold, so rounding alone (Julia version, relative noise of 1e-13 in H(R)) moves these
        # values by up to 0.3 %; hence the loose tolerance.
        even = shc_fermiscan(sm; fermi_energies = [17.9, 26.0], kmesh = (4, 4, 4),
                             eigval_max = 30.0 + 2.0 / 3.0)
        @test even[1] ≈ 1685.7682 rtol = 5e-3
        @test even[2] ≈ 2127.8110 rtol = 5e-3
        @test abs(even[1] - out[2]) < 0.15 * abs(out[2])     # coarse mesh, same magnitude
        # A band exactly at E_F is empty: the static scan and the frequency scan at ω = 0
        # agree there, and the level may be lowered slightly without any change.
        WF = WannierFunctions
        level = WF._berry_kdata(sm.bm, SVector(0.0, 0.0, 0.0)).E[9]
        kw = (; kmesh = (2, 2, 2), adaptive = false, smr_width = 0.05)
        at_level = shc_fermiscan(sm; fermi_energies = [level, level - 1e-9, level + 1e-9], kw...)
        from_freq = shc_freqscan(sm; freqs = [0.0], fermi_energy = level, kw...)
        @test at_level[1] ≈ real(from_freq[1]) rtol = 1e-12
        @test at_level[1] ≈ at_level[2] rtol = 1e-12
        @test abs(at_level[3] - at_level[1]) > 1e-6 * abs(at_level[1])
    else
        @test_skip false
    end

    # kslice: Fe curv+bands (5×5 slice)
    kd2 = joinpath(REFROOT, "testpostw90_fe_kslicecurv")
    if isfile(joinpath(kd2, "Fe.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("Fe.win", "Fe.eig")
            cp(joinpath(kd2, f), joinpath(tmp, f); follow_symlinks = true)
        end
        for f in ("Fe.chk.fmt", "Fe.mmn")
            run(pipeline(`bunzip2 -kc $(joinpath(kd2, f * ".bz2"))`, stdout = joinpath(tmp, f)))
        end
        bm = BerryModel(joinpath(tmp, "Fe"))
        ks = kslice(bm; corner = [0.0, 0.0, 0.0], b1 = [0.5, -0.5, -0.5],
                    b2 = [0.5, 0.5, 0.5], mesh = (5, 5),
                    fermi_energy = 12.6279, tasks = (:bands, :curv))
        @test length(ks.kpts) == 36
        @test ks.bands[1, 1] ≈ 4.43414 atol = 1e-4  # oracle Fe-kslice-bands.dat first entries
        @test ks.bands[2, 1] ≈ 4.5557612 atol = 1e-4
        @test ks.curv[3, 2] ≈ -5.6272413 atol = 1e-4    # oracle curv z at point 2
    else
        @test_skip false
    end
end

