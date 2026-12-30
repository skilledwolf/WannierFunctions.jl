using Random
# Split from the original monolithic runtests.jl — included by runtests.jl (common.jl
# provides REFROOT/DATAROOT, the shared GaAs/diamond models, and helpers).
@testset "spin + kpath + gyrotropic + Ryoo SHC + pdos" begin
    # Stage a reference test dir into a tmpdir: plain files copied, .bz2 decompressed.
    function stage(dir, plain, zipped)
        tmp = mktempdir()
        for f in plain
            cp(joinpath(dir, f), joinpath(tmp, f); follow_symlinks = true)
        end
        for f in zipped
            run(pipeline(`bunzip2 -kc $(joinpath(dir, f * ".bz2"))`, stdout = joinpath(tmp, f)))
        end
        tmp
    end

    # Spin moment + spin-decomposed DOS: Fe (spn is plain text here; no .mmn needed)
    sd = joinpath(REFROOT, "testpostw90_fe_spin")
    if isfile(joinpath(sd, "Fe.spn")) && Sys.which("bunzip2") !== nothing
        tmp = stage(sd, ("Fe.win", "Fe.eig", "Fe.spn"), ("Fe.chk.fmt",))
        sm = SpinModel(joinpath(tmp, "Fe"))
        r = spin_moment(sm; fermi_energy = 12.6279, kmesh = (4, 4, 4))
        @test r.moment[3] ≈ 3.090787 atol = 1e-4      # oracle wpout (tol 1e-3)
        @test abs(r.moment[1]) < 1e-4
        @test r.phi ≈ 5.831720 atol = 1e-2
        es, dtot, dup, ddn = density_of_states(sm.bm; energies = range(10.0, 13.0; length = 16),
                                               kmesh = (4, 4, 4), adaptive = false,
                                               smr_width = 0.5, spin = sm, elec_per_state = 1)
        @test dtot[1] ≈ 0.83154571 atol = 1e-4        # oracle Fe-dos.dat row 1
        @test dup[1] ≈ 0.11547299 atol = 1e-4
        @test ddn[1] ≈ 0.71607272 atol = 1e-4
        @test maximum(abs.(dtot .- dup .- ddn)) < 1e-10
        # spin colouring never leaves [−1, 1]
        res = kpath(sm.bm; segments = [([0.0, 0, 0], [0.5, 0, 0])], num_points = 5,
                    bands_colour = :spin, spin = sm, fermi_energy = 12.6279)
        @test 0.99 < maximum(abs, res.colour) <= 1
        @test all(res.colour[:, 1] .≈ spin_expectation(sm, [0.0, 0, 0])[2])
    else
        @test_skip false
    end

    # Projected DOS: copper d-manifold (WF 1:5)
    pd = joinpath(REFROOT, "testpostw90_example04_pdos")
    if isfile(joinpath(pd, "copper.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(pd, ("copper.win", "copper.eig"), ("copper.chk.fmt",))
        bm = BerryModel(joinpath(tmp, "copper"))
        es, d = density_of_states(bm; energies = range(8.0, 10.0; length = 9),
                                  kmesh = (10, 10, 10), project = collect(1:5))
        @test d[1] ≈ 1.6146066 atol = 1e-4            # oracle copper-dos.dat rows 1, 9
        @test d[9] ≈ 2.8830387 atol = 1e-4
    else
        @test_skip false
    end

    # kpath: Fe bands+morb+curv (byte-level parity checked against staged oracle files in
    # during development; here spot values, incl. the xval construction)
    kd = joinpath(REFROOT, "testpostw90_fe_kpathcurv")
    if isfile(joinpath(kd, "Fe.uHu.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(kd, ("Fe.win", "Fe.eig"), ("Fe.chk.fmt", "Fe.mmn", "Fe.uHu"))
        mm = MorbModel(joinpath(tmp, "Fe"))
        win = read_win(joinpath(tmp, "Fe.win"))
        res = kpath(mm; segments = kpath_segments(win), num_points = 10,
                    tasks = (:bands, :morb, :curv), fermi_energy = 12.6279)
        @test length(res.kpts) == 20
        @test res.xvals[2] ≈ 0.21892688 atol = 1e-7   # current-segment step
        @test res.xvals[11] ≈ 2.1810044 atol = 1e-6   # vertex xval trap (NOT cumulative len)
        @test res.bands[1, 1] ≈ 4.4341400 atol = 1e-4
        @test res.curv[3, 3] ≈ -5.6272413 atol = 1e-3  # −Ω convention
        @test res.morb[3, 1] ≈ 0.32522033 atol = 1e-3  # −(G+H−2E_F F)/2, eV·Å²
    else
        @test_skip false
    end

    # kpath SHC colouring: Pt (fixed smearing 1 eV, Å² band-resolved term)
    pk = joinpath(REFROOT, "testpostw90_pt_kpathshc")
    if isfile(joinpath(pk, "Pt.spn.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(pk, ("Pt.win", "Pt.eig"), ("Pt.chk.fmt", "Pt.mmn", "Pt.spn"))
        sm = ShcModel(joinpath(tmp, "Pt"))
        win = read_win(joinpath(tmp, "Pt.win"))
        res = kpath(sm; segments = kpath_segments(win), num_points = 10, tasks = (:shc,),
                    fermi_energy = 17.9919, smr_width = 1.0, eigval_max = 30.6667)
        @test length(res.shc) == 60
        @test res.shc[1] ≈ 0.073385059 atol = 1e-4    # oracle Pt-shc.dat row 1 (tol 0.1)
        # Kubo sums: the pair numerator is antisymmetric, and the frequency scan (occupied-empty
        # pairs only) reduces at ω = 0 to the Fermi scan built from the band-resolved terms
        _, imjv = shc_imjv(sm, SVector(0.11, 0.23, 0.37))
        @test maximum(abs, imjv .+ imjv') < 1e-9 * maximum(abs, imjv)
        kw = (; kmesh = (4, 4, 4), adaptive = false, smr_width = 0.05, eigval_max = 30.6667)
        fs = shc_fermiscan(sm; fermi_energies = [17.9919], kw...)
        ws = shc_freqscan(sm; freqs = [0.0, 1.0], fermi_energy = 17.9919, kw...)
        @test real(ws[1]) ≈ fs[1] rtol = 1e-9
        @test abs(imag(ws[1])) < 1e-9 && abs(imag(ws[2])) > 1.0
    else
        @test_skip false
    end

    # Gyrotropic: Te, all tasks (oracle: five of six files byte-identical)
    gd = joinpath(REFROOT, "testpostw90_te_gyrotropic")
    if isfile(joinpath(gd, "Te.uHu.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(gd, ("Te.win", "Te.eig", "Te.mmn"), ("Te.chk.fmt", "Te.uHu"))
        mm = MorbModel(joinpath(tmp, "Te"))
        res = gyrotropic(mm; tasks = (:D0, :Dw, :C, :K, :NOA, :dos),
                         fermi_energies = [2.0, 4.0, 6.0, 8.0, 10.0], freqs = [0.0, 0.05, 0.1],
                         kmesh = (5, 5, 5), smr_width = 0.1, degen_thresh = 0.001,
                         box = [0.2 0.0 0.0; 0.0 0.2 0.0; 0.0 0.0 0.2],
                         box_corner = [0.23333, 0.23333, 0.4], eigval_max = 8.6667)
        @test res.C[1, 1, 1] ≈ 0.361959e1 rtol = 1e-4      # oracle C.dat, E_f=2
        @test res.D[1, 1, 1] ≈ 0.472879e-2 rtol = 1e-4     # oracle D.dat
        @test res.Dw[1, 1, 1, 1] ≈ 0.349534e-3 rtol = 1e-4 # oracle tildeD.dat, ω=0
        @test res.K_orb[1, 1, 1] ≈ -0.825797e-7 rtol = 1e-4
        @test res.NOA_orb[1, 1, 1, 1] ≈ -0.443840e2 rtol = 1e-4
        @test res.dos[1] ≈ 0.277695e-3 rtol = 1e-4

        # Every number of the six reference files (all tensor elements, Fermi energies and
        # frequencies). The optical activity at ω ≠ 0 is resonant for a few band pairs at
        # E_F = 2 eV, where it follows the reference to 2e-5 only; all else to file precision.
        write_gyrotropic(joinpath(tmp, "Te"), res)
        numbers(f) = [parse(Float64, t) for l in eachline(f) if !startswith(strip(l), "#")
                      for t in split(l)]
        for (name, rtol) in (("C", 2e-6), ("D", 2e-6), ("tildeD", 2e-6), ("K_orb", 2e-6),
                             ("DOS", 2e-6), ("NOA_orb", 2e-5))
            ours = numbers(joinpath(tmp, "Te-gyrotropic-$name.dat"))
            ref = numbers(joinpath(gd, "reference", "Te-gyrotropic-$name.dat"))
            @test length(ours) == length(ref)
            @test maximum(abs.(ours .- ref)) < rtol * maximum(abs.(ref[3:end]))
        end
    else
        @test_skip false
    end

    # Spin part of the natural optical activity (TAS17 Eqs. C12, C15; no reference data):
    # against the formula written with the Levi-Civita symbol, B^{ac}_{nl} = −i Σ_j ε_{ajc} σ_j[n,l],
    # which is antisymmetric in (a,c); and invariance under band phase changes.
    let WF = WannierFunctions, nb = 5
        herm() = (X = randn(ComplexF64, nb, nb); X + X')
        E, dE, r, S3 = sort(randn(nb)), randn(3, nb), [herm() for _ in 1:3], [herm() for _ in 1:3]
        efs, ωc, kw = [E[2] + 0.01, E[4] - 0.01], [0.3 + 0.05im, 0.0 + 0.05im], 0.37
        noa(r, S3) = WF._gyro_noa!(zeros(3, 3, 2, 2), zeros(3, 3, 2, 2), E, dE, r, collect(1:nb),
                                   efs, ωc, kw, Inf, S3)
        orb, spn = noa(r, S3)
        ε(a, j, c) = (a - j) * (j - c) * (c - a) / 2
        direct = zeros(3, 3, 2, 2)
        for (f, ef) in enumerate(efs), (w, ω) in enumerate(ωc), n in 1:nb, l in 1:nb
            (E[n] < ef <= E[l]) || continue
            B = [-im * sum(ε(a, j, c) * S3[j][n, l] for j in 1:3) for a in 1:3, c in 1:3]
            for i in 1:3, c in 1:3
                a, b = WF.ALPHA_A[i], WF.BETA_A[i]
                direct[i, c, f, w] += kw * real(1 / ((E[l] - E[n])^2 - ω^2)) *
                                      real(r[b][l, n] * B[a, c] - r[a][l, n] * B[b, c])
            end
        end
        @test spn ≈ direct rtol = 1e-12
        @test norm(spn) > 1e-3
        @test WF._noa_B_spin(S3, 1, 2) ≈ -transpose(WF._noa_B_spin(S3, 1, 2))
        @test WF._noa_B_spin(S3, 1, 2)[1, 2] ≈ im * S3[3][1, 2]      # [x,y] = +i σ_z
        Φ = Diagonal(cis.(randn(nb)))
        orbΦ, spnΦ = noa([Φ' * x * Φ for x in r], [Φ' * x * Φ for x in S3])
        @test orbΦ ≈ orb rtol = 1e-10
        @test spnΦ ≈ spn rtol = 1e-10
        @test all(iszero, noa(r, nothing)[2])
    end

    # Ryoo SHC (.sHu/.sIu) + transl_inv_full: Pt frequency scan
    rd = joinpath(REFROOT, "testpostw90_pt_shc_ryoo")
    if isfile(joinpath(rd, "Pt.sHu.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(rd, ("Pt.win", "Pt.eig"),
                    ("Pt.chk.fmt", "Pt.mmn", "Pt.spn", "Pt.sHu", "Pt.sIu"))
        sm = ShcRyooModel(joinpath(tmp, "Pt"))
        shc = shc_freqscan(sm; freqs = [0.0, 7.0], fermi_energy = 18.3823, kmesh = (9, 9, 9),
                           γ = 1, α = 3, β = 2, adaptive = false, smr_width = 0.1,
                           eigval_max = 1000.0)
        @test real(shc[1]) ≈ -2576.0024 rtol = 1e-5        # oracle freqscan rows 1, 71
        @test imag(shc[1]) ≈ 0.0 atol = 1e-9
        @test real(shc[2]) ≈ -67.676662 rtol = 1e-4
        @test imag(shc[2]) ≈ -377.14785 rtol = 1e-4
        # Fermi scan with the Ryoo operators against a sum written out here: pairs with
        # E_n < E_F ≤ E_m of −2 Im(j_nm v_mn)/(gap² + η²) from the per-k numerators.
        efs = [16.5, 18.3823]
        kw = (; kmesh = (3, 3, 3), γ = 1, α = 3, β = 2, adaptive = false, smr_width = 0.1)
        scan = shc_fermiscan(sm; fermi_energies = efs, kw...)
        direct = zeros(2)
        for i in 0:2, j in 0:2, l in 0:2
            E, imjv = WannierFunctions.shc_imjv(sm, SVector(i / 3, j / 3, l / 3); γ = 1, α = 3, β = 2)
            for (f, ef) in enumerate(efs), n in eachindex(E), m in eachindex(E)
                E[n] < ef <= E[m] && (direct[f] += -2 * imjv[n, m] / ((E[m] - E[n])^2 + 0.1^2))
            end
        end
        direct .*= 1.0e8 * WannierFunctions.ELEM_CHARGE_SI^2 /
                   (WannierFunctions.HBAR_SI * WannierFunctions.cell_volume(sm.bm.lattice)) / 2 / 27
        @test scan ≈ direct rtol = 1e-10
        @test abs(scan[2]) > 1                 # not trivially zero (61.7)
        @test scan[2] ≈ real(shc_freqscan(sm; freqs = [0.0], fermi_energy = efs[2], kw...)[1]) rtol = 1e-12
    else
        @test_skip false
    end
    rt = joinpath(REFROOT, "testpostw90_pt_shc_ryoo_transl_inv")
    if isfile(joinpath(rt, "Pt.sHu.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(rt, ("Pt.win", "Pt.eig"),
                    ("Pt.chk.fmt", "Pt.mmn", "Pt.spn", "Pt.sHu", "Pt.sIu"))
        sm = ShcRyooModel(joinpath(tmp, "Pt"); transl_inv_full = true)
        shc = shc_freqscan(sm; freqs = [0.0], fermi_energy = 18.3823, kmesh = (9, 9, 9),
                           γ = 1, α = 3, β = 2, adaptive = false, smr_width = 0.1,
                           eigval_max = 1000.0)
        @test real(shc[1]) ≈ -2130.4230 rtol = 1e-5        # transl_inv_full + ws_distance
        # Origin shift by T: centres c → c + T, overlaps and .sIu/.sHu matrices × e^{−ib·T}.
        # The position-dependent operators change, the conductivity must not.
        WF = WannierFunctions
        seed = joinpath(tmp, "Pt")
        win = read_win(seed * ".win"); chk = WF.read_chk_fmt(seed * ".chk.fmt")
        eig = read_eig(seed * ".eig")
        _, kpb, gpb, nb, nk, nntot = read_mmn(seed * ".mmn")
        spn = WF.read_spn(seed * ".spn"; num_bands = nb, num_kpts = nk)
        shu = WF.read_shu(seed * ".sHu"; num_bands = nb, num_kpts = nk, nntot = nntot)
        siu = WF.read_shu(seed * ".sIu"; num_bands = nb, num_kpts = nk, nntot = nntot)
        bv = WF.build_bvectors(WF.KGrid(win.kpoints, win.mp_grid), WF.Lattice(win.unit_cell),
                               kpb, gpb; kmesh_tol = win.kmesh_tol)
        T = SVector(0.31, -0.22, 0.47)
        chkT, shuT, siuT = deepcopy(chk), copy(shu), copy(siu)
        chkT.centres .+= T
        for q in 1:nk, b in 1:nntot
            phase = cis(-dot(SVector{3}(bv.bvec[:, b, q]), T))
            chkT.m_matrix[:, :, b, q] .*= phase
            shuT[:, :, :, b, q] .*= phase
            siuT[:, :, :, b, q] .*= phase
        end
        scan(m) = shc_freqscan(m; freqs = [0.0, 2.0], fermi_energy = 18.3823, kmesh = (4, 4, 4),
                               γ = 1, α = 3, β = 2, adaptive = false, smr_width = 0.1)
        build(c, hu, iu, full) = WF.ShcRyooModel(win, c, eig, kpb, gpb, spn, hu, iu;
                                                 transl_inv_full = full)
        m0, mT = build(chk, shu, siu, true), build(chkT, shuT, siuT, true)
        # operator level: ⟨0|σ_γ (r−R)_a|R⟩ picks up exactly T_a ⟨0|σ_γ|R⟩
        @test all(mT.SAAr[:, :, :, γ, a] ≈ m0.SAAr[:, :, :, γ, a] .+ T[a] .* m0.SSr[:, :, :, γ]
                  for γ in 1:3, a in 1:3)
        # conductivity: unchanged up to the interpolation error of σH against σ·H (the term in
        # T cancels only if both agree), far below the change of the plain scheme
        @test scan(mT) ≈ scan(m0) rtol = 1e-5
        @test !isapprox(scan(build(chkT, shuT, siuT, false)), scan(build(chk, shu, siu, false));
                        rtol = 1e-4)
    else
        @test_skip false
    end

    # GaAs ac-SHC: Qiao + frequency scan + scissors shift
    ga = joinpath(REFROOT, "testpostw90_gaas_shc")
    if isfile(joinpath(ga, "GaAs.spn.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(ga, ("GaAs.win", "GaAs.eig"), ("GaAs.chk.fmt", "GaAs.mmn", "GaAs.spn"))
        emax = maximum(read_eig(joinpath(tmp, "GaAs.eig"))) + 0.6667
        sm = ShcModel(joinpath(tmp, "GaAs"); scissors_shift = 1.117, num_valence_bands = 8)
        shc = shc_freqscan(sm; freqs = [0.0, 8.0], fermi_energy = 7.9366, kmesh = (10, 10, 10),
                           adaptive = false, smr_width = 0.05, eigval_max = emax)
        @test real(shc[1]) ≈ -428.20457 rtol = 1e-5        # oracle freqscan rows 1, 801
        @test real(shc[2]) ≈ 404.66629 rtol = 1e-4
    else
        @test_skip false
    end

    # morb with transl_inv_full: Fe (oracle wpout: M_z = 0.0415 vs 0.0431 plain)
    mt = joinpath(REFROOT, "testpostw90_fe_morb_transl_inv")
    if isfile(joinpath(mt, "Fe.uHu.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(mt, ("Fe.win", "Fe.eig"), ("Fe.chk.fmt", "Fe.mmn", "Fe.uHu"))
        mm = MorbModel(joinpath(tmp, "Fe"); transl_inv_full = true)
        M = orbital_magnetisation(mm; fermi_energy = 12.6279, kmesh = (10, 10, 10))
        @test M[3] ≈ 0.0415 atol = 1e-3
        @test abs(M[1]) < 1e-3

        # All nine components of C(k) are Hermitian-paired in the equivariant scheme.
        WF = WannierFunctions
        kd, H, B, C = WF._morb_terms_setup(mm, SVector(0.13, 0.27, -0.41))
        @test maximum(norm(C[a, b] - C[b, a]') for a in 1:3, b in 1:3) < 1e-9 * norm(C[1, 2])

        # Origin independence. Moving the crystal by T shifts all centres by T and multiplies
        # ⟨u_q|u_{q+b}⟩ by e^{−ib·T} and ⟨u_{q+b1}|H|u_{q+b2}⟩ by e^{i(b1−b2)·T}. The operators
        # must follow exactly: A → A + T, B_a → B_a + T_a H and, for C_ab = ⟨r_a H (r−R)_b⟩,
        # C_ab → C_ab + T_a B_b + B_a† T_b + T_a T_b H. The last relation holds only with the
        # last term of C as in Lihm et al., Eq. 69b (−r̄_a (r̄−R)_b H, not +r̄_a R_b H).
        seed = joinpath(tmp, "Fe")
        win = read_win(seed * ".win")
        eig = read_eig(seed * ".eig")
        Mraw, kpb, gpb, nb, nk, nntot = read_mmn(seed * ".mmn")
        lattice, kgrid = Lattice(win.unit_cell), KGrid(win.kpoints, win.mp_grid)
        bv = WF.build_bvectors(kgrid, lattice, kpb, gpb; kmesh_tol = win.kmesh_tol)
        uhu = WF.read_uhu(seed * ".uHu"; num_bands = nb, num_kpts = nk, nntot = nntot)
        function moved_model(T; transl_inv_full = true)
            chk = WF.read_chk_fmt(seed * ".chk.fmt")
            Mt, ut = copy(Mraw), copy(uhu)
            bvec(b, q) = SVector{3}(bv.bvec[:, b, q])
            chk.centres .+= T
            for q in 1:nk, b in 1:nntot
                chk.m_matrix[:, :, b, q] .*= cis(-dot(bvec(b, q), T))
                Mt[:, :, b, q] .*= cis(-dot(bvec(b, q), T))
                for b1 in 1:nntot
                    ut[:, :, b1, b, q] .*= cis(dot(bvec(b1, q) - bvec(b, q), T))
                end
            end
            MorbModel(chk, eig, Mt, ut, bv, kgrid, lattice;
                      use_ws_distance = win.use_ws_distance, transl_inv_full)
        end
        T = [0.7, -0.4, 1.1]
        m0, m1 = moved_model(zeros(3)), moved_model(T)
        kf = SVector(0.13, 0.27, -0.41)
        kd, H, B, C = WF._morb_terms_setup(m0, kf)
        A = copy.(kd.A)
        kd1, H1, B1, C1 = WF._morb_terms_setup(m1, kf)
        @test maximum(norm(kd1.A[a] - A[a] - T[a] * I) for a in 1:3) < 1e-10
        @test maximum(norm(B1[a] - B[a] - T[a] * H) for a in 1:3) < 1e-10
        @test maximum(norm(C1[a, b] - C[a, b] - T[a] * B[b] - B[a]' * T[b] - T[a] * T[b] * H)
                      for a in 1:3, b in 1:3) < 1e-10
        # The moment at a single k then changes by ∓2 T_a Im Tr[P B_b], which is a finite-
        # difference error and vanishes only in the Brillouin-zone sum: for Fe by inversion
        # symmetry, which the Wannier functions obey to about 1e-7. The plain finite
        # differences are not covariant and give a moment that depends on the origin.
        morb(m) = orbital_magnetisation(m; fermi_energy = 12.6279, kmesh = (4, 4, 4))
        @test morb(m0) ≈ morb(mm) rtol = 1e-12
        @test maximum(abs.(morb(m1) .- morb(m0))) < 1e-6
        plain(T) = morb(moved_model(T; transl_inv_full = false))
        @test maximum(abs.(plain(T) .- plain(zeros(3)))) > 1e-3
    else
        @test_skip false
    end
end

@testset "shift current + kdotp + w90 output extras" begin
    # kdotp: GaAs at L, bands 4-5 (oracle checks only order 0 — orders 1/2 are gauge-sensitive)
    kd = joinpath(REFROOT, "testpostw90_gaas_kdotp")
    if isfile(joinpath(kd, "gaas.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        cp(joinpath(kd, "gaas.win"), joinpath(tmp, "gaas.win"); follow_symlinks = true)
        cp(joinpath(kd, "gaas.eig"), joinpath(tmp, "gaas.eig"); follow_symlinks = true)
        run(pipeline(`bunzip2 -kc $(joinpath(kd, "gaas.chk.fmt.bz2"))`, stdout = joinpath(tmp, "gaas.chk.fmt")))
        bm = BerryModel(joinpath(tmp, "gaas"))
        res = kdotp(bm; kpoint = [0.0, 0.5, 0.0], bands = [4, 5])
        @test real(res.T0[1, 1]) ≈ 6.4827435 atol = 1e-4      # oracle gaas-kdotp_0.dat
        @test real(res.T0[2, 2]) ≈ 8.6209080 atol = 1e-4
        @test abs(res.T0[1, 2]) < 1e-10
    else
        @test_skip false
    end

    # shift current: GaAs σ_xyz, TB phase convention, no eta correction (25³ in the oracle —
    # here the same physics on the benchmark mesh but only spot frequencies via coarse 10³ run)
    sc = joinpath(REFROOT, "testpostw90_gaas_sc_xyz_ws")
    if isfile(joinpath(sc, "gaas.mmn.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("gaas.win", "gaas.eig")
            cp(joinpath(sc, f), joinpath(tmp, f); follow_symlinks = true)
        end
        for f in ("gaas.chk.fmt", "gaas.mmn")
            if isfile(joinpath(sc, f))               # already decompressed in place
                cp(joinpath(sc, f), joinpath(tmp, f); follow_symlinks = true)
            else
                run(pipeline(`bunzip2 -kc $(joinpath(sc, f * ".bz2"))`, stdout = joinpath(tmp, f)))
            end
        end
        emax = maximum(read_eig(joinpath(tmp, "gaas.eig"))) + 0.6667
        freqs = collect(range(0.0, 10.0; length = 201))
        res = shift_current(joinpath(tmp, "gaas"); fermi_energy = 7.7414, freqs = freqs,
                            kmesh = (10, 10, 10), phase_conv = 1, sc_eta = 0.04,
                            eta_corr = true, eigval_max = emax)
        # oracle gaas-sc_xyz.dat (ws variant, 10³ mesh): σ_xyz at ω = 1.65 eV (row 34)
        ixyz = 6                                    # bc packing: xx yy zz xy xz yz
        @test res.sc[1, ixyz, 34] ≈ 0.72455917e-5 atol = 1e-6
        # The benchmark run leaves out bands above the frozen window + 2/3 eV (the driver's
        # default eigval_max); with that the whole benchmark spectrum is reproduced.
        ref = [parse(Float64, split(l)[2]) for l in
               readlines(joinpath(sc, "benchmark", "gaas-sc_xyz.dat"))]
        kw = (; fermi_energy = 7.7414, freqs = freqs, kmesh = (10, 10, 10), sc_eta = 0.04,
              eigval_max = 14.0 + 2.0 / 3.0)
        res1 = shift_current(joinpath(tmp, "gaas"); phase_conv = 1, kw...)
        @test maximum(abs, res1.sc[1, ixyz, :] .- ref) < 1e-4 * maximum(abs, ref)
        # the two phase conventions differ only by interpolation error
        res2 = shift_current(joinpath(tmp, "gaas"); phase_conv = 2, kw...)
        @test maximum(abs, res2.sc[1, ixyz, :] .- res1.sc[1, ixyz, :]) < 1e-4 * maximum(abs, ref)
    else
        @test_skip false
    end

    # _r.dat: diamond (reference-exact gauge trajectory via the :w90 optimiser)
    rd = joinpath(REFROOT, "testw90_rmn")
    if isfile(joinpath(rd, "diamond.mmn")) || isfile(joinpath(rd, "diamond.mmn.bz2"))
        tmp = mktempdir()
        for f in ("diamond.win", "diamond.eig", "diamond.amn", "diamond.mmn")
            src = joinpath(rd, f)
            if isfile(src)
                cp(src, joinpath(tmp, f); follow_symlinks = true)
            elseif isfile(src * ".bz2") && Sys.which("bunzip2") !== nothing
                run(pipeline(`bunzip2 -kc $(src * ".bz2")`, stdout = joinpath(tmp, f)))
            end
        end
        model = read_model(joinpath(tmp, "diamond"))
        win = read_win(joinpath(tmp, "diamond.win"))
        result = run_wannier(model, win)
        out = write_rmn(joinpath(tmp, "diamond"), model, result.Mrot)
        lines = readlines(out)
        @test strip(lines[2]) == "4"
        @test strip(lines[3]) == "93"
        @test length(lines) == 3 + 93 * 16
    else
        @test_skip false
    end
end

@testset "TB input + disentangle/wannierise options + FermiSurfer" begin
    # dis_spheres: LaVO3 (Ω_total 7.508128029, Ω_I 7.457463597) — plain inputs, no bz2
    dd = joinpath(REFROOT, "testw90_lavo3_dissphere")
    if isfile(joinpath(dd, "LaVO3.win"))
        m = read_model(joinpath(dd, "LaVO3")); w = read_win(joinpath(dd, "LaVO3.win"))
        r = run_wannier(m, w)
        @test r.spread.Ω ≈ 7.508128029 atol = 1e-5
        @test r.omega_I ≈ 7.457463597 atol = 1e-5
    else
        @test_skip false
    end

    # PDWF (dis_froz_proj + dis_proj_min/max): graphene (Ω_total 15.803349910)
    pd = joinpath(REFROOT, "testw90_graphene_pdwf")
    if isfile(joinpath(pd, "graphene.win"))
        m = read_model(joinpath(pd, "graphene")); w = read_win(joinpath(pd, "graphene.win"))
        r = run_wannier(m, w)
        @test r.spread.Ω ≈ 15.803349910 atol = 1e-5
        @test r.omega_I ≈ 7.962090079 atol = 1e-5
    else
        @test_skip false
    end

    # guiding_centres + select_projections: silicon (22.738496505 Bohr² = Ω/bohr²)
    gs = joinpath(REFROOT, "testw90_guidingcentre_selectproj")
    if isfile(joinpath(gs, "silicon.win"))
        m = read_model(joinpath(gs, "silicon")); w = read_win(joinpath(gs, "silicon.win"))
        r = run_wannier(m, w)
        bohr = 0.52917720859
        @test r.spread.Ω / bohr^2 ≈ 22.738496505 atol = 1e-4
        @test all(s -> isapprox(s / bohr^2, 5.68462413; atol = 1e-4), r.spread.spreads)
    else
        @test_skip false
    end

    # preconditioned CG: GaAs reaches the same minimum (4.466880976)
    pc = joinpath(REFROOT, "testw90_precond_1")
    if isfile(joinpath(pc, "gaas1.win"))
        m = read_model(joinpath(pc, "gaas1")); w = read_win(joinpath(pc, "gaas1.win"))
        r = run_wannier(m, w)
        @test r.spread.Ω ≈ 4.466880976 atol = 1e-6
    else
        @test_skip false
    end

    # TB-model input round-trip: build a BerryModel, write/read a _tb.dat, reproduce it
    fe = joinpath(REFROOT, "testpostw90_fe_ahc")
    if isfile(joinpath(fe, "Fe.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = mktempdir()
        for f in ("Fe.win", "Fe.eig")
            cp(joinpath(fe, f), joinpath(tmp, f); follow_symlinks = true)
        end
        for f in ("Fe.chk.fmt", "Fe.mmn")
            run(pipeline(`bunzip2 -kc $(joinpath(fe, f * ".bz2"))`, stdout = joinpath(tmp, f)))
        end
        bm = BerryModel(joinpath(tmp, "Fe"))
        pos = reshape(bm.Ar, size(bm.Ar, 1), size(bm.Ar, 2), size(bm.Ar, 3), 3)
        tbf = joinpath(tmp, "RT_tb.dat")
        write_tb(tbf, bm.lattice, size(bm.Hr, 1), bm.irvec, bm.ndegen, bm.Hr; pos = pos)
        tb = tb_model(tbf)
        @test tb.irvec == bm.irvec
        # bands identical to the source model
        k = SVector(0.1, 0.2, 0.3)
        E1, _ = eig_deleig(bm, k; deriv = false)
        E2, _ = eig_deleig(tb, k; deriv = false)
        @test maximum(abs.(E1 .- E2)) < 1e-5
        # AHC reproduced from the TB model alone
        a1 = anomalous_hall(bm; fermi_energy = 12.6279, kmesh = (8, 8, 8))
        a2 = anomalous_hall(tb; fermi_energy = 12.6279, kmesh = (8, 8, 8))
        @test a2[3] ≈ a1[3] rtol = 1e-4

        # FermiSurfer .frmsf: layout + energies match interpolation
        E, _ = tabulate_3d(tb; mesh = (4, 4, 4))
        @test size(E) == (size(bm.Hr, 1), 4, 4, 4)
        ffile = joinpath(tmp, "t.frmsf")
        write_frmsf(ffile, tb.lattice, E; fermi_energy = 12.0)
        lines = readlines(ffile)
        @test length(lines) == 6 + size(E, 1) * 64      # header(6) + nband*4^3 energies
        Ek, _ = eig_deleig(tb, [0.0, 0.0, 0.0]; deriv = false)
        @test E[1, 1, 1, 1] ≈ Ek[1] atol = 1e-8
    else
        @test_skip false
    end
end

@testset "tetrahedron kernels" begin
    WF = WannierFunctions
    kernels = (WF.UnitKernel(), WF.DeltaKernel(), WF.PrincipalValueKernel(), WF.InverseSquareKernel())
    rng = MersenneTwister(7)

    # 20-point correction: exact rational derivation, published normalisation
    C = WF.tetra_correction_matrix()
    @test all(isinteger, 1260 .* C) && all(==(1), sum(C; dims = 2)) && C[1, 1] == 1440 // 1260
    cubic(λ) = λ[1]^3 - 2λ[2] * λ[3] * λ[4] + λ[1] * λ[4]^2 + 3λ[2] - λ[3]^2 + 0.5
    linear(λ) = 0.3λ[1] - 1.1λ[2] + 2λ[3] + 0.7λ[4]
    # a linear function is reproduced; a cubic gives the least-squares linear fit on the simplex
    @test WF.TETRA_CORRECTION * [linear(p) for p in WF.TETRA_POINTS] ≈ [0.3, -1.1, 2, 0.7]
    c = WF.TETRA_CORRECTION * [cubic(p) for p in WF.TETRA_POINTS]

    # Brute force: Gauss–Legendre in collapsed coordinates, ∫_T f = ∫ f(λ(u,v,w)) u² v du dv dw
    function gauss(n)
        x, V = eigen(SymTridiagonal(zeros(n), [k / sqrt(4k^2 - 1) for k in 1:n-1]))
        return (x .+ 1) ./ 2, V[1, :] .^ 2
    end
    xs, ws = gauss(40)
    simplex(f) = 6 * sum(ws[a] * ws[b] * ws[d] * xs[a]^2 * xs[b] *
                         f(SVector(1 - xs[a], xs[a] * (1 - xs[b]), xs[a] * xs[b] * (1 - xs[d]),
                                   xs[a] * xs[b] * xs[d]))
                         for a in 1:40, b in 1:40, d in 1:40)     # = ∫_T f / |T|·(1/6)·6
    for i in 1:4          # normal equations of the fit: ∫ λ_i (P − ℓ) = 0
        @test abs(simplex(λ -> λ[i] * (cubic(λ) - dot(c, λ)))) < 1e-12
    end

    # Naive divided difference of a complex function (independent of the package routine)
    function naive(f, y)
        t = [f(v) for v in y]
        for len in 2:length(y), i in 1:(length(y)-len+1)
            t[i] = (t[i+1] - t[i]) / (y[i+len-1] - y[i])
        end
        return t[1]
    end
    # ∫ F/(Δ − z) and ∫ F/(Δ − z)² by Hermite–Genocchi with complex antiderivatives
    hg(G, Δ, F) = sum(F[i] * naive(G, [Δ..., Δ[i] + 1e-6]) for i in 1:4)   # repeated node split
    for trial in 1:6
        Δ = SVector{4}(randn(rng, 4)); F = SVector{4}(randn(rng, 4))
        # (a) the formula against brute force, kernels made smooth by a complex shift z = a + iη
        z = 0.3 * randn(rng) + 0.25im
        @test hg(x -> (x - z)^3 * log(x - z) / 6, Δ, F) ≈
              simplex(λ -> dot(F, λ) / (dot(Δ, λ) - z)) / 6 rtol = 1e-4
        @test hg(x -> -(x - z)^2 * log(x - z) / 2, Δ, F) ≈
              simplex(λ -> dot(F, λ) / (dot(Δ, λ) - z)^2) / 6 rtol = 1e-4
        # (b) η → 0⁺: 1/(Δ − a − i0) = PV + iπδ, and its a-derivative gives the finite part
        a = 0.5 * (minimum(Δ) + maximum(Δ)) + 0.1 * randn(rng)   # the plane Δ = a cuts T
        lim = hg(x -> (x - a - 1e-11im)^3 * log(x - a - 1e-11im) / 6, Δ, F)
        @test dot(F, WF.tetra_weights(WF.PrincipalValueKernel(), Δ .- a)) ≈ real(lim) rtol = 1e-3
        @test dot(F, WF.tetra_weights(WF.DeltaKernel(), Δ .- a)) ≈ imag(lim) / π rtol = 1e-3
        lim2 = hg(x -> -(x - a - 1e-11im)^2 * log(x - a - 1e-11im) / 2, Δ, F)
        @test dot(F, WF.tetra_weights(WF.InverseSquareKernel(), Δ .- a)) ≈ real(lim2) rtol = 1e-3
        # (c) no singularity inside: direct quadrature of the real integrand
        Δp = abs.(Δ) .+ 0.2
        @test dot(F, WF.tetra_weights(WF.InverseSquareKernel(), Δp)) ≈
              simplex(λ -> dot(F, λ) / dot(Δp, λ)^2) / 6 rtol = 1e-10
        @test dot(F, WF.tetra_weights(WF.PrincipalValueKernel(), Δp)) ≈
              simplex(λ -> dot(F, λ) / dot(Δp, λ)) / 6 rtol = 1e-10
        # g = 1: the weights are 1/24 each (volume = |det t|/6)
        @test WF.tetra_weights(WF.UnitKernel(), Δ) ≈ fill(1 / 24, 4) rtol = 1e-11
        # corner permutation
        p = SVector{4}(randperm(rng, 4))
        for K in kernels
            @test WF.tetra_weights(K, Δ[p]) ≈ WF.tetra_weights(K, Δ)[p] rtol = 1e-12
        end
    end

    # Coinciding nodes: continuous limit, and agreement with 4-fold equal corners (g(x)/24 each)
    for K in kernels[2:4], x0 in (0.7, -1.3)
        base = SVector(x0, x0 + 0.4, x0 + 0.4, x0 - 0.9)
        w0 = WF.tetra_weights(K, base)
        for ε in (1e-13, 1e-10, 1e-7, 1e-5)
            @test WF.tetra_weights(K, base + ε * SVector(0.3, 1.0, -1.0, 0.2)) ≈ w0 rtol = 100ε + 1e-13
        end
    end
    @test WF.tetra_weights(WF.InverseSquareKernel(), @SVector fill(0.37, 4)) ≈ fill(1 / (24 * 0.37^2), 4)
    @test WF.tetra_weights(WF.PrincipalValueKernel(), SVector(2.0, 2.0, 2.0, 2.0 + 1e-9)) ≈ fill(1 / 48, 4) rtol = 1e-8

    # Cuts: volume fraction, and independence of the triangulation
    for trial in 1:20
        e = SVector{4}(randn(rng, 4)); level = 0.6 * randn(rng)
        v = map(1:2) do variant
            n, pieces = WF.cut_below(e, level; variant)
            @test all(maximum(pieces[q]' * e) <= level + 1e-12 for q in 1:n)
            sum(abs(det(pieces[q])) for q in 1:n; init = 0.0)
        end
        @test v[1] ≈ v[2] atol = 1e-12
        # fraction of the volume below the level = 24 × ∫ of the step function's 3rd antiderivative
        s = sort(e)
        frac = 6 * naive(x -> max(level - x, 0)^3 / 6, collect(s .+ 1e-9 .* (1:4)))
        @test v[1] ≈ abs(frac) atol = 1e-6
        # region E_o < level ≤ E_e integrated with both triangulations
        Eo = e; Ee = e + SVector{4}(0.3 .+ rand(rng, 4)); F = SVector{4}(randn(rng, 4))
        tot = map(1:2) do variant
            acc = Ref(0.0)
            WF._foreach_piece(Eo, Ee, F, level, variant) do Δ, Fp, vol
                acc[] += vol * WF._static_piece(Δ, Fp) + vol * real(WF._dynamic_piece(Δ, Fp, 0.45)) +
                         vol * imag(WF._dynamic_piece(Δ, Fp, 0.45))
            end
            acc[]
        end
        @test tot[1] ≈ tot[2] rtol = 1e-9 atol = 1e-9
    end
end

@testset "shift current: generalised derivative" begin
    # Random 3-band tight-binding model; R_ca against a central difference of r_c taken in the
    # parallel-transport gauge (eigenvectors at k ± h phase-aligned with those at k):
    #   ∂_a r_c[n,m] = R_ca[n,m] + i (Ā_a[n,n] − Ā_a[m,m]) r_c[n,m]      (sc_eta → 0)
    WF = WannierFunctions
    rng = MersenneTwister(11)
    nw = 3
    lattice = WF.Lattice([1.0 0.2 0.0; 0.0 1.1 0.3; 0.1 0.0 0.9])
    irvec = vec([(i, j, l) for i in -1:1, j in -1:1, l in -1:1])
    index = Dict(R => ir for (ir, R) in enumerate(irvec))
    Hr = zeros(ComplexF64, nw, nw, 27); Ar = zeros(ComplexF64, nw, nw, 27, 3)
    for (ir, R) in enumerate(irvec)             # O(−R) = O(R)†: Hermitian H(k), A(k)
        ir2 = index[.-R]
        ir <= ir2 || continue
        X = randn(rng, ComplexF64, nw, nw, 4) ./ (1 + sum(abs2, R))
        ir == ir2 && (X .= (X .+ conj.(permutedims(X, (2, 1, 3)))) ./ 2)
        Hr[:, :, ir] = X[:, :, 1]; Hr[:, :, ir2] = X[:, :, 1]'
        for c in 1:3
            Ar[:, :, ir, c] = X[:, :, c+1]; Ar[:, :, ir2, c] = X[:, :, c+1]'
        end
    end
    Rcart = [lattice.A * SVector{3,Float64}(R) for R in irvec]
    ops = WF._ScOps(lattice, irvec, Rcart, Hr, Ar, zeros(3, nw), zeros(3, nw))
    k0 = SVector(0.13, 0.27, 0.41); h = 1e-4
    at0 = WF._sc_k_matrices(ops, k0, 1e-9, false)
    function aligned_r(k, c)                    # r_c at k with phases aligned to k0
        at = WF._sc_k_matrices(ops, k, 1e-9, false)
        φ = [sign(dot(at0.U[:, n], at.U[:, n])) for n in 1:nw]
        return Diagonal(φ) * at.r[c] * Diagonal(conj.(φ))
    end
    for a in 1:3, c in 1:3
        dk = h / (2π) * (lattice.A' * SVector{3,Float64}(ntuple(d -> d == a, 3)))
        fd = (aligned_r(k0 + dk, c) - aligned_r(k0 - dk, c)) / (2h)
        for n in 1:nw, m in 1:nw
            n == m && continue
            expect = at0.R[c, a][n, m] + im * real(at0.r[a][n, n] - at0.r[a][m, m]) * at0.r[c][n, m]
            @test fd[n, m] ≈ expect atol = 1e-6
        end
    end
    # the finite-η correction vanishes with sc_eta, and matters at finite sc_eta
    with = WF._sc_k_matrices(ops, k0, 1e-9, true)
    @test all(with.R[c, a] ≈ at0.R[c, a] for a in 1:3, c in 1:3)
    @test !(WF._sc_k_matrices(ops, k0, 0.3, true).R[1, 2] ≈ WF._sc_k_matrices(ops, k0, 0.3, false).R[1, 2])
end

@testset "tetrahedron cell division and Fermi-level rule" begin
    W = WannierFunctions
    for signs in ((1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1))
        tets = W._cell_tetrahedra(signs)
        @test length(tets) == 6
        vols = [abs(det(hcat((Float64.(t[c] - t[1]) for c in 2:4)...))) / 6 for t in tets]
        @test all(v -> v ≈ 1 / 6, vols)
        @test all(t -> t[4] - t[1] == SVector(signs), tets)            # all share the diagonal
        @test all(t -> all(c -> all(x -> x in (0, 1), c), t), tets)    # corners of the cell
        @test length(unique(Tuple.(sum.(tets)))) == 6                  # six different ones
        off = W._tetra_sample_offsets(signs)
        @test size(off) == (20, 6)
        @test all(off[c, q] == Tuple(tets[q][c]) for c in 1:4, q in 1:6)
        @test extrema(x for o in off for x in o) == (-1, 2)
    end
    cubic = W.Lattice([1.0 0 0; 0 1 0; 0 0 1])
    @test W._shortest_diagonal(cubic, (4, 4, 4)) == (1, 1, 1)             # tie: first one
    sheared = W.Lattice([1.0 0 0; 0 1 0; -0.9 -0.9 1])    # b₃ = 2π (0.9, 0.9, 1)
    d = W._shortest_diagonal(sheared, (4, 4, 4))
    len(s) = norm(sheared.B * collect(s))
    @test all(len(d) <= len(s) + 1e-12 for s in ((1, 1, 1), (1, 1, -1), (1, -1, 1), (-1, 1, 1)))
    @test d == (1, 1, -1)

    # A band lying exactly at the Fermi level counts as empty, in the static sum and in the
    # frequency sum at ω = 0 alike. Bands: 1 below, 2 flat at E_F, 3 above.
    ef = 1.0
    function one_tetrahedron(freqs)
        st = W._TetraScratch(3, max(1, length(freqs)))
        st.E[1] = SVector(0.2, 0.3, 0.1, 0.4)
        st.E[2] = SVector(ef, ef, ef, ef)
        st.E[3] = SVector(1.7, 1.4, 1.1, 1.9)
        Jv = [SVector(1.0, 2.0, -1.0, 0.5), SVector(0.3, -0.7, 1.1, 2.0), SVector(-1.0, 0.4, 0.6, 0.9)]
        st.J[1, 2], st.J[1, 3], st.J[3, 2] = Jv
        st.J[2, 1], st.J[3, 1], st.J[2, 3] = -Jv[1], -Jv[2], -Jv[3]
        W._tetra_integrate!(st, W._TetraScan([ef], freqs, 3e-4, 1))
        return st.acc
    end
    static = one_tetrahedron(Float64[])[1]
    dynamic = one_tetrahedron([0.0, 1e-3])
    @test real(static) ≈ real(dynamic[1]) rtol = 1e-12
    @test real(dynamic[2]) ≈ real(static) rtol = 1e-4         # continuous in ω
    pair12 = dot(SVector(1.0, 2.0, -1.0, 0.5),
                 W.tetra_weights(W.InverseSquareKernel(), SVector(0.8, 0.7, 0.9, 0.6)))
    @test abs(pair12) > 0.1                                   # the pair (1, 2) matters here
    # band 2 is the empty partner of band 1 and never an occupied one
    pair13 = dot(SVector(0.3, -0.7, 1.1, 2.0),
                 W.tetra_weights(W.InverseSquareKernel(), SVector(1.5, 1.1, 1.0, 1.5)))
    @test real(static) ≈ pair12 + pair13 rtol = 1e-12
end

@testset "tetrahedron SHC" begin
    # Pt tetrahedron scans (Kawamura correction), qiao operators, 10^3 mesh
    td = joinpath(REFROOT, "testpostw90_pt_tetra_shcfermi")
    if isfile(joinpath(td, "Pt.spn.bz2")) && Sys.which("bunzip2") !== nothing
        WF = WannierFunctions
        tmp = mktempdir()
        for f in ("Pt.win", "Pt.eig")
            cp(joinpath(td, f), joinpath(tmp, f); follow_symlinks = true)
        end
        for f in ("Pt.chk.fmt", "Pt.mmn", "Pt.spn")
            run(pipeline(`bunzip2 -kc $(joinpath(td, f * ".bz2"))`, stdout = joinpath(tmp, f)))
        end
        sm = ShcModel(joinpath(tmp, "Pt"))
        efs = collect(13.0:0.5:23.0)
        shc = shc_tetra(sm; kmesh = (10, 10, 10), fermi_energies = efs, γ = 3, α = 1, β = 2,
                        cutoff = 1e-1, avoid_deg = 3e-4)
        # Stored values of this implementation (six tetrahedra around the shortest diagonal of
        # the mesh cell, 20-point correction, weights without any shift of corner energies).
        # They are stable to 1e-3 against the triangulation of the cut pieces and avoid_deg and
        # are checked by direct sampling of the same interpolants further down. The result
        # does depend on how the cell is divided: listing the corners of the same six
        # tetrahedra in another order (the 20-point set is not symmetric) moved these numbers
        # by 0.3 %, 0.1 % and 1.3 %. The benchmark file of the test suite has −1047.7881,
        # 1863.5104, 522.79635 (rows 1, 11, 21), 1-4 % away; it is kept as a 6 % bound.
        @test shc[1] ≈ -1068.41 atol = 0.2
        @test shc[11] ≈ 1851.66 atol = 0.2
        @test shc[21] ≈ 541.53 atol = 0.2
        @test shc[1] ≈ -1047.7881 rtol = 0.06
        @test shc[11] ≈ 1863.5104 rtol = 0.06
        @test shc[21] ≈ 522.79635 rtol = 0.06
        # no dependence on the cut triangulation, on avoid_deg or on the (unused) cutoff
        other = shc_tetra(sm; kmesh = (10, 10, 10), fermi_energies = efs[[1, 11, 21]],
                          cutoff = 1e-4, avoid_deg = 3e-3, cut_variant = 2)
        @test maximum(abs, other .- shc[[1, 11, 21]]) < 1e-2

        # Frequency scan at E_F = 18.3823 eV. The benchmark Pt-shc-freqscan.dat has 910.21 at
        # ω = 0, which the sampling check below excludes for our interpolants, and Im σ = 1.873,
        # 1655.69, 1552.06 at ω = 0.1, 1.0, 1.5 eV (ours: −4.75, 1567.19, 1473.92). Its real
        # parts at ω > 0 agree with ours within 1.2 %. The stored values are those of this mesh, not
        # converged ones: 14³ and 20³ points give 1583 and 1606 at ω = 0.
        freq = shc_tetra(sm; kmesh = (10, 10, 10), freqs = [0.0, 0.1, 1.0, 1.5],
                         fermi_energy = 18.3823)
        static = shc_tetra(sm; kmesh = (10, 10, 10), fermi_energies = [18.3823])[1]
        @test real(freq[1]) ≈ static rtol = 1e-12
        @test imag(freq[1]) == 0
        @test static ≈ 1473.84 atol = 0.2
        @test imag.(freq[2:4]) ≈ [-4.754, 1567.19, 1473.92] atol = 0.2
        @test real.(freq[2:4]) ≈ [1577.905, 1486.568, 419.544] atol = 0.2
        @test all(isapprox.(real.(freq[2:4]), [1575.4522, 1500.0304, 414.96159]; rtol = 0.02))
        # an upper band limit is not a keyword: it would cut single mesh points out of the fit
        @test_throws MethodError shc_tetra(sm; kmesh = (2, 2, 2), fermi_energies = [18.0],
                                           eigval_max = 23.0)

        # Independent check by sampling. The same linear interpolants are summed on a regular
        # grid of points in every tetrahedron (no weights, no cuts), per band pair, on the part
        # of the region E_o < E_F ≤ E_e with gap Δ > δ0 where the summand is bounded. The
        # analytic method restricted in the same way (one more cut) must agree; the rest
        # (Δ < δ0) is small. Im σ(ω) is sampled as a histogram of Δ around ω.
        samples = WF._shc_tetra_samples(sm, (10, 10, 10), 3, 1, 2)
        prefactor = 1.0e8 * WF.ELEM_CHARGE_SI^2 / (WF.HBAR_SI * WF.cell_volume(sm.bm.lattice)) / 2
        function lattice_points(s)      # midpoint lattice in a tetrahedron; face points count 1/2
            [(SVector(1 - (ix - 0.5) / s, (ix - iy) / s, (iy - iz) / s, (iz - 0.5) / s),
              1 / ((ix == iy == iz ? 6 : (ix == iy || iy == iz) ? 2 : 1) * s^3))
             for ix in 1:s for iy in 1:ix for iz in 1:iy]
        end
        # returns σ from: sampling Δ > δ0, analytic Δ > δ0, analytic (all Δ), sampled Im σ(ω)
        function sampled_and_analytic(samples, prefactor, ef, δ0, ω, bin)
            W = WannierFunctions
            nw = size(samples.E, 1)
            st = W._TetraScratch(nw, 1)
            coarse, fine = lattice_points(12), lattice_points(40)
            sums = zeros(4)
            for l in 0:9, j in 0:9, i in 0:9, itet in 1:6
                W._corrected_corners!(st, samples, i, j, l, itet)
                for o in 1:nw, e in 1:nw
                    Eo, Ee, J = st.E[o], st.E[e], st.J[o, e]
                    (o == e || maximum(abs, Ee - Eo) < 3e-4) && continue
                    (minimum(Eo) < ef && maximum(Ee) >= ef) || continue
                    W._foreach_piece(Eo, Ee, J, ef, 1) do Δ, F, vol
                        sums[3] += vol * W._static_piece(Δ, F)
                        n, parts = W.cut_below(-Δ, -δ0)
                        for q in 1:n
                            sums[2] += vol * abs(det(parts[q])) *
                                       W._static_piece(parts[q]' * Δ, parts[q]' * F)
                        end
                    end
                    for (λ, w) in (minimum(Ee - Eo) < 0.15 ? fine : coarse)
                        (dot(λ, Eo) < ef <= dot(λ, Ee)) || continue
                        Δ = dot(λ, Ee - Eo)
                        Δ > δ0 && (sums[1] += w * dot(λ, J) / Δ^2)
                        abs(Δ - ω) < bin / 2 && (sums[4] += w * dot(λ, J) * π / (2ω * bin))
                    end
                end
            end
            return (-2 * prefactor / 1000) .* sums
        end
        smp, ana, all_, _ = sampled_and_analytic(samples, prefactor, 13.0, 0.003, 1.0, 0.1)
        @test all_ ≈ shc[1] rtol = 1e-10
        @test smp ≈ ana rtol = 3e-3                       # sampling confirms the weights and cuts
        @test abs(all_ - ana) < 5                         # small-gap remainder
        smp, ana, all_, im_smp = sampled_and_analytic(samples, prefactor, 18.3823, 0.003, 1.0, 0.1)
        @test smp ≈ ana rtol = 3e-3
        @test abs(smp + (all_ - ana) - 910.21052) > 400   # benchmark ω = 0 value excluded
        @test im_smp ≈ imag(freq[3]) rtol = 0.015         # ours: 1567.19
    else
        @test_skip false
    end
end
