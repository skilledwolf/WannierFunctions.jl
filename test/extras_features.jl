# Split from the original monolithic runtests.jl — included by runtests.jl (common.jl
# provides REFROOT/DATAROOT, the shared GaAs/diamond models, and helpers).
@testset "higher-order finite differences (higher_order_n)" begin
    # knbo3 (3×3×3, higher_order_n = 2): the b-list carries every b and 2b with
    # central-difference weights 4/3·w and −w/12; the full MV spread must match the benchmark.
    gd = joinpath(REFROOT, "testw90_knbo3_higher")
    if isfile(joinpath(gd, "knbo3.mmn")) && isfile(joinpath(gd, "knbo3.amn"))
        m = read_model(joinpath(gd, "knbo3"))
        @test m.bvectors.nntot == 12                       # 6 first-order + 6 doubled
        w = m.bvectors.shell_weight
        @test length(w) == 4
        @test w[3] / w[1] ≈ -1 / 16 atol = 1e-12           # (−1/12) / (4/3)
        _, _, res = run_wannier(joinpath(gd, "knbo3"))
        @test res.spread.ΩI ≈ 11.742315886 atol = 2e-6
        @test res.spread.ΩD ≈ 0.005696019 atol = 1e-6
        @test res.spread.ΩOD ≈ 2.044878523 atol = 1e-6
        @test res.spread.Ω ≈ 13.792890427 atol = 2e-6
        # -pp generation: nnkpts block must list the multiples in the reference's canonical
        # order (validated byte-identical vs wannier90.x -pp during development)
        tmpd = mktempdir()
        cp(joinpath(gd, "knbo3.win"), joinpath(tmpd, "knbo3.win"); follow_symlinks = true)
        generate_nnkp(joinpath(tmpd, "knbo3"))
        txt = read(joinpath(tmpd, "knbo3.nnkp"), String)
        @test occursin(r"begin nnkpts\s+12", txt)
    else
        @test_skip false
    end

    # postw90 with higher-order b-sums: Fe morb (transl_inv_full) and Pt SHC fermi scan
    function stage(dir, plain, zipped)
        tmp = mktempdir()
        for f in plain
            cp(joinpath(dir, f), joinpath(tmp, f); follow_symlinks = true)
        end
        for f in zipped
            if isfile(joinpath(dir, f))
                cp(joinpath(dir, f), joinpath(tmp, f); follow_symlinks = true)
            else
                run(pipeline(`bunzip2 -kc $(joinpath(dir, f * ".bz2"))`, stdout = joinpath(tmp, f)))
            end
        end
        tmp
    end
    mt = joinpath(REFROOT, "testpostw90_fe_morb_transl_inv_higher")
    if isfile(joinpath(mt, "Fe.uHu.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(mt, ("Fe.win", "Fe.eig"), ("Fe.chk.fmt", "Fe.mmn", "Fe.uHu"))
        mm = MorbModel(joinpath(tmp, "Fe"); transl_inv_full = true)   # unformatted .uHu
        M = orbital_magnetisation(mm; fermi_energy = 12.6631, kmesh = (10, 10, 10))
        @test M[3] ≈ -0.0617 atol = 1e-3
        @test abs(M[1]) < 1e-3
    else
        @test_skip false
    end
    pt = joinpath(REFROOT, "testpostw90_pt_shc_higher")
    if isfile(joinpath(pt, "Pt.spn.bz2")) && Sys.which("bunzip2") !== nothing
        tmp = stage(pt, ("Pt.win", "Pt.eig"), ("Pt.chk.fmt", "Pt.mmn", "Pt.spn"))
        sm = ShcModel(joinpath(tmp, "Pt"))
        emax = maximum(read_eig(joinpath(tmp, "Pt.eig"))) + 2.0 / 3.0
        out = shc_fermiscan(sm; fermi_energies = [8.4, 17.9, 26.0], kmesh = (15, 15, 15),
                            eigval_max = emax)
        @test out[1] ≈ -3.9190876 rtol = 1e-5
        @test out[2] ≈ 1633.0502 rtol = 1e-5
        @test out[3] ≈ 435.58483 rtol = 1e-5
    else
        @test_skip false
    end
end

@testset "Stengel–Spaldin functional (use_ss_functional)" begin
    # The SS surface is a long, nearly-flat valley: the benchmark's "converged" value is where
    # the default Δ-criterion happens to stop (wannier90.x itself reaches 13.312 when run with
    # conv_tol = 1e-16). The robust oracle checks are objective parity at the shared initial
    # gauge, descent at least as deep as the benchmark, and gradient/objective consistency.
    gd = joinpath(REFROOT, "testw90_knbo3_higher_stengel_spaldin")
    if isfile(joinpath(gd, "knbo3.mmn")) && isfile(joinpath(gd, "knbo3.amn"))
        m = read_model(joinpath(gd, "knbo3"))
        bv = m.bvectors
        ssd = WannierFunctions.ss_data(bv)
        U0 = initial_gauge(m.A)
        Mrot0 = rotate_overlaps(m.M, U0, bv.kpb)
        # objective parity: w90's iteration-0 spread
        @test WannierFunctions.ss_spread(Mrot0, bv, ssd).Ω ≈ 14.7994988992 atol = 1e-8
        # gradient/objective consistency along the optimiser's parametrisation
        wbtot = sum(@view bv.wb[:, 1])
        G = WannierFunctions.ss_gradient(Mrot0, bv, ssd)
        X = similar(G)
        for k in axes(X, 3)
            A = ComplexF64.(reshape(sin.(1:size(X, 1)^2) .+ k, size(X, 1), size(X, 1)))
            X[:, :, k] = (A - A') / 2 + im * (A + A') / 20
            X[:, :, k] = (X[:, :, k] - X[:, :, k]') / 2
        end
        slope = -real(LinearAlgebra.dot(G, X)) / (4wbtot)
        h = 1e-6
        Ω(s) = begin
            R = WannierFunctions.expm_all(X .* (s / (4wbtot)))
            Ut = copy(U0); Mt = copy(Mrot0)
            WannierFunctions.apply_rotation!(Ut, Mt, bv.kpb, R)
            WannierFunctions.ss_spread(Mt, bv, ssd).Ω
        end
        @test slope ≈ (Ω(h) - Ω(-h)) / (2h) rtol = 1e-4
        # full pipeline: MV Ω_I is data-level invariant; the SS descent must reach at least
        # the benchmark's stopping point (13.845371018)
        _, _, res = run_wannier(joinpath(gd, "knbo3"))
        @test res.spread.ΩI ≈ 11.742315886 atol = 2e-6
        @test WannierFunctions.ss_spread(res.Mrot, bv, ssd).Ω <= 13.845371018 + 1e-6
    else
        @test_skip false
    end
end

@testset "injection current (vs WannierBerri)" begin
    # Circular injection current on GaAs; anchors from WannierBerri's InjectionCurrent
    # calculator on the SAME tight-binding model (12³ mesh, 0.1 eV Gaussian).
    sc = joinpath(REFROOT, "testpostw90_gaas_sc_xyz")
    if isfile(joinpath(sc, "gaas.chk.fmt.bz2")) && Sys.which("bunzip2") !== nothing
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
        bm = BerryModel(joinpath(tmp, "gaas"))
        η = injection_current(bm; freqs = [1.0, 1.5, 2.0], fermi_energy = 7.7414,
                              kmesh = (12, 12, 12), smr_width = 0.1)
        # WannierBerri anchors on the SAME tb.dat. Agreement is limited to
        # ~1e-4 by the two codes' degenerate-state regularisation conventions (GaAs has exact
        # band degeneracies at high-symmetry points on the 12³ grid).
        # The anchors are real parts (the function now returns the complex tensor).
        @test real(η[2, 3, 1, 1]) ≈ -8.218173e-8 rtol = 3e-4    # yzx at ω = 1.0
        @test real(η[2, 3, 1, 2]) ≈ -1.769306e-6 rtol = 3e-4    # yzx at ω = 1.5
        @test real(η[1, 2, 3, 2]) ≈ 5.237471e-7 rtol = 3e-4     # xyz at ω = 1.5
        @test η ≈ conj(permutedims(η, (1, 3, 2, 4))) rtol = 1e-12  # η_acb = η_abc*
    else
        @test_skip false
    end
end

@testset "injection current: symmetries and quantised circular effect" begin
    WF = WannierFunctions
    @test WF.INJ_FACTOR ≈ -0.001161792936599752 rtol = 1e-6     # −π e³/ħ² × 1e-15
    # Random tight-binding models on the 27 nearest cells; H(−R) = H(R)†, A(−R) = A(R)†.
    cells = vec([(i, j, k) for i in -1:1, j in -1:1, k in -1:1])
    lat = Lattice([3.1 0.4 0.2; 0.0 2.7 0.5; 0.3 0.0 3.4])
    function model(lat, H, A)                       # H, A: cell => matrix, vector of matrices
        nw = size(H[(0, 0, 0)], 1)
        Hr, Ar = zeros(ComplexF64, nw, nw, 27), zeros(ComplexF64, nw, nw, 27, 3)
        for (n, R) in enumerate(cells)
            Hr[:, :, n] = H[R]
            for c in 1:3
                Ar[:, :, n, c] = A[R][c]
            end
        end
        BerryModel(lat, cells, ones(Int, 27), [lat.A * SVector{3,Float64}(R) for R in cells],
                   Hr, Ar)
    end
    function random_model(T; inversion)
        H, A = Dict(), Dict()
        for R in cells
            haskey(H, R) && continue
            h, a = 0.4 .* randn(T, 3, 3), [0.2 .* randn(T, 3, 3) for _ in 1:3]
            if inversion                            # H(−R) = H(R), A(−R) = −A(R)
                h, a = (h + h') / 2, [(x - x') / 2 .* (R != (0, 0, 0)) for x in a]
            elseif R == (0, 0, 0)
                h, a = (h + h') / 2, [(x + x') / 2 for x in a]
            end
            H[R], A[R] = h, a
            H[.-R], A[.-R] = Matrix(h'), [Matrix(x') for x in a]
        end
        model(lat, H, A)
    end
    inj(bm) = injection_current(bm; freqs = [0.5, 1.0, 1.5], fermi_energy = 0.1,
                                kmesh = (6, 6, 6), smr_width = 0.2)
    swap_bc(η) = permutedims(η, (1, 3, 2, 4))
    # Fixed seed: about 1 % of such random models have no transitions near these frequencies.
    Random.seed!(1)
    # Time reversal without inversion (real H(R), A(R)): only the circular part survives.
    η = inj(random_model(Float64; inversion = false))
    @test maximum(abs, imag(η)) > 1e-8
    @test maximum(abs, real(η)) < 1e-12 * maximum(abs, imag(η))
    @test η ≈ -swap_bc(η) rtol = 1e-10
    # Neither symmetry: both parts, real symmetric and imaginary antisymmetric in (b,c).
    η = inj(random_model(ComplexF64; inversion = false))
    @test maximum(abs, real(η)) > 1e-8
    @test η ≈ conj(swap_bc(η)) rtol = 1e-12
    # Inversion (time reversal broken): everything vanishes.
    scale = maximum(abs, η)
    @test maximum(abs, inj(random_model(ComplexF64; inversion = true))) < 1e-12 * scale

    # Quantised circular photogalvanic effect (de Juan et al., Nat. Commun. 8, 15995):
    # H(k) = sin k·σ + t0 (cos kx + cos ky + cos kz) has eight Weyl nodes; the lower band
    # carries the Chern number χ = Π_i cos k_i around each. With E_F = t0 only the three
    # nodes with one k_i = π (χ = −1) sit at the Fermi level, the others are Pauli blocked,
    # so that tr β = −i (π e³/h²) Σχ = 3i π e³/h², whatever ω, t0 and the lattice constant.
    σ = ([0 1; 1 0], [0 -im; im 0], [1 0; 0 -1])
    t0, a = 0.8, 2.3
    H = Dict{Any,Any}(R => zeros(ComplexF64, 2, 2) for R in cells)
    for c in 1:3
        e = ntuple(i -> Int(i == c), 3)
        H[e] = σ[c] / 2im + t0 / 2 * I            # sin k = (e^{ik} − e^{−ik})/2i
        H[.-e] = -σ[c] / 2im + t0 / 2 * I
    end
    A = Dict(R => [zeros(ComplexF64, 2, 2) for _ in 1:3] for R in cells)
    weyl = model(Lattice(a * Matrix(1.0I, 3, 3)), H, A)
    η = injection_current(weyl; freqs = [1.0, 1.2], fermi_energy = t0, kmesh = (64, 64, 64),
                          smr_width = 0.15)
    ε(j, b, c) = (j - b) * (b - c) * (c - j) / 2
    for iω in 1:2
        trβ = im * sum(ε(j, b, c) * imag(η[j, b, c, iω]) for j in 1:3, b in 1:3, c in 1:3)
        @test trβ ≈ 3im * abs(WF.INJ_FACTOR) / (2π)^2 rtol = 1e-3
        @test maximum(abs, real(η[:, :, :, iω])) < 1e-10 * abs(trβ)
    end
end

@testset "DFTK live end-to-end (extension)" begin
    # Full all-Julia pipeline: DFTK silicon SCF → in-memory Model → wannierisation. Runs only
    # when DFTK is available in the test environment (heavy dependency); the reference run
    # gives Ω = 6.4566 Å², bond-centred WFs, and mesh-band reproduction at 1e-11 eV.
    if Base.find_package("DFTK") !== nothing
        include("dftk_e2e.jl")                # separate file so the suite parses without DFTK
    else
        @test_skip false
    end
end

@testset "in-memory model bridge (DFTK-style)" begin
    # The DFTK bridge hands off in-memory arrays via wannier_model; check the in-memory path
    # produces an identical wannierisation to reading the same content from files.
    sd = joinpath(REFROOT, "testw90_example01")
    seed = isfile(joinpath(sd, "gaas.win")) ? joinpath(sd, "gaas") : GAAS_SEED
    if isfile(seed * ".mmn") && isfile(seed * ".amn")
        m1 = read_model(seed)
        M, kpb, gpb, _, _, _ = read_mmn(seed * ".mmn")
        A, _, _, _ = read_amn(seed * ".amn")
        w = read_win(seed * ".win")
        eig = isfile(seed * ".eig") ? read_eig(seed * ".eig") : nothing
        m2 = wannier_model(; unit_cell = w.unit_cell, kpoints = w.kpoints, mp_grid = w.mp_grid,
                           num_wann = w.num_wann, M = M, A = A, kpb = kpb, gpb = gpb, eig = eig)
        r1 = run_wannier(m1, w)
        r2 = run_wannier(m2, w)
        @test r1.spread.Ω ≈ r2.spread.Ω atol = 1e-9      # in-memory == file path
        @test m2.num_bands == m1.num_bands
    else
        @test_skip false
    end
end

@testset "CLI wrappers (install_cli + argv entry points)" begin
    # Bad-usage paths return exit codes rather than exiting.
    @test WannierFunctions.wannier90_cli(String[]) == 1
    @test WannierFunctions.postw90_cli(String[]) == 1
    @test WannierFunctions.w90chk2chk_cli(["-bogus", "x"]) == 1

    mktempdir() do dir
        written = install_cli(; dir = dir, julia_flags = ["-O0"])
        names = basename.(written)
        @test "wannier90.jl" in names && "postw90.jl" in names && "w90chk2chk.jl" in names
        script = read(joinpath(dir, "wannier90.jl"), String)
        @test occursin(Base.active_project(), script)        # launches this environment
        @test occursin("wannier90_cli", script) && occursin("-O0", script)
        Sys.iswindows() || @test uperm(joinpath(dir, "wannier90.jl")) & 0x01 != 0  # executable
    end
end

@testset "scdm_auto (Vitale μ/σ fit)" begin
    # Synthetic erfc projectability with known parameters + bounded deterministic noise:
    # the LM fit must recover (μ_fit, σ_fit) and apply the μ = μ_fit − 3σ_fit shift.
    μt, σt = -3.5, 1.7
    nb, nk = 40, 12
    eig = zeros(nb, nk); proj = zeros(nb, nk)
    for k in 1:nk, m in 1:nb
        e = -12.0 + 24.0 * (m - 1) / (nb - 1) + 0.13 * sin(2.3m + 0.7k)
        eig[m, k] = e
        proj[m, k] = clamp(0.5 * WannierFunctions.erfc_((e - μt) / σt) + 0.02 * sin(11.0m + 3.1k),
                           0.0, 1.0)
    end
    r = scdm_auto(proj, eig; sigma_factor = 3.0)
    @test isapprox(r.mu_fit, μt; atol = 0.15)
    @test isapprox(r.sigma_fit, σt; atol = 0.15)
    @test isapprox(r.mu, μt - 3σt; atol = 0.5)
    @test r.rms < 0.05

    # The .amn convenience method: projectability is the diagonal of the trial-space
    # projector, so it is guaranteed ∈ [0,1] even for non-orthonormal / rank-deficient
    # columns. Build a low-energy manifold with strong overlap on the trial block and
    # check the fit places μ below the manifold and returns a valid, positive σ.
    A = zeros(ComplexF64, nb, 4, nk)
    for k in 1:nk, m in 1:nb
        # bands 1..8 carry the trial character (energies well below μt), higher bands ~none
        wt = m <= 8 ? 1.0 : 0.01
        for j in 1:4
            A[m, j, k] = wt * cis(0.3m + 0.9j + 0.1k) * (0.5 + 0.5 * cos(1.7m + 2.1j))
        end
    end
    r2 = scdm_auto(A, eig; sigma_factor = 3.0)
    @test isfinite(r2.mu) && r2.sigma > 0 && isfinite(r2.rms)
    @test r2.mu < r2.mu_fit                     # the −kσ shift moved μ down
end

@testset "broadening, Fermi factor, erfc" begin
    es = collect(0.0:0.05:4.0)
    deposit(level, w) = sum(WannierFunctions._level_height(es[i] - level, 0.05, w) * 0.05
                            for i in WannierFunctions._level_bins(es, 0.05, level, w); init = 0.0)
    @test deposit(2.013, 0.15) ≈ 1 atol = 1e-12                 # Gaussian, unit area
    @test deposit(0.0, 0.15) ≈ 0.5 + 0.05 / (0.3 * sqrt(π)) atol = 1e-12   # half on the grid
    @test deposit(2.013, 0.09) == deposit(4.02, 0.0) == 1       # too narrow: nearest bin
    @test WannierFunctions._level_bins(es, 0.05, 2.013, 0.0) == 41:41
    @test deposit(4.03, 0.0) == deposit(-1.0, 0.15) == 0        # off the grid

    # the bin rule needs a uniform ascending grid; anything else is refused, not misread
    for bad in ([0.0, 0.1, 1.0, 2.0], [2.0, 1.0, 0.0], [1.0, 1.0], Float64[])
        @test_throws ErrorException WannierFunctions._uniform_grid(bad)
    end
    @test WannierFunctions._uniform_grid(8:0.25:9) == [8.0, 8.25, 8.5, 8.75, 9.0]
    @test WannierFunctions._uniform_grid([3]) == [3.0]

    es = WannierFunctions._tdf_energies((-1.0, 2.0), 0.01, 0.1)     # margin: three widths
    @test es[1] ≈ -1.3 && es[end] ≈ 2.3 && length(es) == 361
    @test WannierFunctions._tdf_energies((-1.0, 2.0), 0.01, 0.0)[1] ≈ -1.2

    mfd = WannierFunctions.minus_fermi_derivative
    @test sum(mfd(e, 0.3, 0.025) for e in -2:0.001:3) * 0.001 ≈ 1 atol = 1e-12
    @test mfd(1.25, 1.0, 0.1) == mfd(0.75, 1.0, 0.1)
    @test mfd(0.2, 0.0, 0.1) ≈ -(1 / (exp(2.01) + 1) - 1 / (exp(1.99) + 1)) / 0.002 rtol = 1e-4
    @test mfd(1e6, 0.0, 1e-6) == 0

    # Abramowitz & Stegun, table 7.1, and both sides of the change of method at x = 2
    @test WannierFunctions.erfc_(0.5) ≈ 0.4795001221869535 rtol = 1e-14
    @test WannierFunctions.erfc_(-1.0) ≈ 1.8427007929497148 rtol = 1e-14
    @test WannierFunctions.erfc_(prevfloat(2.0)) ≈ 0.004677734981047266 rtol = 1e-12
    @test WannierFunctions.erfc_(2.0) ≈ 0.004677734981047266 rtol = 1e-12
end

@testset "known .win keywords" begin
    # every input of the reference test-suite must pass the strict check of names
    wins = isdir(REFROOT) ? [joinpath(root, f) for (root, _, fs) in walkdir(REFROOT)
                             for f in fs if endswith(f, ".win")] : String[]
    accepted(path) = try
        Base.CoreLogging.with_logger(() -> read_win(path), Base.CoreLogging.NullLogger())
        true
    catch err
        !occursin("unknown", sprint(showerror, err))
    end
    @test filter(!accepted, wins) == String[]
    known = union(WannierFunctions.W90_KNOWN_KEYWORDS, WannierFunctions.W90_KNOWN_BLOCKS)
    @test issubset(WannierFunctions.SUPPORTED_KEYWORDS, known)
    @test issubset(WannierFunctions.SUPPORTED_BLOCKS, known)
    @test issubset(WannierFunctions.IGNORED_KEYWORDS, known)
end

@testset "postw90 keywords: index lists and smearing defaults" begin
    for str in ("2, 6-8, 12", "2 6-8 12", "2,6 - 8 12", "12 6:8,2", " 8,7,6 2 12 2")
        @test parse_range_list(str) == [2, 6, 7, 8, 12]
    end
    @test parse_range_list("") == Int[]
    for bad in ("1-", "a", "1.5", "3-1", "1-3-5")
        @test_throws ErrorException parse_range_list(bad)
    end

    smearing(pairs...) = WannierFunctions._pw_smearing(Dict{String,String}(pairs...), "dos_")
    @test smearing() == (adaptive = true, adpt_fac = sqrt(2.0), adpt_max = 1.0, smr_width = 0.0)
    r = smearing("adpt_smr" => "false", "smr_fixed_en_width" => "0.3", "adpt_smr_max" => "2",
                 "adpt_smr_fac" => "1", "dos_smr_fixed_en_width" => "0.5",
                 "kubo_smr_fixed_en_width" => "9")
    @test r == (adaptive = false, adpt_fac = 1.0, adpt_max = 2.0, smr_width = 0.5)
    @test_logs (:warn, r"not implemented") smearing("smr_type" => "m-v")
end

@testset "k-path sampling" begin
    lattice = Lattice([2.0 0 0; 0 2 0; 0 0 1])                  # |b| = π, π, 2π
    Γ, X, Z = [0.0, 0, 0], [0.5, 0, 0], [0.0, 0, 0.5]
    kpts, x = kpath_points([(Γ, X), (Γ, Z)], lattice; num_points = 4)
    @test length(kpts) == length(x) == 4 + 8 + 1
    @test kpts[1] == Γ && kpts[5] == Γ && kpts[end] == Z         # X itself is not listed
    @test diff(x)[1:end-1] ≈ fill(π / 8, 11)
    @test x[end] ≈ 1.5π
    @test length(kpath_points([(Γ, X), (X, X)], lattice; num_points = 4)[1]) == 5
    @test_throws ErrorException kpath_points([(Γ, Γ), (Γ, X)], lattice)
end

@testset "home cell, spin angles, cube and bxsf files" begin
    lattice = Lattice([0.0 2.8 2.8; 2.8 0 2.8; 2.8 2.8 0])       # fcc, columns are a_i
    f = translate_home(lattice.A * [1.25, -0.25, -1e-15], lattice)
    @test lattice.A \ f ≈ [0.25, 0.75, 0.0] atol = 1e-12
    @test WannierFunctions._folded_azimuth(-1.0, 1.0) ≈ -45
    @test WannierFunctions._folded_azimuth(0.0, -1.0) == 90
    @test WannierFunctions._folded_azimuth(0.0, 0.0) == 0

    # cube: a Gaussian about a centre in a neighbouring cell, periodic over the supercell
    bohr = WannierFunctions.BOHR
    ng, supercell = (8, 8, 8), (3, 3, 3)
    los = .-(supercell .÷ 2) .* ng
    centre = lattice.A * [0.9, 0.2, 1.3]
    w = zeros(ComplexF64, supercell .* ng)
    for I in CartesianIndices(w)
        r = lattice.A * ((collect(Tuple(I)) .+ los .- 2) ./ ng)
        for T in Iterators.product(-3:3:3, -3:3:3, -3:3:3)
            w[I] += exp(-sum(abs2, r + lattice.A * collect(T) - centre) / 0.5) + 0.3im
        end
    end
    dir = mktempdir()
    atoms = [("Ga", lattice.A * [5.0, 0, 0]), ("Xx", lattice.A * [0.25, 0.25, 0.25])]
    cube(; kw...) = write_cube(joinpath(dir, "g"), 7, lattice, ng, w, los, centre, atoms;
                               supercell, kw...)
    @test_throws ErrorException cube(radius = 3.0)              # box leaves the supercell
    path = cube(radius = 3.0, mp_grid = (3, 3, 3))
    @test basename(path) == "g_00007.cube"
    rows = [parse.(Float64, split(l)) for l in readlines(path)[3:end]]
    nat, origin = Int(rows[1][1]), rows[1][2:4]
    counts = [Int(rows[1+i][1]) for i in 1:3]
    voxel = reduce(hcat, [rows[1+i][2:4] for i in 1:3])
    @test maximum(abs, voxel - lattice.A ./ 8 ./ bohr) < 5.1e-6   # five decimals in the file
    atom_rows, data = rows[5:4+nat], reduce(vcat, rows[5+nat:end])
    @test length(data) == prod(counts)
    # every atom image within the radius, found independently over a large block of cells
    expected = [(Z, lattice.A * [i, j, k] + p) for (Z, p) in ((31.0, zeros(3)), (0.0, atoms[2][2]))
                for i in -8:8 for j in -8:8 for k in -8:8
                if sqrt(sum(abs2, lattice.A * [i, j, k] + p - centre)) <= 3.0]
    @test nat == length(expected) > 0
    @test all(any(r[1] == Z && isapprox(r[3:5], p / bohr; atol = 1e-4) for r in atom_rows)
              for (Z, p) in expected)
    values = permutedims(reshape(data, reverse(counts)...), (3, 2, 1))     # z runs fastest
    @test all(CartesianIndices(values)) do I
        r = (origin + voxel * (collect(Tuple(I)) .- 1)) * bohr
        nearest = minimum(sum(abs2, r + lattice.A * collect(T) - centre)
                          for T in Iterators.product(-3:3:3, -3:3:3, -3:3:3))
        isapprox(values[I], exp(-nearest / 0.5); atol = 2e-3)
    end
    # the box holds the sphere: no face is closer to the centre than the radius
    c = voxel \ (centre / bohr - origin)
    planes = [2π / (8 * sqrt(sum(abs2, lattice.B[:, i]))) for i in 1:3]
    @test all(min.(c, counts .- 1 .- c) .* planes .>= 3.0 - 1e-3)

    # bxsf: one band ε(k) = 2 cos(2πk_z), from H(±a₃) = 1
    Hr = ones(ComplexF64, 1, 1, 2)
    path = write_bxsf(joinpath(dir, "b"), lattice, Hr, [(0, 0, 1), (0, 0, -1)], [1, 1];
                      fermi_energy = 0.5, num_points = 4)
    lines = strip.(readlines(path))
    @test "Fermi Energy: 0.50000000" in lines
    tags = filter(l -> startswith(l, r"BEGIN|END"), lines)
    @test tags[[1, 2, 3, 5, 6]] == ["BEGIN_INFO", "END_INFO", "BEGIN_BLOCK_BANDGRID_3D",
                                    "END_BANDGRID_3D", "END_BLOCK_BANDGRID_3D"]
    band = findfirst(startswith("BAND:"), lines)
    @test parse.(Float64, lines[band+1:band+5]) ≈ [2, 0, -2, 0, 2] atol = 1e-7
    @test length(lines) == band + 5^3 + 2
end
