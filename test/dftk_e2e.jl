# Live DFTK → WannierFunctions end-to-end (included by runtests.jl only when DFTK is
# available). Mirrors examples/06_dftk_end_to_end.jl with test assertions.
using DFTK
using PseudoPotentialData

let
    a = 10.26
    lattice = a / 2 * [[0 1 1.0]; [1 0 1.0]; [1 1 0.0]]
    Si = ElementPsp(:Si, PseudoFamily("cp2k.nc.sr.lda.v0_1.largecore.gth"))
    model = model_DFT(lattice, [Si, Si], [ones(3) / 8, -ones(3) / 8];
                      functionals = LDA(), symmetries = false)
    basis = PlaneWaveBasis(model; Ecut = 14, kgrid = (4, 4, 4))
    scfres = self_consistent_field(basis; tol = 1e-10)

    # the four Si–Si bond centres (reduced coordinates; the atoms sit at ±(1,1,1)/8)
    centers = [[0.0, 0.0, 0.0], [0.5, 0.0, 0.0], [0.0, 0.5, 0.0], [0.0, 0.0, 0.5]]
    projs = [DFTK.GaussianWannierProjection(c) for c in centers]
    wmodel = wannier_model(scfres, projs; num_wann = 4)
    res = wannierise(wmodel; num_iter = 500, algorithm = :w90, conv_tol = 1e-10,
                     conv_window = 5)
    @test res.converged
    @test res.spread.Ω ≈ 6.4566 atol = 0.01
    # WFs sit on the four Si–Si bond centres: (0,0,0), (½,0,0), (0,½,0), (0,0,½) mod 1
    Binv = inv(Matrix(wmodel.lattice.A))
    for e in centers
        @test any(1:4) do n
            d = Binv * res.spread.centres[:, n] .- e
            all(abs.(d .- round.(d)) .< 0.02)             # periodic distance
        end
    end
    # interpolation reproduces the SCF eigenvalues on the mesh
    irvec, ndegen = wigner_seitz(wmodel.lattice, wmodel.kgrid.mp_grid)
    Hr, _ = build_hr(res.U, wmodel.eig, wmodel.kgrid, irvec)
    maxdev = 0.0
    for (ik, kf) in enumerate(wmodel.kgrid.frac)
        E = interpolate_bands(Hr, irvec, ndegen, [kf])[:, 1]
        maxdev = max(maxdev, maximum(abs.(E .- wmodel.eig[:, ik])))
    end
    @test maxdev < 1e-8

    # SCDM (projection-free) path: num_wann is the only Wannier-specific input, and it must
    # reach the identical maximally-localised gauge.
    wmodel2 = wannier_model(scfres; num_wann = 4)
    res2 = wannierise(wmodel2; num_iter = 500, algorithm = :w90, conv_tol = 1e-10,
                      conv_window = 5)
    @test res2.converged
    @test res2.spread.Ω ≈ res.spread.Ω atol = 1e-6

    # The same crystal in the other representations DFTK offers. Without a magnetic moment and
    # without spin-orbit coupling the bands are the same, so the spread is known.
    symmetric(; kwargs...) = self_consistent_field(
        PlaneWaveBasis(model_DFT(lattice, [Si, Si], [ones(3) / 8, -ones(3) / 8];
                                 functionals = LDA(), kwargs...); Ecut = 14, kgrid = (4, 4, 4));
        tol = 1e-10)
    spread(m) = run_wannier(m).spread

    # symmetry-reduced k-points
    scf_sym = symmetric()
    @test length(scf_sym.basis.kpoints) < 64
    @test spread(wannier_model(scf_sym, projs; num_wann = 4)).Ω ≈ res.spread.Ω atol = 1e-6
    @test spread(wannier_model(scf_sym; num_wann = 4)).Ω ≈ res.spread.Ω atol = 1e-6
    @test_throws ErrorException wannier_model(scf_sym; num_wann = 4, spin = 2)

    # collinear: one model per spin channel
    scf_col = symmetric(; magnetic_moments = [0.0, 0.0], spin_polarization = :collinear)
    for spin in (1, 2)
        @test spread(wannier_model(scf_col; num_wann = 4, spin)).Ω ≈ res.spread.Ω atol = 1e-6
    end
    @test_throws ErrorException wannier_model(scf_col; num_wann = 4)

    # spinors: every function twice
    if hasmethod(DFTK.unfold_bz, Tuple{NamedTuple}, (:skip_hamiltonian,))
        scf_full = symmetric(; spin_polarization = :full)
        @test spread(wannier_model(scf_full, projs; num_wann = 8)).Ω ≈ 2res.spread.Ω atol = 1e-6
        @test spread(wannier_model(scf_full; num_wann = 8)).Ω ≈ 2res.spread.Ω atol = 1e-6
        @test_throws ErrorException wannier_model(scf_full, projs; num_wann = 4)
    end

    # Ultrasoft or PAW, if the environment names a silicon UPF file of that kind and the installed
    # DFTK supports it. Without the augmentation charges the overlaps are wrong by about 10 %.
    if haskey(ENV, "WANNIER_TEST_SI_USPP")
        Siu = ElementPsp(:Si, load_psp(ENV["WANNIER_TEST_SI_USPP"]))
        ultrasoft = model_DFT(lattice, [Siu, Siu], [ones(3) / 8, -ones(3) / 8]; functionals = PBE())
        scf_us = self_consistent_field(
            PlaneWaveBasis(ultrasoft; Ecut = 14, kgrid = (4, 4, 4), supersampling = sqrt(8));
            tol = 1e-10)
        mu = wannier_model(scf_us; num_wann = 4)
        @test all(sum(abs2, M) <= 4 + 1e-6 for M in eachslice(mu.M; dims = (3, 4)))
        @test spread(mu).Ω ≈ res.spread.Ω rtol = 0.02
        @test spread(wannier_model(scf_us, projs; num_wann = 4)).Ω ≈ spread(mu).Ω atol = 1e-6
    end
end
