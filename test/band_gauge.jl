@testset "Public Bloch-to-Wannier band gauge" begin
    lattice = Lattice(Matrix{Float64}(I, 3, 3))
    kgrid = KGrid([SVector(0.0, 0.0, 0.0)], (1, 1, 1))
    bvectors = BVectors(
        1,
        ones(Int, 1, 1),
        zeros(Int, 3, 1, 1),
        zeros(3, 1, 1),
        ones(1, 1),
        [0.0],
        [1.0],
    )

    @testset "isolated manifold" begin
        θ = 0.37
        U = reshape(ComplexF64[cos(θ) -sin(θ); sin(θ) cos(θ)], 2, 2, 1)
        centres = [0.1 0.4; 0.2 0.5; 0.3 0.6]
        spread = SpreadResult(centres, zeros(2), 0.0, 0.0, 0.0, 0.0)
        result = WannierResult(
            U,
            zeros(ComplexF64, 2, 2, 1, 1),
            zeros(2, 1),
            spread,
            false,
            0.0,
            0,
            true,
            nothing,
        )
        model = Model(
            lattice,
            kgrid,
            bvectors,
            2,
            2,
            zeros(ComplexF64, 2, 2, 1, 1),
            zeros(ComplexF64, 2, 2, 1),
            zeros(2, 1),
            "isolated",
        )

        gauge = WannierFunctions.band_gauge(model, result)
        @test gauge.band_indices == [[1, 2]]
        @test gauge.coefficients[1] ≈ U[:, :, 1]
        @test gauge.centres_cartesian == centres
        @test gauge.coefficients[1]' * gauge.coefficients[1] ≈ I
    end

    @testset "noncontiguous disentanglement window" begin
        rows = [1, 3, 4]
        window_data = WindowData(
            [1],
            [3],
            [0],
            [Int[]],
            [[1, 2, 3]],
            [falses(3)],
            false,
            [rows],
        )
        Uopt = [ComplexF64[1 0; 0 1; 0 0]]
        Uloc = reshape(ComplexF64[0 1; im 0], 2, 2, 1)
        C = Uopt[1] * Uloc[:, :, 1]
        M = zeros(ComplexF64, 4, 4, 1, 1)
        M[rows, rows, 1, 1] .= ComplexF64[2 0 0; 0 3 0; 0 0 5]
        Mrot = reshape(C' * M[rows, rows, 1, 1] * C, 2, 2, 1, 1)
        centres = [0.1 0.4; 0.2 0.5; 0.3 0.6]
        spread = SpreadResult(centres, zeros(2), 0.0, 0.0, 0.0, 0.0)
        dis = DisentangleResult(
            copy(Uloc),
            copy(Mrot),
            zeros(2, 1),
            Uopt,
            0.0,
            Tuple{Int,Float64,Float64,Float64}[],
            0,
            window_data,
        )
        result = WannierResult(
            Uloc,
            Mrot,
            zeros(2, 1),
            spread,
            true,
            0.0,
            0,
            true,
            dis,
        )
        model = Model(
            lattice,
            kgrid,
            bvectors,
            4,
            2,
            M,
            zeros(ComplexF64, 4, 2, 1),
            zeros(4, 1),
            "entangled",
        )

        gauge = WannierFunctions.band_gauge(model, result)
        @test gauge.band_indices == [rows]
        @test gauge.coefficients[1] ≈ C
        @test gauge.coefficients[1]' * gauge.coefficients[1] ≈ I
        @test gauge.coefficients[1]' * M[rows, rows, 1, 1] * gauge.coefficients[1] ≈
              result.Mrot[:, :, 1, 1]
    end
end
