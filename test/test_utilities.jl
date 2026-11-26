@testset "Utilities" begin
    @testset "create_vector_points" begin
        pts = create_vector_points(0.0, [1.0, 2.0], [3.0, 4.0, 5.0])
        @test pts isa Vector{SVector{3,Float64}}
        @test length(pts) == 6
        @test pts[1] == [0.0, 1.0, 3.0] && pts[2] == [0.0, 1.0, 4.0] && pts[4] == [0.0, 2.0, 3.0]
        @test length(create_vector_points(rand(5), rand(7), rand(17))) == 5 * 7 * 17
        @test create_vector_points(-0.1:0.1:0.1, [1], 2:3) == create_vector_points([-0.1, 0.0, 0.1], [1.0], [2.0, 3.0])
    end

    @testset "compute_Ek" begin
        @test compute_Ek([1.2, 0.1, 0.3], 1.0) ≈ (0.2^2 + 0.1^2 + 0.3^2) * 0.5
        @test compute_Ek(SVector(1.2, 0.1, 0.3), 1.0) ≈ 0.07
        @test compute_Ek([SVector(1.2, 0.1, 0.3), SVector(1.0, 0.0, 0.0)], 1.0) ≈ [0.07, 0.0]
    end

    @testset "fft_from_signal" begin
        dt = 0.01
        t = 0:dt:(10 - dt)
        q = sin.(2π * 5 .* t) .+ 0.3 .* sin.(2π * 20 .* t)
        psd, f = fft_from_signal(collect(q), dt)
        @test length(psd) == length(f) == length(q) ÷ 2 - 1
        @test all(>(0), f)
        @test f[argmax(psd)] ≈ 5.0
        order = sortperm(psd; rev = true)
        @test f[order[2]] ≈ 20.0
        @test fft_from_signal(q, dt) == (psd, f)          # ranges accepted
    end
end
