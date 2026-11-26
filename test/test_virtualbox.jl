@testset "VirtualBox" begin
    σ = 0.1
    a = 0.0
    b = 5.0
    y = collect(a:0.1:b)
    z = collect(a:0.1:b)

    @testset "default box" begin
        Vb = VirtualBox(y, z, σ)
        @test Vb.σ == [σ, σ, σ]
        @test Vb.X_start == -σ && Vb.X_end == σ
        @test Vb.Y_start == a - σ && Vb.Y_end == b + σ
        @test Vb.Z_start == a - σ && Vb.Z_end == b + σ
        @test Vb.N == round(Int, (b - a + 2σ)^2 / σ^2)       # one eddy per σ² of the padded inlet plane
        @test Vb.V_b ≈ 2σ * (b - a + 2σ)^2
        @test Vb.periodic == (false, false, false)
        @test Vb.T == 0.0
        @test Vb.shape_fun === tent_fun
        @test Vb.rng === Random.default_rng()
        # ranges are accepted as coordinates
        @test VirtualBox(a:0.1:b, a:0.1:b, σ).N == Vb.N
        # only the extrema are used, in any order
        @test VirtualBox([b, a], [a, b, a], σ).N == Vb.N
    end

    @testset "anisotropic σ and options" begin
        σv = [0.1, 0.05, 0.02]
        σx, σy, σz = σv
        Vb = VirtualBox([0.0], y, z, σv; shape_fun = step_fun, rng = Xoshiro(3))
        @test Vb.σ == [σx, σy, σz]
        @test Vb.X_start == -σx && Vb.X_end == σx
        @test Vb.Y_start == a - σy && Vb.Y_end == b + σy
        @test Vb.Z_start == a - σz && Vb.Z_end == b + σz
        @test Vb.N == round(Int, (b - a + 2σy) * (b - a + 2σz) / (σy * σz))
        @test Vb.shape_fun === step_fun
        @test Vb.rng isa Xoshiro
        @test VirtualBox(y, z, SVector(σx, σy, σz)).σ == σv
    end

    @testset "explicit x extent" begin
        Vb = VirtualBox(collect(-1.0:0.1:1.0), y, z, σ)
        @test Vb.X_start == -1 - σ && Vb.X_end == 1 + σ
        @test Vb.N == round(Int, Vb.V_b / (2σ^3))
        @test Vb.V_b ≈ (2 + 2σ) * (b - a + 2σ)^2
    end

    @testset "argument checks" begin
        @test_throws ArgumentError VirtualBox(y, z, [0.1, 0.1])
        @test_throws ArgumentError VirtualBox(y, z, -0.1)
        @test_throws ArgumentError VirtualBox(y, z, [0.1, 0.0, 0.1])
    end

    @testset "periodic_directions" begin
        @test periodic_directions(false) == (false, false, false)
        @test periodic_directions(true) == (false, false, true)
        @test periodic_directions(nothing) == (false, false, false)
        @test periodic_directions(()) == (false, false, false)
        @test periodic_directions(:y) == (false, true, false)
        @test periodic_directions(:Z) == (false, false, true)
        @test periodic_directions((:x, :z)) == (true, false, true)
        @test periodic_directions([:Y, :Z]) == (false, true, true)
        @test periodic_directions((true, true, false)) == (true, true, false)
        @test_throws ArgumentError periodic_directions(:w)
        @test_throws ArgumentError periodic_directions((:x, :q))
    end

    @testset "periodic box" begin
        Vbp = VirtualBox(y, z, σ; periodic = true)
        @test Vbp.periodic == (false, false, true)
        @test Vbp.Z_start == a && Vbp.Z_end == b               # no padding in the periodic direction
        @test Vbp.Y_start == a - σ && Vbp.Y_end == b + σ       # padding kept in the others
        @test Vbp.N == round(Int, (b - a + 2σ) * (b - a) / σ^2)
        @test Vbp.V_b ≈ 2σ * (b - a + 2σ) * (b - a)

        Vbyz = VirtualBox(y, z, σ; periodic = (:y, :z))
        @test Vbyz.periodic == (false, true, true)
        @test Vbyz.Y_start == a && Vbyz.Y_end == b && Vbyz.Z_start == a && Vbyz.Z_end == b

        Vbx = VirtualBox(collect(0.0:0.5:3.0), y, z, σ; periodic = :x)
        @test Vbx.periodic == (true, false, false)
        @test Vbx.X_start == 0.0 && Vbx.X_end == 3.0

        # the period must contain at least one eddy diameter
        @test_throws ArgumentError VirtualBox(y, z, 3.0; periodic = true)
        @test_throws ArgumentError VirtualBox([0.0], y, z, σ; periodic = :x)
        @test VirtualBox(y, z, 2.5; periodic = true).periodic == (false, false, true)
    end

    @testset "show" begin
        Vbp = VirtualBox(y, z, σ; periodic = true)
        @test occursin("periodic = (false, false, true)", sprint(show, Vbp))
        long = sprint(show, MIME("text/plain"), Vbp)
        @test occursin("VirtualBox", long) && occursin("Z_end = 5.0", long)
    end
end
