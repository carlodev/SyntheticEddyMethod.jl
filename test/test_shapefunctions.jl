@testset "Shape functions" begin
    # numerical integral of f² over the support [-1,1]³ (midpoint rule)
    function support_integral_sq(f; n = 160)
        h = 2 / n
        xs = range(-1 + h / 2, 1 - h / 2; length = n)
        s = 0.0
        for x in xs, y in xs, z in xs
            s += f(SVector(x, y, z))^2
        end
        return s * h^3
    end

    @testset "normalisation ∫f² dV = 1" begin
        @test support_integral_sq(tent_fun) ≈ 1 rtol = 1e-3
        @test support_integral_sq(step_fun) ≈ 1 rtol = 1e-3
        @test support_integral_sq(trunc_gauss_fun) ≈ 1 rtol = 1e-3
    end

    @testset "values, support and type stability" begin
        @test tent_fun(SVector(0.0, 0.0, 0.0)) ≈ sqrt(1.5)^3
        @test tent_fun([0.5, 0.0, 0.0]) ≈ sqrt(1.5)^3 * 0.5
        @test step_fun([0.3, -0.2, 0.9]) ≈ 1 / sqrt(8)
        @test trunc_gauss_fun([0.0, 0.0, 0.0]) ≈ 1.301^3
        for f in (tent_fun, step_fun, trunc_gauss_fun)
            @test f([1.5, 0.0, 0.0]) == 0.0
            @test f([0.0, -1.01, 0.0]) == 0.0
            @test f([0.0, 0.0, 1.0]) == f([0.0, 0.0, -1.0])            # symmetric
            @test @inferred(f(SVector(0.2, 0.2, 0.2))) isa Float64
            @test @inferred(f(SVector(2.0, 0.2, 0.2))) isa Float64     # zero branch also Float64
            @test fσ([0.1, 0.2, 0.3], f) == f([0.1, 0.2, 0.3])
        end
    end

    @testset "DFSEM_fun" begin
        @test DFSEM_fun(0.5) ≈ 0.5 * sin(pi / 2)^2
        @test DFSEM_fun(0.0) == 0.0
        @test DFSEM_fun(1.0) ≈ 0.0 atol = 1e-15
        @test DFSEM_fun(1.2) == 0.0
        @test @inferred(DFSEM_fun(0.3)) isa Float64
        # q(r)/r³ = sin²(πr)/r² stays finite for r → 0 (tends to π²)
        @test DFSEM_fun(1e-6) / 1e-6^3 ≈ pi^2 rtol = 1e-6
    end
end
