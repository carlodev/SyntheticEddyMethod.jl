using XLSX
using Tables

@testset "Reynolds stress" begin
    file2 = joinpath(@__DIR__, "Data", "Re_ch.xlsx")       # columns Z, Y, ..., UU, VV, WW, UV, UW, VW
    file1 = joinpath(@__DIR__, "Data", "Re_stress.xlsx")   # columns Y, yplus, UU, VV, WW, UV, UW, VW

    @testset "Cholesky decomposition" begin
        A = cholesky_decomposition(R_AN)
        @test A isa SMatrix{3,3,Float64}
        @test A * A' ≈ R_AN
        @test A ≈ cholesky(Symmetric(R_AN)).L
        @test istril(A)
        @test cholesky_decomposition(0.01 * I(3)) ≈ 0.1 * I(3)
        @test cholesky_decomposition(zeros(3, 3)) == zeros(3, 3)
        @test_throws ArgumentError cholesky_decomposition(ones(2, 2))
        @test_throws ArgumentError cholesky_decomposition([1.0 2.0 0.0; 2.0 1.0 0.0; 0.0 0.0 1.0])  # indefinite
        @test_throws ArgumentError cholesky_decomposition(-R_ISO)
    end

    @testset "constant tensor" begin
        p = [0.0, 1.0, 2.0]
        @test Reynolds_stress_point(p, R_AN) == R_AN
        @test Reynolds_stress_point(p, R_AN) isa SMatrix{3,3,Float64}
        @test Reynolds_stress_points(p, R_AN) == cholesky_decomposition(R_AN)
    end

    @testset "interpolator from a (z, y) table" begin
        Re2 = get_reynolds_stress_from_file(file2; dims = (:Z, :Y))
        @test Re2 isa Reynolds_stress_interpolator
        @test Re2.dims == (:Z, :Y)
        S = Reynolds_stress_point([0.0, 0.9, 4.0], Re2)
        @test S isa SMatrix{3,3,Float64}
        @test S == S'
        @test isposdef(S)
        # the dims order and case are irrelevant
        @test Reynolds_stress_point([0.0, 0.9, 4.0], get_reynolds_stress_from_file(file2; dims = (:y, :z))) == S
        # the tabulated values are recovered exactly at the nodes
        tbl = Tables.columntable(XLSX.readtable(file2, "Sheet1"))
        for i in (1, 500, length(tbl.Y))
            Si = Reynolds_stress_point([0.0, tbl.Y[i], tbl.Z[i]], Re2)
            @test Si[1, 1] ≈ tbl.UU[i] && Si[2, 2] ≈ tbl.VV[i] && Si[3, 3] ≈ tbl.WW[i]
            @test Si[1, 2] ≈ tbl.UV[i] && Si[1, 3] ≈ tbl.UW[i] && Si[2, 3] ≈ tbl.VW[i]
        end
        # outside the table the boundary value is used
        ymin = minimum(Float64.(tbl.Y))
        @test Reynolds_stress_point([0.0, ymin - 1.0, 4.0], Re2) == Reynolds_stress_point([0.0, ymin, 4.0], Re2)
        # the Cholesky factor at a point
        @test Reynolds_stress_points([0.0, 0.9, 4.0], Re2) ≈ cholesky(Symmetric(Matrix(S))).L
    end

    @testset "interpolator from a (y) table" begin
        Re1 = get_reynolds_stress_from_file(file1; dims = (:Y,))
        @test Re1.dims == (:Y,)
        @test get_reynolds_stress_from_file(file1; dims = :Y).dims == (:Y,)
        # independent of z
        @test Reynolds_stress_point([0.0, 0.5, 100.0], Re1) == Reynolds_stress_point([0.0, 0.5, -3.0], Re1)
        tbl = Tables.columntable(XLSX.readtable(file1, "Sheet1"))
        i = 40
        Si = Reynolds_stress_point([0.0, tbl.Y[i], 0.0], Re1)
        @test Si[1, 1] ≈ tbl.UU[i] && Si[1, 2] ≈ tbl.UV[i] && Si[3, 3] ≈ tbl.WW[i]
        # a missing coordinate column is reported
        @test_throws ErrorException get_reynolds_stress_from_file(file1; dims = (:Z, :Y))
        @test_throws ArgumentError get_reynolds_stress_from_file(file1; dims = (:X,))
        @test_throws ArgumentError get_reynolds_stress_from_file(file1; dims = (:Y, :Y))
    end

    @testset "manual construction" begin
        S = Reynolds_stress_tensor(2, 3)
        @test size(S.UU) == (2, 3) && all(iszero, S.VW)
        S.UU .= 1.0
        S.VV .= 2.0
        S.WW .= 3.0
        itp = Reynolds_stress_interpolator([0.0, 1.0], [0.0, 1.0, 2.0], S, (:Y, :Z))
        @test Reynolds_stress_point([0.0, 0.5, 1.5], itp) == Diagonal([1.0, 2.0, 3.0])
        itp1 = Reynolds_stress_interpolator([0.0, 1.0], [0.0], S, :Y)
        @test Reynolds_stress_point([0.0, 0.25, 7.0], itp1) == Diagonal([1.0, 2.0, 3.0])
        @test_throws ArgumentError Reynolds_stress_interpolator([1.0, 0.0], [0.0, 1.0, 2.0], S, (:Y, :Z))
    end
end
