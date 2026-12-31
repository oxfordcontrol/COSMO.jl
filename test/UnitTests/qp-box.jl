# Box constrained problems

using Test, LinearAlgebra, SparseArrays, Random
using COSMO

# This test is precision agnostic and will be run with T precision
if !@isdefined(UnitTestFloats)
    UnitTestFloats = [Float64] #if not run in full test setup, just do it for one float type
end
@testset "Box Problems" begin

for T in UnitTestFloats

    @testset "Box Problems (T = $(T))" begin
        @testset "Box Problems - feasible" begin
            A = SparseMatrixCSC{T, Int64}([1. 0; 0. 1.])
            b = T[0.;0.]

            P = Matrix(Diagonal(ones(T, 2)))
            q = T[1.;-1.]
            l = T[0.;0]
            u = T[1.;1.]
            constraint = COSMO.Constraint(A,b, COSMO.Box(l,u))
            constraints = [constraint]

            model = COSMO.Model{T}()
            assemble!(model, P, q, constraints)

            res = COSMO.optimize!(model)
            @test res.status == :Solved
            @test isapprox(res.obj_val, -0.5, atol=1e-5)
        end
        nothing

        @testset "Bounded linear objective (issue #90)" begin
            for scaling in (0, 10)
                nn = COSMO.Constraint(Matrix{T}(I, 2, 2), zeros(T, 2), COSMO.Nonnegatives)
                bounds = COSMO.Constraint(T[1 1], zeros(T, 1), COSMO.Box(T[2], T[12]))
                model = COSMO.Model{T}()
                settings = COSMO.Settings{T}(check_termination = 25, check_infeasibility = 5,
                    scaling = scaling, accelerator = COSMO.EmptyAccelerator)
                assemble!(model, spzeros(T, 2, 2), T[-1, -1], [nn, bounds], settings = settings)
                res = COSMO.optimize!(model)
                @test res.status == :Solved
                @test isapprox(res.obj_val, T(-12), atol = T(1e-3))
            end
        end

        @testset "Box Problems - primal infeasible" begin
            A = SparseMatrixCSC{T, Int64}([1. 0; 1. 0.])
            b = T[2.;0.]

            P = Matrix(Diagonal(ones(T, 2)))
            q = T[1.;-1.]
            l = T[0.;0]
            u = T[1.;1.]
            constraint = COSMO.Constraint(A,b, COSMO.Box(l,u))
            constraints = [constraint]

            model = COSMO.Model{T}()
            assemble!(model, P, q, constraints)

            res = COSMO.optimize!(model)
            @test res.status == :Primal_infeasible
        end

        @testset "Box Problems - primal infeasible" begin
            A = SparseMatrixCSC{T, Int64}([1. 0; 1. 0.])
            b = T[0.;0.]

            P = Matrix(Diagonal(ones(T, 2)))
            q = T[1.;-1.]
            l = T[0.;2.]
            u = T[1.;3.]
            constraint = COSMO.Constraint(A,b, COSMO.Box(l,u))
            constraints = [constraint]

            model = COSMO.Model{T}()
            assemble!(model, P, q, constraints)

            res = COSMO.optimize!(model)
            @test res.status == :Primal_infeasible
        end

        @testset "Box Problems - dual infeasible (unscaled)" begin
            A = SparseMatrixCSC{T, Int64}([1. 0; 0. 1.])
            b = T[1.;1.]

            P = Matrix(Diagonal(zeros(T, 2)))
            q = T[1.;1.]
            l = T[0.;-Inf]
            u = T[1.;3.]
            constraint = COSMO.Constraint(A,b, COSMO.Box(l,u))
            constraints = [constraint]

            model = COSMO.Model{T}()
            settings = COSMO.Settings{T}(check_infeasibility=20,scaling=0)
            assemble!(model, P, q, constraints,settings  = settings)

            res = COSMO.optimize!(model)
            @test res.status == :Dual_infeasible
        end

        @testset "Box Problems - dual infeasible (scaled)" begin
            A = SparseMatrixCSC{T, Int64}([1. 0; 0. 1.])
            b = T[1.;1.]

            P = Matrix(Diagonal(zeros(T, 2)))
            q = T[1.;1.]
            l = T[0.;-Inf]
            u = T[1.;3.]
            constraint = COSMO.Constraint(A,b, COSMO.Box(l,u))
            constraints = [constraint]
            model = COSMO.Model{T}()
            settings = COSMO.Settings{T}(check_infeasibility=40,scaling=10)
            assemble!(model, P, q, constraints,settings = settings)

            res = COSMO.optimize!(model)
            @test res.status == :Dual_infeasible
        end
    end
end
end
nothing
