using COSMO, Test, LinearAlgebra, SparseArrays, Random

# Ruiz equilibration accumulates the scaling in the diagonal matrices D and E.
# Updating them must cost O(n), not O(n^2) (dense fallback of lmul! on two Diagonals).
@testset "Ruiz scaling cost is linear in the problem size" begin
    function box_qp_model(n)
        rng = Random.MersenneTwister(1)
        P = spdiagm(0 => 1 .+ rand(rng, n))
        q = rand(rng, n)
        constraint = COSMO.Constraint(sparse(1.0I, n, n), zeros(n), COSMO.Box(-ones(n), ones(n)))
        model = COSMO.Model()
        COSMO.assemble!(model, P, q, constraint, settings = COSMO.Settings(verbose_timing = true, scaling = 10, max_iter = 1))
        return model, P, sparse(1.0I, n, n)
    end

    # compile everything on a small problem first
    COSMO.optimize!(box_qp_model(10)[1])

    n = 50_000
    model, P, A = box_qp_model(n)
    COSMO.optimize!(model)
    # O(n) work takes a few milliseconds here; the O(n^2) updates took tens of seconds
    @test model.times.scaling_time < 2.0
    @test model.sm.D isa Diagonal && all(isfinite, model.sm.D.diag) && all(>(0), model.sm.D.diag)
    @test model.sm.E isa Diagonal && all(isfinite, model.sm.E.diag) && all(>(0), model.sm.E.diag)
    @test model.sm.Dinv.diag ≈ 1 ./ model.sm.D.diag
    # the accumulated scalings reproduce the scaled data
    D, E, c = model.sm.D, model.sm.E, model.sm.c[]
    @test model.p.P ≈ c * D * P * D
    @test model.p.A ≈ E * (-A) * D # COSMO stores the constraint matrix as -A
end
nothing
