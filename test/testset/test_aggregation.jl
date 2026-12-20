@testset "+ $(basename(@__FILE__))" verbose = true begin
    # aggregation of boundary nodes in the dynamic relaxation (aggregation.jl; Coombs et al. 2025, Sutcliffe et al.
    # 2026 Algorithm 2), on the §4.3 block over the paper's grid (h = 1 m)
    EP = ElastoPlasm
    function block_problem(; kw...)
        c = example("block", [16, 9]; plot=(; status=false), stab=(; aggregate=true), kw...)
        D, S = discretize(c), sequence(c)
        p = EP.period_problem(D, S, 1, :static)                               # the block's equilibrium
        EP.ignite(p.mpts, p.mesh, p.basis, p.solver)
        return p
    end
    p    = block_problem()
    ag   = EP.aggregation(p.mpts, p.mesh, p.basis)
    x    = p.mesh.x
    nno  = length(x)
    none = falses(2, nno)
    @testset "the aggregated nodes" begin
        @test !isempty(ag.node) && all(ag.isagg[ag.node]) && count(ag.isagg) == length(ag.node)
        @test all(!any(ag.isagg[c]) for c ∈ ag.corner)                     # extended from interior nodes only
        @test all(sum(w) ≈ 1 for w ∈ ag.w)
        # every aggregated node lies on the block's boundary: its right side (x ≥ 8 m) or its top (z ≥ 8 m)
        @test all(x[b][1] ≥ 8.0 || x[b][2] ≥ 8.0 for b ∈ ag.node)
    end
    @testset "[E] and [E]ᵀ" begin
        e  = (; ag..., fixed=none)
        a, B = EP.SVector(0.3, -0.2), EP.SMatrix{2,2}(0.1, 0.05, -0.07, 0.02)
        u  = [ag.isagg[n] ? zero(EP.SVector{2,Float64}) : a + B * x[n] for n ∈ 1:nno]
        EP.extend!(u, e)
        @test all(isapprox(u[b], a + B * x[b]; atol=1e-12) for b ∈ ag.node)  # a linear field is extended exactly
        uⁱ = [ag.isagg[n] ? zero(EP.SVector{2,Float64}) : EP.SVector{2}(randn(2)) for n ∈ 1:nno]
        R  = randn(2, nno)
        Eu = EP.extend!(copy(uⁱ), e)
        Rᵃ = EP.aggregate_residual(R, e)
        @test sum(EP.dot(Eu[n], R[:,n]) for n ∈ 1:nno) ≈ sum(EP.dot(uⁱ[n], Rᵃ[:,n]) for n ∈ 1:nno if !ag.isagg[n])
    end
    @testset "[E]ᵀ[M̃][E]" begin
        M̃     = EP.fictitious_mass(p.mpts, p.mesh, p.basis)
        fixed = p.mesh.s.bcs.status
        free  = .!fixed .& (M̃ .> 0)' .& .!ag.isagg'
        m     = EP.aggregated_mass(M̃, ag, free, fixed)
        for d ∈ 1:2                                                            # the dense product, axis by axis
            E = zeros(nno, length(m.dofs[d]))
            for (j, n) ∈ enumerate(m.dofs[d])
                E[n, j] = 1.0
            end
            for (b, c, w) ∈ zip(ag.node, ag.corner, ag.w), (j, n) ∈ enumerate(m.dofs[d])
                fixed[d,b] || (k = findfirst(==(n), c); k === nothing || (E[b, j] = w[k]))
            end
            @test Matrix(m.M[d]) ≈ E' * EP.Diagonal(M̃) * E
        end
    end
    @testset "a run" begin
        relax(q; kw...) = EP.elastoquasistatic!(q.mpts, q.mesh, q.basis, q.time, q.solver; kw...)
        its = relax(block_problem(); lstps=2, G=10.0)
        @test all(its .< 1_000)
        @test_throws ArgumentError relax(block_problem(; basis=(; which="bsmpm")); lstps=1)
        c = example("block", [16, 9]; plot=(; status=false), stab=(; aggregate=true), basis=(; which="bsmpm"))
        @test any(contains("stab.aggregate"), check_case(c).errors)
    end
end
