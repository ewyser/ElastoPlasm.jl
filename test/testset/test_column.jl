@testset "+ $(basename(@__FILE__))" verbose = true begin

# Configuration Generators
# ==============================================================================

"""
    generate_nels_cases() -> Vector{Vector{Int}}

Generate all combinations of element numbers.
"""
function generate_nels_cases()
    # one element wide with square elements, as in Sutcliffe et al. (2026), Fig 4a
    return [[1, 5], [1, 10], [1, 20], [1, 40],]
end

# Helper Functions
# ==============================================================================

"""
    load_run_setup(file::String) -> NamedTuple

Load the mesh, material points and folder of a saved run.
"""
function load_run_setup(file::String)
    run = load_run(file); D = run.discretum
    return (; D.mesh, D.mpts, run.folder)
end

"""
    compute_column_error(sim_file, l0) -> Float64

Compute error between numeric and analytic solution for the elastic column test.
"""
function compute_column_error(jld2, l0, solver)
    # Load setup to get initial material point positions
    initial = load_run_setup(jld2)
    idx   = length(initial.mesh.prprt.nel)-1
    z0    = getindex.(initial.mpts.x, idx)

    # Run simulation
    solve!(jld2)                                   # its periods: the workflow `solver` names

    # Reload to get final state
    let problem = load_run(jld2).discretum
        mesh = problem.mesh
        mpts = problem.mpts
        ρ0   = (1 - mpts.n₀[1]) * mpts.s.ρ₀[1]   # effective density: mass is (1-n₀)ρ₀Ω₀

        # Numeric and analytic solution
        # mpts.s.σᵢ holds CauchyStress objects (tensor.jl): read the vertical normal stress (idx = D)
        xnum = abs.(getindex.(get_tensor.(mpts.s.σᵢ), idx, idx))
        ynum = z0
        x    = abs.(ρ0 * 9.81 * (l0 .- z0))
        y    = z0
        err  = sum(sqrt.((xnum .- x).^2) .* mpts.Ω₀) / (9.81 * ρ0 * l0 * sum(mpts.Ω₀))

        return err
    end
end

"""
    run_column_convergence_tests(basis, l0, plot_cfg, fwrk_cfg) -> Nothing

Run convergence tests for a given basis configuration.
"""
function run_column_convergence_tests(solver, fwrk)
    l0     = 50.0
    nels   = generate_nels_cases()
    nk     = length(nels) + 1
    errors = zeros(nk)
    hs     = zeros(nk)
    errors[1], hs[1] = Inf, Inf
    plot_path = ""
    for (k, nel) ∈ enumerate(nels)
        @testset "- nel = $nel" verbose = true begin
            material = (; plastic = get_default().material.plastic, elastic = fwrk.elastic)
            basis    = merge(get_default().basis, (; which = "gimpm", trsfr = fwrk.trsfr, C_pf = fwrk.C_pf))
            stab     = merge(get_default().stab, (; locking = fwrk.locking, damping = fwrk.damping, musl = fwrk.musl))
            c   = column(nel, 0.0, 1.0e4, 80.0, l0; folder = "test/column", material=material, basis=basis, stab=stab)
            copy!(c.settings.sequence, ElastoPlasm.run_periods(merge(ElastoPlasm.period_run(c), (; workflow=solver, lstps=10))))
            sim = setup(c)

            initial = load_run_setup(sim)
            err = compute_column_error(sim, l0, solver)
            errors[k+1] = err
            hs[k+1] = initial.mesh.prprt.h[end]
            plot_path = initial.folder
            @test errors[k+1] < errors[k]
        end
    end
    return errors, hs, plot_path
end

# Main Test Execution
# ==============================================================================

all_errors = []
all_hs = []
all_labels = []
plot_path = ""



fwrks = [
    #=
    (;
        elastic = "hypoelastic",
        trsfr = "std",
        C_pf = 1.0,
        musl = false,
        locking = false,
        damping = 0.0
    ),
    =#
    (;
        elastic = "hencky",
        trsfr = "std",
        C_pf = 1.0,
        musl = false,
        locking = false,
        damping = 0.0
    ),
]

solver = "elastoquasistatic!"                       # a workflow name: the column's period (run_periods)

for fwrk in fwrks
    @info "Running convergence tests for workflow: $solver"
    @testset "- 2d elastic column" verbose = true begin
        errors, hs, sim_plot_path = run_column_convergence_tests(solver, fwrk)
        plot_path = sim_plot_path
        push!(all_errors, errors)
        push!(all_hs, hs)
        push!(all_labels, "$(string(solver)), $(fwrk.elastic))")
    end
end

# Create convergence plot
config_plot()
opts = (;
    dims    = (450, 250),
    backend = gr(legend=true, markersize=2.0, markershape=:circle, markerstrokewidth=0.75),
    tit     = "Convergence for elastic column",
    file    = joinpath(plot_path, "2d_elastic_column_convergence.png"),
)
opts.backend




for j in 1:length(all_errors)
    if j == 1
        p = plot(
            1.0 ./ all_hs[j][2:end], all_errors[j][2:end],
            seriestype = :line,
            xlabel     = L"h^{-1} \,\, [\mathrm{m}^{-1}]",
            ylabel     = L"\epsilon" * " [-]",
            yscale     = :log10,
            label      = all_labels[j],
            title      = opts.tit,
            size       = opts.dims,
        )
    else
        p = plot!(
            1.0 ./ all_hs[j][2:end], all_errors[j][2:end],
            seriestype = :line,
            label      = all_labels[j],
            title      = opts.tit,
            size       = opts.dims,
        )
    end
end
display(current())
save_plot(opts)

end # @testset