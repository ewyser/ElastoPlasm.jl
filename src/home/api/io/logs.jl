"""
    welcome_log(; greeting::String="Welcome to ϵlastσPlasm 👻 v$(get_version())")

Prints a styled welcome message to the console, highlighting "Welcome" and vertical bars in green and bold.

# Arguments
- `greeting::String`: The greeting message to display at the top (default: "Welcome to ϵlastσPlasm 👻 v$(get_version())").

# Returns
- `Nothing`. Prints the welcome message to the console.

# Example
```julia
welcome_log()
welcome_log(greeting="Hello from ElastoPlasm!")
```
"""
function welcome_log(; greeting::String="Welcome to ϵlastσPlasm 👻 v$(get_version())", showcase::String = "slumping") 
    printstyled("┌ $greeting\n", color=:green, bold=true)
    printstyled("│", color=:green, bold=true); println(" New comer ? Try $(showcase) out")
    if showcase == "slumping"
        printstyled("│", color=:green, bold=true); println("   file = setup(example(\"slump\"; cli()...));")
        printstyled("└", color=:green, bold=true); println("   solve!(file);")
    elseif showcase == "heating"
        printstyled("│", color=:green, bold=true); println("   file = setup(example(\"thermal\", [80,20]));")
        printstyled("└", color=:green, bold=true); println("   solve!(file);")
    elseif showcase == "collapsing"
        printstyled("│", color=:green, bold=true); println("   nel  = [92,22];")
        printstyled("│", color=:green, bold=true); println("   file = setup(example(\"collapse\", nel));")
        printstyled("└", color=:green, bold=true); println("   solve!(file);")
    else
        printstyled("└", color=:green, bold=true); println("   ...$(showcase) ?!? \e[5m¯\\_(ツ)_/¯\e[0m")
    end

    return nothing
end

"""
    ic_log(D, S) -> String

The summary `setup` logs: precision, elements, material points and the periods (`describe_period`).
"""
function ic_log(D::Discretum, S::Sequence)
    logs = [
        "Summary: ",
        "- $(S.options.dtype.precision)",
        "- elements: $(D.mesh.prprt.nel[end])",
        "- material points: $(D.mpts.nmp)",
        "- periods:",
    ]
    for (k, p) ∈ enumerate(S.periods)
        push!(logs, "   $k. $(describe_period(p, S.load_steps[k]))")
    end
    return join(logs, "\n")::String
end
# a period in words: what kind, how long, in how many load steps, its gravity ramp
function describe_period(p, load_steps)
    kind = period_kind(p)
    yield = p.plastic ? "plastic" : "elastic"
    kind == :static && return "equilibrium, $yield, $load_steps load steps (dynamic relaxation)"
    kind == :thermal && return "heat, $(p.duration) s (explicit)"
    ramp = p.loading isa EasyDraw.Ramp ? ", gravity ramped over $(p.loading.duration) s" : ""
    return "dynamic, $yield, $(p.duration) s$ramp (explicit)"
end

"""
    period_log(problem; msg="") -> String

What `solve!` logs before each period (`msg`, its name): version, threads, solution, elastic law,
transfer scheme, basis, and F-bar or viscoplastic regularization when on (the latter for plastic periods).
"""
function period_log(p::Problem; msg::String="")
    solver = p.solver
    # build the list of log lines
    logs = [
        "Launching ϵlastσPlasm 👻 v$(get_version()):",
        "└ $(nthreads()) active thread(s)",
        "- solver: $(solver.solution)",
        "- $(laws(p.mpts).elastic) material",
        "- $(solver.basis.trsfr) mapping scheme",
        "- $(solver.basis.which) calculation cycle",
    ]
    # add optional lines only if the corresponding flags are true
    if solver.stab.locking
        push!(logs, "- F-bar locking mitigation")
    end
    if solver.stab.eta_vp > 0 && occursin("plastic",msg)
        push!(logs, "- viscoplastic regularization, η_vp = $(solver.stab.eta_vp) Pa·s")
    end
    return join(logs,"\n")
end
