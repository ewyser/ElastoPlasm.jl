export sequence, solve!, setup

"""
    sequence(case; overrides…) -> Sequence
    sequence(periods; load_steps, overrides…) -> Sequence

How a case's periods (EasyDraw's `case_evolution`) are solved: each equilibrium's load steps (the shared `evolution.load_steps`)
and the case's numerical options (`case_numerics`, `overrides` merged over them field by field). In code, a sequence
of `periods` (`EasyDraw.Period`s) with one load step count each and options over `get_default()`'s.

# Throws
- `ArgumentError`: a period ElastoPlasm does not run (`period_kind`), or physics among the overrides.

# Examples
```julia
case = example("slump")
D, S = discretize(case), sequence(case)
solve!(D, S)
```
"""
function sequence(case::Case; overrides...)
    catalog = get_case_catalog()
    periods = EasyDraw.case_evolution(case; catalog).periods
    entries = EasyDraw.case_periods(case)
    steps   = [isnothing(p.duration) ? Int(EasyDraw.period_option(e, "evolution.load_steps"; catalog)) : get_load_steps()
               for (p, e) ∈ zip(periods, entries)]
    options = solver_instr(; dim=length(case.layout.L), case_numerics(case; overrides...)...)
    return checked(Sequence(periods, steps, options))
end
function sequence(periods::AbstractVector; load_steps=fill(get_load_steps(), length(periods)), overrides...)
    refuse_physics(named_tuple((; overrides...)))
    return checked(Sequence(periods, load_steps, solver_instr(; overrides...)))
end
# a sequence whose every period ElastoPlasm runs (`period_kind`), the conditions set once (the first period's)
function checked(S::Sequence)
    foreach(period_kind, S.periods)
    any(p -> !isnothing(p.conditions), S.periods[2:end]) &&
        throw(ArgumentError("a period changes the conditions: ElastoPlasm holds the first period's throughout"))
    gravity(S) > 0 || !any(p -> period_kind(p) == :static, S.periods) ||
        throw(ArgumentError("an equilibrium without gravity: dynamic relaxation loads the body by its weight (evolution.G > 0)"))
    return S
end

"""
    gravity(S::Sequence) -> Float64

The gravity [m/s²] every period of `S` is solved with: the first period's conditions' (the shared option
`evolution.G`, `case_evolution`), else 9.81 (periods written in code without conditions).
"""
function gravity(S::Sequence)
    c = S.periods[1].conditions
    return isnothing(c) ? 9.81 : c.G
end

"""
    period_kind(period) -> Symbol

How ElastoPlasm solves a period: `:static`, an equilibrium, by dynamic relaxation (`elastoquasistatic!`, the gravity
applied in load steps); `:dynamic`, a duration with inertia where the displacement evolves, by the explicit cycle
(`explicit!`, the gravity in full or ramped); `:thermal`, a duration where the temperature alone evolves, by the
explicit heat cycle (`thermodynamic!`).

# Throws
- `ArgumentError`: what ElastoPlasm does not run: a quasi-static duration (no inertia), a load history, other fields
  evolving (pore pressure), an equilibrium of the temperature alone.
"""
function period_kind(p::EasyDraw.Period)
    if isnothing(p.duration)
        isnothing(p.evolves) || :u ∈ p.evolves ||
            throw(ArgumentError("an equilibrium of $(p.evolves) alone: ElastoPlasm solves the displacement's"))
        return :static
    end
    p.evolves == (:T,) && return :thermal
    p.inertia || throw(ArgumentError("a quasi-static period (a duration without inertia): ElastoPlasm runs " *
                                     "equilibria and dynamic periods"))
    isnothing(p.evolves) || p.evolves ⊆ (:u, :T) ||
        throw(ArgumentError("a period where $(p.evolves) evolve: ElastoPlasm evolves the displacement and temperature"))
    isnothing(p.loading) || p.loading isa EasyDraw.Ramp ||
        throw(ArgumentError("a load history: ElastoPlasm ramps the gravity (a Ramp) or applies it in full"))
    return :dynamic
end

"""
    solve!(D, S; folder=nothing, output=nothing, append=false) -> Discretum

Solve a discretum's remaining periods (after `D.period`) in order, each with a solver compiled for the discretum's
types (`build_solver`): an equilibrium by dynamic relaxation in its load steps (no time passes), a dynamic period by
the explicit cycle over its duration (`D.t` running on), the temperature alone by the explicit heat cycle. After each,
`D.period` counts it; `upto` stops after that period. With `S.options.output.status` and an `output` file, the run is
recorded as an HDF5 time series (started afresh, or continued with `append`; `case_text`, the case's TOML, among its
attributes); with `folder`, a plot of each period's end is saved there when `plot.status`.

# Throws
- `ArgumentError`: a sequence in another precision than the discretum's.
"""
function solve!(D::Discretum{T1,T2,Dim}, S::Sequence; folder=nothing, output=nothing, append::Bool=false,
                upto::Integer=length(S.periods), case_text=nothing) where {T1,T2,Dim}
    Tuple(S.options.dtype.T0) == (T1, T2) ||
        throw(ArgumentError("a sequence in $(S.options.dtype.T0) for a discretum in $((T1, T2)): discretize with its options"))
    todo = D.period+1:min(upto, length(S.periods))
    isempty(todo) && return D
    rec  = nothing
    try
        for k ∈ todo
            p, kind = S.periods[k], period_kind(S.periods[k])
            problem = period_problem(D, S, k, kind)
            if k == first(todo) && S.options.output.status && !isnothing(output)
                rec = open_output(output, problem; append, case_text)
            end
            name = "period $k ($kind, $(p.plastic ? "plastic" : "elastic"))"
            task_local_storage(:output_recorder, rec) do
                task_local_storage(:output_workflow, name)
                @info period_log(problem; msg=name)
                run_period!(problem, p, kind, S.load_steps[k], gravity(S))
                record!(problem.mpts, problem.mesh, problem.time, problem.solver)   # the state the period ends on
                isnothing(folder) || save_period_plot(problem, k, folder)
            end
            kind == :static || (D.t += p.duration)
            D.period = k
        end
    finally
        isnothing(rec) || close(rec)
    end
    return D
end

# the problem period `k` is solved on: the discretum's parts, its clock (an equilibrium counts its load steps from 0) and
# a solver compiled for the discretum's types, its solution the period's
function period_problem(D::Discretum{T1,T2,Dim}, S::Sequence, k, kind) where {T1,T2,Dim}
    p     = S.periods[k]
    ramp  = p.loading isa EasyDraw.Ramp ? min(p.loading.duration, something(p.duration, 0.0)) : 0.0
    if kind == :static
        time = Time{T1,T2}(T2[0.0, S.load_steps[k]], T2(0.0))
    else
        time = Time{T1,T2}(T2.([D.t, D.t + p.duration]), T2(ramp))
    end
    solution = kind == :static ? "implicit" : "explicit"
    solver   = build_solver(merge(S.options, (; solution)), Dim)
    return Problem{T1,T2,Dim,typeof(D.mpts),typeof(D.mesh),typeof(D.basis),typeof(solver)}(D.mpts, D.mesh, D.basis, time, solver)
end

# one period on its problem, as its kind says
function run_period!(problem::Problem{T1,T2}, p::EasyDraw.Period, kind::Symbol, load_steps::Int, G::Float64) where {T1,T2}
    m, g, b, time, solver = problem.mpts, problem.mesh, problem.basis, problem.time, problem.solver
    if kind == :static
        elastoquasistatic!(m, g, b, time, solver; lstps=load_steps, plastic=p.plastic, G)
    elseif kind == :thermal
        thermodynamic!(m, g, b, time, solver)
    else
        ramp = p.loading isa EasyDraw.Ramp ? time.ramp : nothing
        explicit!(m, g, b, time, solver; stop=time.t[2], plastic=p.plastic, t0=time.t[1], ramp, G,
                  name=p.plastic ? "elastoplastic" : "elastodynamic")
    end
    return nothing
end

# a run's HDF5 output and the text of its case TOML, if one was written, in its folder
output_file(folder::AbstractString) = joinpath(folder, "$(basename(folder))_output.h5")
function case_text(folder::AbstractString)
    f = joinpath(folder, "$(basename(folder))_case.toml")
    return isfile(f) ? read(f, String) : nothing
end
# the plot saved into `folder` after period `k`, when `plot.status`
function save_period_plot(p::Problem, k, folder)
    p.solver.plot.status || return nothing
    solver   = p.solver
    quantity = join([plot_entry(w).name for w ∈ solver.plot.what], "_")
    name     = "$(length(p.mesh.prprt.L))d_$(solver.basis.which)_$(solver.basis.trsfr)_$(laws(p.mpts).elastic)_" *
               "period$(k)_$(solver.solution)_$(quantity).png"
    save_plot((; file=joinpath(mkpath(folder), replace(name, " " => "_"))))
end

"""
    solve!(run::Run; output=output_file(run.folder), append=false) -> Run
    solve!(file) -> file

Solve a run's remaining periods (`solve!(D, S)`), its plots and output in its folder. On a `.jld2` (`setup`'s), the
run is loaded, solved period by period and written back after each, its output continued: `load_run(file)` then holds
the results, and an interrupted run resumes where its file stopped.
"""
function solve!(run::Run; output=output_file(run.folder), append::Bool=false)
    solve!(run.discretum, run.sequence; folder=run.folder, output, append, case_text=case_text(run.folder))
    return run
end
function solve!(file::AbstractString)
    run = load_run(file)
    for k ∈ run.discretum.period+1:length(run.sequence.periods)
        solve!(run.discretum, run.sequence; folder=run.folder, output=output_file(run.folder), append=true, upto=k,
               case_text=case_text(run.folder))
        save_run(run, file)                                   # the state after each period
    end
    return file
end

"""
    setup(case; folder=case_folder(case), overrides…) -> String

A case made ready to solve in a folder: its discretum (`discretize(case)`) and its sequence (`sequence(case)`), the
numerical `overrides` merged over its options field by field, saved as a `Run` (`save_run`, `<name>_run.jld2`) with
the case as solved beside it (`save_case(file, case, sequence)`, `<name>_case.toml`), the initial fields plotted when
`plot.status`; an output left there by an earlier run is removed. Returns the `.jld2` path, for `solve!(file)`. The
folder is the case's (its run settings' `folder`, else its file's folder), a name under `dump/` or a path.

# Examples
```julia
file = setup(example("slump"))
solve!(file)
D = load_run(file).discretum               # the points, mesh and basis at the end
```
"""
function setup(case::Case; folder::AbstractString=case_folder(case), overrides...)
    @info "Setting up mesh & material point system for a $(length(case.layout.L))d problem ($(length(case.layout.zones)) zones)"
    S   = sequence(case; overrides...)
    run = Run(discretize(case; overrides...), S; folder)
    D   = run.discretum
    @info ic_log(D, S)
    mkpath(run.folder)
    S.options.plot.status && plot_initial_fields(period_problem(D, S, 1, period_kind(S.periods[1])), run.folder)
    try
        save_case(joinpath(run.folder, "$(basename(run.folder))_case.toml"), case, S; folder)
    catch e
        @warn "Case not written as TOML: $(sprint(showerror, e))"
    end
    rm(output_file(run.folder); force=true)                  # a new run starts a new output
    return save_run(run)
end
