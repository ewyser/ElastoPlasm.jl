export elastoplastic!,elastodynamic!,thermodynamic!              

"""
    explicit_only(solver, name)

Refuse to run `name`, an explicit workflow, with a solver of another solution (`solution = "implicit"`), with an
`ArgumentError`, rather than stepping a problem set up for dynamic relaxation.
"""
function explicit_only(solver::Solver, name::AbstractString)
    solver.solution == "explicit" && return nothing
    throw(ArgumentError("$name is an explicit workflow, and this solver's solution is \"$(solver.solution)\": " *
                        "build one with solution = \"explicit\""))
end

"""
    explicit!(mpts, mesh, basis, time, solver; stop, plastic, t0=0, ramp=nothing, name="explicit")

Advance a problem by the explicit MPM cycle from `time.t[1]` to `stop` [s], each step the CFL time step (`get_dt`):
elastic (`elasto`) or with the return map (`plastic`, `elastoplast`). The gravity is full, or with `ramp` [s] ramped up
linearly over the first `ramp` seconds after `t0`. Plots and records at the checkpoints (`checkpoints`), on the
solver's device (`to_device`), the host problem brought up to date there and at the end. What `solve!` runs for a
dynamic period, and `elastodynamic!`/`elastoplastic!` for today's two stages.

# Throws
- `ArgumentError`: a solver whose solution is not `"explicit"` (`explicit_only`).
"""
function explicit!(mpts::Point{T1,T2},mesh::Mesh{T1,T2},basis::Basis{T1,T2},time::Time{T1,T2},solver::Solver{T1,T2};
                   stop, plastic::Bool, t0=T2(0.0), ramp=nothing, name::AbstractString="explicit") where {T1,T2}
    explicit_only(solver, name)
    it,stops = T1(0), checkpoints(time,solver,stop)     # (t, plot, record): get.jl
    t0       = T2(t0)
    gfull    = get_g(mesh.prprt; G = T2(9.81))
    # the arrays on the solver's device (the same objects on the host: device.jl)
    dm,dg,db = to_device((mpts,mesh,basis),solver)
    # action
    prog = Progress(length(stops);dt=0.5,desc="Solving $(name)...",barlen=10)
    for (T, plotted, recorded) ∈ stops
        while time.t[1] < T
            # adaptative dt
            dt = get_dt(dm,dg.prprt,time,T)
            # the gravity, ramped up over `ramp` after `t0`
            if isnothing(ramp) || time.t[1] - t0 > ramp
                g = gfull
            else
                g = get_g(dg.prprt; G = T2(9.81*(time.t[1] - t0)/ramp))
            end
            # mpm cycle
            ignite(dm,dg,db,solver)
            mapsto(dm,dg,db,g,dt,solver)
            if plastic
                elastoplast(dm,dg,db,dt,solver)
            else
                elasto(dm,dg,db,dt,solver)
            end
            # update sim parameters
            time.t[1],it = time.t[1]+dt,it+T1(1)
        end
        # plot, record (from the host problem, brought up to date)
        (plotted || recorded) && to_host!((mpts,mesh,basis),(dm,dg,db))
        plotted  && bake(mpts,mesh,time.t[1],solver)
        recorded && record!(mpts,mesh,time,solver; step=it)
        # update progress bar
        next!(prog;showvalues = get_vals(mesh,mpts,it))
    end
    to_host!((mpts,mesh,basis),(dm,dg,db))
    finish!(prog)
    return nothing
end

"""
    elastodynamic!(mpts, mesh, basis, time, solver)

The elastic stage: the explicit cycle (`explicit!`) until `time.te`, the gravity ramped up over `time.tg` from 0.
"""
function elastodynamic!(mpts::Point{T1,T2},mesh::Mesh{T1,T2},basis::Basis{T1,T2},time::Time{T1,T2},solver::Solver{T1,T2}) where {T1,T2}
    return explicit!(mpts,mesh,basis,time,solver; stop=time.te, plastic=false, ramp=time.tg, name="elastodynamic!")
end
"""
    elastoplastic!(mpts, mesh, basis, time, solver)

The plastic stage: the explicit cycle with the return map (`explicit!`) until `time.t[2]`, the gravity in full.
"""
function elastoplastic!(mpts::Point{T1,T2},mesh::Mesh{T1,T2},basis::Basis{T1,T2},time::Time{T1,T2},solver::Solver{T1,T2}) where {T1,T2}
    return explicit!(mpts,mesh,basis,time,solver; stop=time.t[2], plastic=true, name="elastoplastic!")
end
"""
    thermodynamic!(mpts::Point{T1,T2,D,CM},mesh::Mesh{T1,T2,D},basis::Basis{T1,T2,D},time::Time{T1,T2},instr::S) where {T1,T2,D,CM,S<:Solver{T1,T2,D}}

Run the explicit thermodynamic workflow for the given mesh, material points, constitutive model, and simulation configuration.

# Arguments
- `mpts::Point{T1,T2,D,CM}`: Material point data structure.
- `mesh::Mesh{T1,T2,D}`: Mesh data structure.
- `basis::Basis{T1,T2,D}`: Topology container linking `mesh` and `mpts`.
- `time::Time{T1,T2}`: Time stepping configuration.
- `instr::S`: Solver instance, explicit (`solution = "explicit"`), with matching `T1,T2,D`.

# Behavior
- Advances the simulation in time using an explicit MPM cycle with thermodynamic update.
- Plots and saves results at specified intervals.
- Displays a progress bar.

# Returns
- `nothing`
"""
function thermodynamic!(mpts::Point{T1,T2,D,CM},mesh::Mesh{T1,T2,D},basis::Basis{T1,T2,D},time::Time{T1,T2},instr::S) where {T1,T2,D,CM,S<:Solver{T1,T2,D}}
    explicit_only(instr, "thermodynamic!")
    host_only(instr, "thermodynamic!")
    it,stops = T1(0), checkpoints(time,instr,time.t[2])     # (t, plot, record): get.jl
    # action
    prog = Progress(length(stops);dt=0.5,desc="Solving thermodynamic!...",barlen=10)
    for (T, plotted, recorded) ∈ stops
        while time.t[1] < T
            # set clock on/off
            tic = time_ns()
            # adaptative dt & linear increase of gravity
            dt  = get_dt(mpts,mesh.prprt,time,T)
            # mpm cycle
            ignite(mpts,mesh,basis,instr)
            mapsto(mpts,mesh.t,basis,dt,instr)
            thermo(mpts,mesh.t,basis,instr)
            # update sim parameters
            time.t[1],it,toc = time.t[1]+dt,it+T1(1),(time_ns()-tic)
        end
        # plot, record
        plotted  && bake(mpts,mesh,time.t[1],instr)
        recorded && record!(mpts,mesh,time,instr; step=it)
        # update progress bar
        next!(prog;showvalues = get_vals(mesh,mpts,it))
    end
    finish!(prog)
    return nothing
end

# the workflows on a whole problem (`execute!(sim)`)
elastodynamic!(p::Problem) = elastodynamic!(p.mpts, p.mesh, p.basis, p.time, p.solver)
elastoplastic!(p::Problem) = elastoplastic!(p.mpts, p.mesh, p.basis, p.time, p.solver)
thermodynamic!(p::Problem) = thermodynamic!(p.mpts, p.mesh, p.basis, p.time, p.solver)
