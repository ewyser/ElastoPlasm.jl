function init_update(instr::NamedTuple; update::Dict{Symbol,Cairn} = Dict{Symbol,Cairn}())
    backend = exec_backend(instr)   # the solver's device (backend.exec), CPU() for the host
    update[:deform!] = deform(backend)
    
    update[:heat!] = heatflux(backend)
    if instr[:stab][:locking]
        update[:ΔJn!] = ΔJn(backend)
        update[:ΔJp!] = ΔJp(backend)
    end
    
    update[:elast!] = elast(backend)


    # dispatch resolves at kernel launch from Point's CM (DruckerPrager/VonMises) and ST
    # (LogarithmicStrain/InfinitesimalStrain) type parameters — see DP.jl's `retmap`
    # docstring. Unrecognized `material.plastic` strings now fail fast in `setup_cmp`
    # (setup time), not here.
    update[:retmap!] = retmap(backend)

    # update mp's coordinates
    update[:coords!] = coord(backend)
    
    return (;update...)
end

function elasto(mpts::Point{T1,T2},mesh::Mesh{T1,T2},basis::Basis{T1,T2},dt::T2,solver::Solver{T1,T2}) where {T1,T2}
    bk = exec_backend(solver)
    # update {logarithmic|infinitesimal} strains
    solver.cairn.update.deform!(mpts, mesh, basis, dt; ndrange=mpts.nmp)
    sync(bk)
    # volumetric locking correction
    if solver.stab.locking
        # init mesh quantities to zero
        fill!(mesh.ΔJ,T2(0.0))
        # calculate dimensional cst.
        dim = T2(1.0/(length(mesh.prprt.nel)-1))
        # mapping to mesh
        solver.cairn.update.ΔJn!(mpts, mesh, basis; ndrange=mpts.nmp)
        sync(bk)
        # compute determinant Jbar
        solver.cairn.update.ΔJp!(mpts, mesh, basis, dim; ndrange=mpts.nmp)
        sync(bk)
    end
    # update {kirchoff|cauchy} stresses
    solver.cairn.update.elast!(mpts; ndrange=mpts.nmp)
    sync(bk)
    # update mp's coordinates
    solver.cairn.update.coords!(mpts, mesh; ndrange=mpts.nmp)
    sync(bk)
    return nothing
end

function elastoplast(mpts::Point{T1,T2},mesh::Mesh{T1,T2},basis::Basis{T1,T2},dt::T2,solver::Solver{T1,T2}) where {T1,T2}
    bk = exec_backend(solver)
    # update {logarithmic|infinitesimal} strains
    solver.cairn.update.deform!(mpts, mesh, basis, dt; ndrange=mpts.nmp)
    sync(bk)
    # volumetric locking correction
    if solver.stab.locking
        # init mesh quantities to zero
        fill!(mesh.ΔJ,T2(0.0))
        # calculate dimensional cst.
        dim = T2(1.0/(length(mesh.prprt.nel)-1))
        # mapping to mesh
        solver.cairn.update.ΔJn!(mpts, mesh, basis; ndrange=mpts.nmp)
        sync(bk)
        # compute determinant Jbar
        solver.cairn.update.ΔJp!(mpts, mesh, basis, dim; ndrange=mpts.nmp)
        sync(bk)
    end
    # update {kirchoff|cauchy} stresses
    solver.cairn.update.elast!(mpts; ndrange=mpts.nmp)
    sync(bk)
    # plastic corrector
    # the step's starting plastic strain, which the return maps soften from (ϵpII[2]) while they increment ϵpII[1]
    map!(e -> SVector{2,T2}(e[1], e[1]), mpts.s.ϵpII, mpts.s.ϵpII)   # element-wise: any device
    # plastic return-mapping dispatcher
    # (stab.eta_vp > 0) viscoplastic regularization, overstress η_vp·Δλ/Δt (Popov et al. 2025)
    solver.cairn.update.retmap!(mpts, T2(solver.stab.eta_vp)/dt; ndrange=mpts.nmp)
    sync(bk)
    # update mp's coordinates
    solver.cairn.update.coords!(mpts, mesh; ndrange=mpts.nmp)
    sync(bk)
    return nothing
end

function thermo(mpts::Point{T1,T2},mesh::MeshThermalPhase{T1,T2},basis::Basis{T1,T2},solver::Solver{T1,T2}) where {T1,T2}
    bk = exec_backend(solver)
    # update temperature
    solver.cairn.update.heat!(mpts, mesh, basis; ndrange=mpts.nmp)
    sync(bk)
    return nothing
end

