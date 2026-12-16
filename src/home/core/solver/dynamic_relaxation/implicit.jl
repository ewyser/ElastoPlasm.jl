# Implicit quasi-static MPM by dynamic relaxation (DR), after Sutcliffe, Coombs, Zhang, Duddu,
# Pretti & Augarde (2026), "A Matrix-Free, Scalable, and Robust Implicit Material Point
# Method", IJNME 127:e70384 — Algorithm 1, and Algorithm 2 with aggregation (`stab.aggregate`,
# `aggregation.jl`). Equation numbers below refer to that paper.

function init_implicit(instr::NamedTuple; implicit::Dict{Symbol,Cairn} = Dict{Symbol,Cairn}())
    backend = exec_backend(instr)   # the solver's device (backend.exec), CPU() for the host
    implicit[:mass_assembly!] = mass_assembly(backend)
    implicit[:kinematics!]    = dr_kinematics(backend)
    implicit[:fint!]          = dr_fint(backend)
    implicit[:update!]        = update(backend)
    return (; implicit...)
end

"""
    fictitious_mass(mpts, mesh, basis; ζM=2) -> Vector

Diagonal fictitious mass `M̃ᵥᵥ = ζ_M ΔT²/4 Σₚ (U_est/h)² M′ₚ Vₚ` (Eq 35, `ΔT = 1`), summed
over the material points whose support contains node `v`, with the Hencky P-wave modulus
`M′ₚ = exp(−ε_III)/det F · (K + 4G/3)` (Eqs 38, 50). Assembled at the start of the load step,
where `ΔF = I`, so `U_est = 1` (Eq 36). `ε_III` is the smallest principal logarithmic strain;
the stored strain is 3×3, so in 2D plane strain the out-of-plane strain takes part.
"""
function fictitious_mass(mpts::Point{T1,T2,D},mesh::Mesh{T1,T2,D},basis::Basis{T1,T2,D}; ζM::T2=T2(2.0)) where {T1,T2,D}
    h⁻² = inv(minimum(mesh.prprt.h))^2
    M̃   = zeros(T2, mesh.prprt.nno[end])
    for p ∈ 1:mpts.nmp
        ϵIII = minimum(eigen(mpts.s.ϵn[p]).values)
        cmp  = mpts.s.cmp[p]
        M′   = exp(-ϵIII) / mpts.J[p] * (cmp.Kc + T2(4.0/3.0)*cmp.Gc)
        for no ∈ basis.p2n[p]
            iszero(no) && continue
            M̃[no] += h⁻² * M′ * mpts.Ω[p]
        end
    end
    return ζM / T2(4.0) .* M̃
end

"""
    relax!(mpts, mesh, basis, g, instr; tol=1e-9, itmax=1_000_000, plastic=false, sf=nothing) -> Int

Solve one quasi-static load step (Algorithm 1) and return the number of DR iterations. The
nodal displacement increment `Δu` is the primary variable and is held in `mesh.s.v`. Each
iteration recomputes stress and out-of-balance force `−R = fᵉˣᵗ − fⁱⁿᵗ` from the current `Δu`,
picks the critical damping factor `α` (Eq 40), and advances the fictitious velocity and `Δu`
with the midpoint rule (Eqs 32-33, `ΔT = 1`; the denominator is `2 + αΔT`, as in Eq 44),
until `‖R‖/‖fᵉˣᵗ‖ < tol` over the free degrees of freedom. With `plastic=true` the stress
goes through `retmap!` after `elast!`, each iteration starting again from the load step's
converged plastic strain (the same `ϵpII[2] ← ϵpII[1]` seeding as the explicit path) — the
elastic strain itself is reset by `dr_kinematics` — so no plastic state carries from one
iteration to the next. With `instr.stab.aggregate` (Algorithm 2) the nodes on the body's boundary
are aggregated (`aggregation`): the unknowns are the other nodes' `Δu`, the residual is `[E]ᵀ{R}`
(Eq 10), the mass `[E]ᵀ[M̃][E]` (Eq 42), the damping Eq 43, the update Eqs 44-47.
"""
function relax!(mpts::Point{T1,T2,D},mesh::Mesh{T1,T2,D},basis::Basis{T1,T2,D},g::AbstractVector{T2},instr::S; tol::T2=T2(1e-9), itmax::Int=1_000_000, plastic::Bool=false, sf=nothing) where {T1,T2,D,S<:Solver{T1,T2,D}}
    bk = exec_backend(instr)
    # reset grid, lumped mass and external force fᵉˣᵗ = Σ S m g (Eq 22)
    fill!(mesh.s.m, T2(0.0))
    fill!(mesh.s.v, zero(eltype(mesh.s.v)))
    instr.cairn.implicit.mass_assembly!(mpts, mesh, basis; ndrange=mpts.nmp)
    sync(bk)
    M̃    = fictitious_mass(mpts,mesh,basis)
    free = .!mesh.s.bcs.status .& (M̃ .> T2(0.0))'
    # (if stab.sfrac > 0) fix ill-conditioned nodes: exclude them from the update, residual and damping
    sf === nothing || (free .&= .!inactive_nodes!(sf.inactive,sf.r,mpts,mesh,basis,sf.V,instr)')
    # (if stab.aggregate) aggregate the boundary nodes: no longer unknowns, extended from interior elements (Eqs 9-13, 42)
    ag   = instr.stab.aggregate ? aggregation(mpts,mesh,basis) : nothing
    if ag !== nothing
        free .&= .!ag.isagg'
        ag    = aggregated_mass(M̃, ag, free, mesh.s.bcs.status)
    end
    fᵉˣᵗ = g .* mesh.s.m'
    nfᵉˣᵗ = norm(fᵉˣᵗ)
    # midpoint starter v₋½ = −½ΔT M̃⁻¹ fᵉˣᵗ (Eq 47 with aggregation)
    v    = mass_solve(M̃, ag, -T2(0.5) .* aggregate_residual(fᵉˣᵗ, ag), free)
    oobf₀ = similar(mesh.s.oobf)
    α     = T2(0.0)
    ϵpIIₙ = [SVector{2,T2}(ϵ[1], ϵ[1]) for ϵ ∈ mpts.s.ϵpII]
    for it ∈ 0:itmax
        # stress and out-of-balance force for the current Δu
        fill!(mesh.s.oobf, T2(0.0))
        instr.cairn.implicit.kinematics!(mpts, mesh, basis; ndrange=mpts.nmp)
        sync(bk)
        instr.cairn.update.elast!(mpts; ndrange=mpts.nmp)
        sync(bk)
        if plastic
            copyto!(mpts.s.ϵpII, ϵpIIₙ)
            instr.cairn.update.retmap!(mpts, T2(instr.stab.eta_vp); ndrange=mpts.nmp)   # one load step is Δt = 1 s
            sync(bk)
        end
        instr.cairn.implicit.fint!(mpts, mesh, basis, g; ndrange=mpts.nmp)
        sync(bk)
        R = aggregate_residual(mesh.s.oobf, ag)
        r = sqrt(sum(abs2, R[free]))
        r / nfᵉˣᵗ < tol && return it
        isfinite(r) || error("relax!: the residual is not finite at iteration $it (the relaxation diverged)")
        # critical damping α = 2ω₀ from the Rayleigh quotient (Eqs 39-40, 43), fⁱⁿᵗᵢ − fⁱⁿᵗᵢ₋₁ = −(Rᵢ − Rᵢ₋₁)
        if it > 0
            num = T2(0.0)
            for no ∈ axes(free,2), d ∈ 1:D
                free[d,no] || continue
                num += v[d,no] * (oobf₀[d,no] - R[d,no])
            end
            den = mass_norm(M̃, ag, v, free)
            α   = num > T2(0.0) && den > T2(0.0) ? min(T2(2.0) * sqrt(num / den), T2(1.9)) : T2(0.0)
        end
        copyto!(oobf₀, R)
        # midpoint update of fictitious velocity (Eqs 32, 44) and displacement increment (Eqs 33, 45), extended (Eq 46)
        c₁, c₂ = (T2(2.0) - α) / (T2(2.0) + α), T2(2.0) / (T2(2.0) + α)
        v    .= c₁ .* v .+ mass_solve(M̃, ag, c₂ .* R, free)
        for no ∈ axes(free,2)
            Δu = MVector(mesh.s.v[no])
            for d ∈ 1:D
                free[d,no] || continue
                Δu[d] += v[d,no]
            end
            mesh.s.v[no] = SVector(Δu)
        end
        extend!(mesh.s.v, ag)
    end
    @warn "relax!: no convergence after $itmax iterations"
    return itmax
end
