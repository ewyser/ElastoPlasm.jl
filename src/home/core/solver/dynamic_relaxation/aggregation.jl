# Aggregation of the nodes on the body's boundary, for the dynamic relaxation (Coombs et al. 2025, CMAME
# 442:118012, §3.1; Sutcliffe et al. 2026, IJNME 127:e70384, §2.3 and Algorithm 2). A node attached only to
# elements on the boundary of the body ("small cuts") is no longer an unknown: its displacement is extrapolated with
# the linear element basis of an interior element, `{u} = [E]{uⁱⁿᵗ}` (Eqs 9, 11-13), the residual is aggregated
# by `[E]ᵀ` (Eq 10) and the fictitious mass becomes `[E]ᵀ[M̃][E]` (Eq 42), block-diagonal. Only for the bases on a
# linear grid (gimpm, smpm): `[E]` samples the linear element's basis at the node, and the unknowns must be nodal
# values, which B-spline coefficients are not. `stab.aggregate` switches it on; it replaces `stab.sfrac`.

"""
    occupied_elements(kind, mpts, mesh, basis) -> BitVector

The elements the material occupies (Coombs et al. 2025, §3.1, step (i)), by element index: for GIMP, every element
a point's domain overlaps, i.e. those whose nodes its basis reaches; for the standard basis, the element holding
each point. Other basis kinds throw an `ArgumentError`.
"""
function occupied_elements(kind::GimpBasis, mpts::Point{T1,T2,D}, mesh::Mesh{T1,T2,D}, basis::Basis{T1,T2,D}) where {T1,T2,D}
    nel = Tuple(Int.(mesh.prprt.nel[1:D]))
    occ = falses(nel...)
    for p ∈ 1:mpts.nmp
        ξ  = (mpts.x[p] .- mesh.x₀) ./ mesh.prprt.h
        λ  = mpts.ℓ[p] ./ mesh.prprt.h
        lo = ntuple(d -> clamp(floor(Int, ξ[d] - λ[d]) + 1, 1, nel[d]), D)
        hi = ntuple(d -> clamp(ceil(Int, ξ[d] + λ[d]), 1, nel[d]), D)
        occ[CartesianIndex(lo):CartesianIndex(hi)] .= true
    end
    return vec(occ)
end
function occupied_elements(kind::LinearBasis, mpts::Point{T1,T2,D}, mesh::Mesh{T1,T2,D}, basis::Basis{T1,T2,D}) where {T1,T2,D}
    occ = falses(mesh.prprt.nel[end])
    for p ∈ 1:mpts.nmp
        occ[basis.p2e[p]] = true
    end
    return occ
end
function occupied_elements(kind::AbstractBasisKind, mpts::Point, mesh::Mesh, basis::Basis)
    throw(ArgumentError("stab.aggregate needs a basis on a linear grid (gimpm, smpm), not $(nameof(typeof(kind)))"))
end

"""
    aggregation(mpts, mesh, basis) -> NamedTuple or nothing

The aggregated nodes and their extension (Coombs et al. 2025, §3.1): the occupied elements (`occupied_elements`);
the interior ones, none of whose faces borders an unoccupied element (the mesh's own sides do not count); the
aggregated nodes, those of occupied elements that belong to no interior element. Each boundary element is connected
to the first interior element across one of its faces, else to the interior element whose centre is closest; each
aggregated node takes the connected element of the first boundary element holding it, and its row of `[E]`: that
element's bilinear (trilinear) basis at the node, `Eᵦⱼ = Nⱼ(xᵦ)` (Sutcliffe et al. 2026, Eq 11), extrapolated.
`nothing`, with a warning, if no element is interior.

Returns `(; isagg, node, corner, w)`: a node mask, the aggregated nodes, and for each its connected element's
corner nodes and their weights.
"""
function aggregation(mpts::Point{T1,T2,D}, mesh::Mesh{T1,T2,D}, basis::Basis{T1,T2,D}) where {T1,T2,D}
    nel  = Tuple(Int.(mesh.prprt.nel[1:D]))
    nno  = Tuple(Int.(mesh.prprt.nno[1:D]))
    elem = CartesianIndices(nel)
    node = LinearIndices(nno)
    unit = ntuple(d -> CartesianIndex(ntuple(i -> Int(i == d), D)), D)
    occ  = occupied_elements(basis.kind, mpts, mesh, basis)
    function faces(e)
        f = CartesianIndex{D}[]
        for d ∈ 1:D
            e[d] > 1      && push!(f, e - unit[d])
            e[d] < nel[d] && push!(f, e + unit[d])
        end
        return f
    end
    corners(e) = vec([node[e + c - oneunit(e)] for c ∈ CartesianIndices(ntuple(_ -> 1:2, D))])
    lin      = LinearIndices(elem)
    interior = [occ[lin[e]] && all(occ[lin[f]] for f ∈ faces(e)) for e ∈ elem]
    inner    = findall(vec(interior))
    if isempty(inner)
        @warn "stab.aggregate: no interior element, nothing aggregated"
        return nothing
    end
    nn     = Int(mesh.prprt.nno[end])
    active = falses(nn)
    isint  = falses(nn)
    for e ∈ elem
        occ[lin[e]]  && (active[corners(e)] .= true)
        interior[e]  && (isint[corners(e)]  .= true)
    end
    isagg  = active .& .!isint
    centre = [SVector{D}(Tuple(elem[i])) .* mesh.prprt.h for i ∈ inner]
    con    = zeros(Int, nn)
    for e ∈ elem
        occ[lin[e]] && !interior[e] || continue
        any(isagg[n] && iszero(con[n]) for n ∈ corners(e)) || continue
        k = findfirst(f -> interior[f], faces(e))
        c = k === nothing ? inner[argmin([sum(abs2, SVector{D}(Tuple(e)) .* mesh.prprt.h - ci) for ci ∈ centre])] : lin[faces(e)[k]]
        for n ∈ corners(e)
            isagg[n] && iszero(con[n]) && (con[n] = c)
        end
    end
    nodes  = findall(isagg)
    corner = Vector{Vector{Int}}(undef, length(nodes))
    w      = Vector{Vector{T2}}(undef, length(nodes))
    for (i, b) ∈ enumerate(nodes)
        ce        = elem[con[b]]
        corner[i] = corners(ce)
        t         = (mesh.x[b] .- mesh.x[corner[i][1]]) ./ mesh.prprt.h
        w[i]      = [prod(o[d] == 1 ? one(T2) - t[d] : t[d] for d ∈ 1:D) for o ∈ CartesianIndices(ntuple(_ -> 1:2, D))][:]
    end
    return (; isagg, node=nodes, corner, w)
end

"""
    aggregated_mass(M̃, ag, free, fixed) -> NamedTuple

The aggregated fictitious mass `[M̃ᵃ] = [E]ᵀ[M̃][E]` (Sutcliffe et al. 2026, Eq 42), per axis over that axis'
unknowns (`free`, the aggregated nodes excluded), with its Cholesky factorization (in `Float64`). An aggregated
node fixed along an axis has no row there (fixed boundary conditions are kept out of `[E]`, §3.3). Returns `ag`
with `fixed`, `dofs`, `M` and `F` added.
"""
function aggregated_mass(M̃::Vector{T2}, ag::NamedTuple, free::AbstractMatrix{Bool}, fixed::AbstractMatrix{Bool}) where {T2}
    D    = size(free, 1)
    dofs = [findall(free[d,:]) for d ∈ 1:D]
    M    = map(1:D) do d
        pos = zeros(Int, length(M̃))
        pos[dofs[d]] .= eachindex(dofs[d])
        I, J, V = copy(dofs[d]), copy(dofs[d]), M̃[dofs[d]]
        I .= pos[I]; J .= pos[J]
        for (b, c, w) ∈ zip(ag.node, ag.corner, ag.w)
            fixed[d,b] && continue
            for j ∈ eachindex(c), k ∈ eachindex(c)
                (pos[c[j]] > 0 && pos[c[k]] > 0) || continue
                push!(I, pos[c[j]]); push!(J, pos[c[k]]); push!(V, M̃[b] * w[j] * w[k])
            end
        end
        sparse(I, J, V, length(dofs[d]), length(dofs[d]))
    end
    F = [cholesky(Symmetric(SparseMatrixCSC{Float64,Int}(m))) for m ∈ M]
    return (; ag..., fixed, dofs, M, F)
end

"""
    aggregate_residual(R, ag) -> Rᵃ

`{Rᵃ} = [E]ᵀ{R}` (Sutcliffe et al. 2026, Eq 10): each aggregated node's residual moved onto its connected element's
corners, weighted by its row of `[E]`. `R` itself without aggregation (`ag === nothing`).
"""
function aggregate_residual(R::AbstractMatrix, ::Nothing)
    return R
end
function aggregate_residual(R::AbstractMatrix, ag::NamedTuple)
    Rᵃ = copy(R)
    for (b, c, w) ∈ zip(ag.node, ag.corner, ag.w), d ∈ axes(R, 1)
        ag.fixed[d,b] && continue
        for j ∈ eachindex(c)
            Rᵃ[d,c[j]] += w[j] * R[d,b]
        end
    end
    return Rᵃ
end

"""
    extend!(u, ag)

`{u} = [E]{uⁱⁿᵗ}` (Sutcliffe et al. 2026, Eq 46): set each aggregated node's displacement from its connected
element's corners (zero along a fixed axis). Nothing to do without aggregation.
"""
function extend!(u::AbstractVector, ::Nothing)
    return u
end
function extend!(u::AbstractVector{SVector{D,T2}}, ag::NamedTuple) where {D,T2}
    for (b, c, w) ∈ zip(ag.node, ag.corner, ag.w)
        u[b] = SVector(ntuple(d -> ag.fixed[d,b] ? zero(T2) : sum(w[j] * u[c[j]][d] for j ∈ eachindex(c)), D))
    end
    return u
end

"""
    mass_solve(M̃, ag, b, free) -> x

`x = [M̃]⁻¹b` over the unknowns `free`, zero elsewhere: the diagonal fictitious mass without aggregation, the
aggregated one, `[M̃ᵃ]⁻¹` (Sutcliffe et al. 2026, Eqs 44, 47), with it.
"""
function mass_solve(M̃::Vector{T2}, ::Nothing, b::AbstractMatrix{T2}, free::AbstractMatrix{Bool}) where {T2}
    return [free[d,no] ? b[d,no] / M̃[no] : zero(T2) for d ∈ axes(b,1), no ∈ axes(b,2)]
end
function mass_solve(M̃::Vector{T2}, ag::NamedTuple, b::AbstractMatrix{T2}, free::AbstractMatrix{Bool}) where {T2}
    x = zeros(T2, size(b))
    for d ∈ axes(b,1)
        x[d,ag.dofs[d]] .= T2.(ag.F[d] \ Float64.(b[d,ag.dofs[d]]))
    end
    return x
end

"""
    mass_norm(M̃, ag, v, free) -> vᵀ[M̃]v

The fictitious mass' quadratic form over the unknowns `free`, the denominator of the damping factor (Sutcliffe et
al. 2026, Eq 40, and Eq 43 with aggregation).
"""
function mass_norm(M̃::Vector{T2}, ::Nothing, v::AbstractMatrix{T2}, free::AbstractMatrix{Bool}) where {T2}
    den = zero(T2)
    for no ∈ axes(free,2), d ∈ axes(free,1)
        free[d,no] || continue
        den += v[d,no]^2 * M̃[no]
    end
    return den
end
function mass_norm(M̃::Vector{T2}, ag::NamedTuple, v::AbstractMatrix{T2}, free::AbstractMatrix{Bool}) where {T2}
    return sum(dot(v[d,ag.dofs[d]], ag.M[d] * v[d,ag.dofs[d]]) for d ∈ axes(v,1))
end
