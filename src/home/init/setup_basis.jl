
"""
    setup_basis(mesh, mpts, basis) -> Basis
    setup_basis(mesh, mpts, solver) -> Basis

The connectivity and shape-function state linking `mesh` and `mpts`, from the options `basis` (a `get_default().basis`
section; the solver's in the second form): the basis kind (`basis.which`, GIMP's `basis.domain`) and transfer scheme
(`basis.trsfr`), element-to-node (`e2n`)
connectivity, the nodes' boundary layers (`type`), and the per-point
node and element indices (`p2n`, `p2e`) and shape values (`N`, `∂N`), zero here and filled every
step by the `p2e2n` and `shpfun!` kernels.
"""
function setup_basis(mesh::Mesh{T1,T2,D}, mpts::Point{T1,T2,D}, solver::S) where {T1,T2,D,S<:Solver{T1,T2,D}}
    return setup_basis(mesh, mpts, solver.basis)
end
function setup_basis(mesh::Mesh{T1,T2,D}, mpts::Point{T1,T2,D}, options::NamedTuple) where {T1,T2,D}
    nel, nno = collect(mesh.prprt.nel), collect(mesh.prprt.nno)
    kind     = get_basis(options.which, T1, D; domain=options.domain)
    NN       = prod(length.(kind.stencils))
    e2n_data = get_element_to_nodes(nel, nno, kind.stencils)
    nmp      = mpts.nmp
    transfer = get_transfer(options.trsfr, T2, D, nmp)
    return Basis{T1,T2,D,NN}(
        kind,
        transfer,
        e2n_data,
        [zero(SVector{NN,T1}) for _ in 1:nmp]  , # p2n
        T1.(zeros(Int,nmp))                    , # p2e
        T1.(get_node_type(T1(D),nno))          , # type
        zeros(T2,NN,nmp)                       , # N
        zeros(T2,NN,D,nmp)                     , # ∂N
    )
end
