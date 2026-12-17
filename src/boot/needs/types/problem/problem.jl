# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Problem: a period being solved, the discretum's parts with the period's clock and solver
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

"""
    Problem{T1,T2,D,P,M,B,S}

A period being solved: the discretum's parts (`mpts`, `mesh`, `basis`, the same objects), the period's clock (`time`)
and a solver compiled for it (`solver`: the sequence's options, the period's solution, the kernels). `solve!` builds
one for each period (`period_problem`); the kernels, the output and the logs read it. Internal: a run is a `Discretum`
and a `Sequence` (`Run`).

# Fields
- `mpts::P`: the material points, a `Point`.
- `mesh::M`: the background grid, a `Mesh`.
- `basis::B`: the connectivity, shape functions and transfer scheme, a `Basis`.
- `time::Time{T1,T2}`: the period's clock.
- `solver::S`: the period's compiled `Solver`.

`T1`, `T2` and `D` are the index type, float type and dimension, shared by all its parts; `P`, `M`, `B` and `S` are
the parts' types.
"""
struct Problem{T1,T2,D,P,M,B,S}
    mpts   ::P
    mesh   ::M
    basis  ::B
    time   ::Time{T1,T2}
    solver ::S
end
