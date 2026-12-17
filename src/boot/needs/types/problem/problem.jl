# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Problem: what is solved (a Case) and how (a Solver), built
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

export Problem

"""
    Problem(case, solver) -> Problem

What is solved and how, built: the material points `mpts`, the background `mesh`, the `basis` linking them
(connectivity, shape functions, transfer scheme), the `time` stages and the `solver` (configuration, run settings and
kernels). Workflows run on it (`elastodynamic!(problem)`), and a `Simulation` holds it, ready to run (`execute!`).

A problem is always built from a case and a solver: the case's continuum (EasyDraw's `case_continuum`, read with
`get_case_catalog()`) made discrete (`discretize`: the mesh over its domain with its boundary conditions, the material
points from its zones, models and random field, the basis) in the solver's precision and with the solver's basis, and
the time stages from the solver's run settings. The case is not kept: the built objects hold all it describes, and `setup` writes it as
TOML beside the `.jld2`. For a case solved as its settings say, `Problem(case, Solver(case))`.

# Fields
- `mpts::P`: the material points, a `Point`.
- `mesh::M`: the background grid, a `Mesh`.
- `basis::B`: the connectivity, shape functions and transfer scheme, a `Basis`.
- `time::Time{T1,T2}`: the time stages.
- `solver::S`: how it is solved, a `Solver`.

`T1`, `T2` and `D` are the index type, float type and dimension, shared by all its parts (the solver's); `P`, `M`, `B`
and `S` are the parts' types, those of what `Problem(case, solver)` builds.

# Throws
- `ArgumentError`: when the solver's dimension is not the case's.
"""
struct Problem{T1,T2,D,P,M,B,S}
    mpts   ::P
    mesh   ::M
    basis  ::B
    time   ::Time{T1,T2}
    solver ::S
end

function Problem(case::Case, solver::Solver{T1,T2,D}) where {T1,T2,D}
    L, nel = case.layout.L, case.layout.nel
    length(L) == D || throw(ArgumentError("a $(D)D solver cannot solve a $(length(L))D case: build one for it, Solver(case)"))
    ph     = case_physics(case)                               # checked, and its boundaries and random field
    C      = EasyDraw.case_continuum(case; catalog=get_case_catalog())
    d      = discretize(C; nel, ni=case.layout.ni, bcs=ph.bcs, basis=solver.basis, dtype=(T1, T2), grf=ph.grf)
    time   = setup_time(solver; te=solver.run.te, tg=solver.run.tg, tep=solver.run.tep)
    return Problem{T1,T2,D,typeof(d.mpts),typeof(d.mesh),typeof(d.basis),typeof(solver)}(d.mpts, d.mesh, d.basis, time, solver)
end
