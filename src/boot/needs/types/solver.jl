# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Solver: how a case is solved
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

export Solver

"""
    Solver{T1,T2,D,…}

A period's compiled solver: the numerical options, the period's settings (`run`) and the kernels built on them, for a
discretum's types and dimension. `solve!` compiles one per period from a `Sequence` (`period_problem`); `Solver(; dim, …)`
builds one in code, for the kernels alone.

# Fields
- `solution::String`: the method, `"explicit"` (a dynamic period: `explicit!`, `thermodynamic!`, which refuse another,
  `explicit_only`) or `"implicit"` (an equilibrium, by dynamic relaxation: `elastoquasistatic!`).
- `dtype::NamedTuple`: the precision, `(; precision, T0, bits)`: `T0 = (T1, T2)`.
- `basis::NamedTuple`: the basis and transfer scheme, `(; which, trsfr, C_pf, domain)`.
- `stab::NamedTuple`: stabilisation and regularisation, `(; locking, damping, musl, sfrac, aggregate, eta_vp)`.
- `plot::NamedTuple`: live plots, `(; status, freq, dpi, what)`.
- `output::NamedTuple`: the HDF5 output, `(; status, every, what)`.
- `backend::NamedTuple`: where the kernels run, `(; select, exec)`: `exec` is the UnifiedBackend `Platform` selected.
- `run::NamedTuple`: the period, in the run settings' terms, `(; te, tg, tep, workflow, lstps)` (`solver_run`); read
  by the logs.
- `cairn::NamedTuple`: the kernels, `(; ignite, mapsto, update, implicit)`.

`T1` and `T2` are the index and float types (`dtype.T0`), `D` the dimension; the other parameters are the fields'
types.

# Constructors
    Solver(; dim=2, sections…)

`get_default()` with `sections` merged over it, ending with `build_solver`, as `solve!`'s solvers do.

# Throws
- `ArgumentError`: for physics among the options (`material`, `grf`, `bcs`: a case's), an unknown or invalid option,
  an unknown solution.

See also: `get_default`, `get_option`, `solve!`.
"""
struct Solver{T1,T2,D,DT,BA,SB,PT,OT,BK,RN,CN}
    solution ::String
    dtype    ::DT
    basis    ::BA
    stab     ::SB
    plot     ::PT
    output   ::OT
    backend  ::BK
    run      ::RN
    cairn    ::CN
end
function Solver{T1,T2,D}(solution::String,dtype::DT,basis::BA,stab::SB,plot::PT,output::OT,backend::BK,run::RN,cairn::CN) where {T1,T2,D,DT,BA,SB,PT,OT,BK,RN,CN}
    return Solver{T1,T2,D,DT,BA,SB,PT,OT,BK,RN,CN}(solution,dtype,basis,stab,plot,output,backend,run,cairn)
end
