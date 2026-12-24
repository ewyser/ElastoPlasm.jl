export Sequence

"""
    Sequence

How a case's periods are solved: the periods (EasyDraw's shared description, `case_evolution`), the load steps of each
equilibrium, and the numerical options every period is solved with. Built by `sequence(case)`; run on a `Discretum` by
`solve!`, which compiles a solver for each period (dynamic relaxation for an equilibrium, the explicit solver for a
dynamic period).

# Fields
- `periods ::Vector{EasyDraw.Period}`: the periods, in order.
- `load_steps ::Vector{Int}`: each period's load steps (`evolution.load_steps`), read for an equilibrium only.
- `options ::NamedTuple`: the numerical options (`get_default()`'s sections, merged), without the solution, which
  follows each period.

# Constructors
    Sequence(periods, load_steps, options)

# Throws
- `ArgumentError`: when the periods and load steps differ in number, or a load step count is below 1.

See also `sequence`, `solve!`, `discretize`.
"""
struct Sequence
    periods    ::Vector{EasyDraw.Period}
    load_steps ::Vector{Int}
    options    ::NamedTuple
    function Sequence(periods, load_steps, options::NamedTuple)
        length(periods) == length(load_steps) ||
            throw(ArgumentError("Sequence: $(length(periods)) periods and $(length(load_steps)) load step counts"))
        all(≥(1), load_steps) || throw(ArgumentError("Sequence: load steps must be ≥ 1"))
        return new(collect(EasyDraw.Period, periods), collect(Int, load_steps), options)
    end
end
