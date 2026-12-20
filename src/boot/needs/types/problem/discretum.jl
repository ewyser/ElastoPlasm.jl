# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
# Discretum: a continuum made discrete for the material point method (`discretize`)
# ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------

export Discretum

"""
    Discretum{T1,T2,D,P,M,B}

A continuum (EasyDraw's `Continuum`) made discrete for ElastoPlasm's material point method (PFEMlasm's word for its
own): the material points, the background mesh and the basis linking them, with the time reached. Built by
`discretize`; what a run advances, period by period.

# Fields
- `mpts ::P`: the material points, a `Point`.
- `mesh ::M`: the background grid, a `Mesh`.
- `basis ::B`: the connectivity, shape functions and transfer scheme, a `Basis`.
- `t ::Float64`: the time reached [s], 0 when built.
- `period ::Int`: the periods of an evolution solved on it, 0 when built.

`T1`, `T2` and `D` are the index type, float type and dimension, shared by all its parts; `P`, `M` and `B` the parts'
types.

# Constructors
    Discretum(mpts, mesh, basis; t=0.0, period=0)

# Throws
- `ArgumentError`: parts of different index types, float types or dimensions.

See also `discretize`.
"""
mutable struct Discretum{T1,T2,D,P,M,B}
    mpts   ::P
    mesh   ::M
    basis  ::B
    t      ::Float64
    period ::Int
end
function Discretum(mpts::Point{T1,T2,D}, mesh::Mesh{T1,T2,D}, basis::Basis{T1,T2,D}; t::Real=0.0, period::Integer=0) where {T1,T2,D}
    return Discretum{T1,T2,D,typeof(mpts),typeof(mesh),typeof(basis)}(mpts, mesh, basis, Float64(t), Int(period))
end
function Discretum(mpts, mesh, basis; kwargs...)
    throw(ArgumentError("a Discretum's points, mesh and basis share their index type, float type and dimension"))
end
