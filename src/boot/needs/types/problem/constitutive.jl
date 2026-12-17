abstract type AbstractConstitutiveModel{T2,D} end

export DruckerPrager,VonMises,CappedDruckerPrager

"""
    DruckerPrager{T2,D} <: AbstractConstitutiveModel{T2,D}

A point's constants for the Drucker–Prager model (`material.plastic = "DP"`): its elastic moduli and yield surface,
fixed once built. The evolving plastic state (`Δλ`, `ϵpII`, `ϵpV`) is the solid phase's (`PointSolidPhase`).

# Fields
- `Gc::T2`, `Kc::T2`: the shear and bulk moduli [Pa]; the elastic laws apply them to the stress's pressure and
  deviator directly (`get_Del` builds the 6×6 Voigt stiffness when a matrix is needed).
- `Hp::T2`: the softening modulus [Pa]: the cohesion is `max(cᵣ, c₀ + Hp·ϵpII)`.
- `c₀::T2`, `cᵣ::T2`: the initial and residual cohesion [Pa].
- `ϕ₀::T2`: the friction angle [rad].

`T2` is the float type, `D` the dimension: in 2D the cone matches Mohr–Coulomb in plane strain, in 3D the inner cone.

The return map is `retmap`'s method for `Point`'s `CM <: DruckerPrager` and its strain type `ST`; the elastic law is
`Point`'s `EL`, not part of these constants.

# Constructors
    DruckerPrager{T2,D}(Gc, Kc, Hp, c₀, cᵣ, ϕ₀)

`setup_cmp` builds one per point.

See also: `VonMises`, `get_constitutive_laws`.
"""
struct DruckerPrager{T2,D} <: AbstractConstitutiveModel{T2,D}
    Gc ::T2
    Kc ::T2
    Hp ::T2
    c₀ ::T2
    cᵣ ::T2
    ϕ₀ ::T2
end

"""
    VonMises{T2,D} <: AbstractConstitutiveModel{T2,D}

A point's constants for the von Mises (J2) model (`material.plastic = "VM"`): `DruckerPrager`'s without the friction
angle, since the yield surface does not depend on the pressure.

# Fields
- `Gc::T2`, `Kc::T2`: the shear and bulk moduli [Pa].
- `Hp::T2`: the softening modulus [Pa]: the cohesion is `c = max(cᵣ, c₀ + Hp·ϵpII)`.
- `c₀::T2`, `cᵣ::T2`: the initial and residual cohesion [Pa], a √J₂ strength (`√J₂ ≤ c`, the shared description's
  meaning), so the yield radius is `√(2J₂) = κ = √2·c` (`vm_radius`). Until Phase 4 step 5 they were the radius itself
  (the Lode reading).

`T2` is the float type, `D` the dimension.

# Constructors
    VonMises{T2,D}(Gc, Kc, Hp, c₀, cᵣ)

`setup_cmp` builds one per point.

See also: `DruckerPrager`, `get_constitutive_laws`.
"""
struct VonMises{T2,D} <: AbstractConstitutiveModel{T2,D}
    Gc ::T2
    Kc ::T2
    Hp ::T2
    c₀ ::T2
    cᵣ ::T2
end

"""
    CappedDruckerPrager{T2,D} <: AbstractConstitutiveModel{T2,D}

A point's constants for the model of Popov, Berlie & Kaus (2025, *Geosci. Model Dev.* 18:7035,
`reference/library/articles/plasticity/return_mapping/popov-etal-2025-dilatant-visco-elasto-viscoplasticity.pdf`),
`material.plastic = "DPC"`: a Drucker–Prager cone fitted to Mohr–Coulomb, joined smoothly to a circular tensile cap,
and a flow potential built the same way (copied from PFEMlasm's `CappedDruckerPrager`). Surface and potential are
continuous and differentiable everywhere, so a trial stress has one return direction (`capped_return`), viscoplastic
with `stab.eta_vp` (their Perzyna model, Eq A17).

# Fields
- `Gc::T2`, `Kc::T2`: the shear and bulk moduli [Pa].
- `Hp::T2`: the softening modulus [Pa]: the Mohr–Coulomb cohesion is `max(cᵣ, c₀ + Hp·ϵpII)`, `ϵpII` at the step's
  start (applied between steps, as their Eq 24 is).
- `c₀::T2`, `cᵣ::T2`: the initial and residual Mohr–Coulomb cohesion [Pa].
- `ϕ₀::T2`: the friction angle [rad].
- `ψ₀::T2`: the dilation angle [rad]; `setup_cmp` sets 0, as `DruckerPrager`'s return assumes.
- `pT::T2`: the tensile strength as a pressure [Pa], ≤ 0 (pressure is positive in compression), `−sigt` of the case's
  material: the cap's tip, the most tensile mean stress. It must lie above the cone's apex, `pT > −c·cot φ` (`c` the
  smaller of `c₀`, `cᵣ`), for the cap to meet the cone.

`T2` is the float type, `D` the dimension.

# Constructors
    CappedDruckerPrager{T2,D}(Gc, Kc, Hp, c₀, cᵣ, ϕ₀, ψ₀, pT)

`setup_cmp` builds one per point.

# Throws
- `ArgumentError`: `pT > 0`, or `pT` at or beyond the cone's apex.

See also: `DruckerPrager`, `cap_geometry`, `capped_return`, `get_constitutive_laws`.
"""
struct CappedDruckerPrager{T2,D} <: AbstractConstitutiveModel{T2,D}
    Gc ::T2
    Kc ::T2
    Hp ::T2
    c₀ ::T2
    cᵣ ::T2
    ϕ₀ ::T2
    ψ₀ ::T2
    pT ::T2
    function CappedDruckerPrager{T2,D}(Gc, Kc, Hp, c₀, cᵣ, ϕ₀, ψ₀, pT) where {T2,D}
        if pT > 0
            throw(ArgumentError("CappedDruckerPrager: the tensile strength pT = $pT Pa must be ≤ 0 (a tension)"))
        end
        c = min(c₀, cᵣ)
        apex = -c * cos(ϕ₀) / sin(ϕ₀)
        if sin(ϕ₀) > 0 && pT ≤ apex
            throw(ArgumentError("CappedDruckerPrager: pT = $pT Pa lies at or beyond the cone's apex, −c·cot φ = $apex Pa " *
                                "(c = $c Pa): the tensile strength must be smaller"))
        end
        return new{T2,D}(Gc, Kc, Hp, c₀, cᵣ, ϕ₀, ψ₀, pT)
    end
end
