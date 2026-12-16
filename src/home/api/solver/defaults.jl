export get_default

"""
    get_default() -> NamedTuple

Return default configuration values for the solver.

# Returns
- `NamedTuple`: Default configuration values for simulation, including precision, basis, deformation framework, mapping scheme, locking mitigation, random field generator, plasticity, non-local regularization, plotting options, and performance mode.

# Example
```julia
cfg = get_default()
println(cfg.basis.which)  # prints the default basis type
```

# Configuration Keys
- `:dtype`    — Arithmetic precision (e.g., 64 for Float64)
- `:basis`    — Shape function type/options, and the P2G/G2P transfer scheme and its blend knob, and GIMP's particle-domain update (`domain`)
- `:stab`     — Numerical stabilization (F-bar locking correction, damping, MUSL reprojection, the small-cut treatments of
  dynamic relaxation, viscoplastic regularization `eta_vp`)
- `:bcs`      — Boundary condition settings
- `:grf`     — Gaussian Random Field generator options
- `:material` — Plastic constitutive model (`plastic`) and strain formulation/elastic
  law (`elastic ∈ {"hypoelastic","hencky","improved_hencky"}`) — `"hypoelastic"` alone implies
  the infinitesimal-strain/Jaumann-Cauchy formulation; `"hencky"`/`"improved_hencky"`
  both imply finite/logarithmic strain and differ only in the volumetric elastic law.
  `Point`'s `ST`/`EL` type parameters are both derived from this single key in
  `build_solid_phase` — there is no separate strain-formulation config key.
- `:nonloc`  — Non-local regularization options
- `:plot`    — Plotting options
"""
function get_default()
    default = (;
        solution = "explicit",
        dtype = (;
            T0 = (Int64,Float64),
            bits = Int64(64),
            precision = "64-bit precision (or double precision)"
        ),
        basis = (;
            which = "bsmpm",
            trsfr = "std",
            C_pf = 1.0,
            domain = "stretch",
        ),
        stab     = (;
            locking = true,
            damping = 0.1,
            musl = true,
            sfrac = 0.003,  # dynamic relaxation only: fix nodes whose relative solid fraction is below this (0 = off), see sfrac.jl
            aggregate = false,  # dynamic relaxation only: aggregate boundary nodes (gimpm, smpm; replaces sfrac), see aggregation.jl
            eta_vp = 0.0,  # viscoplastic regularization viscosity η_vp [Pa·s], Perzyna (Popov et al. 2025): overstress η_vp·Δλ/Δt, Δt the time step or one load step (1 s); 0 = rate-independent
        ),
        bcs   = (;
            dirichlet = [
                :roller :roller;
                :roller :roller;
                :roller :roller], # for 2d, this translates to [lower_x upper_x;lower_y upper_y]
        ),
        grf   = (;
            status = false,
            covariance = "gaussian",
            param = (;
                σ  = 5.0e3,
                Iₓ= [2.5,2.5,2.5],
                Nₕ = 5000,
                kₘ = 100,
            ),
        ),
        material = (;
            plastic = "DP",
            elastic = "hencky",
        ),
        nonloc = (;
            status=true,
            ls=0.5,
        ),
        plot  = (;
            status = true,
            freq   = 1.0,
            dpi    = 500,
            what   = ["p"],                    # plottable quantities, by key (`quantities()`)
        ),
        output = (;                          # HDF5 time series beside the .jld2 (output.jl)
            status = false,
            every  = 1.0,                    # [s] between frames of the explicit workflows
            what   = (;                      # fields to record, by object and phase (`quantities()`)
                point = (; base=["x", "J"], solid=["u", "v", "p", "dev", "epII"], fluid=String[], thermal=String[]),
                mesh  = (; solid=String[], thermal=String[]),
            ),
        ),
        backend = (;
            select="host",
        ),
    )
    return default
end
