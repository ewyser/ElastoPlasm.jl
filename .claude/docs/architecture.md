## Core types

What is solved is a `Case` (EasyDraw's: a layout with its settings, read as the shared description's `Continuum` and
`Evolution`); ElastoPlasm makes it discrete (`discretize` → `Discretum`), reads its periods and numerics (`sequence` →
`Sequence`) and runs them (`solve!`), a solver compiled per period. A `Run` bundles the two with a folder: what a
`.jld2` holds. Phase 4 of `feat-continuum` (after PFEMlasm's API) replaced `Solver(case)`, `Problem(case, solver)`,
`Simulation` and `execute!`. After setup the points' own types carry the physics (`laws(mpts)`).

```
EasyDraw: what a model is, for any method; plain data, what a file holds
  Case(layout, settings)   Layout: L, nel, ni, zones (name + shape)   Settings: zones, defaults, sides, options,
                                                                                sequence (periods), run (folder)
  case_continuum(case; catalog) → Continuum (Space, Material: a Model per zone, Fields: T0, v0, …)
  case_evolution(case; catalog) → Evolution (Periods: equilibrium or duration, inertia, plastic, Ramp; Conditions)
                                   │                                         │
ElastoPlasm: how it is solved      ▼                                         ▼
  discretize(case | C; nel, ni, bcs, basis, dtype, grf)          sequence(case | periods; load_steps, overrides…)
  ┌─ Discretum{T1,T2,D,P,M,B} (mutable) ───────────┐               ┌─ Sequence ──────────────────────────────────┐
  │ mpts  ::Point    from the zones' models, grf   │               │ periods    ::Vector{Period}  case_evolution │
  │ mesh  ::Mesh     from L, nel, bcs              │               │ load_steps ::Vector{Int}     per period     │
  │ basis ::Basis    from mpts, mesh, basis opts   │               │ options    ::NamedTuple      get_default()  │
  │ t      ::Float64 time reached                  │               │                     + case's + overrides    │
  │ period ::Int     periods done                  │               └─────────────────────────────────────────────┘
  └────────────────────────────────────────────────┘
                     │ solve!(D, S; folder, output, append): for each period after D.period
                     ▼
        period_problem(D, S, k, kind) → Problem (internal): D's parts, the period's Time (clock, ramp) and a Solver
        compiled for D's T1, T2, D (build_solver: options + kernels `cairn`, solution per period)
          :static   equilibrium            → elastoquasistatic!  (dynamic relaxation, load steps; D.t unchanged)
          :dynamic  duration with inertia  → explicit!           (CFL steps, gravity ramped or full; D.t += duration)
          :thermal  only T evolves         → thermodynamic!
  ┌─ Run{T1,T2,D,DT}: what a .jld2 holds ──────────┐
  │ discretum ::Discretum, sequence ::Sequence     │  setup(case; folder, overrides…) → <folder>/<name>_run.jld2,
  │ folder    ::String                             │    <name>_case.toml beside it;  solve!(file) runs / resumes it
  └────────────────────────────────────────────────┘
```

Until `refactor-case-in-easydraw` ElastoPlasm had its own `Case` (the layout and settings with their typed reading as
fields, `case.material`, `case.bcs`, …, and a keyword constructor `Case(; L, nel, …)`); the user asked for "Case,
Layout and Setting [to] belong to EasyDraw, whereas Problem is from ElastoPlasm", towards one goal: "make things
independent of each other wherever possible". Until `refactor-solver-split` the solver held its case (`solver.case`) and copies of the case's laws, random field and
boundaries, and `Problem(solver)` built from it; the user chose the other direction ("Problem unifies what and how").
Every type's docstring lists its fields (`# Fields`), in the house layout of `conventions.md`.

- `Mesh{T1,T2,D}` — Eulerian background grid. Carries no connectivity (`e2n` lives
  on `Basis`).
- **Host or device arrays: the containers' array types are type parameters.** `Point`, `PointSolidPhase`, `Mesh`,
  `MeshSolidPhase`, the thermal phases, `Basis` and `ApicTransfer` take one parameter per distinct array type (`V`, `VV`,
  `VM`, …), appended after the parameters code dispatches on, so `Point{T1,T2,D,CM,ST,EL}`, `Mesh{T1,T2,D}`,
  `Basis{T1,T2,D,NN,K,TR}` still match every version and field syntax is unchanged. These parameters are unbounded:
  bounds such as `V<:AbstractVector{T2}` refer to the other parameters and made subtype checks, hence compilation,
  about three times slower (a first problem built 10 → 34 s, `test_case` 43 s → 9 min); partial constructors
  (`Mesh{T1,T2,D}(…)`, `Basis{T1,T2,D,NN}(…)`, …) take the arrays' types from the arguments. Each container's
  `Adapt.adapt_structure` rebuilds it through `adapt_fields` (`boot/needs/utils.jl`), keeping plain-bits fields, so
  `adapt(backend, mpts)` holds that backend's arrays and `adapt(Array, ·)` brings them back with the same type.
  `MeshProperties{T1,T2,D,N,M}` is a plain value (static vectors), read alike on the host and in kernels; `mpts.f`/`t`
  and `mesh.t` are `Nothing` or the phase through parameters, not `Union` fields. The CPU code is unchanged (bit-identical, single thread).
- `Point{T1,T2,D,CM<:AbstractConstitutiveModel,ST<:AbstractStrain,EL<:AbstractElasticLaw,L,…}`
  — material points (Lagrangian). Every parameter up to `EL` is a real dispatch axis; `L == D*D`
  only exists to keep the `D×D` kinematic fields (`SMatrix{D,D,T2,L}`: `F`, `ΔF`, `∇v`, ...)
  concrete, since Julia can't compute `D*D` in a field type —
  kernels never dispatch on it and recover a field's type via `eltype`. `ST` is the typed
  strain storage on `mpts.s` (see "Typed strain/stress tensor storage" in `planned-improvements.md`);
  `mpts.s.σᵢ[p]` returns a `CauchyStress`, **not** an `SVector` — read it with
  `get_tensor(...)`, or its `.p`/`.dev` split. Stress and strain are full 3D
  tensors in every dimension (plane strain in 2D), stored as pressure/volumetric plus a trace-free
  Voigt deviator, while kinematic fields (`F`, `ΔF`, `∇v`, `ω`) stay `D×D`; see
  "Typed strain/stress tensor storage" in `planned-improvements.md`. Carries no `NN` or
  connectivity (those live on `Basis`).
  `mpts.x :: Vector{SVector{D,T2}}` — NOT a matrix; index with `getindex.(x, i)` or
  iterate, never `x[i, :]`. `mpts.s.m` is the constant solid mass `(1−n₀)ρ₀Ω₀`, set once
  at setup; kernels read it instead of recomputing `ρ·Ω`, which `deform!` keeps equal to it
  (a future fluid phase needs its own, separately evolving mass). `mpts.s.cmp::Vector{CM}` is the per-particle
  constitutive-model bundle (moduli and plastic constants only; the elastic laws use `Kc`/`Gc`
  directly; `get_Del(cmp)` in `elasticity.jl` builds the Voigt stiffness when a matrix is needed) (see "Typed constitutive-model abstraction" in
  `planned-improvements.md`). `CM` resolves to `DruckerPrager`, `VonMises` or `CappedDruckerPrager` depending
  on `material.plastic` (see "DP/J2 retmap kernel unification"). `ST` (`LogarithmicStrain`/
  `InfinitesimalStrain`) and `EL<:AbstractElasticLaw` (`HenckySolid`/`ImprovedHenckySolid`/
  `HypoelasticSolid`, the elastic-law tag `elast.jl` and `get_dt`'s `_Ktan` dispatch on) are both
  picked together from `material.elastic` by `build_solid_phase`.
- `Solver{T1,T2,D,…}` (`src/boot/needs/types/solver.jl`) — a compiled solver, internal since Phase 4: `solve!` builds
  one per period (`build_solver`) from the sequence's options for the discretum's `T1`, `T2`, `D`, its `solution`
  `"implicit"` for an equilibrium, else `"explicit"` (the explicit loop checks it, `explicit_only`). Fields: the
  numerical option sections and the kernels (`cairn`). `Solver(; dim, sections…)` (`src/home/api/solver/build.jl`)
  still builds one in code (tests, benchmarks); it refuses physics (`refuse_physics`). Not saved: a `Run` stores the
  options, the kernels and device are compiled on the machine that solves it.
- `Problem{T1,T2,D,P,M,B,S}` (`src/boot/needs/types/problem/problem.jl`) — internal: one period's bundle, `mpts`,
  `mesh`, `basis` (the discretum's), `time` (`Time{T1,T2}`: the period's clock `t = [t₀, t₀ + duration]` and gravity
  `ramp`) and `solver`, built by `period_problem(D, S, k, kind)`; what the period functions run on. Until Phase 4 step
  4d it was the user's run object, `Problem(case, solver)`, run by a `Simulation`.
- `Discretum{T1,T2,D,P,M,B}` (`src/boot/needs/types/problem/discretum.jl`) — a continuum made discrete: `mpts`, `mesh`,
  `basis`, the time reached `t` and the periods done `period` (both 0 when built; mutable, advanced by `solve!`).
  Built by `discretize(C; nel, ni, bcs, basis, dtype, grf)` from EasyDraw's `Continuum`, no solver involved
  (`setup_mesh(L, nel, bcs, T1, T2)`, `setup_basis(mesh, mpts, basis)`); `discretize(case; overrides…)` reads a case's
  grid and numerics.
- `Sequence` (`src/boot/needs/types/problem/sequence.jl`) — how the periods are solved: `periods` (EasyDraw's
  `Period`s), `load_steps` (one per period, read for equilibria) and `options` (the numerical sections, `solver_instr`).
  Built by `sequence(case; overrides…)` or `sequence(periods; load_steps, overrides…)`; refuses what ElastoPlasm cannot
  run (`period_kind`, `checked`).
- `Run{T1,T2,D,DT}` (`src/boot/needs/types/problem/run.jl`) — a discretum and its sequence in a folder (absolute; a name
  given is under `dump/`): what a `.jld2` holds (`save_run`/`load_run`, `src/home/api/io/run.jl`). `setup(case;
  folder=case_folder(case), overrides…)` builds, logs and saves one, writing beside it the case as solved
  (`save_case(file, case, S)`: its numerical options that differ from `get_default()` and its periods, so
  `sequence(load_case(file))` is the same sequence); `solve!(file)` runs it period by period, saving after each.
- `Case` (EasyDraw's, `lib/EasyDraw/src/case.jl`, imported and re-exported) — what is solved: a `Layout`, the
  geometry (`case.layout`: domain, grid, zones, each a name and a shape `Polygon`/`Block`/`Ball`/`Region`), and its
  `Settings`, the values (`case.settings`: zones' values by name, defaults, sides, options, run), its own copies,
  checked against each other (`check_settings`); EasyDraw gives the values no meaning. Its file is
  `save_case`/`load_case` (EasyDraw's; geometry and settings may also be separate files, `load_case(geometry,
  settings)`; a file with top-level tables a case file does not have, such as ElastoPlasm's older `bcs`/`material`/
  `solver`, is refused). **ElastoPlasm reads it** (`src/boot/needs/types/problem/case.jl`): `case_physics(case)`, the
  typed reading of its physics, checked, from the keys of EasyDraw's shared description (`get_shared_keys()`,
  `shared_options`, since Phase 4 step 2) under ElastoPlasm's names (`material`: `get_material()` with the defaults;
  `properties`: each zone's constants by name, against `get_zone_properties()`; `bcs`: the sides, `side_axes`; `laws`:
  `(; elastic, plastic)`, `material.mechanical.law`/`.model` over `get_default()`'s; `grf`, likewise; `thermal`; it checks the numerical options and
  run settings too); `case_settings(; properties, material, bcs, solver, thermal, run)`,
  settings written in ElastoPlasm's terms (`Case(Layout(…), case_settings(…))`, what `Case(; …)` was); `case_folder(case)`
  (the run settings' `folder`, else the layout's file's folder, else `get_run().folder`); `case_points`, its
  `PointData`, the explicit per-point contract `setup_mpts` reads; `save_case(file, case, solver)`, a method of
  EasyDraw's. 2D or 3D (no extruded form: x–z shapes extend along y). The drawing window (EasyDraw's) edits it. See
  "Describing a case" and "Drawing a case" in `operations.md`.
- **The constitutive laws, by name and by type.** `get_constitutive_laws()` (`lagrangian.jl`, shaped like the `material` section) maps the option
  values (`"hencky"`, `"improved_hencky"`, `"hypoelastic"`; `"DP"`, `"VM"`) to the points' types (`ST`/`EL`; `CM`):
  `build_solid_phase`/`setup_cmp` read them one way (`table_value`), `laws(mpts)` the other, and `get_option`'s lists
  derive from them. After setup nothing reads the laws from the solver or the case: the run-time readers (the `σᵢ!`
  skip for hypoelastic in `mapsto`, plot file names, logs, HDF5 attributes, the initial plot, `sfrac.jl`) use
  `laws(mpts)`, and `init_mapsto` registers `σᵢ!` always.
- `Basis{T1,T2,D,NN,K<:AbstractBasisKind,TR<:AbstractTransfer}`
  (`src/boot/needs/types/basis/basis.jl`) — independent struct owning ALL
  mesh/point connectivity (`e2n`, `p2n`, `p2e`; an element-to-element `e2e`, the non-local regularization's
  neighbour search, was removed with it: "Capped Drucker–Prager and viscoplasticity on the slump" in `planned-improvements.md`), plus `kind::K`
  (dispatches shape-function evaluation, `eval_basis`/`shpfun!`), `transfer::TR`
  (dispatches P2G/G2P transfer-scheme kernels, `p2n!`/`Bij` — see "Transfer scheme
  dispatch" below), `NN` (nodes per element — only known once mesh+basis kind are fixed,
  hence its own type param), `type` (per-axis node boundary-layer classification,
  `BSplineBasis`-specific), and the shape-function cache `N`/`∂N` (see below).
- Construction order is always **mesh → material points → basis** (basis depends on
  both). Function argument order is always **`(mpts, mesh, basis, ...)`**.
- Shape-function evaluation is `eval_basis(mpts, mesh, basis, ip, nn)`. Concrete kinds
  live in `basis/{bsmpm,gimpm,smpm,mlsmpm}.jl`, each defining its own
  `stencils::NTuple{D,UnitRange{T}}` field on the kind struct.
- **Shape values/gradients are cached, not recomputed per call site.** `Basis.N` /
  `Basis.∂N` (plain `Matrix{T2}` / `Array{T2,3}`, sized `(NN,nmp)` / `(NN,D,nmp)` — see
  `gotchas.md` for why not `Vector{SVector}`/`Vector{SMatrix}`)
  are populated once per particle per timestep by the `shpfun!` ignite kernel
  (`src/home/core/common/shpfun.jl`). Every P2G/G2P/update kernel reads `basis.N[nn,p]` /
  `∂Nrow(basis.∂N,nn,p,Val(D))` (a small helper in `basis.jl` extracting a gradient row
  via a `Val`-unrolled `ntuple`, since `M[nn,:]` on an `SMatrix` allocates for a runtime
  `nn`) instead of calling `eval_basis` inline. `dynamic_relaxation` does the same: its
  shape functions are cached by `ignite` once per load step, which is valid because
  particles only move after the step has converged.
- `MLSBasis` (`basis/mlsmpm.jl`) is a fourth kind implementing structured-grid Moving
  Least Squares shape functions (Cao et al. 2025, *Comput. Mech.* 75:655–678, §2.3.1 —
  only the structured-grid case). Needs no boundary node-type correction (`basis.type`)
  — a per-particle moment-matrix projection restores partition-of-unity everywhere on
  its own — but needs a once-per-particle `(D+1)×(D+1)` matrix build+inversion, which is
  why the `shpfun!` caching above exists. `basis.which` and `basis.trsfr` are fully
  orthogonal — any basis kind pairs with any transfer scheme, including `mlsmpm`+`std`.

**Transfer scheme dispatch via `Basis`'s `TR` type parameter.** `p2n!` (P2G projection)
and `Bij` (APIC's affine-velocity update) are dispatched on `Basis`'s `TR`
(`StdTransfer`/`TpicTransfer`/`ApicTransfer`), the exact same "config string → concrete
marker instance → multiple dispatch" pattern `kind`/`get_basis` already uses for basis
kind, and the same pattern the DP/J2 `retmap` unification uses for `Point`'s `CM`+`ST`
(see "DP/J2 retmap kernel unification" in `planned-improvements.md`).
`get_transfer(basis.trsfr, T2, D, nmp)` (`transfer.jl`) maps `"std"`/`"tpic"`/`"apic"`
to `StdTransfer()`/`TpicTransfer()`/`ApicTransfer{T2,D,L}(nmp)`; `init_mapsto` registers
`p2n!(CPU())`/`Bij(CPU())` unconditionally, no string branch. `Bij`'s
`TR<:StdTransfer`/`TpicTransfer` methods are no-ops, so `mapsto.jl` calls it
unconditionally too. Unrecognized `basis.trsfr` strings fail fast in `get_transfer` at
`setup_basis` time.

`ApicTransfer{T2,D,L}` carries `Bᵢⱼ`/`Dᵢⱼ` (`Vector{SMatrix{D,D,T2,L}}` — `L` is a separate
type parameter, computed as `D*D` only once `D` is concrete inside the inner
constructor, since `D*D` on a bare `TypeVar` isn't valid in a struct's own field-type
declaration). These fields used to live on `Point` unconditionally (`Δnp`/`Bᵢⱼ`/`Dᵢⱼ`,
100% APIC-exclusive, allocated on every particle even under `std`/`tpic`); `Δnp` was
dead code and got deleted, `Bᵢⱼ`/`Dᵢⱼ` moved onto `ApicTransfer` (`basis.transfer.Bᵢⱼ`,
not `mpts.Bᵢⱼ`). They persist with the basis (`problem.basis`), not on `mpts`. Removing
this dead/wasted per-`Point` allocation measured **-18.3% memory / -5.4% allocs / 0.0%
time** on `test_performance.jl` vs. the pre-refactor baseline.

**Config note**: `basis.trsfr`/`.C_pf` (transfer scheme + PIC/FLIP blend) live under the
`basis` config section (mirroring `Basis` owning both `kind` and `transfer`); `stab.musl`
(MUSL velocity reprojection) lives under `stab`, since it's a stabilization technique
applied regardless of which transfer scheme ran, not transfer-scheme-specific. There is
no `transfer` config section anymore. See `operations.md` for the full config layout and
the per-field merge (a shallow merge caused a real bug twice during this reorganization).

**Known, deliberate behavior change**: thermal-only workflows now work under any
`basis.trsfr` (previously threw `MethodError` for `apic`/`tpic`) — that restriction was
an accident of `std_p2n`/`tpic_p2n`/`apic_p2n` being separately-named kernels (thermal
only ever had a method under the `std_p2n` name); now that every `p2n!` method shares
one name, thermal's method (which carries no `TR` constraint, since it never needed one)
matches regardless of `TR`. Confirmed via `git worktree` diff against the pre-refactor
commit to be the *only* behavior change from this refactor; not a regression.

## Explicit vs dynamic_relaxation solvers

- `src/home/core/common/` — kernels/wrappers shared by **both** solver paths:
  `tplgy.jl` (`p2e2n`, topology), `shpfun.jl` (`shpfun!`/`Dij_nd`), `ignite.jl`
  (`init_ignite`/`ignite()`), `domain.jl` (`particle_domain(basis.kind, F, ℓ₀, ℓ)`, GIMP's particle-domain
  update, a no-op for the other kinds: called per particle where `F` is updated, in the explicit `deform` and
  the dynamic relaxation's end-of-load-step `update`; no kernel or `basis.which` branch of its own). Which
  update is the `GimpBasis`'s `domain` field (`StretchDomain`/`UndeformedDomain`, from `basis.domain` by
  `get_domain`, `types/basis/gimpm.jl`), dispatched on in `particle_domain`; another update is one
  `AbstractDomain` type and one method. Both `explicit!` (a dynamic period) *and*
  `elastoquasistatic!` (an equilibrium) call the same `ignite(mpts,mesh,basis,solver::Solver)`
  wrapper, taking any solution (unlike `explicit!`, which refuses an implicit solver, `explicit_only` — see
  `solution` in `operations.md`).
- **Running on a device (explicit path).** `explicit!` moves the points, mesh and basis to the
  solver's device once (`to_device`, `src/home/core/device.jl`: the same objects on the host, no copy; otherwise
  `adapt(exec_backend(solver), ·)`), step there, and copy the arrays back into the host problem (`to_host!`) at each
  checkpoint that plots or records and at the end: the host discretum stays what a `Run` holds, saves and plots.
  A step touches the device arrays only through kernels and whole-array operations (`mapreduce`, `map!`, `fill!`,
  `copyto!`): `get_dt`'s wave speed and `mapsto`'s `vmax` are reductions. `elastoquasistatic!` and `thermodynamic!` refuse a device (`host_only`).
- `src/home/core/solver/explicit/` — the primary, actively-used path
  (`explicit!`, one loop for elastic and plastic dynamic periods, which replaced `elastodynamic!`/`elastoplastic!`).
  Kernel dispatch table lives on
  `solver.cairn` (a `NamedTuple`, dot-accessed: `solver.cairn.ignite.tplgy!`,
  `solver.cairn.mapsto.map.p2n!`, `solver.cairn.update.deform!`, ...), built by
  `init_ignite`/`init_mapsto`/`init_update`/`init_implicit` in `api/solver/build.jl`, on the solver's backend
  (`exec_backend(instr)`, the device `backend.exec` selected; `CPU()` for the host); each launch is followed by
  `sync(bk)`, `bk = exec_backend(solver)`: the solver owns the backend, and the kernels, the syncs and `to_device`
  all take it from there (not from the arrays, `get_backend(mpts.x)`, as at first). Every
  kernel/function in this path takes `basis::Basis` as its 3rd positional arg after
  `(mpts, mesh, ...)`.
- `src/home/core/solver/dynamic_relaxation/` — implicit quasi-static path
  (`elastoquasistatic!`), the dynamic-relaxation (DR) MPM of Sutcliffe et al. (2026,
  IJNME 127:e70384), Algorithm 1 (with `stab.aggregate`, Algorithm 2, below). Gravity is applied in `lstps`
  uniform load steps (keyword, default 10, up to 9.81); each step is solved by `relax!`
  (`implicit.jl`) with nodal `Δu` as the primary variable, held in `mesh.s.v`. One DR
  iteration is `dr_kinematics` (ΔF, F, and `ϵᵢ ← ϵn` so no state carries between
  iterations) → the explicit path's `elast!` → `dr_fint` (Eqs 19-22); then the Underwood
  critical damping (Eq 40, capped at 1.9) and the midpoint update (Eqs 32-33, with Eq 44's
  `2+αΔT` denominator; Eq 32's `2+ΔT` is a typo). The fictitious mass is the diagonal
  Hencky P-wave estimate of Eqs 35/38/50 (`fictitious_mass`, `ζ_M=2`, no `N` weight),
  assembled once per step where `ΔF=I`. Converges on `‖R‖/‖fᵉˣᵗ‖ < tol` (1e-9) over free
  DOFs; the period returns the iteration count per load step. `mpts.s.u` accumulates the total displacement over the period (the explicit path stores the per-step increment `dt·v` there instead). Finite strain only
  (`hypoelastic` throws). The load steps are the period's (`sequence.load_steps`);
  the gravity `G` and `plastic` are keywords of the internal `elastoquasistatic!(mpts, mesh, basis, time, solver; …)`.

  **Eq 35 takes one element size `h`**, so on elongated cells (`h = minimum(h)`) the
  long direction is over-massed and the Rayleigh-quotient damping stalls near
  `‖R‖/‖fᵉˣᵗ‖≈1e-8` for tens of thousands of iterations. Use square cells, as the paper
  does. On the paper's §4.1 column (gimpm, one element wide) it reproduces the Fig 5
  trend (stress error 1.3e-2 → 3.8e-4 for h = 6.25 → 0.78 with 40 load steps) at
  ~100–1500 iterations per load step.

  `plastic=true` runs `retmap!` after `elast!` in every iteration, restoring the step's
  converged `ϵpII` (with `ϵpII[2] ← ϵpII[1]`, as the explicit path seeds it) first;
  `G` sets the final gravity. On the §4.3 von Mises collapse (2² MPs/cell, 10 load steps) the
  run-out is 5.74 m against the paper's ~5.6–5.8 m (Fig 17a), **reading the paper's `ρ_y` as a
  Lode radius** (`√(2J₂) = ρ_y`; since Phase 4 step 5 `c0` is a √J₂ strength, `κ = √2·c₀`, so the block's
  file writes `c0 = ρ_y/√2 = 14.14 kPa`, the same radius bit for bit), not the `√J₂ = ρ_y` Eq 49
  prints: with `√J₂` the block barely slumps (2.2 m), since a smooth-base heap can stand up to
  `H = 4c_u/γ`, which is then exactly the 8 m block height. Convergence is far slower than
  the paper's (1.2M iterations; one load step hits the 1e6 cap), and the cause is identified as
  **small cuts**: the slow mode lives on nodes just beyond the free face whose lumped mass is
  1e-5–1e-4 of the maximum but whose fictitious mass is 12–25% of it (Eq 35 has no `N`
  weight), so they are over-massed ~10⁴× relative to their stiffness. The paper's own fix is
  aggregation; this repo fixes nodes with a low nodal solid fraction instead (`stab.sfrac`,
  `common/sfrac.jl`, DR only — see "Nodal solid fraction" in `planned-improvements.md`), which
  brings this run to ~16k iterations at a <1% run-out bias. Re-assembling `M̃` every iteration (§4.3's variants, with
  Eq 51's `M_p = K` for yielding points) was tried and did not help, so the mass stays
  assembled once per load step.

  **Aggregation, the paper's Algorithm 2, is the other option** (`stab.aggregate`, branch `feat-dr-aggregation`,
  `dynamic_relaxation/aggregation.jl`; it replaces `sfrac` when on; `gimpm` and `smpm` only, since `[E]` samples the
  linear element's basis and needs nodal values as unknowns, which `check_case` and `occupied_elements` enforce).
  Per load step, after Coombs et al. (2025, CMAME 442:118012, §3.1): the occupied elements (GIMP: every element a
  point's domain overlaps; standard: the element holding the point); interior ones have no face bordering an
  unoccupied element (the mesh's own sides do not count); the nodes of occupied elements that belong to no interior
  element are aggregated, each extended from the interior element across a face of its boundary element (else the
  closest by centre) with that element's bilinear basis, extrapolated (`Eᵦⱼ = Nⱼ(xᵦ)`, Eq 11; at most 1.5 h away,
  weights up to 4 at a corner). `relax!` then iterates on the other nodes: residual `[E]ᵀ{R}` (Eq 10), mass
  `[E]ᵀ[M̃][E]` (Eq 42, block-diagonal, factorized per axis by sparse Cholesky), damping Eq 43, update Eqs 44-47; an
  aggregated node fixed along an axis has no row there. The path without aggregation is bit-identical to before (the
  same arithmetic through `mass_solve`/`mass_norm`/`aggregate_residual`). Results, and a failure on the fine block shared with `sfrac` (a basal shear band, removed by the viscoplastic regularization `stab.eta_vp`): "Small cuts
  in DR" in `planned-improvements.md`.

## Open/resolved issues

Currently-open bugs live under `.claude/bug/known/`, one file per issue. Resolved bugs with
their full investigation history live under `.claude/bug/fixed/`. Check both before
re-investigating a symptom from scratch.
