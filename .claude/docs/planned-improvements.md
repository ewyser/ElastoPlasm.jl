## Planned improvements (not bugs, just known follow-up work)

- **`Problem` — done: one object holding a run.** `Problem` (`types/problem/problem.jl`) bundles
  `mpts`, `mesh`, `basis`, `time`, `solver`, built by `Problem(case, solver)`; it replaced
  `MechanicalProblem` (`mesh`/`mpts`/`time` only, whose docstring kept `Basis`/`Solver` out because
  `basis.which`/`basis.trsfr` vary independently, which does not argue against bundling them for a
  run). The `Case` is deliberately not a field: the built objects already hold all it describes, it
  would drift once `mpts` evolves, and a `Region` closure does not serialise; its TOML beside the
  `.jld2` is the provenance. Kernels keep their `(mpts, mesh, basis, …)` arguments; workflows are
  functions of a `Problem`, and a `Simulation` (problem + workflow + folder) is what runs and what a
  `.jld2` holds (see `architecture.md`). The stored solver is its configuration only: the kernel table `cairn` and
  the selected devices are rebuilt on load (`build_solver`, `persistence.md`), so the stored `Problem` is pure data. `types/problem/` files load in `boot.jl`'s explicit order, `problem.jl` last (it needs
  `Point`, `Mesh`, `Basis`, `Time`, `Case`).
- **A `Solver` level — done: Case + Solver → Problem → Simulation** (`refactor-solver-split`). A `Case` is the
  geometry with its physics assigned (materials, boundary conditions, constitutive laws, `grf`, thermal); a `Solver`
  holds the numerics (the other option sections), the run settings and the kernels, and nothing of a case;
  `Problem(case, solver)` unifies them ("Problem unifies What and How", the user's wording); `Simulation(problem;
  folder)` runs. The first version (`ecfa4602`) kept the case inside the solver (`solver.case`, `Problem(solver)`) with
  copies of its physics; the next commits made the solver independent: the physics reaches the problem only through
  `Problem(case, solver)` and is read afterwards from the points' types (`laws(mpts)`, `get_constitutive_laws()`),
  the run folder became the case's (`case_folder`, so one solver can run several cases), and `ExplicitSolver`/
  `ImplicitSolver` became one `Solver` struct, its `solution` as text (a marker type was tried and dropped: nothing
  dispatched on it but one guard, now `explicit_only`). Everything bit-identical (setups 188/188, short
  runs at `-t 1` against `ecfa4602`). Possible next steps: give `check_case(case, solver)` a cheaper path than building
  the kernels (the window calls it per edit); a solver without `D`, so that one solver serves 2D and 3D cases (`D` is
  a type parameter of `Solver` read by 27 signatures).
- **Type writing — done, one way** (`refactor-solver-split`, asked for after the type diagram showed inconsistencies;
  see `conventions.md`): `T1`/`T2` always the index/float type, bounds only on kind parameters, `name ::T` fields,
  `Problem`'s parameters in field order, `AbstractBasisKind`, unused abstract types and `PerfectlyElastic` removed,
  every type documented field by field. Follow-ups it found:
  - Fields never read: `PointSolidPhase.σn` and `.∇uᵢⱼ`, `Point.ndim`, `Self`'s `ui.ui`/`bckd`/`logs`, `mpi`,
    `sys.ncell`. `PointSolidPhase.ϵpV` is never updated, though recordable (`epV` in `quantities()`, always 0).
    Removing them changes the stored arrays (`.jld2` format) and `runcmp`-style digests; one step, checked.
  - `KirchhoffStress` has no 3×3 constructor, so the carry constructor `S(M, t)` fails for it (unused today).
  - `get_basis`, `get_transfer` and `get_domain` branch on strings, and `get_option` lists the same names by hand:
    deliberately left as branching functions (one way, with arguments; `conventions.md`), the names still written
    twice.
  - ElastoPlasm's Documenter site (`docs/make.jl`) has pages for `home/api`, `home/core` and `home/script` only, none
    for the types under `src/boot/needs/types/`, so their docstrings show only in the REPL (`?Point`).
- **`Case` in EasyDraw and the window from separate pages — done** (`refactor-case-in-easydraw`; see "Describing a
  case" and "Drawing a case" in `operations.md`). Setups, short runs, the full slump and the examples' case files read
  back were bit-identical. Follow-ups: the hooks of `draw(layout)` take a layout and those of `draw(case)` a case, while
  the window runs on a case inside (`draw` wraps them): a host wanting both kinds of window passes two sets;
  `Editor`'s `status` is a `Ref` shared with `Geometry` and `Values` (their message channel), a field tests read as
  `e.status[]`; a page's QML calls are checked to be registered, not exercised (only the screenshots and the picture's
  size report run them offscreen), so a click-level QML test is still missing; ElastoPlasm's `check_case(case)` throws
  on invalid physics (`case_physics`) instead of listing it as an error.
- **Kernel granularity**: `elast!` is the model to follow — decomposed into small
  functions each doing one specific task, rather than one monolithic kernel body.
  `update.jl`'s `elastoplast`/`elasto` dispatch functions (branch on
  `basis.which`/`stab.locking` inline) would benefit from the same split.
- **Typed constitutive-model abstraction — done.** `mpts.s.cmp::Vector{CM} where
  CM<:AbstractConstitutiveModel` (`constitutive.jl`) bundles the *static* elastic+
  plastic material constants (`Gc`, `Kc`, `Hp`, `c₀`, `cᵣ`, `ϕ₀`) into one typed
  object per particle, replacing an old global `cmpr::NamedTuple` threaded through ~15
  signatures. Evolving plastic state (`Δλ`, `ϵpII`, `ϵpV`) deliberately stays *outside*
  `cmp`, as flat mutable vectors on `PointSolidPhase`, since it's written every
  timestep and bundling it into an immutable per-particle struct would force a
  full-struct reconstruction on every write.
  - `PerfectlyElastic`, defined with **no construction path**, was removed (type-writing pass).
    `DruckerPrager`/`VonMises` both have construction paths, picked by
    `material.plastic` (`get_constitutive_laws()`) — see "DP/J2 retmap kernel unification" below.
  - `PointSolidPhase.rheo::R`/`AbstractRheology` — a parallel, never-read earlier
    attempt at the same per-particle constitutive-data problem — was retired entirely,
    since `cmp` already supersedes it.
- **DP/J2 retmap kernel unification — done.** `retmap/DP.jl`/`retmap/J2.jl`'s four
  separately-named kernels (`finite_DP`/`infinitesimal_DP`/`finite_J2`/
  `infinitesimal_J2`, picked between via a `plast.constitutive`/`strain.deform` string
  branch) are now one kernel name, `retmap`, with four methods dispatched on `Point`'s
  `CM` (`DruckerPrager`/`VonMises`) and `ST` (`LogarithmicStrain`/`InfinitesimalStrain`)
  — mirroring `elast!`'s `ST`-only dispatch, extended to a second axis.
  `init_update` registers `retmap(CPU())` unconditionally, no string branch.

  `VonMises{T2,D,NSTR,L} <: AbstractConstitutiveModel{T2,D}` — same fields as
  `DruckerPrager` minus `ϕ₀` (J2 yield has no pressure dependence). `setup_cmp`
  branches on a `constitutive::String` keyword to build `Vector{DruckerPrager}`
  (`"DP"`) or `Vector{VonMises}` (`"VM"`); an unrecognized string throws immediately at
  setup time. Config string unified to `"VM"` everywhere. Both `DP.jl`/`J2.jl` share a
  per-model return-mapping core (`_druckerprager_return_map`/`_vonmises_return_map`)
  called by both the finite- and infinitesimal-strain `drucker_prager`/`von_mises`
  methods, rather than the infinitesimal kernels hand-duplicating the algebra
  separately — verified the extracted CPA loop matches the original inline version
  bit-for-bit.

  **Gotcha**: `slump_problem` only plots `"phi0"` (friction angle) in its initial-
  condition figure when `material.plastic=="DP"` — `VonMises` genuinely has no `ϕ₀`
  field, so plotting it unconditionally used to crash under `"VM"`. Don't fake a value;
  the field just isn't applicable for a pressure-independent yield surface.
- **Typed strain/stress tensor storage — done, as a scalar plus a 3D Voigt deviator.** `mpts.s.ϵᵢ`/
  `.ϵn` (`LogarithmicStrain{T}`/`InfinitesimalStrain{T}`, picked by `material.elastic`) hold `vol::T`
  (the trace) and `dev::SVector{6,T}`; `.σᵢ`/`.σn`/`.τᵢ` (`CauchyStress{T}`/`KirchhoffStress{T}`)
  hold `p::T` (`-tr/3`, positive in compression) and `dev::SVector{6,T}` (`tensor.jl`, loaded
  before `lagrangian.jl` in `boot.jl`'s explicit list; the elastic step, i.e. the Hencky push-forward,
  the laws and their inverse, sits in `elasticity.jl` right after it). `dev` is trace-free Voigt
  `(xx, yy, zz, yz, xz, xy)` in every dimension: a 2D problem is plane strain (`yz = xz = 0`, `zz`
  carried); 1D is uniaxial strain. Strain shears are **engineering** (`γ = 2ϵ`).
  - **All constitutive code runs on the split.** The Hencky laws: `p = -Kc·vol`,
    `dev_τ = 2Gc·dev_ϵ`, the engineering shears halved to tensor components (`_shear_weights`); their inverse `_elastic_strain`
    rebuilds the strain on yield in both return maps; the hypoelastic increment is the same law
    applied to `ϵ`. Drucker–Prager reads and returns `(p, dev)`. The von Mises CPA moves only
    `dev` (`Del·n̂ = 2G·n̂` for a deviatoric `n̂`, so the pressure is unchanged).
  - **Kinematics meets the split in one place each way:** the 3×3 constructors (`vol = tr`,
    `dev = M − tr/3·I`; the push-forward, the hypoelastic strain increment, the Jaumann term) and
    `get_tensor` (`dev ± …·I`; P2G, DR `fint`). There is no Voigt-vector constructor and no
    projection in the constructors: a `(p, dev)` built directly must already be trace-free, which the
    laws and return maps are by construction.
  - Other readers: `get_tensor(t, Val(D))`, `get_J2`/`get_τII`, `eigen(ϵ)`; pressure and
    volumetric strain are read as `.p`/`.vol`. `get_voigt`, `pressure` and `volumetric` were
    removed once nothing needed a full Voigt vector (1D P2G and `test_column` read
    `get_tensor(σ)[i,i]`, bit-identical).
  - Split storage replaced single `v::SVector{6}` storage (the user preferred the separate
    pressure/deviator concerns). Reproduced it to round-off: DR blocks ≤3e-13 m with identical
    iteration counts, explicit slumps ≤5e-9 m, hypoelastic slumps ≤7e-13 m, column errors to 1e-12,
    `test_column` 4/4. Cost, best of 5 alternating runs: `elast!` 59.6 → 60.3 µs, VM `retmap!`
    490 → 480 µs, DP `retmap!` ~143 → 145 µs. Moving the return maps and the conversions onto the
    split (no `Del` solve, no Voigt round trip) again reproduced results to round-off, and cut the
    cost (median of 5 alternating runs): `elast!` 59.7 → 55.9 µs, VM `retmap!` 480 → 161 µs, DP
    `retmap!` 146 → 40 µs.
  - **3D checked against `dev`** (slump `[64.16, 16.04, 16.04]` m, `[40,10,10]` elements, 11,820
    particles): Drucker–Prager matches `dev` to round-off (positions ≤3e-13 m, stress ≤2.4e-13
    relative). Von Mises differs by up to 4.5 m, entirely from the radial-return fix `fb794f1`: at
    that commit 3D von Mises already matches this branch to 5e-13 m, so no later storage change
    alters 3D results.
  - Constitutive code runs once, in 3D: `elast!` keeps the kinematics D×D (the hypoelastic strain
    increment carries zeros, the Jaumann-rotated stress carries `σzz`, both via the carry
    constructor `S(M, t)`);
    both return maps work on the 3D split; Drucker–Prager keys its
    2D fit on the model's `D`. Hencky's push-forward (`_trial_elastic_strain`) works on the
    in-plane D×D block only and carries the out-of-plane components through unchanged: with
    `ΔF_zz = 1` and no out-of-plane shear, `b_zz = exp(2ϵzz)`, so `ϵzz` is exactly unchanged.
    This replaced a 3×3 push-forward (block-split `eigen`, 3×3 matrix products): `elast!` 67 →
    60 µs (pre-refactor 56 µs; best of 5 alternating runs), results equal to round-off.
  - History: the 3D storage replaced a `(p|vol, dev::SMatrix{D,D})` split, which in 2D could not hold `zz`
    (so plane strain needed a separate `mpts.s.ϵzz` field and 2D-only return methods) and had
    constructors disagreeing on `tr/2` vs `tr/3` (so its `dev` was not trace-free). The switch (branch
    `feat-refactor-tensor-storage`) reproduced the previous results to round-off — DR to 1e-13
    with identical iteration counts, explicit slumps to 7e-9 m, `test_column` errors to 6e-13,
    `test_workflow` matrix 145/192 before and after with the same failing set — at net −336
    lines. Intended change: hypoelastic plasticity now uses full plane-strain invariants
    (plastic slumps move up to 0.77 m). Cost: `elast!` 56 → 74 µs on a 591-particle slump
    (fresh state), since reduced to 60 µs by the in-plane push-forward; `elast!` is a few % of a time step. `get_P` became the true mean pressure
    (`σzz` included) instead of the old "mean of stored Voigt components". `.jld2` files written
    before the switch don't load.
  - `get_J2` (the invariant) and `retmap/J2.jl`'s `_yield_normal` (`(‖ξ‖, n̂)`) are different
    helpers on purpose.
  - **`Del` is not stored; it is built on the fly.** `get_Del(cmp) = Kc·vol + 2Gc·dev`
    (`elasticity.jl`, `StressStrainStiffness{T}`: the 6×6 volumetric/deviatoric Voigt projections,
    `½` on the shear diagonal for engineering strain). `DruckerPrager`/`VonMises` are now
    `{T2,D}` with no stored `Del`, and `get_elastic_stiffness` became `get_elastic_moduli(E, ν) ->
    (Kc, Gc)`. Matches the old stored `Del` to ≤2.5e-16 relative; results: Drucker–Prager
    bit-identical, von Mises to round-off (≤1e-13 m DR with identical iterations, ≤8e-12 m explicit);
    per-particle `cmp` 328 → 40 bytes; von Mises `retmap!` time unchanged (~500 µs, within noise).
    A future non-constant stiffness (e.g. improved Hencky's tangent bulk modulus) only needs a
    different `Kc` passed to the same projections. Since the constitutive code moved onto the split, nothing calls
    `get_Del`; it is kept on purpose for future use (e.g. a consistent tangent).
- ~~`PointSolidPhase.elast::E`/`AbstractElasticity`/`FiniteElasticity`/
  `LinearElasticity`~~ — **removed**, along with the `E` type parameter. `E` had
  decayed into a pure dispatch tag duplicating what `ST` already encodes once the
  tensor port landed (confirmed zero reads of `mpts.s.elast` before removal). Every
  kernel that dispatched on `E<:FiniteElasticity`/`E<:LinearElasticity` (`elast.jl`,
  `dynamic_relaxation/{fint,update}.jl`) now dispatches on `ST` instead.
- ~~`PointSolidPhase.P::Vector{T2}`~~ — **removed**, zero reads; pressure comes from the
  stress objects themselves (`mpts.s.σᵢ[p].p`).
- **`PointSolidPhase.ϵpII` is `Vector{SVector{2,T2}}`**, not `Matrix{T2}` — matches the
  rest of the codebase's per-particle `Vector{SVector}` convention. Since `SVector` is
  immutable, every in-place mutation site (`DP.jl`/`J2.jl`'s CPA updates,
  `update.jl`'s bulk resets) reads the whole `SVector`, rebuilds it, writes it back —
  `drucker_prager`'s internal scratch stays a mutable `MVector{2,T}` for the actual
  return-mapping algebra; only the *stored* `mpts.s.ϵpII[p]` is immutable. Measured
  perf-neutral-to-better vs. the old `Matrix` layout (the `+=`-mutation pattern is
  ~25% *faster* as `Vector{SVector}`).
- **Strain deviators use the engineering-shear convention (`γxy=2εxy`)**, what `Del` acts on. The
  old `mutate`/`_mutate` patches for a factor-of-2 mismatch, `voigt_of` and `get_voigt` (formerly
  `get_vector`) are gone.
- **Unicode subscripts reflect storage — see `conventions.md`.** Stress/strain fields are
  `σᵢ`/`τᵢ`/`ϵᵢ` since the switch to Voigt storage. (History: they were once renamed `σᵢⱼ`/`τᵢⱼ`
  under an earlier rule tying subscripts to physical tensor rank.) **Gotcha discovered during
  that earlier rename**: a blind substring rename also
  caught genuinely-vector *local* variables (`get_voigt(...)` results inside
  `DP.jl`/`J2.jl`/`dynamic_relaxation/fint.jl`), which should have stayed single-index
  — fixed by renaming those specific locals back. Untangling this also surfaced a real,
  separately-introduced bug: `drucker_prager`'s return-mapped stress was briefly being
  written to a variable the function no longer returned, so it silently returned the
  pre-yield stress on every yielding step — verified fixed via a direct unit test (a
  hand-built past-yield stress state now returns an actually-changed result). Lesson:
  a mechanical rename like this needs a semantic check (tensor vs. vector), not just a
  substring match.
- **3D conformity check — done, via `test_workflow.jl` itself.** See
  `.claude/bug/known/test-workflow-smpm-gimpm-grid-crossing-instabilities.md` for the full
  results (149/192 passed overall, 3D not meaningfully less stable than 2D) and the
  related `plast.status` finding.
- **`basis.how` and the alternative GIMP domain updates — removed.** GIMP's particle domain
  is always updated from the stretch `U` of `F` (`particle_domain`, `common/domain.jl`, inside `deform`
  and the dynamic relaxation's `update`; it was a kernel of its own, `Uᵢᵢ`, until `fix-gimpm-stability`:
  dynamic relaxation bit-identical, the explicit slump to round-off, 1 ulp of ℓ per step from `muladd`
  fusing differently inside `deform`, relative ≤1e-8 after the run). The six alternatives
  (`undeformed`, `detFᵢᵢ`, `Fᵢᵢ`, `detΔFᵢᵢ`, `ΔFᵢᵢ`, `ΔUᵢᵢ`) and the `basis.how` knob meant to
  pick between them were only ever referenced from a commented-out block, so `how` was read
  nowhere. `test_workflow.jl`'s GIMP case passed `how="undeformed"` while actually running
  `Uᵢᵢ`. (`basis.ghost` no longer exists either.) **The choice is back, typed**: `basis.domain` =
  `"stretch"` (default) or `"undeformed"` (uGIMP), a `GimpBasis` type parameter dispatched in
  `particle_domain` (default bit-identical to before, slump, column and §4.3 block). The other old
  alternatives were not restored; a further one (diag(F), splitting) is a type and a method.
- **`Basis.N`/`∂N` storage rework**: currently plain `Matrix{T2}`/`Array{T2,3}`
  specifically to dodge the StaticArrays allocation-elision limits (see `gotchas.md`)
  — correct and fast, but a workaround rather than a considered data-layout design.
- **`smpm`'s isolated gradient-consistency glitch**: `test_basis.jl` found
  `max|Σᵢ∂Nᵢ|` off by exactly `1.0` at one sweep point for `LinearBasis`, unlike
  `gimpm`'s broadly-degraded boundary PoU. Never root-caused — an error of exactly
  `1.0` smells like a real (if narrow) bug rather than float noise.
- ~~`DynamicRelaxationSolver`'s fate~~ — **removed** with the one `Solver` struct: the implicit path is a
  `Solver` with `solution = "implicit"`.
- **Staged path to a poro-hydro-mechanical solution: mechanical solver (exists) →
  standalone fluid-only (hydro) solver → fuse the two.** Validate the hydro solver
  independently before coupling. `PointFluidPhase` (`lagrangian.jl`) needs real fields
  first — currently a literal empty placeholder, `mpts.f` always `nothing`.
- **Thermal solution — fixed and viable.** `thermal_problem` (renamed from
  `ic_thermal`) → `execute!(jld2; workflows=[thermodynamic!])` runs end-to-end
  (verified: temperature stays bounded, cools monotonically from the boundary inward,
  both with `musl=true`/`false`). What was broken: stale `mpts.ϕ∂ϕ` reads across
  several kernels (replaced with the same `basis.N`/`∂Nrow(basis.∂N,...)` caching
  pattern the solid phase uses); a mistyped thermal `p2n!` overload dispatching on
  `mesh::Mesh` instead of `MeshThermalPhase`; no thermal-phase `mapsto` overload
  existed at all (added, mirroring the solid-phase one minus gravity/APIC/finite-
  strain concerns); `mesh.t`/`mpts.t` were unconditionally `nothing`
  (`setup_mesh`/`setup_mpts`/`setup_problem` gained a `thermal::Bool=false` kwarg);
  initial temperature was always zero regardless of config (off-by-one in
  `get_thermal.jl`). Not fixed, left as a known gap: `thermal_problem` defaults to
  `plot.status=false` — the plotting path has no `"T"` field entry and
  `display.jl` carries two incompatible `what_plot_field` dispatch styles, a separate
  piece of follow-up work. Separately found+fixed in the same pass: 3D APIC transfer
  for the *solid* phase had the identical dead-`ϕ∂ϕ` bug plus a mismatched mesh-phase
  type — fixed, but 3D+APIC then hits the pre-existing 3D instability noted in
  `.claude/bug/known/test-workflow-smpm-gimpm-grid-crossing-instabilities.md`; 1D APIC has a
  similar unfixed inconsistency (1D is essentially never exercised in this codebase).
- **Consider a persistent Julia session for iteration (Kaimon/Revise pattern, seen in
  sibling repo FEMTools.jl).** A `setup(slump(…))`→`execute!` smoke test costs full
  Julia startup+precompile every invocation today (~30-40s), and
  a finely meshed `elastoquasistatic!` run adds more — exactly the kind of loop a persistent
  `Revise`-backed session amortizes. FEMTools.jl's `.agents/`-documented setup
  (`kaimon -r`, exposing `julia_eval`/`julia_list_sessions`/`julia_restart` over MCP,
  restarting only on `Project.toml`/`struct`/include-order changes Revise can't track)
  is a candidate pattern to port if the user sets up the equivalent tooling here — not
  something to install unprompted, since it's an external dependency/process the user
  needs running before a session starts.
- **Time-series output — done, as HDF5** (`output` solver section, `src/home/api/io/output/` (`fields.jl`, `write.jl`, `read.jl`),
  `src/home/plot/output_plots.jl`; what can be recorded is `quantities()`, `src/home/api/io/quantities.jl`,
  shared with the live plots; each dataset carries its name, SI unit and label as attributes; see
  "Recording a run" in `operations.md`). Follow-ups:
  whole-model series (kinetic energy, run-out, max displacement; one value per frame, `/series/…`);
  an XDMF sidecar so ParaView opens the `.h5` as an animated point cloud; fields of the fluid phase
  once it has some (entries under `quantities().point.fluid`); `plot_output` in 3D shows the x–z projection of all points (a slab or slice option
  would help); the figures share the live plots' cramped sizing.
- **Improved Hencky's porosity is its own elastic-strain measure — decided, keep.**
  `_trial_elastic_stress_improved` (`elasticity.jl`) and `_Ktan` (`explicit/get.jl`) compute
  `n = 1-(1-n₀)/exp(ϵᵥᵉ)`, i.e. Eqs. 22-23 of Pretti et al. (2024) written in the stored
  elastic log strain, rather than reading `mpts.n`. This keeps `n` and `ϵᵥ` on the same
  measure, which is what makes Eq. 34 the derivative of Eq. 33. `mpts.n`/`ρ`/`Ω` come from the
  raw `J = det(F)` in `deform.jl`, so the two porosities differ whenever F-bar is on (the
  default — `ΔJp!` rescales `ΔFᵢⱼ`, never `Fᵢⱼ`/`J`) or plastic flow is dilatant. The paper
  has no F-bar, so the combination is off-paper. Follow-up: the `elasticity.jl` docstring still
  says the two agree "while plastic flow is isochoric", which leaves out F-bar. Related, open:
  `deform.jl` computes `ρ = (1-n)ρ₀` from the *unclamped* `n` but stores `mpts.n` clamped to
  `[0,1]`, so once compaction crosses Pretti's Eq. 30a (`J < 1-n₀`), `mpts.n` sits at 0 while
  `ρ` keeps growing past `ρ₀`. `ρ·Ω` (the solid mass) stays exact either way.
- **DP apex `ϵpII` increment misses the shear-flow part** — deferred follow-up of the fixed
  apex return (`.claude/bug/fixed/dp-apex-return-wrong-pressure.md`). Needs a corner-return
  source (de Souza Neto, Perić & Owen 2008 §8.3) added to `reference/library/` first.
- **Dead or drifting code worth removing, one small verified step at a time:** no `#= … =#` blocks
  are left under `src/`, and `MeshSolidPhase.oobp`/`.p` (the removed u–P path), `PerfectlyElastic` and
  `DynamicRelaxationSolver` are removed. The audit after Phase 4 step 4 (2026-12-17) removed `boot/needs/distributed.jl`
  (a multi-rank domain decomposition nothing called, exporting a `set_dispatch` that did not exist) and the compiled
  solver's `run` field (written per period, never read), then dropped the dependencies `Test`, `Pkg`, `Revise` (loaded by
  `boot.jl`, unused) and `BenchmarkTools` (`Test` and `BenchmarkTools` now test-only, `[extras]`). Still open: the
  unread fields under "Type writing" above.
- **Duplicates left by Phase 4 (audit of 2026-12-17) — removed.** The zones' constants and laws had two readers,
  `continuum_points` and `case_physics`'s `material`/`properties`/`laws` (used by `estimate_dt` and tests): now one,
  `continuum_constants` (the continuum), `case_physics` keeping `bcs`, `grf`, `thermal` and the key checks the
  continuum's reading does not make (`check_zones`, `check_defaults`). The run settings in code (`te`, `tg`, `tep`,
  `workflow`, `lstps`: `run_periods`/`period_run`, `get_workflows()`, `quasistatic`) gave way to periods in code,
  `static_period`/`dynamic_period` (`case_settings(; periods)`, the examples' `periods` keyword). Setups bit-identical.
  - EasyDraw's description has eleven functions nothing here calls (`bishop`, `freezing_curve`, `value_at`, …): the
    physics PFEMlasm's solver evaluates, kept for it.
- **`_fast` kernels and the `perf` config section — removed.** `deform_fast`/`elast_fast`
  (hand-unrolled 2D/3D scalar versions, a legacy port of the original C code) were only
  selected by `perf.status`, which also forced `material.elastic="hypoelastic"` and
  `nonloc.status=false`. Measured before removal: 1.8–2.7× faster per kernel, but
  `deform!`+`elast!` are only ~3–5% of a timestep, so the whole-step cost of removal is small;
  `deform_fast` had also drifted into a wrong porosity update (`n = 1-(1-n_prev)/J` with the
  *total* `J`, no clamp). Default-path results were bit-identical before/after removal.
  Possible follow-up: speed up the generic `deform` (its `MMatrix` accumulation is the likely
  gap), measured, rather than reintroducing a second implementation.
  The removal also silently dropped the hypoelastic Jaumann rotation, which only the `_fast`
  kernels applied (the generic term was identically zero); see
  `.claude/bug/fixed/hypoelastic-jaumann-rotation-is-zero.md`.
- **GPU execution — explicit path wired, not yet run on a GPU** (branch `feat-gpu-explicit`; see "Running on a GPU" in
  `operations.md`). Done, each bit-identical on the CPU: UnifiedBackend (`lib/UnifiedBackend`) selects the device;
  the containers hold host or device arrays; the kernels are built and synchronized on the solver's backend
  (`exec_backend`); the time step has no host loop (`get_dt` and `vmax` are reductions, the `ϵpII` resets a
  `map!`, `norm` of a column written out); `elastodynamic!`/
  `elastoplastic!` run on a device and copy back at checkpoints; saved simulations hold no kernels or devices. Tested on
  JLArrays (`test_device.jl`). Left, in order:
  1. Run `test/cuda/validate_cuda.jl` on an NVIDIA machine and fix what its compile check lists. Likely candidates,
     each with a bit-identical rewrite ready: `MMatrix` scratch in `deform.jl` (accumulate an `SMatrix` instead), in
     MLS's moment matrix (`mlsmpm.jl`) and in the return maps (`DP.jl`/`J2.jl`: `ϵpII` as an `SVector{2}`, `ftol`/`ηmax`
     positional); `eigen(Symmetric(SMatrix))` (analytic in StaticArrays, should compile).
  2. Performance: `basis.N`/`∂N` are `(NN, nmp)`/`(NN, D, nmp)`, so neighbouring threads read strided memory: `(nmp, NN)`
     would coalesce; each step copies `vmax` and the element counts to the host (two small syncs).
  3. Dynamic relaxation and thermal on a device (they refuse it today, `host_only`): `relax!` reduces and updates nodes in
     host loops (`fictitious_mass`, the damping, the midpoint update), `nodal_volume` scatters on the host.
- ~~`@adapt_struct PointSolidPhase` likely can't rebuild the struct on GPU~~ — **fixed**: every container has an
  explicit adapt rule through `adapt_fields`, pinning the parameters no field carries (`architecture.md`).
- ~~`ExplicitSolver`/`ImplicitSolver` are two identical structs kept in lockstep by hand~~ — **done**: one
  `Solver{T1,T2,D,…}` with `solution::String`; the explicit workflows check it (`explicit_only`). The fields stayed
  one per section, so no `solver.xxx` access changed.
- **`test_workflow.jl` doesn't cover `material.elastic="improved_hencky"`** — add it once
  `.claude/bug/known/improved-hencky-explicit-admissibility-crossing.md` is fixed.
- **Lighter `src/home/init/` — done** (branches `refactor-lighter-init` → `fix-grf-point-evaluation`
  → `refactor-init-problem-spec`). Every problem is a `Case` built by `setup`; the
  six hand-written pipelines and the `get_*` generators are gone (see "Describing a case" in
  `operations.md`). Material constants live in `get_material()` (`setup_material_constants` removed, `n₀`
  a material constant), `PointData` replaced the implicit generator NamedTuple and
  `build_solid_phase`'s 11 positional arguments, the solver options merge per field, a 3D column works.
  Verified bit-identical setup by setup with `test_setup.jl` (a stored digest reference, which
  replaced the scratch harness used for the earlier steps). The `Geometry` type is gone too:
  `setup_mesh(L, nel, solver)` builds the node grid once, for any dimension (`mesh_coords`, which
  errors if a floating-point range misses a node), instead of a `Geometry` whose counts `get_coords`
  recomputed and `MeshProperties` stored again. Earlier steps: one `mpts_populate` grid
  construction, the slump slope as one half-plane test.
  `init/` docstrings describe behaviour (Step 8). Remaining:
  - **Step 5b, per-property random fields (deferred until a second random property is needed):**
    `case_points` would take a per-property `grf.fields` config and call `property_field` for each
    listed property. Open questions: truncation at a floor vs lognormal mapping for positive-only
    properties (needs a reference in `reference/library/`, e.g. Fenton & Griffiths 2008); whether zone values
    override or centre the random value (centre since Phase 4 step 3: the continuum does not say which zone set it); independent vs
    cross-correlated fields (shared harmonics).
- **Setup cost — `e2e` fixed (then removed with non-local regularization); IC plot and export are what's left.** `e2e` (`init/basis/e2e.jl`)
  filled a `SparseMatrixCSC` entry by entry; in 1D/3D each row insert shifted all later storage, so
  the build was quadratic (3D slump `[40,10,10]`: 2.4 s; `[60,15,15]`: 28 s; 32,000 elements:
  174 s). It is now one `sparse(I, J, V)` call over `CartesianIndices`, one code path for every
  dimension: 4 ms and 17 ms for those meshes, near-linear up to ~1e6 elements. Same sparsity
  pattern (the only thing `nonlocal.jl` reads); 2D and 3D slumps bit-identical. Whole setup
  (compilation excluded): 3D `[40,10,10]` 4.6 → 2.7 s, `[60,15,15]` 36.6 → 8.5 s. What remains is
  the IC plot (`setup`'s initial plot with `plot.status`, then `slump_problem`; 2.1 s / 5.2 s) and the `.jld2` export (0.3 s /
  2.1 s); both linear, not yet looked at.
- **Random field (`GRF.jl`) open points**, none blocking: (a) the per-axis extension of the
  Gaussian covariance is derived in-repo, not stated in Räss et al. (2019); Sabelfeld (1991) is
  a candidate source. (b) Point sampling at particle centres vs local averaging over the
  particle volume (Vanmarcke; Fenton & Griffiths), which matters more for the rougher
  exponential covariance and when particle spacing approaches the correlation length.
- **Drawing window, possible follow-ups:** the traced-over picture is not saved with the case (a
  `[drawing]` TOML section, ignored by `load_case`'s problem data, could keep its file and placement);
  a rotated scan cannot be straightened (an angle, or a second scale-bar direction). Zones are cut only when
  one is drawn (`cut_earlier!`): a vertex dragged into another zone overlaps it again (shown dashed, later wins),
  and a later zone deleted or moved leaves a gap; a "cut again"/"merge back" action would cover both. Trackpad pinch
  and the middle button were checked only through the Julia logic (`wheel!`, `press!(…; pan)`), not on hardware.
- **EasyDraw (`lib/EasyDraw`), possible follow-ups:** its own repository is done (EasyDraw.jl, a submodule here),
  `feat-continuum` adds the description (not yet on EasyDraw's `main`); with six tabs (Boundaries and Workflow shown)
  the last tab's label ("Create") is cut at the panel's edge (seen in the offscreen shots, likely in PFEMlasm too);
  zone values may be number lists since `fields.v0` (the window parses them as typed, no validator);
  with a documentation site (`docs/`, published from `main` once GitHub Pages serves its `gh-pages` branch);
  a `Field`'s `show_if` hides zone properties and run settings but not option rows (the README said every field; the
  docs now say what the code does): decide whether options should follow it;
  registration once the interface settles (then ElastoPlasm could add it by version instead of the submodule; with
  Julia ≥ 1.11 a `[sources]` entry could replace the Manifest's path); what ElastoPlasm uses of it is public since its audit of
  2026-12-24 (`subcell_centres`, `outside`, `zone_values`, `case_periods`, …; `test_draw` still drives the editor's
  internals);
  for finite differences, the fraction of each zone per cell (sub-cell accuracy at interfaces, e.g. averaged
  viscosities), since `zone_index`/`property` sample one point per grid node; for finite elements, `Physical Curve`s
  for the interfaces between zones (`write_geo` writes the domain's sides only), and circles as Gmsh arcs where nothing
  cuts them (an inscribed `ngon`-gon today, for the regions to fit); 3D beyond x–z shapes (a layout may be 3D since
  `refactor-case-from-layout`, but the window and the x–z functions work in its x–z plane); the window's checks for a
  layout without a host are minimal (`default_check`); a session's first window takes ~20 s, ~12 s of it compiling the
  window's code, which a PrecompileTools workload over the Qt-free editor (`Editor`, edits, `panel_json`,
  `background_json`) could move to precompilation. EasyDraw's compat holds QML at 0.12 (0.12.1, on Qt 6.8.2 like
  Plots/GR); QML 0.13.2 exists: moving to it means checking the window on it, and in ElastoPlasm's environment it needs
  a Qt that Plots/GR accept. The native macOS screenshots taken in the background show the
  tab labels dimmer than when the window has focus; not checked in a focused window since the tabs became a
  `Repeater`.
- **Mesh quantities can't be plotted.** `plot.what` picks plottable *point* quantities only
  (`plottable()`); the mesh entries of `quantities()` can be recorded but have no plot label, and
  `what_plot_field(mesh, opts)` (the `opts.what == "v"` branches in `display.jl`) is not reached. (The old
  mesh plot entry `m` extracted the plastic strain; `quantities()` gives it the nodal mass.)
- **The initial-fields figure is unreadable at the usual `dpi`.** `plot_initial_fields` sizes it
  `dpi × L/L[1]` (300 × 75 px for the 4:1 slump at `dpi = 300`), so its two panels are cramped.
- **Usability findings (second `agent-user` pass), not yet addressed:** reading typed tensors
  (`.p`/`.dev`, `get_tensor`) are undocumented in `README.md`/`docs/src`.
  (The mistyped nested config key it also found now errors naming the valid fields, see `operations.md`.)

- **Implicit dynamic-relaxation MPM (Sutcliffe et al. 2026) — Algorithm 1 and plasticity
  done**, see `architecture.md`. Remaining, in order:
  1. Small cuts — addressed for DR by fixing low-solid-fraction nodes (see "Nodal solid fraction"
     below), and since `feat-dr-aggregation` also by the paper's aggregation (Alg. 2, `stab.aggregate`, linear-grid
     bases only; see "Small cuts in DR: aggregation" below). Original notes, when aggregation was not planned: it
     only applies to linear-element bases, not `bsmpm`. The intended route is to evolve a solid fraction and
     drop empty or near-empty nodes from the residual assembly, after
     `reference/library/articles/mpm/semi_implicit/xie-etal-2026-semi-implicit-double-point.pdf`. Symptom it should remove:
     occasional DR iteration spikes when the column's top surface crosses a cell edge, and
     the collapse's 10k–1M-iteration load steps.
  2. Open reading choices, recorded when implemented: the starter `v₋½ = −½M̃⁻¹fᵉˣᵗₙ` is
     taken literally (full load, not the increment); `ε_III` in 2D includes the zero
     out-of-plane strain (the 3D strain's `zz` component); `‖R‖` is over free DOFs only; the
     paper's `ρ_y` is read as a Lode radius (`√(2J₂)`), which is what reproduces Fig 17a.
- **2D plane-strain invariants — done for every constitutive path.** Stress and strain are full
  3D Voigt vectors (see "Typed strain/stress tensor storage"), so von Mises and Drucker–Prager,
  finite and small strain, include `σzz` in J₂ and the mean stress (Huang et al. 2015, Eqs 15-16).
  Verified: von Mises return radial and matching a 3D return, K₀ yield onset between 60 and
  61 kPa (`κ = √2·20 kPa`, `ν = 0.3`), DP on the yield line with pressure unchanged (`ψ = 0`) and
  apex return under tension. `σzz` follows the elastic law of the full 3D strain.
  - **DP's 2D parameter fit — Popov et al. (2025) Eq 13 since Phase 4 step 5** (`materialParam`, `retmap/DP.jl`):
    `η = sin ϕ`, `ηB = sin ψ`, `ξ = c cos ϕ` on √J₂, in `reference/library/` and the shared description's meaning (as the
    capped model's cone). It replaced the FLAC plane-strain match (`3 tan ϕ/√(9+12 tan²ϕ)`, `3c/√(9+12 tan²ϕ)`), never
    grounded in a library source; 3D keeps Huang et al.'s inner cone. Effect at φ ≈ 20°: η and ξ ~2% larger; the slump
    (40 × 10, 15 s) is indistinguishable, its peak plastic strain 1% lower; the collapse's front 0.214 → 0.207 m, its
    top-1% plastic strain 8.08 → 7.56 (figure `dump/dp_popov/dp_popov.png`).
- **Nodal solid fraction, fixing small-cut nodes in DR — done, DR only.** `src/home/core/common/sfrac.jl`,
  after Xie, Navas & López-Querol (2026, *Eng. Comput.* 42:146, `reference/library/articles/mpm/semi_implicit/
  xie-etal-2026-semi-implicit-double-point.pdf`): nodal volume `V_I = Σ S_I,gp V_gp` over a completely filled grid (Eq 37,
  quadrature points laid out like the material points, the problem's own basis; interior nodes get
  exactly `hᴰ`, `Σ V_I` = domain volume), and relative solid fraction
  `r_I = Σ_p S_Ip V_p (1−n_p)/(1−n₀_p) / V_I` (Eq 36 normalised by the initial solid fraction, so 1
  inside the material; it equals `Σ S_Ip V⁰_p / V_I`). `relax!` fixes (`Δu = 0`) nodes with
  `0 < r_I < stab.sfrac` (default `0.003`, `0` = off) for the load step — the paper's Eq 45
  criterion, whose action there is `p = 0` on the water free surface; for a displacement solve the
  analogue is fixing, which the user chose.
  - **Effect** (§4.3 VM collapse, Lode reading, 2² MPs/cell, 10 load steps): 1,204,516 DR iterations
    (one load step capped at 1e6) → 16,058; the √2-reading VM block 69,074 → 10,199; the DP block
    41,384 → 6,284. `test_column` unchanged (4/4).
  - **Bias: fixing holds the free surface back, in proportion to the threshold.** Run-out vs `ε`:
    0 → 5.74 m, 0.001 → 5.74, 0.003 → 5.69, 0.01 → 5.46, 0.03 → 4.13 (iterations 1.2M, 49k, 16k,
    15k, 11k); `0.003` is the chosen trade-off (<1% run-out bias). Locally the bias can be larger:
    in the √2-reading VM block one particle's stress changed by 42% of the peak stress (positions by
    ≤3.4 cm), most likely a surface particle beside a fixed node.
  - **Not used by the explicit solver**: tried and reverted. Fixing nodes in a flowing explicit run
    made the slump crash after ~3,400 steps (a particle's `b` lost positive-definiteness) —
    hypothesis, not proven: surface particles get a spurious velocity gradient from the fixed nodes
    every step, which accumulates. The explicit runs were stable without it.
  - Follow-ups: an extrapolated (not zero) displacement at fixed nodes would remove the surface bias
    but needs a reference; aggregation (`stab.aggregate`, below) is the published alternative for `gimpm`/`smpm`.
- **Small cuts in DR: aggregation — implemented; at h = 0.25 m with plasticity both treatments fail once a basal shear band localizes (aggregation first), unless regularized (`stab.eta_vp`)**
  (`stab.aggregate`, branch `feat-dr-aggregation`; the user chose to add it beside `sfrac`; see `architecture.md`).
  Measured (`-t 1`, §4.3 block, 2² MPs/cell, `G = 10`; run-out = displacement of the right-most point's domain edge,
  `max(x + ℓₓ) − 8 m`; figure `dump/aggregation/aggregation.png`):
  - elastic, h = 1 m, 10 load steps: none 41,078 iterations, `sfrac` 5,853, aggregation 4,203; run-out 0.1887 /
    0.1888 / 0.1870 m (aggregation 0.9% below: the uniform-stress region it makes at the free surface);
  - von Mises, h = 1 m: none 1,204,516 (step 9 capped at 1e6), run-out 5.856 m; `sfrac` 16,058, 5.794 m; aggregation
    16,989, 5.814 m. The paper reports 6,100–7,750 with aggregation at ζ_M = 2, so the factor of ~2 left is not
    the small cuts (it was there with `sfrac` already);
  - von Mises, h = 0.25 m (the `block()` default grid): `sfrac` 82,905, 6.07 m; aggregation tracks `sfrac` for 8 load
    steps (1,829 … 12,477 iterations) and **diverges in step 9** (NaN; `relax!` now stops on a non-finite residual).
    With 20 load steps `sfrac` finishes (127,019, 5.85 m) and aggregation fails again (a point leaves the mesh after a
    converged step). **Cause found, not aggregation:** the collapse localizes into shear bands reaching the smooth base;
    once their basal plastic strain passes ~1.5 the band's points tangle within a load step (perfect plasticity, no
    regularization in DR, a band one element thick). `sfrac` fails the same way at G = 10.5; aggregation, which does
    not hold the free surface back, gets there at G = 9.5 (its state at G matches `sfrac`'s at G + 0.5). See
    `.claude/bug/fixed/dr-basal-shear-band-tangles-fine-block.md`, figure `dump/aggregation/cause.png`. **Viscoplastic
    regularization removes it** (`stab.eta_vp`, Popov et al. 2025): aggregation, 20 load steps, `Hv = 5 kPa`, run-out
    at G = 10 of 5.57 / 5.70 / 5.73 m at h = 1 / 0.5 / 0.25 m (28,303 / 58,480 / 118,674 iterations) against
    rate-independent 5.80 / 5.88 m / fails (31,175 / 65,830); `Hv = 20 kPa` at h = 0.25 m: 5.15 m. Figure
    `dump/aggregation/viscoplastic.png`;
  - the §4.1 column (exact stress, gimpm, 10 load steps, h = 12.5 → 1.56 m): aggregation's stress error is 1.6 → 1.2×
    that of none/`sfrac` (6.8e-2 → 2.6e-3 against 4.2e-2 → 2.2e-3), at the same iteration counts; Coombs et al. (2025)
    also find "minor differences" on their column, and Sutcliffe et al. show the uniform-stress region at its top.
  - Follow-ups: choosing η_vp (its overstress biases the run-out, 0.23 m at h = 1 m for `Hv = 5 kPa`; a scaling with h
    or the band's strain rate is open); viscoplastic regularization of DP's apex return; a threshold on which boundary elements to aggregate (Coombs et al. aggregate
    every boundary element, even full ones, parameter-free; Yamaguchi et al.'s occupation index 0.25–0.75 is the cited
    alternative), which would also remove the column's accuracy cost; ζ_M = 1 with aggregation (the paper: "generally
    still converges"); the explicit solver (Coombs et al. 2025 §3.1 give the explicit form, Eqs 15-19).
- **Capped Drucker–Prager and viscoplasticity on the slump — done; non-local regularization dropped for it.**
  `material.plastic = "DPC"` (Popov et al. 2025, copied from PFEMlasm with the viscous row, `retmap/CDP.jl`, see
  `operations.md`). On the explicit slump (`slump`, capped DP with softening `Hp = −30 kPa`, `sigt = 0`, bsmpm, 10 s
  elastic + 5 s plastic), peak plastic strain (mean of the top 1% of points) at 40×10 → 80×20:
  local 1.49 → 2.16 (+45%), non-local `ls = 0.5 m` 1.48 → 2.11 (+43%; `ls` is below the point spacing, 0.8 / 0.4 m,
  so it acts as local), non-local `ls = 2 m` 1.38 → 1.81 (+31%), η_vp = 1 kPa·s 1.45 → 1.97 (+36%), **η_vp = 10 kPa·s
  1.13 → 1.18 (+4%)**. The cost of 10 kPa·s: the slide advances ~1 m less (crest 36.7 → 35.6 m). Figure
  `dump/slump_vp/slump_epII.png`. **The user then chose to drop `nonloc` and prefer viscoplasticity** (branch
  `feat-dr-aggregation`, after the capped DP commit): the `nonloc` section and `Solver` field, the two non-local kernels,
  the element buckets they read (`element_particles`), `basis.e2e` and `Adjacency` (no other reader) are gone; `ϵpII[2]`
  stays, the step's starting plastic strain the return maps soften from. Old defaults ran non-local (ls = 0.5 m): the
  new defaults equal the old code with `nonloc = false`, bit for bit (`-t 1`, short DP, VM·gimpm·APIC and
  DPC·η_vp slumps); `test_workflow`'s non-local axis became `eta_vp ∈ {0, 1 kPa·s}`. The `slump` example sets
  `eta_vp = 1.0e4` itself; the package default stays 0 (the user's choice, on the recommendation that a value is
  case-specific and that the explicit `Hv = η_vp/Δt`, Δt ≈ 0.03 s, and dynamic relaxation's Δt = 1 s per load step make
  the same η_vp ~30× apart). Open: a dimensionless setting (e.g. `η_vp = β·c/ε̇_ref`), one meaning of Δt across the two
  solvers, DP's apex return without regularization; then a package default. Also open: η_vp's choice, an overstress
  `η_vp·ε̇` whose length scale depends on the strain rate (only two meshes checked).
- **`get_dt` against Nakamura et al. (2023) Eq 35.** Since the smallest-cell fix
  (`.claude/bug/fixed/get-dt-maximum-over-axes.md`) the step is `0.5·min_d h_d/(c_max + v_max,d)`. Eq 35
  uses the speed `‖v_p‖` (not the largest component per axis, which is smaller by up to √D) and
  `max_p(c_p + ‖v_p‖)` (the code adds the two maxima, which is larger). Matching it means `n2p.jl` tracking
  `max_p(c_p + ‖v_p‖)` instead of `vmax` per axis; it changes every explicit run slightly, so check it the
  same way (old and new reduction in one session, figure).
- **`test_performance.jl` rewrites its tracked baseline on any machine not in it.** The baseline
  (`test/dataset/performance_baseline.jld2`) holds one AMD Ryzen entry; elsewhere the test saves the
  current run as that machine's entry (a change to a tracked file) and then compares the run with
  itself (0.0% everywhere). Restore the file after running it on another machine, or keep machine
  baselines out of git.
- **`test_performance.jl` benchmarks `elast!` on NaN state.** The suite runs the mapping and
  deformation kernels repeatedly on an unsettled problem without resetting it, so `elast!` sees
  NaN input, whose 3×3 symmetric `eigen` is ~4000× slower than a valid one. Its `elast` number is
  therefore meaningless since the 3D storage; benchmark each kernel on a valid, reset state (as
  the scratch `elastbench.jl` did: 56 → 74 µs), then regenerate the baseline deliberately.
- **ElastoPlasm and PFEMlasm on one EasyDraw — done at the file and window level** (2026-12-24, branches
  `feat-solver-container` here and in EasyDraw, `feat-easydraw` in PFEMlasm): PFEMlasm's copy `lib/PFEMDraw` replaced
  by the EasyDraw submodule, the Mesh page moved into EasyDraw (its keys the host's, `Catalog.mesh`), each program's
  options in `[solver]` tagged `method`, `evolution.load_steps` shared; PFEMlasm's 19 case files rewritten, each the
  same options, steps, evolution and mesh before and after. Each program sets up the other's files where the physics
  allows (`operations.md`). **The description, once — done the same day** (PFEMlasm branch `refactor-description`):
  PFEMlasm deleted its `src/continuum/` (the copy EasyDraw's had been made from) and reads EasyDraw's types, its catalog
  `merge_catalogs(description_catalog(), own)` and EasyDraw's case readers; a `Model` is given PFEMlasm's types by its
  `point_model` (as `continuum_points` does here); it refuses what it does not solve (3D, `fields.v0`, friction
  softening), so it now refuses ElastoPlasm's collision instead of setting it up at rest. Its seven whole-run digests
  and its 19 case files unchanged. Next: registering EasyDraw (both hosts then by version).
- **A shared description and PFEMlasm's API — done** (branch `feat-continuum`, the user's plan of 2026-12-16;
  each phase committed there, merged into `dev` only once all are validated). Done: (1) EasyDraw synced with PFEMDraw
  (the file by part, groups and the Boundaries page, the sequence and the Workflow page); (2) every example a case file
  (`operations.md`); (3) the description in EasyDraw (`lib/EasyDraw/src/description/`, copied from PFEMlasm's
  `src/continuum/` and `src/case/read.jl`): `Continuum` (`Space`, `Material`, `Fields`) and `Evolution` (`Period`s
  under `Conditions`), read by `case_continuum`/`case_evolution` with a catalog, `description_catalog()` (the shared
  keys `material.*`, `fields.*`, `evolution.*`) merged with a host's (`merge_catalogs`). The material is data: a
  `Model` is a name and parameters, the law a name; each method maps them. Differences from PFEMlasm: 3D spaces (front
  and back sides), the cohesion softening `Hp`, `cr` among the shared keys, a side not set is `free` (ElastoPlasm's
  files leave roller sides out today, so they must write them once they use the shared keys). ElastoPlasm does not
  read it yet. Phase 4 is planned in seven steps (`~/.claude/plans/lexical-kindling-riddle-of-fb1b91e2-…md`);
  step 1 is done: an initial velocity by zone in the description (`fields.v0`, `Fields.v0`), which the collision
  example needs. Step 2 is done: ElastoPlasm reads and writes a case's physics in the shared keys (`get_shared_keys()`,
  `shared_options`; `get_catalog()` built from `description_catalog()`), the examples' files rewritten in them, every
  setup bit-identical; `case_physics`, `Problem` and the run settings are unchanged until steps 3–4. Step 3 is done: `discretize(C; …) → Discretum` (the continuum made discrete, no solver), through which
  `Problem(case, solver)` is built, every setup bit-identical; the random field now centres on each zone's `c0`. Step 4 is split: 4a (done) a case's run settings are its periods (`run_periods`/`period_run`, the window's
  Workflow page), the run unchanged; 4b (done) `solve!(discretize(case), sequence(case))` runs the periods, every example bit-identical to
  `execute!` at `-t 1` (an equilibrium takes no time: `D.t` stays); 4c–4d (done) the saved run (`Run`,
  `setup(case)`, `solve!(file)`) replaced `Problem(case, solver)`, `Simulation`, `execute!` and the workflow functions,
  every example's end state bit-identical to 4b at `-t 1`. Step 5 (done), the shared meanings decided on 2026-11-14:
  `rho_s` and `n0` in the files since step 2; von Mises `c0` a √J₂ strength (`vm_radius`, κ = √2·c0; the block's file
  `c0 = 20/√2 kPa`, its run bit-identical); 2D Drucker–Prager by Popov et al. Eq 13 (results change, see "2D plane-strain
  invariants" below). Step 6 (done): the slump as an equilibrium then a dynamic period (`slump_static`, route 1,
  `operations.md`). Left: step 7, the docs, then the merge. Lost or
  not expressible since 4d, to restore: a heat-only period in a case file (the catalog has no `evolves` key, so the `thermal`
  example runs mechanics with its temperature; `sequence(periods)` in code takes one); a solver's `solution` set in a
  case is ignored (each period sets it). Not in the description yet: displacements and loads
  along y in 3D.
