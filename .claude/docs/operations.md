## Operating the package

Typical end-to-end run (this is also the standard smoke test after any refactor):

```julia
using ElastoPlasm
file = setup(example("slump"; cli()...))   # the slump's case file → Discretum + Sequence → Run, saved; the .jld2 path
solve!(file)                             # its periods, the file written back after each (resumes where it stopped)
D    = load_run(file).discretum          # the end state: D.mpts, D.mesh, D.basis, D.t, D.period
# or entirely in memory, no .jld2:
case = example("slump", [80, 20])          # another grid (cells per axis), the same geometry
D    = solve!(discretize(case), sequence(case))
# one case, other numerics: overrides merged over its options, the physics and periods as they are
file = setup(example("slump"); basis=(; which="gimpm"), folder="slump_gimp")
```

**The types** (Phase 4 of `feat-continuum`, after PFEMlasm's API): a `Case` (EasyDraw's: geometry, physics, periods)
is made discrete by `discretize(case; overrides…)` → `Discretum` (points, mesh, basis, time reached, periods done) and
read by `sequence(case; overrides…)` → `Sequence` (the periods, each equilibrium's load steps, the numerical options);
`solve!(D, S)` runs the periods, a solver compiled per period (`period_problem`: the discretum's parts, the period's
clock and solver, an internal `Problem`). A `Run` (discretum, sequence, folder) is a `.jld2` (`save_run`/`load_run`),
written by `setup(case; folder, overrides…)` with the case's TOML beside it (`save_case(file, case, S)`), and run or
resumed by `solve!(file)` (`solve!(run)` in memory). They replaced `Solver(case)`, `Problem(case, solver)`,
`Simulation`, `execute!`/`execute` and the workflow functions (`elastodynamic!`, `elastoplastic!`,
`elastoquasistatic!`, `thermodynamic!`), which are now what `solve!` calls per period (`explicit!`,
`elastoquasistatic!`, `thermodynamic!`, internal). Not expressible since: a heat-only period in a case file (the
catalog has no `evolves` key; `sequence(periods)` in code takes one). The gravity is the shared `evolution.G` (9.81 by
default; `[evolution] G = 10.0` in a file, `case_settings(; G)` in code), the same in every period (`gravity(S)`). See the diagram in `architecture.md`.

- **Every example is a case file** (branch `feat-continuum`; the user: "having slump_case.toml instead of
  functions", then "everything defined in slump.jl should normally already be available in slump_case.toml"):
  `src/home/script/cases/<name>/<name>_case.toml` (`example_file(name)`), its description in its header (a TOML
  comment), loaded by one function, `example(name, nel=nothing; width, folder, periods, kwargs...)` → `Case`
  (`src/home/script/cases/cases.jl`; `example()` lists the names): `nel` changes the grid, not the geometry (three
  entries and a `width` extrude a 2D example along y); `kwargs` are solver options merged over the file's field by
  field (`merge_options`; `bcs` sets the sides, `material` the laws); `folder` the run's folder, `periods` other
  periods (`static_period`, `dynamic_period`). Edit an example in its file (by hand, or
  `draw_case(example("slump"))`). Until the audit of 2026-12-20 each example had its own loader function (`slump()`,
  `block()`, …, in `src/home/script/example/`, their docstrings the descriptions now in the files' headers) and the
  files sat in a root `cases/` folder with `cases/make_cases.jl`, which recorded how they were first written from the
  functions before them (it needed that older ElastoPlasm; deleted, in git history). `column` is still a function
  (`src/home/script/cases/column.jl`): its geometry and time follow its arguments.
- `slump`: 64.16 × 16.04 m, two polygons, the slope (`z = 0.625 Lx − 1.25 x` up to 12.03 m, the highest sub-cell
  boundary below 12.8 m on 40 × 10 cells) and the base layer below 3.84 m (`phi = 7.5°`, three times warmer).
  **The geometry no longer follows the grid**: the function put the slope's top on each grid's sub-cell lattice, so
  `slump(L, [80, 20])` had a slope 0.4 m higher (2,506 points) than `slump([80, 20])` (2,450, `test_setup`'s one
  reference change); a mesh comparison now compares one slope. Viscoplastic, `stab.eta_vp = 1.0e4` Pa·s (in its file,
  not `get_default()`'s 0; a `stab` given merges over it field by field): the user's choice once non-local
  regularization was dropped, see "Capped Drucker–Prager and viscoplasticity on the slump" in
  `planned-improvements.md`. `example("slump"; cli()...)` keeps it (`cli()` returns only what is chosen).
- `slump_static` (Phase 4 step 6, route 1): the slump loaded quasi-statically then flowing, its own case file
  (`src/home/script/cases/slump_static/`, the slump's but for its periods and folder): an elastic equilibrium in 10 load steps (dynamic
  relaxation, gravity in full), then 5 s of dynamic plastic flow (explicit). At 40 × 10 (`-t 1`): loading 22 s
  (~2,200–2,500 iterations per load step) against 13 s for the slump's 10 s explicit loading; at the end the slope's
  upper face is at x = 29.0 m against 28.0 m and the top-1% plastic strain 1.24 against 1.33 (figure
  `dump/route1/route1.png`). The difference is the loading: on the slump's smooth (roller) base the equilibrium spreads
  the slope (up to 1.4 m at the toe) and leaves a horizontal stress of only ~0.07 ρgd in the column (the resultant
  across a section is held by the thin base layer alone), while the explicit loading is still moving at 10 s (0.29 m/s;
  the horizontal force across x ≈ 5 m falls from 211 to 43 kN/m over 30 s more), so its pressure near K0 (14% above the
  equilibrium's) is a transient.
- `collapse`: a dry granular Drucker–Prager block `[0, 0.2] × [0, 0.1]` m released under gravity in a
  0.92 × 0.22 m domain, as MaterialPointSolver.jl's `2d_collapse.jl` reference
  (`LandslideSIM/Archive_MaterialPointSolver.jl_paper`): domain, block and material (`ρ0`, `E`, `ν`, `ϕ`,
  `c0 = cr = 0`) match it; `:fixed` (no-slip) base, needed for the material to pile up. **Not to be confused with
  `column`**, the elastic self-weight column convergence test (`test_column.jl`); see
  `.claude/bug/fixed/test-collapse-renamed-and-fixed.md`.
- `block`: the 8 × 8 m self-weight block of Sutcliffe et al. (2026) §4.3 (von Mises, the paper's
  `ρ_y = 20 kPa` read as a Lode radius, `√(2J₂) ≤ 20 kPa`, so `c0 = 20/√2 = 14.14 kPa` in the shared √J₂ meaning, smooth base, GIMP, 64 × 36 cells, h = 0.25 m, in its file). Its one period is an equilibrium (dynamic relaxation),
  elastic, `g = 9.81`; elastic, the base pressure is 37.7 kPa (~16 s). Its file keeps the default gravity; the paper's
  `G = 10` is `[evolution] G = 10.0` there (or `case_settings(; G=10.0)` in code).
- `column(nel, ν, E, ρ0, l0)`, still a function: one `Block` up to `l0` in a `1.25 l0` domain one element wide,
  gravity ramped over `tg = ⌈40 · 2l0/c⌉`; 2D, or 3D with `nel = [1, 1, nz]` (impossible before `Case`).
  `thermal`: the whole 64.16 × 16.04 m domain, `thermal = true`, fixed sides. `collision`: two `Ball`s moving towards
  each other in 1 × 1 m.
- The old `get_slump`/`get_collapse`/`get_column`/`get_thermal`/`get_collision` generators,
  `material_fields`, `setup_problem` and `setup_material_constants` are gone: a shape no polygon,
  block or ball describes is a `Region(x -> …)` zone, so there is one construction path.
- `cli()` (`src/home/api/solver/cli.jl`) parses interactive/CLI overrides for solver
  config; `cli(; ui=true)` prompts interactively, `cli()` with no args returns nothing (the
  example's and `get_default()`'s values apply) — pass its result as `kwargs...` into `example(name; …)`.
- The compiled solver (`Solver{T1,T2,D}`, `src/boot/needs/types/solver.jl`) is internal: `solve!` builds one per period
  with `build_solver` (`src/home/api/solver/build.jl`) from the sequence's options (`get_default()` merged with the
  case's and the overrides, `solver_instr`), for the discretum's `T1`, `T2`, `D`, the solution the period's
  (`"implicit"` for an equilibrium, else `"explicit"`): the execution backend and the `Cairn` dispatch table
  (`cairn.ignite`/`.mapsto`/`.update`/`.implicit`). `Solver(; dim, kwargs…)` still builds one in code (tests,
  benchmarks); `period_problem(D, S, k, kind)` gives a period's `Problem` (parts, clock, solver).
- `solve!(D, S; folder, output, append)` (`src/home/core/solve.jl`) runs the periods after `D.period` in memory and
  returns `D`; `solve!(file)` runs a saved `Run` one period at a time, the file written back after each, and returns
  the path (rerun, it resumes after the last period done); `solve!(run)` runs a `Run` in memory. It replaced
  `execute!`/`execute` (Phase 4 step 4d), which replaced `elastoplasm(problem)`, `elastoplasm(jld2)`,
  `elastoplasm!(jld2)` and `run_simulation`.
- Plotting is opt-in via `plot.status`; when on, `solve!` saves a PNG per period named
  `"$(dim)d_$(basis.which)_$(basis.trsfr)_$(elastic)_period$(k)_$(solution)_$(quantity).png"` into the run's folder.

### Describing a case (`Case`)

A problem starts from a `Case` (EasyDraw's: a layout with its settings), plain data, stored as TOML, made discrete and
solved (`discretize`, `sequence`, `solve!`, `setup`, `src/home/init/case/`, `src/home/core/solve.jl`). No GUI package
needed for any of it.

```julia
layout = Layout(; L=[20, 10], nel=[20, 10], ni=2,
                  zones=[Zone("soil", Block([0, 0], [20, 6])), Zone("rock", Polygon([[0, 0], [20, 0], [20, 2], [0, 2]]))])
case = Case(layout, case_settings(; bcs=[:roller :roller; :fixed :free], properties=Dict("rock" => (; E=5e7, nu=0.2, rho0=2900.0, phi=30*π/180)),
                                    material=(; c0=10.0e3), solver=(; basis=(; which="gimpm")), run=(; folder="layers"),
                                    periods=[dynamic_period(10.0; ramp=10.0), dynamic_period(5.0; plastic=true)]))
case_continuum(case; catalog=ElastoPlasm.get_case_catalog())   # the body: zones' models, densities, fields
case_physics(case)                    # the rest ElastoPlasm reads, checked: bcs, grf, thermal
check_case(case)                      # errors, warnings, points/elements, load steps or estimated time step
file = setup(case)                    # dump/layers/layers_run.jld2, with layers_case.toml beside it
solve!(file)                          # its periods
save_case("layers.toml", case); case = load_case("layers.toml")
```

- **A case is built from an EasyDraw `Layout` and its `Settings`** (branch `refactor-case-from-layout`, asked for: the
  case and the layout described the same model twice, then: "separate Layout (pure geometry) from Case, related to
  physics and solver"). The layout is the geometry: `L`, `nel` (2D x–z, or 3D x, y, z; lower corner at the origin),
  `ni` points per element and axis, `zones` (a name and a shape each, names unique). The settings are the values, as
  plain data: `zones` (each zone's values by zone name), `defaults`, `sides`, `options`, `run`. `Case(layout,
  settings)`, EasyDraw's since `refactor-case-in-easydraw` (the user: "Case, Layout and Setting should belong to
  EasyDraw, whereas Problem is from ElastoPlasm"), holds a copy of both, checked against each other
  (`EasyDraw.check_settings`: values only for the layout's zones, sides its domain has); ElastoPlasm reads its body
  from the continuum (`case_continuum`, `continuum_constants`: each zone's constants and the laws) and the rest with
  `case_physics(case)`: `bcs`, `grf` (over `get_default()`'s), `thermal`, every value checked (until
  `refactor-case-in-easydraw` these were fields of ElastoPlasm's own `Case`; until the audit of 2026-12-17
  `case_physics` also read the constants and laws, a second reader of them). The numerics (the other option sections) are
  read by `case_numerics` for `discretize` and `sequence`, the periods by `sequence` (until Phase 4 by `Solver(case)`,
  which `Problem(case, solver)` unified with the case). A case keeps its own copies: to
  change a model, change a layout or settings and build a new case. One geometry takes several settings:
  `Case(layout, settings_a)`, `load_case(geometry_file, settings_file)`. `Layout`, `Settings`, `load_layout`,
  `load_settings`, `save_settings`, `Case`, `save_case`, `load_case` are re-exported by `using ElastoPlasm`. In code,
  a case is `Case(Layout(; L, nel, ni, zones), case_settings(; properties, material, bcs, solver, thermal, run))`
  (`Case(; …)` until `refactor-case-in-easydraw`; ElastoPlasm cannot add a keyword constructor to EasyDraw's type);
  `case_settings` writes ElastoPlasm's typed keywords as plain settings, **in the keys of EasyDraw's shared
  description** (since Phase 4 step 2 of `feat-continuum`; `get_shared_keys()`), and checks the options and run settings:
  - `properties`: by zone name, `Dict("base" => (; phi=…, T=…))`, any `get_material()` key or `v`; the settings' `zones`,
    each under its shared key (`E` → `material.mechanical.E`, `rho0` → `material.rho_s`, `sigt` → `material.mechanical.sigma_t`,
    `n0` → `material.n0`, `T` → `fields.T0`, `cp` → `material.thermal.cs`, `k` → `material.thermal.kappa_s`, `v` → `fields.v0`);
  - `material`: overrides of `get_material()` (E, nu, rho0, c0, cr, phi, Hp, sigt, n0, T, cp, k; SI, angles in radians), the
    settings' `defaults`, likewise (a velocity among the defaults only at rest: the window writes every zone value's default);
  - `bcs`: one `[lower upper]` row per axis, `:free`/`:roller`/`:fixed` (`bcs` passed among the solver options moves
    here), the settings' `sides` through `side_axes`: x `left`/`right`, z `bottom`/`top`, and with 3 rows y
    `front`/`back`; **a roller side is not written** (roller is what a side not set is), so no dimension is needed and
    `get_default()`'s 3-row all-roller default writes nothing in 2D; a 3-row matrix that is not all roller on a 2D layout is
    refused (`check_settings`: no front/back in 2D);
  - `solver`: option overrides, physics and numerics alike, the settings' `options` in their file form
    (`option_labels`; checked against `get_default()`; the continuum reads the laws, `case_physics` the `grf`,
    `case_numerics` the numerics). The laws `material = (; elastic, plastic)` become the shared options
    `material.mechanical.law` and `.model` (with `behaviour = "plastic"`; `law_options`); ElastoPlasm reads them back
    as the section `material` (`shared_options`, `case_options`). Of the shared parts' options it reads only those,
    `fields.u` (on), `fields.T`, `fields.pw` (off) and `evolution.G` (the gravity, 9.81 by default, ≥ 0, > 0 under an
    equilibrium; `case_settings(; G)` writes it when not 9.81); any other (water, ice, freezing, …) is
    refused, and so are its older keys, named with the shared one to write. `behaviour` is read but not used yet (each period
    says whether it is plastic). Every example's options round-trip exactly;
  - `thermal`: the shared option `fields.T = "on"` (until Phase 4 step 2 the run setting `thermal`, now refused);
  - `periods`: the settings' `sequence`, entries of the shared description: `static_period(; load_steps, plastic)` (an
    equilibrium, `analysis = "static"`, its load steps ElastoPlasm's own `sequence.load_steps`, default
    `get_load_steps()` = 10) and `dynamic_period(duration; plastic, ramp)` (gravity ramped over `ramp`, at most the
    duration); default `get_periods()`, 10 s elastic ramped over 10 s then 5 s plastic. Until the audit of 2026-12-17
    the run settings `te`, `tg`, `tep`, `workflow`, `lstps` said this in code (`run_periods`/`period_run`,
    `get_workflows()`), a second vocabulary beside the periods; they are refused now, in code as in a file;
  - `run`: `(; folder)`, the settings' `run`. The
    folder is the case's, `case_folder(case)`: where `setup` writes the run and the case TOML, named
    after its last part, a name under `dump/` or a path; without one in `run`, the layout's own folder (a file's). 
  - `setup(case; folder, overrides…)`, `sequence(case; overrides…)`, `discretize(case; overrides…)`: numerical
    overrides field by field (a physics section, `bcs` or `run.folder` is refused). `setup` writes beside the run the
    case as solved, `save_case(file, case, S::Sequence)`: its settings with the sequence's numerical options (those
    differing from `get_default()`) and periods, so `sequence(load_case(file))` is the same sequence.
  - No `width`/`nely`: a 2D model extruded along y is a 3D case of x–z shapes (they extend along y), its y sides roller
    by default as the extruded form forced. EasyDraw has the same single 3D form.
- **Zones:** `Zone(name, shape)`, geometry only; a zone's constants are its `properties` (any `get_material()` key or `v`,
  initial velocity; two (x, z) components in 3D). `Zone`, `Layout`, `Settings` and the shapes are EasyDraw's
  (`lib/EasyDraw/src/{shapes,layout}.jl`, imported and re-exported in `boot.jl`), where a zone's values can be anything;
  `Case` checks them against `get_zone_properties()` (an unknown one errors when the case is built, naming the zone). Shapes: `Polygon` (x–z, even–odd, extruded in 3D; several outlines, `Polygon(rings)`, make one zone of
  several parts or with holes: flat `vertices` plus `sizes`, `polygon_rings`), `Block(lo, hi)` (bounds
  included; D coordinates, or two for an extruded block), `Ball(centre, r)` (disk, sphere, or cylinder
  along y), `Region(f)` (a predicate on the point, code only, not writable to TOML). `Block` is not named
  `Box` because GLMakie exports `Box` (ambiguous when both are loaded). A point belongs to the **last** zone containing its sub-cell
  centre (`case_points`); unset constants come from the case's defaults (`continuum_constants`); the random field (its `grf`)
  perturbs the cohesion of every point about its zone's `c0`, bounded below by its zone's `cr`, evaluated over all
  points at once (the RNG sequence of the old generators). Until Phase 4 step 3 a zone setting `c0` was left
  unperturbed; the shared description's continuum does not say which zone set a value (each zone's model holds all its
  parameters), so the field now centres on every zone's value (the examples unchanged: none sets `c0` with the field on).
- **`discretize(C; nel, ni, bcs, basis, dtype, grf) → Discretum`** (`src/home/init/case/discretize.jl`, Phase 4 step 3):
  the case's continuum (EasyDraw's `Continuum`, `case_continuum(case; catalog=get_case_catalog())`, both re-exported)
  made discrete: the mesh (`setup_mesh(L, nel, bcs, T1, T2)`), the points (`continuum_points`: the zones' models' parameters
  by ElastoPlasm's names, a parameter the model lacks `get_material()`'s; one model for every zone; refused: `phi_drop`,
  `soft_*`, `psi`, the solid's `beta_s`/`chi`, a freezing curve, a temperature not by zone) and the basis
  (`setup_basis(mesh, mpts, basis)`), no solver needed. `get_case_catalog()` is `description_catalog()` with
  `get_catalog()` over it. `setup` and `case_points` are built through it, every setup bit-identical.
  `discretize(case; overrides…)` reads a case's grid, sides, random field, basis and precision (`case_numerics`).
- **`sequence(case; overrides…) → Sequence`, `solve!(D, S; folder, output, append) → D`** (`src/home/core/solve.jl`,
  Phase 4 step 4b): the case's periods (`case_evolution`), each equilibrium's load steps and the numerical options
  (`case_numerics`); `sequence(periods; load_steps, overrides…)` in code.
  `period_kind`: an equilibrium → dynamic relaxation (`elastoquasistatic!`, plastic per the period, no time passes);
  a dynamic period → `explicit!` (the one explicit loop, which replaced `elastodynamic!`/`elastoplastic!`; the gravity in
  full, or ramped over the period's `Ramp` from its start); the temperature alone → `thermodynamic!`; refused: a
  duration without inertia, a load history, pore pressure, conditions changed after the first period. `solve!` runs the
  periods after `D.period`, compiling a solver per period for the discretum's types (`build_solver`, the solution the
  period's) and an internal `Problem` on the discretum's parts (`period_problem`), recording output (a frame per
  checkpoint, each named after its period) and a plot per period; a dynamic period advances `D.t` by its duration.
  Every example's run was bit-identical to `execute!`'s at `-t 1` (4b), and again after the old API's removal (4d).
- **`Run` and `setup`** (Phase 4 steps 4c–4d, `types/problem/run.jl`, `api/io/run.jl`): `Run(D, S; folder)`, what a
  `.jld2` holds (`save_run`/`load_run`, `<folder>/<name>_run.jld2`); `setup(case; folder=case_folder(case),
  overrides…)` builds it (`discretize`, `sequence`), logs it, plots the initial fields, writes the case TOML beside it,
  removes a stale output and saves it, returning the path; `solve!(file)` runs it.
- **`PointData`** is the explicit per-point contract (`xp`, `vp`, `zone`, `c0`, `cr`, `phi`, `Hp`, `E`,
  `nu`, `rho0`, `n0`, `T`, `cp`, `k`) that `setup_mpts`/`build_solid_phase`/`build_thermal_phase`/
  `setup_cmp` read; `PointData(xp, ni)` is a uniform default material (used by `sfrac.jl`'s
  quadrature points). `mpts_populate(props; ni)` gives the candidate positions both use.
- **TOML** (`save_case`/`load_case`): a case file is its layout's file with its settings (EasyDraw's
  `save_layout(file, layout, settings)`, `load_layout` + `load_settings`), SI throughout (φ in radians): the geometry
  **by part** (EasyDraw's format since `feat-continuum`, from PFEMDraw): `[space]` (`L`, `nel`, `ni`) with
  `[[space.zone]]` (name, `shape = "polygon"`/`"block"`/`"ball"`); each value in the table of its key's first part,
  the physics in the shared description's keys: `[material.zone.<name>]` and `[material.zone.<name>.mechanical]`,
  `[fields.zone.<name>]` (each zone's constants, `T0`, `v0`), `[material.defaults]` (the material overrides),
  `[material.mechanical]` (`law`, `model`, `behaviour`), `[fields]` (`T = "on"`), `[evolution.sides]` (the examples'
  files write every side, as the shared default is free while ElastoPlasm's is roller), each equilibrium's
  `load_steps` on its `[[evolution.period]]` (shared since 2026-12-24); then ElastoPlasm's own option sections in the
  method container, `[solver]` with `method = "elastoplasm"`: `[solver.basis]`, `[solver.stab]`, `[solver.grf]`, …
  (booleans, numbers and number lists as such, other values as their `get_option()` label, quantities by key;
  `option_value` maps back and accepts any number for a numeric option), read by `solver_options` (EasyDraw's
  `case_solver`): a container tagged for another method (PFEMlasm's) is ignored with a message and `get_default()`'s
  options used, its zone values (`solver.…`, PFEMlasm's elements per zone) skipped (`own_solver`), so ElastoPlasm sets
  up PFEMlasm's files when the physics is ElastoPlasm's (checked on 2026-12-24: its slump, column and column by groups
  set up; the others refused on their physics: pore water, freezing, dilation ψ, an equilibrium without gravity), and
  PFEMlasm, on EasyDraw since then, sets up ElastoPlasm's six examples (warning on `cr`, `v0`, `run.folder`, which it
  does not read); a top-level table that is
  neither a shared part nor `[solver]` is refused. Then `[run]`. The examples' files were rewritten in these keys on 2026-12-17 (with `cases/make_cases.jl`, since deleted), each setup
  bit-identical; a file in ElastoPlasm's own keys of before (`[case.zone.<name>]`, `[material]` with `elastic`/`plastic`,
  `run.thermal`) is refused, naming the key to write. Geometry and settings can also be files of their own
  (`save_layout(file, case.layout)`, `save_settings(file, case.settings)`, `load_case(geometry, settings)`). A file of
  a format before (`[domain]`, `[[zone]]`, `[settings.*]`, top-level `[sides]` …) is refused by EasyDraw since its
  audit of 2026-12-24 (it read them until then), saying to write the file again. `load_case` refuses a case file of the older format (`bcs`,
  `[material]`, `[solver]`, φ in degrees; the user chose dropping them over a converter): set it up again from its
  example. Every example rebuilds identically from its file (each array of the problem).
- **Checks:** `check_case(case; overrides…)`: the geometry and physics: an error (no material points), warnings
  (zone outside the domain, zone without points), info (points, elements); then how it is solved: an error (a sequence
  `sequence` refuses; an equilibrium with hypoelastic, or with aggregation on another basis than `gimpm`/`smpm`),
  warnings (elongated cells under an equilibrium, a ramp longer than its period, 32-bit with GIMP), info (each
  equilibrium's load steps; `estimate_dt`, `get_dt` at rest, tested equal to it, and the steps over the dynamic
  periods). Until 4d there were two, `check_case(case)` and `check_case(case, solver)`.
- Verified: every example's setup bit-identical to the old generators (`test_setup.jl`, a stored
  digest reference; the collision as a point set, its disks now interleave); the standard slump run
  bit-identical; the §4.3 block under dynamic relaxation bit-identical single-threaded (with 8 threads it
  varies by ~1e-10 m between runs of the same code: atomic summation order).

### Drawing a case

```julia
using ElastoPlasm
case = draw_case()                       # opens on the Layout step, blocks until Create…; returns a Case
case = draw_case(example("slump"))       # edit a case
case = draw_case("layers.toml")          # or a case file
solve!(setup(case))
```

- **The window is EasyDraw's** (`lib/EasyDraw/`, EasyDraw.jl, a package and repository of its own included as a git
  submodule, usable without ElastoPlasm, e.g. for finite differences or finite elements; its `README.md` and its documentation site, `docs/`, with a guide to
  the window and screenshots retaken by `docs/shots.jl`): it edits an `EasyDraw.Layout` (domain, zones, a boundary kind per
  side, the zone properties' defaults, options, run settings) with what a host's `EasyDraw.Catalog` offers (zone
  properties, boundary kinds, options, run settings as `Field`s: menu, numeric, integer, list; a display `scale`,
  `min`, `show_if`), TOML both. ElastoPlasm is one host: `get_catalog()` (`src/home/api/solver/catalog.jl`, beside `get_default`/`get_option`) builds its catalog
  from `get_option()`, `get_default()`, `get_material()` and `get_load_steps()` (no hand-written copy) as plain data, a `Dict` shaped
  like the catalog's TOML, which EasyDraw reads (`EasyDraw.Catalog(dict)`; `draw` and `write_catalog` take either), so
  ElastoPlasm builds no EasyDraw type for it (the user's request: it first built `EasyDraw.Field`s, tying ElastoPlasm to
  EasyDraw's API rather than to the file format); EasyDraw stays a dependency for the shapes and `draw_case`.
  The window edits a case (`src/home/script/draw/draw_case.jl`): `draw_case(case)` is `EasyDraw.draw(case;
  catalog=get_catalog(), case_hooks()...)`, all four pages; `assign_case(case)` is `EasyDraw.assign(case; …)`, the
  Physics, Options and Create pages on the same geometry (another set of values; "Start from a file…" takes a case
  file's settings). `case_hooks()` gives what a file cannot, on a case: the checks (`check_case(c, Solver(c))`), what
  Create… writes (the case with the chosen folder as its run folder, as `<name>_case.toml`; it returns that case, which
  the window returns), what "Start from a file…" reads (`load_case`), the title.
  - **The window is not optional** (the user's decision: EasyDraw exists to draw interactively): QML is one of
    EasyDraw's dependencies, so `draw`/`draw_case` work without `using QML`. It was an extension (`EasyDrawQMLExt`, QML a
    weakdep the user installed in the default environment with Qt pins) until then. **QML loads with the first window, not
    with `using`** (`qml()` in `window/window.jl`: `Base.require(EasyDraw, :QML)`, its functions called through
    `invokelatest`): loaded with EasyDraw, it made `using ElastoPlasm` take 15–20 s instead of 4.6–5.8 s (QML itself
    ~8 s, mostly CxxWrap compiling, then ElastoPlasm's code recompiling, ~8 s more, as QML invalidates it); lazily,
    `using ElastoPlasm` is unchanged and `using EasyDraw` alone takes 0.01 s. A session's first window takes ~20 s
    (QML ~8 s, then compiling the window's code), the next ones 0.6 s; the very first in a new environment took ~2 min
    once (first-time caches). Checked in a fresh environment with EasyDraw alone (no ElastoPlasm): it resolves the same
    QML and Qt, and the window opens without `using QML`.
    In ElastoPlasm's environment the resolver keeps QML on Plots/GR's Qt (QML 0.12.1, jlqml_jll 0.9.0, every Qt6 library
    6.8.2), so the `_qt_version_tag` failure of a QML built for another Qt, which forced the pins while QML lived in
    another environment, cannot happen.
  - **Between the two, without loss** (asked for: "seamless compatibility"). *Points:* the window's preview,
    `EasyDraw.points`, `check_case`'s counts (`case_zones`) and the simulation's material points (`case_points`) are the
    same to the bit: one lattice, `EasyDraw.subcell_centres` (the range arithmetic of `mpts_populate`; the preview's own
    `(i - 0.5)h` formula differed by up to 7e-15 m, so a point on a zone's edge could change zone), and one membership
    rule, `EasyDraw.zone_at(zones, x)`, which `case_points` calls (setups bit-identical, `test_setup`). *Files:* a case
    file is a layout file, so `draw_case`, "Start from a file…" and `setup(load_case(…))` take a layout drawn
    with `get_catalog()` in EasyDraw alone, and EasyDraw opens a case file as it is. *Functions:* a `Case` works wherever
    EasyDraw takes a layout, through `case.layout` and `case.settings` (`zone_at`, also 3D, `zone_index`, `property` with the case's
    material as defaults, `points`, `partition`, `write_geo`, `save_layout`), exported by `using ElastoPlasm`; on a 3D
    case the x–z ones work in its x–z plane, while `check_case` counts the 3D points. *Option values:* a case file (`option_value`) and the
    window (`EasyDraw.field_value`) parse them separately, so `test_draw` checks they agree on every option over a set of
    inputs (438 cases); it found `option_value` accepting `Inf`/`NaN`, now refused as the window does.
  - Until `feat-easydraw-package` the window was ElastoPlasm's extension `ext/DrawQMLExt/`, editing a `Case` with
    ElastoPlasm's tables built in.
  - **The window is built from separate pages** (branch `refactor-case-in-easydraw`; the user: "only define one page at a
    time, but the window dynamically construct panels accordingly to the context", with the goal "make things
    independent of each other wherever possible"). Each page is a type and a folder, `lib/EasyDraw/src/pages/<page>/`, one
    Julia file and one QML file (`LayoutPage`, `PhysicsPage`, `OptionsPage`, `CreatePage <: AbstractPage`, `page.jl`):
    its panel data (`page_json`, the panel carries the page shown only), its calls (`page_calls`, registered for the
    window's pages only, names unique across pages, tested together with every `Julia.…` call in its QML file being
    registered), its canvas behaviour (`press!`/`move!`/`release!`/`key!`, `page_overlay`; defaults: pan, select a zone,
    undo the page's part). The frame (`window/EasyDraw.qml`, `frame_calls`) is the canvas, the tabs, "Start from a
    file…", the status line, the points toggle and Fit view; it loads the page shown with a `Loader`
    (`setSource(url, { frame })`; each page imports `jlqml` for the `Julia` object) and knows no page. **Which pages: the
    function opening the window**, so EasyDraw's API follows the types: `draw(layout) → Layout` (Layout, Create; no
    catalog), `draw(case; catalog) → Case` (all four), `assign(case; catalog) → Case` (Physics, Options, Create, the
    layout shown, a click selects, no shape edits). The state is split the same way (`src/editor/`): `Geometry`
    (`geometry.jl`, the layout drawn, its tools, the picture, its own undo; it knows no values), `Values` (`values.jl`,
    the settings, each zone's values by the zone's **id**, so that they follow a rename and come back with an undo; their
    own undo), and the `Editor` composing them with the pages, the view and the host's hooks (on a case: `check(case)`,
    `save(case, folder)` returning the case written, `load(file)`). Screenshots are taken by page name
    (`shots=(dir, [:layout, :physics])`, `layout.png`, …). It replaced one `Editor` holding every concern, one QML file
    with four fixed tabs and a panel carrying every page's data (where Physics showed nothing without a catalog, the
    user's report that started this).
  - EasyDraw's `src/editor/` is everything that needs no Qt (tested without a window): `editor.jl`, the
    state and every edit as a plain Julia `Editor` (`press!`/`move!`/`release!`/`key!`, `set_domain!`, `set_option!`,
    `set_run!`/`pick_run!`, `ready!`/`create!`, `load!`, …); `helpers.jl`, GUI-independent pieces (the preview points
    `drawn_points`, `snap_point`, `insert_on_edge!`, `delete_vertex!`, the options' nested storage); `view.jl`, the
    JSON the window reads (`background_json`, `overlay_json`, `panel_json`). `src/window/window.jl` (beside
    `EasyDraw.qml`) keeps only the QML glue: one table, `qml_calls()`, of what QML may call by
    name, mostly `act(f)` (the open editor, QML strings as Julia strings, returns nothing), so a call cannot
    be defined and left unregistered; any parsing or logic lives in `editor.jl`, tested without Qt. QML counts from 0, Julia from 1: every index crosses through `qml_index`/`julia_index`
    (`view.jl`), and the QML file does no index arithmetic: it gets the tabs and the current one (`panel.tabs`,
    `panel.tab`, three fixed tabs) and the page (`panel.page`), and `set_step` takes a tab, which Julia maps to its
    step.
  - **Cost per mouse move.** The canvas has two layers (`background_json`/`overlay_json`): the
    background (grid, domain, sides, the zones' fills and the points over them) repaints after an edit,
    a zoom or a resize; the overlay (outlines, vertices, the polygon being drawn, the cursor, the
    handle) at every move. A move repaints only the overlay (the panel and `check_case` refresh after
    an edit, on release, on keys and buttons), and the cursor coordinates are drawn on the canvas
    (`readout`), not in the status line. The preview points, the checks and the points' JSON (pixels,
    0.1 px) are cached in `editor.cache` until what they depend on changes (`preview_points`, `checks`,
    `points_json`); while vertices are dragged the preview keeps the last points and follows on release.
    Measured per move (`move` + `scene`, 40 moves, a slope polygon): 628 points 8 → 1.1 ms, 15,700
    points 1,466 → 2.2 ms, 62,800 points 19,557 → 5.2 ms. Most of the old cost was quadratic: the
    points' pixel list was built with `reduce(vcat, …)` over one vector per point. The Qt side, timed in
    the window offscreen (`Date.now()` around each layer's paint): with one layer, every move re-parsed
    and redrew all the points, ~70 ms at 62,800 points (15 ms Julia and the string to Qt, 19 ms
    `JSON.parse` of 0.8 MB, 35 ms drawing); with the overlay, a move costs ~1 ms at any size (<0.5 kB).
  - `EasyDraw.qml` is only a view: two `Canvas` layers draw `Julia.background()`/`Julia.overlay()`, the panel reads
    `Julia.panel()`, both JSON strings (nested vectors don't convert through QML.jl, and property-map
    updates arrive asynchronously), and each widget calls one of `qml_calls()` through `win.act(() => Julia.…)`,
    which refreshes the panel and canvas after it. The calls are registered (`QML.qmlfunction`) by
    `EasyDraw.window` for each window (`register_functions`), not in
    `__init__`: QML.jl forgets them when a window's application ends, so a second `draw_case` in the
    same session got a `Julia` object without them ("Property 'panel' … is not a function").
  - Offscreen (tests, CI): `QT_QPA_PLATFORM=offscreen QT_QUICK_BACKEND=software
    QT_QUICK_CONTROLS_STYLE=Fusion`; `draw(layout; shots=(dir, steps))` (or `draw_case(case; shots)`,
    `EasyDraw.window(editor; shots)`) saves a PNG of each listed step and closes (`grabToImage` on a child item: the window's `contentItem` gives an empty image).
    **Not what a user sees on macOS**: without the style override the window uses Qt's native macOS style,
    which follows dark mode and cannot render offscreen (it crashes in `QMacStyle`). Check a visual change
    there too, with `QT_QPA_PLATFORM=cocoa` and no style or backend override (the window shows for the shots
    and closes). Found that way: a fixed grey (`#444`) status line invisible on the dark panel, and a `Frame`
    without margins in that style (the picture's panel is a `GroupBox`); help texts are the palette's text
    at `opacity: 0.6`, not a fixed `gray`.
- It edits 2D (x–z) problems whose zones are polygons, two-coordinate blocks (opened as their
  rectangle, same points) or two-coordinate balls (circles: `DrawnRegion` with `centre`/`radius` and no
  vertices, kept as a `Ball`, so the points are the same; New zone ▸ Circle draws one, centre then a point on it;
  its centre and radius handle drag, and the panel types its centre and radius); a `Region` or a 3D
  problem is refused. The preview uses each zone's own `inside` rule (`shape_of`), so it equals
  `case_points` (checked on the collision case). Zone properties it does not
  show (`v`, `Hp`, `n0`, `cp`, `k`), the problem's material and its thermal flag are carried through.
- The four pages (`draw(case)`'s; `draw(layout)` has Layout and Create, `assign` all but Layout), the geometry then the physics, as the model's `Layout` and `Settings` (asked for: "would it not be better
  to have both domain and zone on the same page?", then "the point was also to decouple geometry from physics"; it had
  Domain and Zones apart, the canvas doing only one of them on each, and each mixing geometry and values): **Layout**,
  the geometry, the domain and the zones' shapes on one page and one canvas mode. It holds "Start from a file…", then the **Domain** section (always
  shown; a fold was tried and dropped, the user: "no need to make Domain collapsing"): first a choice, *Domain* or *Picture to draw on*, the latter with its own panel, below; drag the handle, which
  sits off the domain's upper-right corner (`handle_point`, 1.2 `tol` along each axis, picked within 0.5 `tol`, so a
  zone's vertex at the corner, picked within `tol`, stays the zone's; hidden while a zone is drawn; `fit!` leaves a 4%
  margin so that it is in view), snapped to a tenth of the order of
  magnitude, `nice_step`, or type `Lx`, `Lz` and the cell size `h`, square cells, `nel_for`; a
  width along y for 3D, `nely` from `h`; points per cell. Undo covers everything the Layout and Physics steps edit (a
  `Snapshot` holds the zones, the domain, the defaults and the sides). Then the zones (the editor below: the list, the
  name, "+ New zone ▾", which opens a menu of shapes, `new_zone!(e, shape)`: Draw (a polygon,
  vertex by vertex), Rectangle (two opposite corners; every corner lying on another zone's edge splits
  it), Triangle (three corners, closes by itself), Circle (centre, then a point on it); the vertex last
  clicked or dragged (`picked`, outlined on the canvas) has one row, x and z typed exactly and "×"
  deleting it, `set_picked!`/`remove_picked!`, which move or delete it in every zone sharing it, through
  undo; the vertices are not listed), **Physics** (the settings' `zones`, `defaults` and `sides`: the selected zone's
  values, the catalog's zone properties, for ElastoPlasm c₀, cᵣ [kPa], φ [°], T, E [MPa], ν, ρ₀, φ hidden when the options
  pick `material.plastic = "VM"` (its `show_if`), each with its default beside it (the case's material, else the
  catalog's; since `feat-continuum`, PFEMDraw's page, the defaults have no rows of their own: `set_default!` remains,
  not shown); the catalog's sections, each a check box unrolling its options and values; one drop-down per side, its kinds and colours the catalog's; on the canvas a click selects a zone
  and a drag pans, no shape is edited), **Options**, always shown (**Load catalog…** first, moved there from the domain:
  the user's decision; "This catalog has no options." when it has none; then one row per catalog option, every section
  (the first part of its key) under its heading (a drop-down picked one section until `feat-continuum`):
  checkbox, name, drop-down; numeric fields take any typed value plus presets; picking or typing a
  value ticks the box, unticking restores the default; multi-selections such as `plot.what` are
  checkbox grids; for ElastoPlasm every `get_option()` field but `dtype.T0`/`bits` (the one `precision` choice sets
  them) and `solution` (it follows the workflow)) and **Create** (named Run until the user pointed out that a generic
  layout has no run: the catalog's run settings under a Run heading when it has some, a drop-down or a field
  each, shown by `show_if` (ElastoPlasm has none since Phase 4 step 4a); the host's checks live, `check_case` for
  ElastoPlasm; then **Create…** and **Cancel**). Since `feat-continuum` two more pages come from PFEMDraw:
  **Boundaries** (sides and groups of nodes picked on a host's mesh, `draw(case; mesh)`; ElastoPlasm passes no mesh)
  and **Workflow** (the settings' `sequence`, shown when a catalog has `sequence` fields): ElastoPlasm's catalog gives
  `evolution.analysis` (`static`, `dynamic`), `elastic`, `duration`, `ramp` and `sequence.load_steps`, so its window
  edits a case's periods there (before Create).
- A picture to draw on (a scanned section or a map, any image Qt reads), drawn under the grid at an
  adjustable opacity (`Backdrop`: file, pixel size reported by a hidden QML `Image`, lower-left corner and
  width in metres, the height from the aspect). The Domain section starts with a choice, *Domain* (sized by
  hand) or *Picture to draw on* (`use_picture!`, `editor.picture`): the latter opens the file dialog and
  shows the picture's own framed panel, in the order picture → scale → placement; *Domain* again hides the
  picture and keeps it. (It used to be a sub-section in the middle of the domain fields, with a separate
  "Apply" and "Fit domain to picture"; the user found the import hard to follow.) The picture opens across
  the domain's width; its scale is a scale bar ("Measure a scale bar": click its two ends on the canvas, a
  crosshair meanwhile, then type its length and Enter: `apply_scale!(e, text)`, a uniform scale about the
  picture's corner) or its width typed. **The domain follows the picture**: once it is loaded, and after
  every change of scale or lower-left corner (`x0`, `z0`, 0 by default; negative crops it), `fit_domain!`
  sets the domain from the origin to the picture's far corner, in whole square elements of the current `h`
  (the nearest number: a measured scale gives an arbitrary size, otherwise slightly elongated cells, which
  `check_case` flags under dynamic relaxation beyond 1%); `Lx`/`Lz` typed afterwards still change it. Checked
  offscreen on a 1000 × 500 px section with a 5 m scale bar (49 px/m): measured on the picture shown 10 m
  wide, it gives a picture 20.41 m wide and a 20.5 × 10 m domain of 41 × 20 elements at `h = 0.5`. A drawing
  aid only: not saved with the case (TOML).
  - **Loading, two Qt traps** (both hit by the user on a macOS screenshot, invisible in the tests until the
    window test loaded a picture, `EasyDraw.window(editor; shots)`): the hidden `Image` loads a local file at once,
    inside the refresh that set its source, so its size report (another refresh) is deferred with
    `Qt.callLater` (called directly: a binding loop on `source`; `asynchronous: true` delayed the report
    past the first paints instead). And the canvas's `loadImage` of a picture Qt already holds (the hidden
    `Image` loaded it) completes at once *without* `imageLoaded`, so the canvas draws it in the same pass
    when `isImageLoaded` turns true; before, the picture stayed blank until the next repaint (another tab, a zoom).
- Only the tabs and the status line are always visible. "Start from a file…" (top of the Layout
  step) loads a file through the host's `load` (`load!`; a case TOML for ElastoPlasm, a layout TOML by default;
  replaces the whole state and clears undo). "Load catalog…" (top of the Options step) replaces the catalog with a TOML file's (asked
  for: a friend loads their own solver's catalog; `load_catalog!`): each zone keeps all its properties, shown or carried
  by the new catalog's list (in the undo steps too), still-valid option overrides and run settings kept, the old
  catalog's others dropped, a host's own run settings kept, an unknown side kind set to the default; not undoable. `draw`'s
  `catalog` may itself be the file (`Catalog(file)`). Checked by loading ElastoPlasm's catalog file
  (`write_catalog(file, get_catalog())`) into a window opened with a two-field catalog: the Options tab appears, a zone's
  `rho` stays carried. **Create…** (end of the
  Create step) runs `check_case` first (`ready!`: errors block it, warnings need a second click), then opens
  Qt's folder dialog (choose, or make with its New Folder button): `create!` sets the run's folder
  (`run.folder`), writes `<name>_case.toml` there and closes with the case;
  `setup` then writes the simulation (`.jld2`, plots, outputs) into that folder instead of
  `dump/<name>/` (a plain name, as for cases made in code). There is no Save…: the case file is written by
  Create…. The dialogs start in the current directory (`draw(…; startdir=pwd())`), not in `dump/`,
  the solver's scratch folder (`clean_dump()` empties it).
- Editing: clicks snap to existing vertices, then edges, then the sub-cell lattice `h/ni`
  (`snap_point`; particles sit at sub-cell centres, so never on a vertex), within a snap radius of 1.5%
  of the visible area (`tol`), so it follows the zoom (`zoom!`; the same radius picks vertices, edges
  and the domain corner). The cursor is grey when no zone is drawn, red while one is (with a crosshair
  pointer and "+ New zone" highlighted), and its shape says what it snapped to: a square on a vertex, a
  diamond on an edge, a ring on the lattice (`cursor_json`). While a zone is drawn, from
  its third vertex on, the cursor snaps onto its first vertex within the snap radius (a larger green
  ring, readout "click to close the zone"), and that click closes it, exactly there: no right click or
  Enter needed. With fewer vertices a click there is refused rather than repeating the vertex. The line's
  other vertices are not snap targets (the outline would touch itself). A vertex drawn onto an edge
  is also inserted into that edge, and dragging moves every zone's vertex at the same place, so shared
  boundaries stay shared (closing a zone inserts its edge-snapped vertices themselves,
  `insert_on_edge!(…; exact=true)`: projecting them again moved them by round-off, so the two zones'
  copies differed); clicking an edge inserts a vertex (`insert_on_edge!`), right-clicking deletes
  one (`delete_vertex!`); each zone is drawn where it applies, since a point belongs to the last zone containing it:
  its fill and solid outline outside the later zones that may cover it (`later`, by bounding box; canvas clips,
  even–odd as `Polygon`'s rule), faint dashes under them (asked for: a first region crossed by later ones still showed
  its whole polygon, though its points already went to the later zones). **Drawing a zone cuts it out of the earlier
  zones** it overlaps (`cut_earlier!`, asked for next; the user chose automatic over on demand): their outlines then
  follow it, sharing its vertices (where outlines cross, the new zone gets a vertex too), so a zone may get several
  outlines (parts, holes); one covered entirely is removed; a cut circle becomes a polygon. The points do not change
  (the new zone won them anyway), checked against the priority rule in EasyDraw's tests, but for a cut circle's next to
  its arc; a circle cuts as an inscribed 32-gon, whose slivers it still wins. Deleting or moving the later zone then
  leaves a gap (undo restores it, one step with the drawing). `cut` (`cut.jl`): the edges of both split where they
  cross or touch, each piece kept when the difference lies on exactly one side of it (probed 1e-7·L away with the
  even–odd rule), chained into outlines turning most to the left; probing sides keeps snapped, shared edges exact.
  Overlaps remain possible (cases written in code, vertices dragged into another zone): the display above shows them.
  The selected zone stands out (asked for:
  a 3 px outline against 2 px was hard to tell): drawn last, a glow and a thick line inside its own area, also along
  the later zones' edges that cut into it, larger white-edged vertices and a stronger fill, the others thin and
  faded, its colour as a swatch beside the zone list; a click inside a zone selects
  it (the topmost, as `case_points` assigns; `clicked`, on release, unless the press became a pan); navigating (asked for once zoomed in to draw: there was no pan, and no way back but
  zooming out): a mouse wheel zooms about the pointer, a trackpad pans with two fingers (`pixelDelta`) and zooms
  with a pinch (`PinchHandler`) or Cmd/Ctrl + scroll (`wheel!`); dragging the empty canvas (a press that starts no
  edit, any tab) or the middle button (anywhere, also while drawing) pans, the grabbed point kept under the cursor
  (`grab`, `pan!`); "Fit view" (canvas corner) recentres on the domain (`fit!`, as switching tabs does; the same fit on every
  step: the old Domain step used to show 1.4 times the domain, room to drag its corner, which left the canvas half
  blank; a drag continues outside the canvas and the view refits on release). x and z
  keep equal scales and the axes fill the canvas: `transform` widens the visible area about its centre along one
  axis, so there are no blank margins outside the axes, only coordinate space beside a domain whose proportions
  differ from the canvas (the user chose this over independent scales, which fill the canvas with the domain but
  stretch the picture, circles and slopes, and would need snapping in screen distances); undo/redo (Cmd/Ctrl+Z,
  Shift+Cmd/Ctrl+Z, buttons) keeps snapshots of the zones. The points to be created are previewed
  (`drawn_points`).

### Recording a run (HDF5 output)

```julia
case = example("slump"; cli()..., plot=(; status=false),
                  output=(; status=true, every=0.5, what=(; point=(; solid=["u", "p", "epII"]))))
file = setup(case)
solve!(file)                                                        # writes <name>_output.h5 beside the .jld2
f    = replace(file, "_run.jld2" => "_output.h5")
output_series(f, "point/solid/p"; point=30)                         # (; t, values, loadstep)
plot_output(f, "point/solid/p"; frame=7); animate_output(f, "point/solid/p"); plot_series(f, "point/solid/p"; point=30)
```

- **Configuration:** the `output` solver section, `(; status, every, what)`; `what` mirrors
  the data model, `point = (; base, solid, fluid, thermal)` and `mesh = (; solid, thermal)`, each a
  list of keys from `quantities()` (`src/home/api/io/quantities.jl`, shaped like `what`: point base
  `x J n Omega ell`, solid `u v p dev epII epV rho q umag vmag c0 phi0`, thermal `T`; mesh solid `v a m`,
  thermal `T`). `quantities()` is the one table of what can be plotted or recorded: per quantity its
  extractor (a frame in SI), readable `name`, SI `unit`, and for the plottable point ones (those with a
  `label`) the displayed unit and factor, colour map and limits. `plot.what` picks from the plottable
  keys (`plottable()`), `get_option()` derives both lists from it, the window and the CLI show the
  readable names (`shown_name`; an older case's `plot.what` written by name still loads). A new quantity
  is one entry there. Partial selections merge per field; a phase the problem lacks is skipped with a
  warning. Multi-selections are any non-numeric option whose default is a list (`multi_select`):
  `plot.what` and these lists, checkbox grids in the window, all on its "output" page (`point · solid`, `mesh · solid`, …; a list
  with nothing to pick, such as the fluid phase's, is not shown).
- **File:** one array per field, frames last (`/point/<phase>/<field>`, `/mesh/<phase>/<field>`),
  chunked per frame, deflate 3, Float64; `/frames/t` (a time, or a load step:
  `/frames/loadstep` 1), `/frames/step`, `/frames/workflow` (the period's name,
  `"period 2 (dynamic, plastic)"`; the dataset keeps its older name); the grid,
  the initial point properties and attributes (case TOML, version, laws). Each field's dataset has the
  attributes `name`, `unit` (SI) and, when plottable, `label` (LaTeX); `/frames/t` has `unit = "s"`
  (`load_output(f).info`, `output_frame`'s `info`). Plain HDF5 (h5py etc.).
- **When:** dynamic periods stop on the `plot.freq` grid and the `output.every` grid, each ending at
  the period's end time (`checkpoints`, `explicit/get.jl`; without output exactly the plot stops, so
  results are bit-identical with output off); an equilibrium records each load step; `solve!`
  records the initial state and the state each period ends on. The recorder lives in
  `task_local_storage` for the run (`record!` does nothing without one), so workflow signatures and
  closures are unchanged. The file is `output` (default `<folder>/<name>_output.h5`, `output_file(folder)`):
  `solve!(file)` appends (it continues the saved state), an in-memory `solve!(D, S; output, append=false)` starts a
  new one, `setup` removes a stale one. Adding stops changes the time-step sequence
  (`get_dt` clips at each stop), so a run with a finer `every` than `plot.freq` differs slightly
  from one without output.
- **After the run:** `output_series`, `output_frame`, `load_output` read it; `plot_output`,
  `animate_output`, `plot_series` draw from the file alone (live-plot colour maps, units and limits
  where the field matches a plot variable). Checked: a frame drawn from the file matches the live
  plot of the same time; `test_output.jl` covers shapes, cadence, last frame = saved state, append,
  skipped phases, load steps and the plotting.

### Running on a GPU (explicit path)

```julia
using CUDA, ElastoPlasm               # CUDA in the environment: UnifiedBackend's CUDA extension registers the GPU
case = example("slump"; backend=(; select="device"))
solve!(setup(case))        # its dynamic periods on the GPU; results back on the host
```

- `backend.select = "device"` picks the first GPU UnifiedBackend registered (CUDA, ROCm); without one, the host, with
  a message. The kernels are built on its backend (`exec_backend`), each dynamic period moves the discretum's parts there once and
  copy them back at the checkpoints that plot or record, and at the end (`to_device`/`to_host!`, `core/device.jl`), so
  plots, HDF5 output and the `.jld2` are as on the host; a saved run reloads anywhere, on that machine's device
  (`persistence.md`). Same precision as on the host (`dtype`); Float64 atomics need compute capability ≥ 6.0, and
  consumer GPUs run Float64 much slower than Float32.
- Not yet on a device: equilibria (dynamic relaxation) and heat-only periods refuse it with an `ArgumentError`.
- Results differ from a host run by round-off (`gotchas.md`): compare with a relative tolerance.
- **Validation on an NVIDIA machine:** `julia -t 1 test/cuda/validate_cuda.jl` from the repository root (cloned with
  `--recursive`) sets up its own environment (`test/cuda`, gitignored), reports the GPU, compiles and runs a few steps
  of every configuration (all errors collected), compares device and host runs, times a step on both and checks that a
  file saved there loads without CUDA; it writes `dump/cuda_validation/report.toml`. `EP_DEVICE=jlarrays` runs it with
  JLArrays instead, without a GPU (small sizes).

### Running tests / benchmarks

```julia
julia --project=. -e 'using Pkg; Pkg.test()'          # or: include("test/runtests.jl")
```

`test/runtests.jl` interactively lets you pick which `test/testset/test_*.jl` files to
run (auto-runs all of them under `GITHUB_ACTIONS=true`). It swallows exceptions inside
`runtests()`'s `try/catch` (just increments a fail counter) — when debugging a failing
test file, `include()` it directly instead of through `runtests()` to see the real
stacktrace, e.g. as below. `Test`, `BenchmarkTools` and `JLArrays` are test-only dependencies (`[extras]`, installed by
`Pkg.test()`), so outside it put an environment holding them on the load path
(`JULIA_LOAD_PATH="@:<env with BenchmarkTools and JLArrays>:@stdlib"`; `Test` is a standard library). Until the
audit of 2026-12-17 `Test`, `BenchmarkTools`, `Pkg` and `Revise` were dependencies of the package itself, unused by it.

```julia
using Test,JLD2,ProgressMeter,Suppressor,Plots,LaTeXStrings,REPL.TerminalMenus,ElastoPlasm
using BenchmarkTools, KernelAbstractions
import KernelAbstractions.@atomic as @atom
import KernelAbstractions.synchronize as sync
global ROOT, DATASET = joinpath(pwd(),"test"), joinpath(pwd(),"test","dataset")
include("test/testset/test_performance.jl")
```

`test_performance.jl` benchmarks core kernels directly via `solver.cairn.*` (including
`ignite.shpfun!`) and compares against `test/dataset/performance_baseline.jld2` (keyed
by CPU name); delete/update that file deliberately if a change is a genuine, intended
perf shift rather than a regression.

`test_setup.jl` compares every example's initial problem (slump 2D/3D/random field/fine, collapse,
block, column, thermal, collision) with `test/dataset/setup_reference.jld2`: per array its size and a
64-bit FNV-1a digest of its bits, so bit-exact without storing the arrays. Run it after any `init/`
change; regenerate the reference (delete the file) only for an intended setup change, and say why.
`test_case.jl` covers `Case`: shapes, validation, zone membership and overrides, TOML round
trip, `check_case`/`estimate_dt` (= `get_dt`, 2D and 3D), a case read from its layout and settings (a copy, 3D sides, one geometry with two settings files), zone constants reaching the particles,
free option values, periods, `solve!` on dynamic, static and mixed sequences (in memory equal to the file run), and the `Run` (set up, saved, loaded, solved; a short 3D run).
`test_easydraw.jl` runs EasyDraw's own tests (`lib/EasyDraw/test/runtests.jl`, also `] test EasyDraw` in an
environment that has it): shapes, zones, layouts and catalogs as TOML, sampling (`zone_at`,
`property`, `points`), the partition (areas by hand, shared edges, sides, holes, a circle) and its `.geo`, the editor
with a small test catalog and with none, driven as a user would (drawing, snapping and shared edges, drag, undo,
cutting, circles, the picture, domain, sides, zone properties, options, run, Create… (its warning confirmation, the
folder) and loading a file, the caches and the readout, the JSON the view reads); then the window offscreen, a PNG
of each step, twice in one session, then once on a picture (a BMP written by
the test: Qt measures it, the domain follows). `test_draw.jl` covers ElastoPlasm's side: `get_catalog` (every
solver option, the zone constants and `show_if`, the run fields, as TOML), a case's layout through the window and back unchanged, a collision's
preview points equal to the problem's, a case drawn through the editor (options, run, `check_case`, Create… writing a
loadable `<name>_case.toml`, loading a case file), and `draw_case`'s window offscreen.

`test_aggregation.jl` covers the dynamic relaxation's aggregation (`stab.aggregate`) on the §4.3 block at h = 1 m:
the aggregated nodes (on the block's right side and top, extended from interior nodes only, weights summing to 1),
`[E]` extending a linear field exactly, `[E]ᵀ` its adjoint, the aggregated mass equal to the dense `EᵀM̃E`, a
two-step run, and `bsmpm` refused (by the run and by `check_case`).

`test_viscoplastic.jl` checks `stab.eta_vp`: the von Mises, Drucker–Prager and capped Drucker–Prager returns keep the
overstress `Hv·Δλ` (von Mises: its closed form, and the rate-independent limit; capped: on the cone and on the cap, on
the surface when `Hv = 0`, and its constructor's refusal of a tensile strength), and a two-step dynamic relaxation of
the block with it.

`test_device.jl` runs dynamic periods on a device: JLArrays (GPUArrays' reference array, on the CPU; a
test-only dependency, `[extras]`, installed by `Pkg.test()`; the file is skipped without it), registered as a
UnifiedBackend device, with host element access forbidden (`allowscalar(false)`). Five 2D configurations, 3D and
Float32 match the host run to round-off (Float64 1e-9 relative, Float32 1e-5; integers and Bools exactly; see
`gotchas.md`), the device copy holds device arrays only and returns to the same types, and dynamic relaxation and
thermal refuse a device. To run it outside `Pkg.test()`, put an environment with JLArrays on the load path
(`JULIA_LOAD_PATH="@:<env with JLArrays>:@stdlib"`).

`test_basis.jl` builds a small `n×m` mesh and, for every basis kind, sweeps a particle
along the mid-height node row, plotting each tracked node's `Nᵢ(x)`/`∂Nᵢ/∂x(x)` and the
partition-of-unity `Σᵢ Nᵢ(x)` — useful as a quick correctness check on a new/changed
basis kind. Both this file and `test_performance.jl` report numeric checks
informationally (`println`, not hard `@test` gates), deliberately — not every basis
kind is expected to hold exact PoU everywhere, so a strict `@test` would be a false
failure rather than a real regression signal. When adding LaTeX to a generated figure:
wrap genuine math expressions but keep plain identifiers (basis kind names) as plain
strings — a multi-letter plain word in math mode doesn't render reliably under the
default GR backend.

### Controlling solver behaviour via `defaults.jl`

`get_default()` (`src/home/api/solver/defaults.jl`) returns the base `NamedTuple`
config merged by `solver_instr` — this is the single place that defines every tunable
knob and its out-of-the-box value. Its physics sections (`material`, `grf`, `bcs`) are a case's (the laws read
from its continuum, `grf` and `bcs` by `case_physics`): overrides refuse them (`refuse_physics`), and a sequence holds the others.

- `solution` — `"explicit"`/`"implicit"`, kept as text in the compiled solver (`solver.solution`), set per period by
  `solve!` (an equilibrium implicit, else explicit; a case's own value is ignored), printed in the plots' file names
  and the HDF5 attributes. The explicit loop and `thermodynamic!` refuse an implicit solver with an `ArgumentError`
  (`explicit_only`), not silently; `elastoquasistatic!` and `ignite()` take any solver. (A marker type, `ExplicitSolution`/`ImplicitSolution`
  with `ExplicitSolver`/`ImplicitSolver` aliases, did this by dispatch for a while; nothing else dispatched on it, so
  the user chose the text and one check.)
- `dtype` — arithmetic precision (`bits`, element types `T0`)
- `basis` — `which` (`"bsmpm"`/`"gimpm"`/`"smpm"`/`"mlsmpm"`, see `get_basis`), `trsfr` (P2G/G2P transfer scheme: `"std"`/`"tpic"`/
  `"apic"`, see `get_transfer`), `C_pf` (PIC/FLIP blend), `domain` (GIMP's particle-domain update, read by
  `gimpm` only: `"stretch"`, the default, `ℓ = ℓ₀ ∘ diag(U)` after Charlton et al. 2017 and AMPLE Eq 34, or
  `"undeformed"`, uGIMP, `ℓ = ℓ₀`; see `get_domain`, `particle_domain`). `trsfr`/`C_pf` live here
  rather than a separate `transfer` section since `Basis` (the struct) owns both
  `kind` and `transfer` as sibling fields — see "Transfer scheme dispatch" in
  `architecture.md`.
- `stab` — `locking` (F-bar volumetric locking correction on/off), `damping`, `musl`
  (MUSL velocity reprojection on/off — lives here rather than under `basis`/`transfer`
  since it's a stabilization technique applied regardless of transfer scheme), and two small-cut treatments for
  dynamic relaxation only: `sfrac` (fix nodes below a relative solid fraction, default 0.003, `common/sfrac.jl`) and
  `aggregate` (default `false`; aggregate the body's boundary nodes, Sutcliffe et al. 2026 Algorithm 2,
  `dynamic_relaxation/aggregation.jl`, `gimpm`/`smpm` only; replaces `sfrac` when on).
  `eta_vp` (default 0, rate-independent): the viscoplastic regularization viscosity η_vp [Pa·s] of the return maps,
  Perzyna after Popov et al. (2025, Eqs 11-12) by backward Euler, MechanicsSBP's `hencky_dp` form: the returned
  stress stays `Hv·Δλ` outside the yield surface, `Hv = η_vp/Δt` with Δt the explicit time step, or one load step
  (1 s) in dynamic relaxation (so there `Hv = η_vp` in Pa); von Mises measures the yield function as `√(2J₂)`,
  Drucker–Prager as `√J₂` (so the same η_vp is √2 apart); the apex return is not regularized. A numerical parameter,
  not physics (Popov et al.: more of it converges faster but smears the band). It is what lets dynamic relaxation
  finish the §4.3 block at h = 0.25 m (`.claude/bug/fixed/dr-basal-shear-band-tangles-fine-block.md`).
- `bcs` — `dirichlet` boundary condition matrix, one `[lower upper]` row per dimension (a case's: its sides; given
  among a case constructor's solver options, it moves to the case)
- `grf` — Gaussian random field for heterogeneous initial cohesion (`status` toggles it on;
  `covariance` `"gaussian"` or `"exponential"`; `param`: standard deviation `σ`, per-axis correlation lengths
  `Iₓ`, harmonics `Nₕ`, max wave number `kₘ`). Evaluated at the material points' own coordinates
  by `property_field`/`random_field` (`init/mpts/GRF.jl`), following Räss et al. (2019), in
  `reference/library/articles/grf/`.
- `material` — `elastic` (`"hencky"`/`"improved_hencky"`/`"hypoelastic"` — picks both
  the strain kinematics and the elastic law, see `AbstractElasticLaw` in `lagrangian.jl`;
  `"hypoelastic"` is the small-strain Jaumann-rate path, the two Hencky laws are finite
  strain) and `plastic` (`"DP"`/`"VM"`/`"DPC"` — the three `setup_cmp` builds; any other value
  is an `ArgumentError`; `get_constitutive_laws()` maps the names to the points' types; the `retmap` kernel
  dispatch lives on `Point`'s `CM` type parameter, not a runtime string — see "DP/J2
  retmap kernel unification" in `planned-improvements.md`). `"DPC"` is the capped Drucker–Prager of Popov et al.
  (2025, GMD 18:7035; copied from PFEMlasm, `retmap/CDP.jl`): a cone fitted to Mohr–Coulomb (`c cos φ`, `sin φ`, on
  `√J₂`) joined smoothly to a circular tensile cap through `p = −sigt` (`sigt`, the material's tensile strength, default
  0: no tension), no dilation, cohesion softened by `Hp` as DP's, returned by their local Newton iteration with line
  search (§3.6), viscoplastic with `stab.eta_vp` (Eq A17's row `F − Hv·Δλ`). A cohesionless material (`cᵣ = 0`, the
  `collapse`'s) cannot take it with `sigt = 0`: the cap would sit at the cone's apex, which `CappedDruckerPrager`
  refuses. A return that does not converge in 50 iterations keeps its last iterate, unreported.
- `plot` — `status`, `freq` (plot every N `Time` checkpoints), `dpi`, `what` (keys of the plottable
  quantities, `plottable()` in `quantities.jl`, e.g. `["p", "epII"]`)
- `backend` — `select` (`"host"`, or `"device"`: a GPU UnifiedBackend registered, through its CUDA/ROCm extension,
  else the host with a message); `build_solver` stores the selected UnifiedBackend `Platform` as `backend.exec`. (A
  `backend.distributed` option existed for multi-device selection, which nothing used; removed with UnifiedBackend 0.1.0,
  so a case file setting it is refused as an unknown option.)

Two ways to change solver behaviour:

1. **Per-run override (preferred, no code change)** — pass any of these keys as
   keyword arguments to `example(name; …)` (every section) or to `setup`/`sequence`/`discretize`/
   `check_case` (the numerical sections); `solver_instr` only keeps
   kwargs whose top-level keys exist in `default` (unrecognized ones get a `@warn`, not
   an error), then merges them over `default` field by field (`merge_config`): a partial
   section changes only the fields it names (`basis=(; trsfr="apic")` keeps `which` and
   `C_pf`), nested sections recurse (`grf=(; param=(; σ=1.0e4))`), and anything that is not
   a section (values, vectors such as `plot.what`) replaces the default. A nested field
   the defaults lack is an error naming the valid ones (`material=(; elastik=…)`); a
   `dtype` with only `precision` gets its `T0`/`bits`. (Until the merge became per field,
   a partial section silently dropped the other fields, a real bug twice:
   `thermal_problem`'s and `test_basis.jl`'s `basis=(;which=...)` lost `trsfr`/`C_pf`;
   full sections, as most callers still pass, merge exactly as before.) Example:
   ```julia
   setup(example("slump"; basis=(; which="gimpm", trsfr="apic"), stab=(; damping=0.1)))
   ```
2. **Change the package-wide default** — edit the literal value in `get_default()`
   directly. Do this only for a genuine change of the shipped default behaviour, not
   for one-off experimentation (use kwargs for that).

New solver-config knobs must be added as a new key inside the relevant block (or a new
top-level block) in `get_default()`'s `default` NamedTuple, then threaded through
wherever `init_ignite`/`init_mapsto`/`init_update`/`init_implicit` branch on
`instr[:section][:key]` to select kernels — grep those `init_*` functions for the
existing pattern before adding a new one. If the new field belongs on the solver
struct itself (like `run` did), it also needs threading through
`Solver`'s field list (`src/boot/needs/types/solver.jl`), its partial constructor, `solver_config`/`stored_solver`
and the corresponding positional arg in `api/solver/build.jl`'s final constructor call. A new physics option (one a case
holds, like the laws) goes into `get_physics_sections()` and a `Case` field instead.

### Using `cli()`

`cli(; ui::Bool=false)` returns the options chosen, a `Dict{Any,Any}` of kwargs suitable for splatting into `example(name; …)` as
`cli()...` (not into `Solver(; …)`, which refuses its physics sections). **Only what is chosen**: the example's own
defaults (`slump`'s `stab.eta_vp`, `collapse`'s fixed base and laws) and then `get_default()` give the rest. Until the
`slump` example got its own `eta_vp` it returned `get_default()`'s whole tree, which silently overrode every example's
own defaults (e.g. `collapse(nel; cli()...)` lost its fixed base).

- `cli()` (default, `ui=false`) — **non-interactive**, returns an empty `Dict`: `example("slump"; cli()...)` is
  `example("slump")`.
- `cli(ui=true)` — **interactive**: first a `MultiSelectMenu` to pick which top-level
  sections to configure, then a `RadioMenu`/`MultiSelectMenu` per leaf option (nested
  sections handled recursively; sections with a `status` field skip sub-prompts when
  answered `false`; `plot.what` gets multi-selection). Only the selected sections are
  returned; the others are the example's, then `get_default()`'s. Use only from a real terminal/REPL — blocks on
  `TerminalMenus.request`, never call from a non-interactive script or agent session.
- To override specific options while using `cli()` for everything else, splat `cli()`
  first then override afterward — later kwargs win (a later section replaces the
  earlier one in the kwargs, then merges per field over the defaults).
- `get_option()` is a reference for valid values per key (e.g.
  `get_option().basis.trsfr` → `["std", "tpic", "apic"]`). `backend.select = "device"` runs the
  dynamic periods on a GPU, while equilibria and heat-only periods refuse it (see "Running on a
  GPU" above). It offered `"cuda"`/`"rocm"` until UnifiedBackend's adoption, values the selection
  refused (`ArgumentError`).
