## Persistence (JLD2)

A run's `.jld2` is a saved `Run`, one `"run"` key: the `Discretum` (`mpts`, `mesh`, `basis`, the time reached, the
periods done), the `Sequence` (the periods, their load steps, the numerical options) and the folder. It is written to
`<folder>/<name>_run.jld2` by `save_run(run)` (or to a given file, `save_run(run, file)`, the one writer of the key)
and read by `load_run(file)` (`src/home/api/io/run.jl`), whose folder is then the file's (a run folder can be moved or
copied); `setup` saves it, and `solve!(file)` loads it, runs the periods not done one at a time and writes it back after
each (a rerun resumes). `mpts.s.cmp` (constitutive constants) and APIC's `Bᵢⱼ`/`Dᵢⱼ` (on `basis.transfer`) persist
inside it. **No solver is stored**: a sequence holds options only, and `solve!` compiles the kernels and picks the
device on the machine that solves it (a file written on a GPU machine opens on a laptop, which runs it on its host
unless it has a GPU).

**Format change (Phase 4 steps 4c–4d, `feat-continuum`):** the `Run` replaced the `Simulation` (`"simulation"` key,
`<name>_simulation.jld2`: a `Problem` with its compiled solver, stored as its configuration by `stored_solver` and
rebuilt by `load_simulation`, and the folder). `load_run` refuses a file without the `"run"` key, and one whose stored
types no longer match, saying to set it up again from its case TOML. Before the `Simulation` the file held
`"problem"`, `"paths"` and `"misc"`, and before `refactor-init-problem-spec` five keys (`ic/problem`, …); none load.
(`cfg["instr"]`, seen in old scripts, was never the key.) `test_column.jl` once lagged a layout change for a long
stretch, see `.claude/bug/fixed/test-collapse-renamed-and-fixed.md`.

**Format change:** one `Solver` struct (`refactor-solver-split`) replaced `ExplicitSolver`/`ImplicitSolver`, its
`solution` as text, holding no case and no physics (`material`, `grf`, `bcs` are the case's; the run settings lost the folder),
and `Problem`'s type parameters follow its fields (`{T1,T2,D,P,M,B,S}`), so `.jld2` files written before don't load;
set them up again from their case TOML. The case TOML is unchanged, and the one `setup(case, solver)`
writes records the solver's numerical options and run settings, so `Solver(load_case(file))` rebuilds it.

**Format change:** `solver.plot.what` holds quantity keys (`["p", "epII"]`) instead of NamedTuples of
plot settings (`quantities()`), so a `.jld2` written before plots nothing it can resolve; set it up
again from its case TOML (`plot.what` there was written by name, which still loads).

**Format change:** stress/strain storage switched to a scalar plus a 3D Voigt deviator
(`feat-refactor-tensor-storage`), and the 2D `mpts.s.ϵzz` field was removed. `.jld2` files written before that don't load;
regenerate them with `setup(<example>_case(...))`.

**The problem as TOML beside the `.jld2`:** `setup` also writes `<name>_case.toml`
(`save_case`) next to `<name>_run.jld2`, so a run's setup can be read, edited, reloaded
(`load_case`) and rebuilt without the `.jld2` (provenance; skipped with a warning when a zone is a
`Region` predicate, which TOML cannot hold). The `.jld2` layout is unchanged.

**Format change (case TOML), by part** (`feat-continuum`, EasyDraw ported from PFEMDraw): a case file's tables are
parts: `[space]` (the domain, `[[space.zone]]`, `[[space.group]]`), each value in the table of its key's first part
(`[case.zone.<name>]`, `[case.defaults]` for ElastoPlasm's keys, which have no dot; `[evolution.sides]`; one table per
option section, `[material]`, `[basis]`, …; `[run]`). Files written before (`[domain]`, `[settings.*]`) loaded until EasyDraw's audit (2026-12-24); now refused.
The examples' files (`src/home/script/cases/`) are in this format.

**Format change (case TOML): the shared keys** (`feat-continuum`, Phase 4 step 2, 2026-12-17): a case's physics is
written in the keys of EasyDraw's shared description (`get_shared_keys()`: `[material.zone.<name>.mechanical]`,
`[material.zone.<name>]` for `rho_s`/`n0`, `[fields.zone.<name>]` for `T0`/`v0`, `[material.defaults]`,
`[material.mechanical]` with `law`/`model`/`behaviour`, `fields.T = "on"` instead of `run.thermal`). A file in
ElastoPlasm's keys of before (`[case.zone.<name>]`, `[case.defaults]`, `[material]` with `elastic`/`plastic`,
`run.thermal`) is refused with the key to write; set it up again from its example. `.jld2` files are not affected.

**Format change (case TOML): the method container** (2026-12-24, with PFEMlasm moving onto EasyDraw): ElastoPlasm's own
option sections moved under `[solver]` (`method = "elastoplasm"`; `[solver.stab]`, …) and an equilibrium's load steps
onto its period (`[[evolution.period]] load_steps`, replacing `[[sequence.period]]`). A file with them at the top level
(`[stab]`, `[basis]`, …) is refused, saying they go under `[solver]`. The examples' files were rewritten by a script,
each setup bit-identical (`test_setup`).

**Format change (case TOML): periods** (Phase 4 step 4a): a case's times, workflow and load steps are its periods,
`[[evolution.period]]` (`analysis`, `elastic`, `duration`, `ramp`) with `[[sequence.period]]` (`load_steps`), and
`[run]` holds only the `folder`. A `[run]` with `te`, `tg`, `tep`, `workflow` or `lstps` is refused; set the case up
again from its example. The examples' files were rewritten so (every run the same; the thermal example's empty plastic
stage, `tep = 0`, is no longer a second workflow).

**Case files since `refactor-case-in-easydraw`:** the format is unchanged, but a roller side is no longer written
(`case_settings`; roller is what a side not set is), so the examples' files lost their all-roller `[settings.sides]`;
read back, every one builds the same problem (each array, bit for bit). EasyDraw's `load_case` refuses a file with
top-level tables a case file does not have, which covers ElastoPlasm's older format (`bcs`, `[material]`, `[solver]`).

**Format change (case TOML):** since `refactor-case-from-layout` a case file is its EasyDraw layout's file with its
settings (geometry: `[domain]`, `[[zone]]` with name and shape; settings: `[settings.zones.<name>]`,
`[settings.defaults]`, `[settings.sides]`, `[settings.options]`, `[settings.run]`; SI, φ in radians; see "Describing a
case" in `operations.md`). Geometry and settings can also be separate files. Case files written before (`bcs`, `[material]`, `[solver]`, φ in degrees) are refused by `load_case`
with a message (the user chose no converter): set them up again from their example. The advice below to set an old
`.jld2` up again "from its case TOML" holds only for case files written since. `.jld2` files are not affected (they
hold the `Simulation`, not the case).

**Format change:** `GimpBasis` gained a `domain` field and type parameter (`basis.domain`), so GIMP `.jld2`
files written before don't load (checked; other bases' files still load, the new `basis.domain` option is read only
at setup); set them up again from their case TOML, which still loads (a missing `domain` is the default).

**Format change:** `MeshSolidPhase` lost its unused `oobp` and `p` fields, `MeshProperties` and
`Point` their `nn`, and the file moved to the one `"problem"` key (`refactor-init-problem-spec`), so
`.jld2` files written before don't load; regenerate them with
`setup(<example>_case(...))` or `setup(load_case(<name>_case.toml))`.

**Format change:** the mesh, point and basis containers hold their arrays through type parameters (`feat-gpu-explicit`,
so that a device's arrays fit them), `MeshProperties` holds static vectors, and `basis.e2e` is an `Adjacency` (two index
vectors) instead of a `SparseMatrixCSC`: `.jld2` files written before don't load, and `load_simulation` says so (a
file whose stored types no longer match is not a `Simulation` once read); set them up again from their case TOML.

**Format change:** non-local regularization was removed (on `feat-dr-aggregation`, for viscoplasticity, `stab.eta_vp`): `Solver` lost its
`nonloc` field and `Basis` its `e2e`, so `.jld2` files written before don't load; set them up again from their case TOML.
A case TOML with an `[settings.options.nonloc]` table is refused as an unknown option; delete the table.

**Format change:** the solver structs gained `run` (the run settings) and `case` (stored as `nothing`), and `Simulation`
lost `workflow`/`lstps` (now `problem.solver.run`) (`refactor-solver-split`), so `.jld2` files written before don't
load; `load_simulation` says so. Set them up again from their case TOML.

**HDF5 output beside it:** with `output.status`, a run also writes `<name>_output.h5` in the run's
folder (plain HDF5, one array per recorded field with frames last); see "Recording a run" in
`operations.md`. The `.jld2` stays the setup/restart file, the `.h5` the time series for analysis.
