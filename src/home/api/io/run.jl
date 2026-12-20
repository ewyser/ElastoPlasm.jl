export save_run, load_run

"""
    save_run(run, file=<folder>/<name>_run.jld2) -> file
    load_run(file) -> Run

Write a `Run` to `file` (by default in its folder, `name` the folder's last part) and read it back; the file holds one
`"run"`, plain data (the discretum's arrays, the periods, the options: no kernels, no device), so it opens on any
machine, whose solvers are compiled when it is solved. A loaded run's folder is the file's, so a run folder can be
moved or copied.

# Throws
- `ArgumentError`: a file written before `Run` (a `Simulation`), or by an ElastoPlasm whose types differ: set it up
  again, `setup(load_case(<name>_case.toml))`.
"""
function save_run(run::Run, file::AbstractString=joinpath(mkpath(run.folder), "$(basename(run.folder))_run.jld2"))
    jldsave(file; run)
    return file
end
function load_run(file::AbstractString)
    again = "set it up again, setup(load_case(<name>_case.toml))"
    r = jldopen(file, "r") do f
        haskey(f, "run") || throw(ArgumentError("$file was written before Run (a Simulation): $again"))
        f["run"]
    end
    r isa Run || throw(ArgumentError("$file was written by an earlier ElastoPlasm whose types differ: $again"))
    return Run(r.discretum, r.sequence; folder=dirname(abspath(file)))
end
