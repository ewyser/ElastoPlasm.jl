export Run

"""
    Run{T1,T2,D,DT}

A case ready to be solved in a folder: its discretum (what is solved, as far as it has been) and its sequence (how
its periods are solved). What a run's `.jld2` holds (`save_run`/`load_run`), written by `setup`, run or resumed by
`solve!(file)`.

# Fields
- `discretum ::DT`: the `Discretum`, its periods done (`period`) and time reached (`t`).
- `sequence ::Sequence`: the periods, their load steps and the numerical options.
- `folder ::String`: where its files go (the `.jld2`, the case's TOML, plots, the HDF5 output), an absolute path: a
  name given is under `dump/`. `setup` gives it the case's (`case_folder`); a loaded run's is its file's.

`T1`, `T2` and `D` are the discretum's index type, float type and dimension; `DT` its type.

# Constructors
    Run(discretum, sequence; folder=get_run().folder)

See also `setup`, `solve!`, `save_run`, `load_run`.
"""
struct Run{T1,T2,D,DT}
    discretum ::DT
    sequence  ::Sequence
    folder    ::String
end
function Run(discretum::Discretum{T1,T2,D}, sequence::Sequence; folder::AbstractString=get_run().folder) where {T1,T2,D}
    dir = rstrip(isabspath(folder) ? normpath(folder) : joinpath(self.sys.dump, folder), ['/', '\\'])
    return Run{T1,T2,D,typeof(discretum)}(discretum, sequence, String(dir))
end
