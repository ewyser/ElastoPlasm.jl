# ϵlastσPlasm.jl 👻

[![Build Status](https://github.com/ewyser/ElastoPlasm.jl/workflows/CI/badge.svg)](https://github.com/ewyser/ElastoPlasm.jl/actions)
[![Documentation](https://github.com/ewyser/ElastoPlasm.jl/actions/workflows/docs.yaml/badge.svg)](https://github.com/ewyser/ElastoPlasm.jl/actions/workflows/docs.yaml)
[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://ewyser.github.io/ElastoPlasm.jl/stable)

<!--
[![](https://img.shields.io/badge/NVIDIA-CUDA-green.svg?logo=nvidia)](https://developer.nvidia.com/cuda-toolkit)
[![](https://img.shields.io/badge/AMD-ROCm-red.svg?logo=amd)](https://www.amd.com/en/products/software/rocm.html)
[![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://juliaci.github.io/PkgTemplates.jl/stable)
[![](https://img.shields.io/badge/docs-stable-blue.svg?logo=quicklook)](https://github.com/LandslideSIM/MaterialPointSolver.jl/wiki)
[![](https://img.shields.io/badge/version-v0.3.0-926116)]()

[![](https://img.shields.io/badge/Intel-oneAPI-blue.svg?logo=intel)](https://www.intel.com/content/www/us/en/developer/tools/oneapi/overview.html)
[![](https://img.shields.io/badge/Apple-Metal-purple.svg?logo=apple)](https://developer.apple.com/metal/)
--->

---

## ✨ Overview

**ϵlastσPlasm.jl** is the spiritual successor to the somewhat cumbersome [`ep2-3De v1.0`](https://github.com/ewyser/ep2-3De), now reborn in pure **Julia** 🦑. Designed for **rapid prototyping** and **serious production**, it brings:

- **Updated Lagrangian explicit formulation** for elastoplastic simulations.
- **Finite** and **infinitesimal deformation** frameworks:
  - **Finite deformation**: logarithmic strains & Kirchhoff stresses.
  - **Infinitesimal deformation**: Jaumann rate formulation.
- Multiple **shape function bases**:
    - Linear: $N_n(\boldsymbol{x}_p)$
    - GIMP: $S_n(\boldsymbol{x}_p)$
    - Cubic B-spline: $\phi_n(\boldsymbol{x}_p)$
- Mapping scheme for Node ($n$ or $v$) ↔ Material point ($p$):
    - PIC-FLIP
    - TPIC-TFLIP
    - APIC-AFLIP
- Update scheme
    - standard USL
    - augmented mUSL

---

## 🛠️ Installation

1. **Install Julia:** [Download here](https://julialang.org/downloads/) and follow the instructions.
2. **Clone the repo:**
   ```sh
   git clone --recursive https://github.com/ewyser/ElastoPlasm.jl.git
   cd ElastoPlasm.jl
   ```
   `--recursive` also fetches [EasyDraw.jl](https://github.com/ewyser/EasyDraw.jl), the drawing window, into
   `lib/EasyDraw`. Already cloned without it? Run `git submodule update --init`.
3. **Start Julia** (on macOS, drag & drop `start_macOS.sh` in the terminal).
   ```sh
   julia --project=. 
   ```
4. **Quick Start:**
    ```julia
    using Pkg
    Pkg.instantiate()
    julia> using ElastoPlasm
    ┌ Welcome to ϵlastσPlasm 👻 v0.4.2
    │ New comer ? Try slumping out
    │   file = setup(example("slump"; cli()...));
    └   solve!(file);

    julia> 
    # plasming begins here!
    ```
5. **Your own problem:** describe it as data (domain, zones of material, boundaries, numerical options,
   periods), or draw it in a window (see `?draw_case`); a case is made discrete (`discretize`), its periods read
   (`sequence`) and solved (`solve!`), one solver per period (an equilibrium by dynamic relaxation, a dynamic period
   by explicit MPM):
    ```julia
    layout = Layout(; L=[20.0, 10.0], nel=[20, 10],                                       # the geometry
                      zones=[Zone("soil", Block([0, 0], [20, 6])), Zone("rock", Block([0, 0], [20, 2]))])
    case = Case(layout, case_settings(; bcs=[:roller :roller; :fixed :free],              # its values
                                        properties=Dict("rock" => (; E=5e7)), run=(; folder="layers")))
    check_case(case)          # points, time step, warnings
    solve!(setup(case))       # results under dump/layers/ (kept until clean_dump())
    solve!(setup(case; basis=(; which="gimpm"), folder="layers_gimp"))                 # other numerics, same case
    D = solve!(discretize(case), sequence(case))      # or in memory: D.mpts, D.mesh, D.basis
    save_case("layers.toml", case)    # geometry and settings in one file: EasyDraw opens it too
    case = load_case("layers.toml")   # and back

    save_layout("slope.toml", case.layout)                       # or apart: one geometry …
    case = load_case("slope.toml", "stiff.toml")                  # … with one of several settings files

    case = draw_case()        # draw the domain, zones, options and run settings
    ```

---

## ✍️ Contributing

Contributions, issues, and feature requests are welcome  
Feel free to check the [issues page](https://github.com/ewyser/ElastoPlasm.jl/issues), the [project page](https://github.com/users/ewyser/projects/2) or open a [pull request](https://github.com/ewyser/ElastoPlasm.jl/pulls).

---

## 🧠 Philosophy

ϵlastσPlasm.jl aims to be a fun sandbox to use. Happy plasming! 🎉

---

