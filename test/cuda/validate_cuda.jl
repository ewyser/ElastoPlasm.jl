# Validate ElastoPlasm's explicit solver on an NVIDIA GPU (CUDA), against the host. From the repository root, on the
# GPU machine (cloned with --recursive):
#
#     julia -t 1 test/cuda/validate_cuda.jl
#
# It sets up its own environment in test/cuda (ElastoPlasm, EasyDraw and UnifiedBackend from this checkout, plus
# CUDA), then: reports the device; compiles and runs a few steps of every configuration, collecting all errors;
# compares device and host runs; times a step on both; checks that a simulation saved there loads without CUDA. It
# prints a summary and writes dump/cuda_validation/report.toml (send that file back). To try the script without a GPU,
# with JLArrays as the device (small sizes only): EP_DEVICE=jlarrays julia -t 1 test/cuda/validate_cuda.jl
using Pkg
const ROOT = dirname(dirname(@__DIR__))
const MODE = get(ENV, "EP_DEVICE", "cuda")
Pkg.activate(@__DIR__; io=devnull)
Pkg.develop([PackageSpec(path=joinpath(ROOT, "lib", "EasyDraw")), PackageSpec(path=joinpath(ROOT, "lib", "UnifiedBackend")),
             PackageSpec(path=ROOT)]; io=devnull)
Pkg.add(MODE == "cuda" ? "CUDA" : "JLArrays"; io=devnull)
using TOML, LinearAlgebra
MODE == "cuda" ? (@eval using CUDA) : (@eval using JLArrays)
using ElastoPlasm
const EP, UB, KA = ElastoPlasm, ElastoPlasm.UnifiedBackend, ElastoPlasm.KernelAbstractions
report = Dict{String,Any}("mode" => MODE, "julia" => string(VERSION), "threads" => Threads.nthreads())

# ---- 1. the device
if MODE == "cuda"
    report["device"] = Dict("name" => CUDA.name(CUDA.device()), "capability" => string(CUDA.capability(CUDA.device())),
                            "cuda_driver" => string(CUDA.driver_version()), "cuda_runtime" => string(CUDA.runtime_version()),
                            "CUDA.jl" => string(pkgversion(CUDA)))
    CUDA.capability(CUDA.device()) ≥ v"6.0" || @warn "compute capability below 6.0: no native Float64 atomic add"
else
    @eval KA.synchronize(::JLBackend) = nothing                                   # JLArrays has none
    UB.register!(UB.Platform(; name="JLArrays", backend=JLBackend(), arraytype=JLArray))
    report["device"] = Dict("name" => "JLArrays (CPU stand-in)")
end
isempty(UB.device_platforms()) && error("no GPU registered by UnifiedBackend: is CUDA functional? (CUDA.functional())")
const DEVICE = (; backend=(; select="device"))
noplot = (; plot=(; status=false))
L2 = [64.1584, 64.1584/4]
with_run(c; te, tep=te/2) = Case(c.layout, Settings(; zones=c.settings.zones, defaults=c.settings.defaults, sides=c.settings.sides,
                                                       options=c.settings.options, run=c.settings.run,
                                                       sequence=[dynamic_period(te; ramp=te), dynamic_period(tep; plastic=true)]))
println("device: ", report["device"]["name"], ", backend ", EP.exec_backend(Solver(; DEVICE...)))

# ---- 2. every configuration compiles and runs a few steps
configs = [
    "defaults: bsmpm, std, DP, Hencky, MUSL, F-bar" => (;),
    "GIMP" => (; basis=(; which="gimpm")), "uGIMP" => (; basis=(; which="gimpm", domain="undeformed")),
    "linear (smpm)" => (; basis=(; which="smpm")), "MLS" => (; basis=(; which="mlsmpm")),
    "TPIC" => (; basis=(; trsfr="tpic")), "APIC" => (; basis=(; trsfr="apic")), "GIMP, APIC" => (; basis=(; which="gimpm", trsfr="apic")),
    "von Mises" => (; material=(; plastic="VM")), "hypoelastic" => (; material=(; elastic="hypoelastic")),
    "improved Hencky" => (; material=(; elastic="improved_hencky")),
    "no MUSL, F-bar" => (; stab=(; musl=false, locking=false)),
    "capped DP, viscoplastic" => (; material=(; plastic="DPC"), stab=(; eta_vp=1.0e3)),
    "Float32" => (; dtype=(; precision="32-bit precision (or single precision)")),
    "Float32, von Mises" => (; dtype=(; precision="32-bit precision (or single precision)"), material=(; plastic="VM")),
]
compile = Dict{String,Any}()
for (dims, nel) ∈ (("2D", [16, 4]), ("3D", [8, 2, 2])), (name, opts) ∈ configs
    dims == "3D" && name ∉ ("defaults: bsmpm, std, DP, Hencky, MUSL, F-bar", "GIMP", "MLS", "APIC", "von Mises",
                            "hypoelastic", "Float32") && continue
    key = "$dims, $name"
    t = @elapsed compile[key] = try
        c = with_run(example("slump", nel; width=L2[2], noplot..., opts..., DEVICE...); te=0.02)
        p = solve!(discretize(c), sequence(c))                          # its two periods, elastic then plastic
        all(v -> all(isfinite, v), p.mpts.x) && all(isfinite, p.mpts.J) ? "ok" : "ok (ran; non-finite values)"
    catch e
        first(sprint(showerror, e), 2000)
    end
    println(rpad(key, 64), startswith(compile[key], "ok") ? compile[key] : "ERROR", "  ($(round(t; digits=1)) s)")
end
report["compile"] = compile

# ---- 3. device vs host: the same runs, relative differences (whole arrays) and totals. Plasticity amplifies
# round-off where a point sits at the yield threshold, so in a plastic run single fields (the plastic strain above all;
# percents in Float32) can differ much more than the totals (run-out, largest plastic strain, kinetic energy).
function fields(p)
    m = p.mpts
    num(v) = Float64.(collect(reinterpret(eltype(eltype(v)), v)))
    return Dict("x" => num(m.x), "v" => num(m.s.v), "J" => Float64.(m.J), "p" => Float64.(getfield.(m.s.σᵢ, :p)),
                "dev" => num(getfield.(m.s.σᵢ, :dev)), "epII" => num(m.s.ϵpII))
end
totals(p) = Dict("runout" => Float64(maximum(getindex.(p.mpts.x, 1))), "epII" => Float64(maximum(first.(p.mpts.s.ϵpII))),
                 "kinetic" => Float64(sum(p.mpts.s.m .* sum.(abs2, p.mpts.s.v)) / 2))
accuracy = Dict{String,Any}()
for (name, opts, plastic, te) ∈ (("elastic, Float64", (;), false, 0.5),
                                 ("plastic, DP, Float64", (;), true, 1.0),
                                 ("plastic, von Mises, Float64", (; material=(; plastic="VM")), true, 1.0),
                                 ("plastic, DP, Float32", (; dtype=(; precision="32-bit precision (or single precision)")), true, 1.0))
    try
        tep = plastic ? te/2 : 0.0                                       # a plastic period after the elastic one, or none
        hc = with_run(example("slump", [40, 10]; noplot..., opts...); te, tep)
        dc = with_run(example("slump", [40, 10]; noplot..., opts..., DEVICE...); te, tep)
        host, dev = solve!(discretize(hc), sequence(hc)), solve!(discretize(dc), sequence(dc))
        a, b = fields(host), fields(dev)
        rel = Dict(k => norm(a[k] .- b[k]) / max(norm(a[k]), floatmin()) for k ∈ keys(a))
        th, td = totals(host), totals(dev)
        accuracy[name] = Dict("relative" => rel, "totals_host" => th, "totals_device" => td,
                              "totals_relative" => Dict(k => abs(th[k] - td[k]) / max(abs(th[k]), floatmin()) for k ∈ keys(th)))
        println(rpad(name, 32), "largest relative difference ", maximum(values(rel)), "; run-out host ", th["runout"], ", device ", td["runout"])
    catch e
        accuracy[name] = first(sprint(showerror, e), 2000); println(rpad(name, 32), "ERROR")
    end
end
report["accuracy"] = accuracy

# a case's first period: its parts with a solver compiled for it
first_problem(c) = (D = discretize(c); S = sequence(c); EP.period_problem(D, S, 1, EP.period_kind(S.periods[1])))

# ---- 4. time per elastoplastic step, host (this process's threads) and device, after a warm-up
function step_time(p; steps=20, warm=3)
    m, g_, b, t, s = p.mpts, p.mesh, p.basis, p.time, p.solver
    dm, dg, db = EP.to_device((m, g_, b), s)
    function step!()
        g, dt = EP.get_g(dg.prprt), EP.get_dt(dm, dg.prprt, t, t.te)
        EP.ignite(dm, dg, db, s); EP.mapsto(dm, dg, db, g, dt, s); EP.elastoplast(dm, dg, db, dt, s)
        t.t[1] += dt
    end
    foreach(_ -> step!(), 1:warm)
    return (@elapsed foreach(_ -> step!(), 1:steps)) / steps
end
sizes = MODE == "cuda" ? [[80, 20], [160, 40], [320, 80], [40, 10, 10]] : [[16, 4]]
timing = Dict{String,Any}()
for nel ∈ sizes, (prec, dt) ∈ (("Float64", (;)), ("Float32", (; dtype=(; precision="32-bit precision (or single precision)"))))
    key = "$(join(nel, "x")), $prec"
    try
        hc, dc = example("slump", nel; width=L2[2], noplot..., dt...), example("slump", nel; width=L2[2], noplot..., dt..., DEVICE...)
        h = step_time(first_problem(hc))
        d = step_time(first_problem(dc))
        n = discretize(hc).mpts.nmp
        timing[key] = Dict("particles" => Int(n), "host_s_per_step" => h, "device_s_per_step" => d, "speedup" => h / d)
        println(rpad(key, 24), "$n points: host $(round(1e3h; digits=2)) ms, device $(round(1e3d; digits=2)) ms per step, ×$(round(h/d; digits=1))")
    catch e
        timing[key] = first(sprint(showerror, e), 2000); println(rpad(key, 24), "ERROR")
    end
end
report["timing"] = timing

# ---- 5. a run set up for the device loads where CUDA is not loaded (ElastoPlasm's own environment), solved on its host
file = joinpath(mktempdir(), "device_run.jld2")
sc = example("slump", [16, 4]; noplot..., DEVICE...)
save_run(Run(discretize(sc), sequence(sc)), file)
cmd = `$(Base.julia_cmd()) --project=$ROOT -e 'using Pkg; Pkg.instantiate(; io=devnull); using ElastoPlasm; r = load_run(ARGS[1]); p = ElastoPlasm.period_problem(r.discretum, r.sequence, 1, :dynamic); print(nameof(typeof(ElastoPlasm.exec_backend(p.solver))))' $file`
report["roundtrip"] = try
    "loaded, on " * last(split(readchomp(cmd), "\n"))   # its last line (ElastoPlasm prints a banner first)
catch e
    first(sprint(showerror, e), 2000)
end
println("set up for the device, loaded without CUDA: ", report["roundtrip"])

out = joinpath(ROOT, "dump", "cuda_validation", "report.toml")
mkpath(dirname(out))
open(io -> TOML.print(io, report; sorted=true), out, "w")
println("report: ", out)
