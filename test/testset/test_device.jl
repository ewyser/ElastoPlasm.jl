# The explicit workflows on a device, with JLArrays (GPUArrays' reference array type, on the CPU: a KernelAbstractions
# backend whose launches adapt their arguments, and indexing such an array element by element from the host is an
# error), registered as a UnifiedBackend device. It runs the same kernels in the same order as the host, but compiled
# for other argument types, so StaticArrays' `muladd`s fuse into FMAs differently: `F = ΔF·F` in `deform` first differs
# by an ulp, and a short plastic slump by at most 9e-12 relative (Float64), 8e-7 (Float32); integer and Bool arrays
# (connectivity, boundaries) are equal. JLArrays is a test-only dependency (`Pkg.test()` installs it).
const HAS_JLARRAYS = !isnothing(Base.find_package("JLArrays"))
HAS_JLARRAYS && @eval using JLArrays

@testset "+ $(basename(@__FILE__))" verbose = true begin
    EP, UB = ElastoPlasm, ElastoPlasm.UnifiedBackend
    if !HAS_JLARRAYS
        @info "JLArrays is not installed: the device tests are skipped (Pkg.test() installs it)"
    else
        # JLArrays has no `synchronize` method: its kernels run when launched
        hasmethod(KernelAbstractions.synchronize, Tuple{JLBackend}) || @eval KernelAbstractions.synchronize(::JLBackend) = nothing
        UB.register!(UB.Platform(; name="JLArrays (a CPU stand-in)", backend=JLBackend(), arraytype=JLArray))
        JLArrays.allowscalar(false)
        try
            noplot = (; plot=(; status=false))
            L      = [64.1584, 64.1584/4]
            function short(c; te=0.3)                                    # the same case, its stages shortened
                s = deepcopy(c.settings)
                copy!(s.sequence, [dynamic_period(te; ramp=te), dynamic_period(te/2; plastic=true)])   # its periods
                return Case(c.layout, s)
            end
            # a case's first period: its parts with a solver compiled for it
            first_problem(c) = (D = discretize(c); S = sequence(c); EP.period_problem(D, S, 1, EP.period_kind(S.periods[1])))
            # every array of a problem's points, mesh and basis, by path (plain values, such as SVectors, left out)
            function arrays(x, path="", out=Pair{String,Any}[])
                if isbits(x)
                    nothing
                elseif x isa AbstractArray
                    push!(out, path => x)
                elseif isstructtype(typeof(x)) && parentmodule(typeof(x)) === EP || x isa Tuple
                    foreach(f -> arrays(getfield(x, f), "$path.$f", out), fieldnames(typeof(x)))
                end
                return out
            end
            # host and device arrays agree: integers and Bools exactly, floats to round-off (relative, whole array)
            function numbers(x)
                T = eltype(x)
                T <: Number && return vec(x)
                F = fieldtype(T, 1)
                return reinterpret(F <: Number ? F : eltype(F), vec(x))   # SVector, SMatrix, stresses, strains, models
            end
            function same(x, y)
                a, b = numbers(x), numbers(y)
                eltype(a) <: AbstractFloat || return a == b
                rtol = eltype(a) == Float32 ? 1e-5 : 1e-9
                return EP.norm(a .- b) ≤ rtol * max(EP.norm(a), EP.norm(b))
            end
            configs = [
                "bsmpm, std, DP, Hencky; MUSL, F-bar"           => (;),
                "capped DP, viscoplastic"                      => (; material=(; plastic="DPC"), stab=(; eta_vp=1.0e3)),
                "GIMP, APIC, von Mises, hypoelastic"           => (; basis=(; which="gimpm", trsfr="apic"), material=(; plastic="VM", elastic="hypoelastic")),
                "MLS, TPIC, DP, Hencky"                        => (; basis=(; which="mlsmpm", trsfr="tpic")),
                "linear, std, von Mises; no stabilisation"     => (; basis=(; which="smpm"), material=(; plastic="VM"), stab=(; musl=false, locking=false)),
                "Float32"                                      => (; dtype=(; precision="32-bit precision (or single precision)")),
            ]
            for (name, opts) ∈ configs
                @testset "$name: device run ≈ host run" begin
                    hc = short(example("slump", [16, 4]; noplot..., opts...))
                    dc = short(example("slump", [16, 4]; noplot..., opts..., backend=(; select="device")))
                    host, dev = solve!(discretize(hc), sequence(hc)), solve!(discretize(dc), sequence(dc))   # both periods
                    @test EP.exec_backend(first_problem(dc).solver) isa JLBackend && EP.exec_backend(first_problem(hc).solver) isa CPU
                    a, b = arrays((host.mpts, host.mesh, host.basis)), arrays((dev.mpts, dev.mesh, dev.basis))
                    @test first.(a) == first.(b)
                    @test all((((_, x), (_, y)),) -> same(x, y), zip(a, b))
                    @test all(((_, y),) -> y isa Array, b)                                  # the host problem stays on the host
                    @test dev.t == host.t && dev.period == host.period == 2
                end
            end
            @testset "3D" begin
                hc = short(example("slump", [8, 2, 2]; width=L[2], noplot...); te=0.1)
                dc = short(example("slump", [8, 2, 2]; width=L[2], noplot..., backend=(; select="device")); te=0.1)
                host, dev = solve!(discretize(hc), sequence(hc)), solve!(discretize(dc), sequence(dc))
                @test all((((_, x), (_, y)),) -> same(x, y), zip(arrays((host.mpts, host.mesh)), arrays((dev.mpts, dev.mesh))))
            end
            @testset "the device copy: device arrays only, back to the same types" begin
                c = example("slump", [16, 4]; noplot..., basis=(; which="gimpm", trsfr="apic"), backend=(; select="device"))
                p = first_problem(c)
                d = EP.to_device((p.mpts, p.mesh, p.basis), p.solver)
                @test all(((_, x),) -> x isa JLArray, arrays(d))                           # no host array left in a kernel argument
                @test typeof(EP.Adapt.adapt(Array, d)) == typeof((p.mpts, p.mesh, p.basis))
                @test EP.to_host!((p.mpts, p.mesh, p.basis), d) === (p.mpts, p.mesh, p.basis)
                @test_throws Exception d[1].x[1]                                           # element access from the host refused
            end
            @testset "dynamic relaxation and thermal refuse a device" begin
                bc = example("block", [8, 4]; noplot..., backend=(; select="device"))
                q  = first_problem(bc)                                                     # the block's equilibrium
                @test_throws ArgumentError EP.elastoquasistatic!(q.mpts, q.mesh, q.basis, q.time, q.solver; lstps=1)
                tc = short(example("thermal", [8, 2]; noplot..., backend=(; select="device")))
                t  = first_problem(tc)
                @test_throws ArgumentError EP.thermodynamic!(t.mpts, t.mesh, t.basis, t.time, t.solver)
            end
        finally
            JLArrays.allowscalar(true)
            filter!(p -> !(p.backend isa JLBackend), UB.device_platforms())
        end
    end
end
