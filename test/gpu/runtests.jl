# GPU backend tests (`backend = :gpu`).
#
# Not part of `Pkg.test()`: CI has no GPU, and CUDA/Metal are heavy. Run
# locally on a machine with a GPU, see test/gpu/README.md:
#
#     julia --project=test/gpu -e 'using Pkg; Pkg.instantiate()'
#     julia --project=test/gpu test/gpu/runtests.jl
#
# Select the device package with BA_GPU_PACKAGE=CUDA|Metal (default: Metal on
# macOS, CUDA elsewhere). This file uses plain @testset (no @testitem) so that
# TestItemRunner in the main suite does not pick it up.

using Test
using BiochemicalAlgorithms
using BiochemicalAlgorithms: compile, compute_energy!, compute_forces!,
    prepare_eval!, CompiledForceField
import KernelAbstractions

const GPU_PACKAGE = Symbol(get(ENV, "BA_GPU_PACKAGE", Sys.isapple() ? "Metal" : "CUDA"))
@eval using $GPU_PACKAGE
const IS_CUDA = GPU_PACKAGE === :CUDA

const GPUExt = Base.get_extension(BiochemicalAlgorithms, :BiochemicalAlgorithmsGPUExt)
const REG = BiochemicalAlgorithms._GPU_DEVICE[]

maxabs(x) = isempty(x) ? 0.0 : maximum(abs, x)
maxforcediff(F1, F2) = maximum(Float64(maxabs(F1[k] - F2[k])) for k in eachindex(F1))

# Names of the device kernels launched while running `f` (CUDA only; `nothing`
# on other devices). This is the direct proof that work ran on the GPU, rather
# than only that the dispatch types look right.
function launched_kernels(f)
    IS_CUDA || (f(); return nothing)
    res = CUDA.@profile f()
    Set(filter(n -> !startswith(n, "["), res.device.name))
end
launched(kernels, name) = any(k -> occursin(name, k), kernels)

function alaala(T = Float32; kwargs...)
    p = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), T)
    infer_topology!(p, FragmentDB{T}())
    p, AmberFF(p; kwargs...)
end

# has hydrogen bonds, so all three nonbonded kernels run
function alaglyser(T = Float64)
    fdb = FragmentDB{T}()
    sys = load_hinfile(ball_data_path("../test/data/AlaGlySer.hin"), T)
    normalize_names!(sys, fdb); label_terminal_fragments!(sys, fdb)
    sys, AmberFF(sys, ball_data_path("forcefields/AMBER/amber91.ini");
                 assign_charges = false, assign_typenames = false)
end

# a component `compile` cannot handle (forces the reference path)
struct DummyComponent{T} <: BiochemicalAlgorithms.AbstractForceFieldComponent{T}
    energy::Dict{String, T}   # read by compute_energy!(::ForceField)
end
DummyComponent{T}() where T = DummyComponent{T}(Dict{String, T}("Dummy" => zero(T)))
BiochemicalAlgorithms.compute_energy!(::DummyComponent{T}) where T = zero(T)
BiochemicalAlgorithms.compute_forces!(::DummyComponent) = nothing

accs = REG !== nothing && REG.f64 ? (Float32, Float64) : (Float32,)
tol(acc) = acc === Float64 ? (etol = 1e-6, ftol = 1e-6) : (etol = 1e-1, ftol = 1e-1)

@testset "GPU backend ($GPU_PACKAGE)" begin

    @testset "setup" begin
        @test GPUExt !== nothing
        @test REG !== nothing
        IS_CUDA && @test CUDA.functional()
        @info "GPU backend" GPU_PACKAGE device=REG.device float64=REG.f64
    end

    @testset "compile(:gpu) builds a device-resident evaluator" begin
        _, ff = alaala()
        cff = compile(ff; backend = :gpu)
        @test cff.backend isa GPUExt.KAGPUBackend
        @test cff.gpu isa GPUExt.GPUState
        for arr in (cff.gpu.rx, cff.gpu.Fx, cff.gpu.lj_i, cff.gpu.es_q)
            @test KernelAbstractions.get_backend(arr) isa typeof(REG.device)
        end
        # evaluation dispatches to the extension, not to a CPU method
        for f in (compute_energy!, compute_forces!)
            @test parentmodule(which(f, Tuple{typeof(cff)})) === GPUExt
        end
    end

    @testset "kernels actually launch" begin
        IS_CUDA || return @test_skip "kernel profiling only implemented for CUDA"
        _, ff = alaglyser()
        cff = compile(ff; acc = Float32, backend = :gpu)
        @test !isempty(cff.hb.i)
        compute_energy!(cff); compute_forces!(cff)     # compile kernels first
        ke = launched_kernels(() -> compute_energy!(cff))
        kf = launched_kernels(() -> compute_forces!(cff))
        for name in ("_k_energy_lj", "_k_energy_hb", "_k_energy_es")
            @test launched(ke, name)
        end
        for name in ("_k_force_lj", "_k_force_hb", "_k_force_es")
            @test launched(kf, name)
        end
    end

    @testset "matches the serial backend" begin
        systems = [
            ("AlaAla/Float32",    () -> alaala(Float32)[2]),
            ("AlaAla/Float64",    () -> alaala(Float64)[2]),
            ("AlaGlySer/Float64", () -> alaglyser(Float64)[2]),
            ("AlaAla/periodic",   () -> alaala(Float32; periodic_boundary_conditions = true)[2]),
        ]
        for (name, mk) in systems, acc in accs
            @testset "$name, acc = $acc" begin
                ff = mk()
                (; etol, ftol) = tol(acc)
                cs = compile(ff; acc = acc, backend = :serial)
                cg = compile(ff; acc = acc, backend = :gpu)
                Es = compute_energy!(cs); Eg = compute_energy!(cg)
                @test Eg isa acc
                @test isapprox(Float64(Eg), Float64(Es); atol = etol, rtol = etol)
                for (k, v) in cs.energy
                    @test isapprox(Float64(cg.energy[k]), Float64(v); atol = etol, rtol = etol)
                end
                compute_forces!(cs); compute_forces!(cg)
                @test maxforcediff(cs.F, cg.F) <= ftol
            end
        end
    end

    @testset "pair list rebuild re-uploads to the device" begin
        for acc in accs
            (; etol, ftol) = tol(acc)
            sys, ff = alaglyser()
            cs = compile(ff; acc = acc, backend = :serial, max_displacement = 0.01)
            cg = compile(ff; acc = acc, backend = :gpu, max_displacement = 0.01)
            r = collect(Float64, Iterators.flatten(atoms(sys).r))
            for step in 1:3
                r[1:3:end] .+= 0.3          # well past the skin -> rebuild
                prepare_eval!(cs, r); prepare_eval!(cg, r)
                @test cg.iters_since_build == 0
                @test length(cg.gpu.lj_i) == length(cg.lj.i)
                @test length(cg.gpu.es_i) == length(cg.es.i)
                @test isapprox(Float64(compute_energy!(cg)), Float64(compute_energy!(cs));
                               atol = etol, rtol = etol)
                compute_forces!(cs); compute_forces!(cg)
                @test maxforcediff(cs.F, cg.F) <= ftol
            end
        end
    end

    @testset "constrained atoms get zero force" begin
        _, ff = alaala(Float32; constrained_atoms = [1, 2, 3])
        cff = compile(ff; backend = :gpu)
        compute_forces!(cff)
        @test all(iszero, cff.F[1:3])
        @test any(!iszero, cff.F[4:end])
    end

    @testset "mini-batches keep constrained atoms fixed" begin
        for T in (Float32, Float64)
            T in accs || continue
            constrained = [1, 2, 3]
            sys, ff = alaala(T; constrained_atoms = constrained)
            r_before = copy(atoms(sys).r)
            optimize_structure_mini!(compile(ff; backend = :gpu); epochs = 2, batchsize = 100)
            @test atoms(sys).r[constrained] == r_before[constrained]
            @test all(atoms(sys).r[4:end] .!= r_before[4:end])
        end
    end

    @testset "mini-batches match the serial backend" begin
        for T in (Float32, Float64)
            T in accs || continue
            (; etol, ftol) = tol(T)
            # short cutoffs, so that some listed pairs are left out of the batches
            opts = (nonbonded_cutoff = T(7), vdw_cutoff = T(4), vdw_cuton = T(3),
                    electrostatic_cutoff = T(4), electrostatic_cuton = T(3))
            params = map((:serial, :gpu)) do backend
                cff = compile(alaala(T; opts...)[2]; backend)
                batches = BiochemicalAlgorithms.create_interaction_batches!(cff, 50; pair_buffer = 0.5)
                BiochemicalAlgorithms.MiniBatchParams(cff, batches, 1; batchsize = 50, pair_buffer = 0.5)
            end
            ps, pg = params
            @test last(pg.batches[end].es_range) < length(pg.cff.es.i)
            r = collect(Float64, Iterators.flatten(ps.cff.r))
            gs = similar(r); gg = similar(r)
            # the second pass moves atoms past the buffer, which refreshes the batches
            for shift in (0.0, 0.4)
                r[1:3:30] .+= shift
                for k in eachindex(ps.batches)
                    k <= min(length(ps.batches), length(pg.batches)) || break
                    ps.current_batch_idx = pg.current_batch_idx = k
                    BiochemicalAlgorithms._compute_grad!(gs, r, ps)
                    BiochemicalAlgorithms._compute_grad!(gg, r, pg)
                    @test maxabs(gs - gg) <= ftol
                    @test isapprox(BiochemicalAlgorithms._compute_energy_loss(r, pg),
                        BiochemicalAlgorithms._compute_energy_loss(r, ps); atol = etol, rtol = etol)
                end
                @test ps.early_refreshes == pg.early_refreshes == (shift > 0)
            end
        end
    end

    @testset "optimize_structure!(backend = :gpu)" begin
        _, ffs = alaala(Float32)
        optimize_structure!(ffs; backend = :serial)
        E_serial = compute_energy!(ffs)

        _, ffg = alaala(Float32)
        E0 = compute_energy!(ffg)
        kernels = launched_kernels() do
            @test Int(optimize_structure!(ffg; backend = :gpu).retcode) == 1
        end
        if kernels !== nothing
            # the optimizer's energy and gradient evaluations ran on the device
            @test launched(kernels, "_k_energy_lj")
            @test launched(kernels, "_k_force_lj")
            @test launched(kernels, "_k_force_es")
        end
        E_gpu = compute_energy!(ffg)
        @test E_gpu < E0
        # Float32 atomics reorder sums, so the L-BFGS paths may diverge
        # slightly; both must reach the same minimum basin
        @test isapprox(E_gpu, E_serial; atol = 1.0)
    end

    @testset "errors instead of falling back to the CPU" begin
        _, ff = alaala(Float64)
        if !REG.f64
            @test_throws ArgumentError compile(ff; acc = Float64, backend = :gpu)
        end
        # uncompilable components must not silently drop the :gpu request
        push!(ff.components, DummyComponent{Float64}())
        @test_throws ArgumentError compile(ff; backend = :gpu)
        kernels = launched_kernels() do
            @test_throws ArgumentError optimize_structure!(ff; backend = :gpu, maxiters = 1)
        end
        IS_CUDA && @test !any(k -> occursin("_k_", k), kernels)
    end
end

# kernel-level checks on the KernelAbstractions CPU backend
include("kernels.jl")
