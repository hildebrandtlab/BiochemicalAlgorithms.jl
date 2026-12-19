@testitem "Optimize structure" begin
    sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"))
    infer_topology!(sys)

    ff = AmberFF(sys)
    @test compute_energy!(ff) ≈ 1425.5979f0
    @test Int(optimize_structure!(ff).retcode) == 1
    @test compute_energy!(ff) ≈ -374.3136f0

    # pre-minimized structure: re-optimizing should barely change energy
    e_before = compute_energy!(ff)
    @test Int(optimize_structure!(ff).retcode) == 1
    e_after = compute_energy!(ff)
    @test isapprox(e_before, e_after; atol=0.01)
end

@testitem "Optimize structure/Float64" begin
    sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), Float64)
    infer_topology!(sys, FragmentDB{Float64}())

    ff = AmberFF(sys)
    @test compute_energy!(ff) isa Float64
    @test Int(optimize_structure!(ff).retcode) == 1
    @test compute_energy!(ff) < -370.0
end

@testitem "Optimize hydrogen positions" begin
    sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"))
    infer_topology!(sys)

    ff = AmberFF(sys)
    @test compute_energy!(ff) ≈ 1425.5979f0
    @test Int(optimize_hydrogen_positions!(ff).retcode) == 1
    @test compute_energy!(ff) ≈ 1421.212f0
end

@testitem "Optimize structure/constrained atoms" begin
    sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"))
    infer_topology!(sys)
    ff = AmberFF(sys)
    constrained = findall(a -> a.element != Elements.H, atoms(sys))
    r_before = copy(atoms(sys).r)

    old = [1]
    append!(empty!(ff.constrained_atoms), old)
    optimize_hydrogen_positions!(ff; maxiters = 5)
    @test ff.constrained_atoms == old
    @test atoms(sys).r[constrained] == r_before[constrained]
    @test all(iszero, atoms(sys).F[constrained])
    @test any(!iszero, atoms(sys).F)

    # constraints are restored when the optimization throws
    @test_throws ArgumentError optimize_hydrogen_positions!(ff; max_displacement = 100)
    @test ff.constrained_atoms == old
end

@testitem "Optimize structure/callback state" begin
    using BiochemicalAlgorithms: compile, compute_forces!, prepare_eval!

    sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), Float64)
    infer_topology!(sys, FragmentDB{Float64}())
    ff = AmberFF(sys)
    reference = compile(ff)

    calls = Ref(0)
    mismatch = Ref(0.0)
    optimize_structure!(ff; maxiters = 10, callback = (state, loss) -> begin
        calls[] += 1
        at = atoms(sys)
        mismatch[] = max(mismatch[], maximum(abs, state.u .- collect(Iterators.flatten(at.r))))
        prepare_eval!(reference, state.u)
        compute_forces!(reference)
        mismatch[] = max(mismatch[], maximum(sqrt(squared_norm(reference.F[k] - at.F[k])) for k in eachindex(at.F)))
        false
    end)
    @test calls[] > 0
    @test mismatch[] < 1e-9
end

@testitem "Optimize structure/custom components" begin
    using BiochemicalAlgorithms: AbstractForceFieldComponent, NonBondedComponent, compile

    # a harmonic restraint on the first atom, implemented only through the public
    # component interface
    struct RestraintComponent{T} <: AbstractForceFieldComponent{T}
        ff::ForceField{T}
        energy::Dict{String, T}
    end
    function BiochemicalAlgorithms.compute_energy!(c::RestraintComponent{T}) where T
        e = squared_norm(atoms(c.ff.system).r[1])
        c.energy["Restraint"] = e
        e
    end
    function BiochemicalAlgorithms.compute_forces!(c::RestraintComponent)
        at = atoms(c.ff.system)
        at.F[1] -= 2 * at.r[1]
        nothing
    end

    sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), Float64)
    infer_topology!(sys, FragmentDB{Float64}())
    ff = AmberFF(sys)
    push!(ff.components, RestraintComponent{Float64}(ff, Dict{String, Float64}()))
    @test_throws ArgumentError compile(ff)

    e_before = compute_energy!(ff)
    @test_logs (:warn, r"reference path") match_mode=:any optimize_structure!(ff; maxiters = 20)
    @test compute_energy!(ff) < e_before

    # options the reference path cannot honor are rejected, not ignored
    for kw in ((; accumulation = Float32), (; backend = :threads), (; backend = :gpu),
               (; update_frequency = 5), (; max_displacement = 1.0))
        @test_throws ArgumentError optimize_structure!(ff; maxiters = 1, kw...)
    end

    # force fields without nonbonded terms stay on the compiled path
    sys2 = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), Float64)
    infer_topology!(sys2, FragmentDB{Float64}())
    ff2 = AmberFF(sys2)
    filter!(c -> !(c isa NonBondedComponent), ff2.components)
    e2 = compute_energy!(ff2)
    optimize_structure!(ff2; maxiters = 20)
    @test compute_energy!(ff2) < e2
end

# ========== MINIBATCH TESTS ==========

@testitem "Optimize structure/minibatch" begin
    sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"))
    infer_topology!(sys)

    ff = AmberFF(sys)
    cff = compile(ff)

    e_before = compute_energy!(ff)
    @test e_before ≈ 1425.5979f0

    sol = optimize_structure_mini!(cff; epochs=5, batchsize=5)
    @test Int(sol.retcode) == 0

    e_after = compute_energy!(cff.ff)
    @test e_after < e_before
end

@testitem "Optimize structure/minibatch Float64" begin
    sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), Float64)
    infer_topology!(sys, FragmentDB{Float64}())

    ff = AmberFF(sys)
    cff = compile(ff)

    sol = optimize_structure_mini!(cff; epochs=3, batchsize=8)
    @test Int(sol.retcode) == 0

    e_final = compute_energy!(cff.ff)
    @test e_final isa Float64
    @test e_final < 1425.0
    @show e_final
end

@testitem "Optimize structure/minibatch constrained atoms" begin
    for T in [Float32, Float64], backend in [:serial, :threads]
        sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), T)
        infer_topology!(sys, FragmentDB{T}())
        constrained = findall(a -> a.element != Elements.H, atoms(sys))
        free = setdiff(1:natoms(sys), constrained)
        r_before = copy(atoms(sys).r)

        cff = compile(AmberFF(sys; constrained_atoms=constrained); backend)
        optimize_structure_mini!(cff; epochs=3, batchsize=8)

        @test atoms(sys).r[constrained] == r_before[constrained]
        @test all(atoms(sys).r[free] .!= r_before[free])
        @test all(iszero, atoms(sys).F[constrained])
    end
end

@testitem "Optimize structure/minibatch protein" begin
    for T in [Float32, Float64]
        sys = load_pdb(ball_data_path("../test/data/bpti.pdb"), T)
        infer_topology!(sys, FragmentDB{T}())

        us = map([:serial, :threads]) do backend
            s = deepcopy(sys)
            cff = compile(AmberFF(s); backend)
            e_before = compute_energy!(cff)

            sol = optimize_structure_mini!(cff; epochs=10, batchsize=50_000)
            @test Int(sol.retcode) == 0
            @test all(isfinite, sol.u)
            @test T.(sol.u) == collect(Iterators.flatten(atoms(s).r))

            e_after = compute_energy!(cff)
            @test e_after < e_before / 2
            @test compute_energy!(cff.ff) ≈ e_after rtol=1e-3
            sol.u
        end
        @test us[1] ≈ us[2] rtol=1e-3
    end
end

# ========== BACKEND CONSISTENCY TESTS ==========

@testitem "Optimize structure/minibatch thread consistency" begin
    using Random

    # Setup: create identical systems with serial and threaded backends
    sys1 = load_pdb(ball_data_path("../test/data/AlaAla.pdb"))
    infer_topology!(sys1)
    ff1 = AmberFF(sys1)
    cff1 = compile(ff1, backend=:serial)

    sys2 = deepcopy(sys1)
    ff2 = AmberFF(sys2)
    cff2 = compile(ff2, backend=:threads)

    # ===== PART 1: Verify force field components match =====
    @test cff1.stretch.i == cff2.stretch.i
    @test cff1.stretch.j == cff2.stretch.j
    @test cff1.bend.i == cff2.bend.i
    @test cff1.proper.i == cff2.proper.i
    @test cff1.improper.i == cff2.improper.i
    @test cff1.es.i == cff2.es.i

    # ===== PART 2: Verify batch creation matches =====
    Random.seed!(1234)
  
    ds1 = BiochemicalAlgorithms.create_interaction_batches!(cff1, 100)
    Random.seed!(1234)
    ds2 = BiochemicalAlgorithms.create_interaction_batches!(cff2, 100)

    b1 = ds1[1]
    b2 = ds2[1]

    @test b1.stretch_range == b2.stretch_range
    @test b1.bend_range == b2.bend_range
    @test b1.torsion_range == b2.torsion_range
    @test b1.improper_range == b2.improper_range
    @test b1.es_range == b2.es_range

    # ===== PART 3: Verify _chunk_range partitioning =====
    for i in eachindex(ds1)
        batch1 = ds1[i]
        batch2 = ds2[i]

        for t in 1:Threads.nthreads()
            sr1 = BiochemicalAlgorithms._chunk_range(batch1.stretch_range, Threads.nthreads(), t)
            sr2 = BiochemicalAlgorithms._chunk_range(batch2.stretch_range, Threads.nthreads(), t)
            @test sr1 == sr2

            br1 = BiochemicalAlgorithms._chunk_range(batch1.bend_range, Threads.nthreads(), t)
            br2 = BiochemicalAlgorithms._chunk_range(batch2.bend_range, Threads.nthreads(), t)
            @test br1 == br2

            tr1 = BiochemicalAlgorithms._chunk_range(batch1.torsion_range, Threads.nthreads(), t)
            tr2 = BiochemicalAlgorithms._chunk_range(batch2.torsion_range, Threads.nthreads(), t)
            @test tr1 == tr2

            ir1 = BiochemicalAlgorithms._chunk_range(batch1.improper_range, Threads.nthreads(), t)
            ir2 = BiochemicalAlgorithms._chunk_range(batch2.improper_range, Threads.nthreads(), t)
            @test ir1 == ir2

            hbr1 = BiochemicalAlgorithms._chunk_range(batch1.hb_range, Threads.nthreads(), t)
            hbr2 = BiochemicalAlgorithms._chunk_range(batch2.hb_range, Threads.nthreads(), t)
            @test hbr1 == hbr2
        end
    end

    # Verify all indices are covered exactly once
    batch = ds1[1]
    nt = Threads.nthreads()
    all_threaded_stretch = Int[]
    for t in 1:nt
        sr = BiochemicalAlgorithms._chunk_range(batch.stretch_range, nt, t)
        append!(all_threaded_stretch, collect(sr))
    end
    serial_stretch = collect(batch.stretch_range)
    @test sort(all_threaded_stretch) == sort(serial_stretch)
    @test length(all_threaded_stretch) == length(serial_stretch)

    # ===== PART 4: Verify initial configuration matches =====
    r1 = collect(Float64, Iterators.flatten(atoms(cff1.ff.system).r))
    r2 = collect(Float64, Iterators.flatten(atoms(cff2.ff.system).r))
    @test r1 == r2

    # ===== PART 5: Verify energy computation matches =====
    p1 = BiochemicalAlgorithms.MiniBatchParams(cff1, ds1, 1)
    p2 = BiochemicalAlgorithms.MiniBatchParams(cff2, ds2, 1)

    e1_serial = BiochemicalAlgorithms._compute_energy_loss(r1, p1)
    e2_serial = BiochemicalAlgorithms._compute_energy_loss(r2, p2)
    @test isapprox(e1_serial, e2_serial; rtol=1e-6)

    # ===== PART 6: Verify optimization produces reproducible results =====
    SEED = 12345

    r0_1 = collect(Float64, Iterators.flatten(atoms(cff1.ff.system).r))
    sol1 = optimize_structure_mini!(cff1; epochs=1, batchsize=100, seed=SEED)

    r0_2 = collect(Float64, Iterators.flatten(atoms(cff2.ff.system).r))
    sol2 = optimize_structure_mini!(cff2; epochs=1, batchsize=100, seed=SEED)

    @test sol1.retcode == sol2.retcode
    @test sol1.stats.iterations == sol2.stats.iterations
    @test isapprox(sol1.u, sol2.u; rtol=1e-2)
    @test isapprox(sol1.objective, sol2.objective; rtol=1e-3)
end

@testitem "optimize_structure_mini! without trace callback" begin
    # Test minibatching without computing full energy every iteration
    sys= load_pdb(ball_data_path("../test/data/AlaAla.pdb"))
    infer_topology!(sys)
    ff = AmberFF(sys)
    cff = compile(ff, backend=:serial)

    
    initial_energy = compute_energy!(cff)
    
    sol = optimize_structure_mini!(
        cff;
        epochs=3,
        batchsize=5,
        trace=false,
        callback=nothing,
        seed=42
    )
    
    final_energy = compute_energy!(cff)
    
    # Verify optimization improved energy
    @test final_energy < initial_energy
    # Verify solution contains coordinates
    @test length(sol.u) == 3 * length(atoms(cff.ff.system))
end

@testitem "optimize_structure_mini! with trace callback" begin
    sys= load_pdb(ball_data_path("../test/data/AlaAla.pdb"))
    infer_topology!(sys)
    ff = AmberFF(sys)
    cff = compile(ff, backend=:serial)
    
    initial_energy = compute_energy!(cff)
    
    callback_energies = Float64[]
    callback_iters = Int[]
    
    function trace_callback(iter, energy)
        push!(callback_iters, iter)
        push!(callback_energies, energy)
    end
    
    sol = optimize_structure_mini!(
        cff;
        epochs=3,
        batchsize=5,
        trace=true,
        callback=trace_callback,
        seed=42
    )
    
    final_energy = compute_energy!(cff)
    
    # Verify optimization improved energy
    @test final_energy < initial_energy
    # Verify callback was called
    @test length(callback_energies) > 0
    # Verify energies are being recorded (full system energy)
    @test all(e isa Float64 for e in callback_energies)
    @test length(callback_iters) == length(callback_energies)
end

@testitem "optimize_structure_mini! callback without trace uses batch loss" begin
    # Test that user callback receives batch loss when trace=false
    sys= load_pdb(ball_data_path("../test/data/AlaAla.pdb"))
    infer_topology!(sys)
    ff = AmberFF(sys)
    cff = compile(ff, backend=:serial)
    
    callback_losses = Float64[]
    callback_iters = Int[]
    
    function loss_callback(iter, loss)
        push!(callback_iters, iter)
        push!(callback_losses, loss)
    end
    
    sol = optimize_structure_mini!(
        cff;
        epochs=2,
        batchsize=5,
        trace=false,
        callback=loss_callback,
        seed=42
    )
    
    # Verify callback received batch losses (smaller than full system)
    @test length(callback_losses) > 0
    # Each loss is the plain sum of the energies of the interactions in one batch. It is
    # not normalized by the number of interactions.
    @test all(l isa Float64 for l in callback_losses)
end

@testitem "optimize_structure_mini! learning rate schedule" begin
    using ParameterSchedulers

    function make_cff()
        sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), Float64)
        infer_topology!(sys, FragmentDB{Float64}())
        compile(AmberFF(sys))
    end

    r0 = collect(Float64, Iterators.flatten(atoms(make_cff().ff.system).r))
    sol_ref = optimize_structure_mini!(make_cff(); epochs=3, batchsize=8)

    @testset "constant schedule matches fixed learning rate" begin
        sol = optimize_structure_mini!(make_cff(); epochs=3, batchsize=8, lr_schedule=t -> 0.01)
        @test sol.u == sol_ref.u
    end

    @testset "zero learning rate leaves coordinates unchanged" begin
        sol = optimize_structure_mini!(make_cff(); epochs=3, batchsize=8, lr_schedule=t -> 0.0)
        @test sol.u == r0
    end

    @testset "epoch-wise schedule" begin
        ts = Int[]
        sched = Exp(0.01, 0.5)
        sol = optimize_structure_mini!(make_cff(); epochs=3, batchsize=8,
            lr_schedule=t -> (push!(ts, t); sched(t)))
        @test unique(ts) == [1, 2, 3]
        @test issorted(ts)
        @test sol.u != sol_ref.u
    end

    @testset "iteration-wise schedule" begin
        ts = Int[]
        sol = optimize_structure_mini!(make_cff(); epochs=2, batchsize=8,
            lr_schedule=t -> (push!(ts, t); 0.01), lr_schedule_unit=:iteration)
        @test ts == collect(1:length(ts))
        @test length(ts) == sol.stats.iterations
    end

    @testset "invalid arguments" begin
        @test_throws ArgumentError optimize_structure_mini!(make_cff(); epochs=1,
            lr_schedule=t -> 0.01, lr_schedule_unit=:step)
        # solvers without a set_learning_rate! method
        @test_throws ArgumentError BiochemicalAlgorithms.set_learning_rate!(nothing, 0.01)
    end
end

@testitem "optimize_structure_mini! force convergence" begin
    for T in [Float32, Float64]
        function make_cff(; kwargs...)
            sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), T)
            infer_topology!(sys, FragmentDB{T}())
            compile(AmberFF(sys; kwargs...))
        end
        # RMS force component and largest atom force at the final coordinates
        function force_norms(cff)
            compute_forces!(cff)
            F = [Float64.(f) for (f, c) in zip(cff.F, cff.constrained_mask) if !c]
            (sqrt(sum(f -> sum(abs2, f), F) / (3 * length(F))), maximum(f -> sqrt(sum(abs2, f)), F))
        end
        run!(cff; kwargs...) = optimize_structure_mini!(cff; epochs=50, batchsize=50, kwargs...)

        cff_ref = make_cff()
        sol_ref = run!(cff_ref)
        steps_per_epoch = sol_ref.stats.iterations ÷ 50

        @testset "stops early, $T" begin
            cff = make_cff()
            sol = run!(cff; force_rms_tol=60)
            @test sol.stats.iterations < sol_ref.stats.iterations
            @test force_norms(cff)[1] <= 60

            cff = make_cff()
            sol = run!(cff; force_max_tol=300)
            @test sol.stats.iterations < sol_ref.stats.iterations
            @test force_norms(cff)[2] <= 300
        end

        @testset "both tolerances have to be satisfied, $T" begin
            sol = run!(make_cff(); force_rms_tol=1e6, force_max_tol=1e-6)
            @test sol.stats.iterations == sol_ref.stats.iterations
        end

        @testset "check interval, $T" begin
            sol = run!(make_cff(); force_rms_tol=1e6, force_check_interval=3)
            @test sol.stats.iterations == 3 * steps_per_epoch
        end

        @testset "unreached tolerance does not change the result, $T" begin
            sol = run!(make_cff(); force_rms_tol=1e-6)
            @test sol.u == sol_ref.u
        end

        @testset "constrained atoms do not count, $T" begin
            cff = make_cff(; constrained_atoms=[1, 2, 3])
            compute_forces!(cff)
            @test all(isapprox.(BiochemicalAlgorithms._force_norms(cff), force_norms(cff); rtol=1e-5))
        end
    end

    sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"))
    infer_topology!(sys)
    cff = compile(AmberFF(sys))
    @test_throws ArgumentError optimize_structure_mini!(cff; force_rms_tol=0)
    @test_throws ArgumentError optimize_structure_mini!(cff; force_max_tol=-1)
    @test_throws ArgumentError optimize_structure_mini!(cff; force_rms_tol=1, force_check_interval=0)
end

@testitem "optimize_structure_mini! pair selection" begin
    using BiochemicalAlgorithms: MiniBatchParams, create_interaction_batches!, _compute_energy_loss
    using LinearAlgebra: norm
    using Base.CoreLogging: Info

    flat(r) = collect(Float64, Iterators.flatten(r))
    dists(cff, p) = [norm(cff.r[i] - cff.r[j]) for (i, j) in zip(p.i, p.j)]

    # sum of the losses of all batches at the coordinates `r`
    function total_loss(p, r)
        sum(eachindex(p.batches)) do k
            p.current_batch_idx = k
            _compute_energy_loss(r, p)
        end
    end

    @testset "batches hold the pairs within cutoff + buffer, $T" for T in [Float32, Float64]
        sys = load_pdb(ball_data_path("../test/data/bpti.pdb"), T)
        infer_topology!(sys, FragmentDB{T}())
        cff = compile(AmberFF(sys))
        e = compute_energy!(cff)
        pairs = Set(zip(cff.es.i, cff.es.j))

        batches = create_interaction_batches!(cff, 20_000; pair_buffer=2.5)
        for (p, range) in ((cff.lj, :ljp_range), (cff.es, :es_range))
            n = last(getfield(batches[end], range))
            @test reduce(vcat, getfield.(batches, range)) == 1:n
            @test 0 < n < length(p.i)
            d = dists(cff, p)
            @test all(<=(17.5 + 1e-3), d[1:n])
            @test all(>(17.5 - 1e-3), d[n+1:end])
        end

        # the remaining pairs are still listed, and leaving them out changes nothing
        @test Set(zip(cff.es.i, cff.es.j)) == pairs
        @test compute_energy!(cff) ≈ e rtol=1e-4
        @test total_loss(MiniBatchParams(cff, batches, 1), flat(cff.r)) ≈ e rtol=1e-4
    end

    # short cutoffs, so that the pair selection also matters for a small system
    function make_cff(T; kwargs...)
        sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), T)
        infer_topology!(sys, FragmentDB{T}())
        compile(AmberFF(sys; nonbonded_cutoff=T(7), vdw_cutoff=T(4), vdw_cuton=T(3),
            electrostatic_cutoff=T(4), electrostatic_cuton=T(3)); kwargs...)
    end

    @testset "early refresh, $T, pair_buffer = $pair_buffer" for T in [Float32, Float64], pair_buffer in [0.5, Inf]
        cff = make_cff(T)
        batches = create_interaction_batches!(cff, 20; pair_buffer)
        p = MiniBatchParams(cff, batches, 1; batchsize=20, pair_buffer)

        # within the safe limits: same batches
        r = flat(cff.r)
        r[1] += 0.2
        _compute_energy_loss(r, p)
        @test p.early_refreshes == 0
        @test p.batches === batches
        @test p.max_displacement ≈ 0.2 atol=1e-3

        # past the limit of the pair buffer (0.25 Å) or of the pair list (1.5 Å)
        r[1:3:30] .+= pair_buffer == 0.5 ? 0.3 : 2
        _compute_energy_loss(r, p)
        @test p.early_refreshes == 1
        @test p.batches !== batches
        @test p.r_at_refresh == cff.r
        p.current_batch_idx = 1
        e = compute_energy!(cff)
        @test total_loss(p, r) ≈ e rtol=1e-4
        rebuild_pairlist!(cff)
        @test compute_energy!(cff) ≈ e rtol=1e-4
    end

    @testset "optimization with $pair_buffer Å buffer, $T" for T in [Float32, Float64], pair_buffer in [nothing, 0.05]
        cff = make_cff(T)
        e = compute_energy!(cff)
        logs, sol = Test.collect_test_logs(; min_level=Info) do
            optimize_structure_mini!(cff; epochs=4, batchsize=20, pair_buffer, log_displacement=true)
        end
        epochs = [l for l in logs if startswith(l.message, "optimize_structure_mini!: epoch")]
        @test length(epochs) == 4
        for l in epochs
            @test l.kwargs[:max_displacement] > 0
            @test l.kwargs[:safe_displacement] ≈ something(pair_buffer, 1.5) / 2
            if pair_buffer === nothing
                @test l.kwargs[:early_refreshes] == 0
                @test l.kwargs[:max_displacement] <= l.kwargs[:safe_displacement]
            end
        end
        pair_buffer === nothing || @test sum(l.kwargs[:early_refreshes] for l in epochs) > 0
        @test compute_energy!(cff) < e
    end

    # nothing is logged by default
    for T in [Float32, Float64]
        cff = make_cff(T)
        @test_logs min_level=Info optimize_structure_mini!(cff; epochs=2, batchsize=20)
    end

    @test_throws ArgumentError optimize_structure_mini!(make_cff(Float64); pair_buffer=-1)
end

@testitem "optimize_structure_mini! maxiters" begin
    for T in [Float32, Float64]
        function run(; kwargs...)
            sys = load_pdb(ball_data_path("../test/data/AlaAla.pdb"), T)
            infer_topology!(sys, FragmentDB{T}())
            losses = Float64[]
            sol = optimize_structure_mini!(compile(AmberFF(sys)); epochs=1, batchsize=50,
                callback=(_, l) -> push!(losses, l), kwargs...)
            @test T.(sol.u) == collect(Iterators.flatten(atoms(sys).r))
            sol, losses
        end

        # the last step of an epoch evaluates its batch without another update, so one
        # step less leads to the same coordinates
        sol_ref, losses_ref = run()
        n = sol_ref.stats.iterations
        sol, losses = run(; maxiters=n - 1)
        @test sol.stats.iterations == n - 1
        @test losses == losses_ref[1:n-1]
        # the lowest batch loss belongs to an earlier step
        @test argmin(losses) < n - 1
        @test sol.u == sol_ref.u

        @test_throws ArgumentError run(; save_best=true)
    end
end
