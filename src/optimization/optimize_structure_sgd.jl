export
    optimize_structure_mini!


struct InteractionBatch
    stretch_range::UnitRange{Int}
    bend_range::UnitRange{Int}
    torsion_range::UnitRange{Int}
    improper_range::UnitRange{Int}
    ljp_range::UnitRange{Int}
    es_range::UnitRange{Int}
    hb_range::UnitRange{Int}
    count::Int  # total interactions in this batch
end


function InteractionBatch(
    stretch_range::UnitRange{Int},
    bend_range::UnitRange{Int},
    torsion_range::UnitRange{Int},
    improper_range::UnitRange{Int},
    ljp_range::UnitRange{Int},
    es_range::UnitRange{Int},
    hb_range::UnitRange{Int}
)
    count = length(stretch_range) + length(bend_range) + length(torsion_range) +
            length(improper_range) + length(ljp_range) + length(es_range) + length(hb_range)
    return InteractionBatch(stretch_range, bend_range, torsion_range, improper_range,
        ljp_range, es_range, hb_range, count)
end


"""Mutable container for tracking batch index during minibatch optimization."""
mutable struct MiniBatchParams{T,Acc}
    cff::CompiledForceField{T,Acc}
    batches::Vector{InteractionBatch}
    current_batch_idx::Int

    # how to rebuild the batches when atoms move too far within an epoch
    batchsize::Int
    pair_buffer::Acc
    refresh_seed::Int                  # seed of the next early refresh

    # positions the batches were built from, and how far atoms have moved since
    r_at_refresh::Vector{Vector3{Acc}}
    max_displacement::Acc              # largest displacement seen in this epoch
    early_refreshes::Int               # number of early refreshes in this epoch
end

# without a pair buffer, batches hold all listed pairs
function MiniBatchParams(cff::CompiledForceField{T,Acc}, batches::Vector{InteractionBatch}, current_batch_idx::Int;
        batchsize::Int=10, pair_buffer::Real=Inf, refresh_seed::Int=42) where {T,Acc}
    MiniBatchParams{T,Acc}(cff, batches, current_batch_idx, batchsize, Acc(pair_buffer), refresh_seed,
        copy(cff.r), zero(Acc), 0)
end


# Gap between `nonbonded_cutoff` and the largest interaction cutoff. A larger pair
# buffer has no effect, since the pair list ends at `nonbonded_cutoff`.
function _cutoff_gap(cff::CompiledForceField{T,Acc}) where {T,Acc}
    nbc = _nonbonded_component(cff.ff)
    nbc === nothing && return typemax(Acc)
    max(zero(Acc), Acc(nbc.cache.nonbonded_cutoff) - max(cff.vdw_sw.cutoff, cff.es_sw.cutoff))
end


# Move the pairs within `cutoff` to the front of the pair arrays, keeping the order
# within both groups, and return their number.
function _partition_pairs!(cff::CompiledForceField{T,Acc}, p::Union{PairLJArrays{Acc},PairESArrays{Acc}}, cutoff::Acc) where {T,Acc}
    n = length(p.i)
    isfinite(cutoff) || return n

    r = cff.r
    sq_cutoff = cutoff^2
    near = Vector{Bool}(undef, n)
    @inbounds for k in 1:n
        near[k] = squared_norm(_disp(r[p.i[k]], r[p.j[k]], cff.box)) <= sq_cutoff
    end
    nnear = count(near)
    nnear == n && return n

    perm = append!(findall(near), findall(!, near))
    for name in fieldnames(typeof(p))
        _permute_rows!(getfield(p, name), perm)
    end
    nnear
end


# Batches cover the bonded interactions and all listed pairs within the interaction
# cutoff + `pair_buffer` at the current coordinates `cff.r`. The other pairs stay at
# the end of the pair arrays, where full evaluations still see them.
function create_interaction_batches!(cff::CompiledForceField{T,Acc}, batchsize::Integer=10; seed::Int=42, pair_buffer::Real=Inf) where {T,Acc}

    # generate a new permutation of the interactions
    shuffle_interactions!(cff; seed)
    buffer = Acc(pair_buffer)
    nljp = _partition_pairs!(cff, cff.lj, cff.vdw_sw.cutoff + buffer)
    nhb = _partition_pairs!(cff, cff.hb, cff.vdw_sw.cutoff + buffer)
    nes = _partition_pairs!(cff, cff.es, cff.es_sw.cutoff + buffer)
    # device backends keep their own copy of the pair arrays: bring it into the
    # shuffled order, so the batch ranges below index it correctly
    _backend_upload_pairs!(cff)

    counts = (
        stretch=length(cff.stretch.i),
        bend=length(cff.bend.i),
        torsion=length(cff.proper.i),
        improper=length(cff.improper.i),
        ljp=nljp,
        es=nes,
        hb=nhb,
    )

    ninteractions = sum(counts)
    nbatches = max(1, cld(ninteractions, batchsize))
    batches = Vector{InteractionBatch}(undef, nbatches)

    for b in 1:nbatches
        batches[b] = InteractionBatch(
            _partition_range(counts.stretch, nbatches, b),
            _partition_range(counts.bend, nbatches, b),
            _partition_range(counts.torsion, nbatches, b),
            _partition_range(counts.improper, nbatches, b),
            _partition_range(counts.ljp, nbatches, b),
            _partition_range(counts.es, nbatches, b),
            _partition_range(counts.hb, nbatches, b),
        )
    end

    batches
end


"""
    optimize_structure!(ff::ForceField)

Attempts to solve the energy optimization problem represented by the given force field object with a minibatching approach.

# Supported keyword arguments
This function passes all keyword arguments to
[Optimization.solve](https://docs.sciml.ai/Optimization/stable/API/solve/),
with the following default values:
 - `alg = ()`

If `maxiters` is given and reached before the last epoch ends, the result holds the final
coordinates. Optimisers.jl solvers would by default return those with the lowest batch loss
instead (`save_best = true`), which is not supported here: batch losses are partial sums
over different interactions and cannot be compared.

# Learning rate scheduling
 - `lr_schedule = nothing` — callable `t -> η` returning the learning rate for step `t`
   (1-based), e.g. any schedule from ParameterSchedulers.jl such as `Exp(0.01, 0.9)`.
   Overrides the learning rate of `alg`.
 - `lr_schedule_unit::Symbol = :epoch` — whether `t` counts epochs (`:epoch`) or
   solver iterations (`:iteration`)

The learning rate is applied through [`set_learning_rate!`](@ref), which currently
supports Optimisers.jl rules (`OptimizationOptimisers`).

# Pair selection
The pair list reaches up to `nonbonded_cutoff`, but pairs beyond `vdw_cutoff` or
`electrostatic_cutoff` do not interact. Batches therefore only hold pairs within the
respective interaction cutoff + `pair_buffer`, selected again at the start of every epoch.
 - `pair_buffer = nothing` — buffer in Å. By default, half of the gap between
   `nonbonded_cutoff` and the larger interaction cutoff (2.5 Å for the default cutoffs
   of [`AmberFF`](@ref)).

No pair can come into range unnoticed as long as no atom moves further than
`pair_buffer / 2` from where the batches were built, and no further than the
`max_displacement` of `cff` (see [`compile`](@ref)) from where the pair list was built.
If an atom does, the pairs are selected again early and the epoch continues with its
remaining steps on the new batches. Small buffers thus make batches cheaper, but can cause
many early refreshes.
 - `log_displacement::Bool = false` — log the largest displacement and the number of early
   refreshes of every epoch at the `Info` level

# Convergence
By default, the optimization runs for `epochs` epochs. It stops earlier if a force
tolerance is given and the forces of the full force field (not of a single batch)
satisfy it. If both tolerances are given, both have to be satisfied.
 - `force_rms_tol = nothing` — tolerance for the root mean square of the force
   components of all unconstrained atoms, in kJ/(mol Å)
 - `force_max_tol = nothing` — tolerance for the largest force on a single atom, in
   kJ/(mol Å)
 - `force_check_interval::Int = 1` — check the forces every `force_check_interval` epochs
"""
function optimize_structure_mini!(cff::CompiledForceField{T,Acc}; alg=OptimizationOptimisers.Adam(0.01), epochs::Int=10, batchsize::Int=10, callback=nothing, trace::Bool=false, seed::Int=42, lr_schedule=nothing, lr_schedule_unit::Symbol=:epoch, force_rms_tol::Union{Nothing,Real}=nothing, force_max_tol::Union{Nothing,Real}=nothing, force_check_interval::Int=1, pair_buffer::Union{Nothing,Real}=nothing, log_displacement::Bool=false, kwargs...) where {T,Acc}
    lr_schedule_unit in (:epoch, :iteration) ||
        throw(ArgumentError("lr_schedule_unit must be :epoch or :iteration, got :$lr_schedule_unit"))
    for (name, tol) in (("force_rms_tol", force_rms_tol), ("force_max_tol", force_max_tol))
        tol === nothing || tol > 0 || throw(ArgumentError("$name must be positive, got $tol"))
    end
    force_check_interval > 0 ||
        throw(ArgumentError("force_check_interval must be positive, got $force_check_interval"))
    pair_buffer === nothing || pair_buffer >= 0 ||
        throw(ArgumentError("pair_buffer must not be negative, got $pair_buffer"))
    if alg isa OptimizationOptimisers.Optimisers.AbstractRule
        get(kwargs, :save_best, false) && throw(ArgumentError(
            "save_best=true is not supported: batch losses of different batches are not comparable"))
        kwargs = (; kwargs..., save_best=false)
    end
    buffer = pair_buffer === nothing ? _cutoff_gap(cff) / 2 : Acc(pair_buffer)

    r0 = collect(Float64, Iterators.flatten(atoms(cff.ff.system).r))

    # pairs are selected by distance, so `cff` has to be at the start coordinates
    prepare_eval!(cff, r0)
    batches = create_interaction_batches!(cff, batchsize; seed=seed, pair_buffer=buffer)

    # early refreshes use seeds after those of the epochs
    state = MiniBatchParams(cff, batches, 1; batchsize, pair_buffer=buffer, refresh_seed=seed + epochs)

    optf = Optimization.OptimizationFunction(
        (r, p=nothing) -> begin
            p = p !== nothing ? p : state
            _compute_energy_loss(r, p)
        end,
        grad=(g, r, p=nothing) -> begin
            p = p !== nothing ? p : state
            _compute_grad!(g, r, p)
        end
    )

    prob = Optimization.OptimizationProblem(optf, r0, state)

    iters_in_epoch = Ref(0)
    epoch_steps = Ref(max(1, length(batches)))
    done_epochs = Ref(0)
    base_seed = Ref(seed)

    combined_callback = (opt_state, l) -> begin
        # Update the current batch index for the next iteration
        state.current_batch_idx = mod1(state.current_batch_idx + 1, length(state.batches))

        # update learning rate; must happen before the epoch bookkeeping below,
        # since the solver applies this iteration's update after the callback returns
        if lr_schedule !== nothing
            t = lr_schedule_unit === :epoch ? done_epochs[] + 1 : opt_state.iter
            set_learning_rate!(opt_state.original, lr_schedule(t))
        end

        # did we complete an epoch?
        stop = _epoch_minibatch_callback(
            opt_state, l, state, iters_in_epoch, epoch_steps, done_epochs, epochs, batchsize, base_seed;
            force_rms_tol, force_max_tol, force_check_interval, log_displacement
        )

        # Only compute full energy if trace is enabled and user provided a callback
        if trace && callback !== nothing
            e = compute_energy!(cff)
            callback(opt_state.iter, e)
        elseif callback !== nothing && !trace
            # User callback without tracing full energy (user responsible for logging)
            callback(opt_state.iter, l)
        end

        return stop
    end

    sol = Optimization.solve(
        prob,
        alg;
        callback=combined_callback,
        maxiters=_max_steps(cff, epochs, batchsize),
        kwargs...
    )

    finalize_optimization!(cff, sol.u)
    sol
end


# Upper bound on the number of solver steps in `epochs` epochs. The number of batches
# changes between epochs, so the callback counts the epochs and ends the optimization.
function _max_steps(cff::CompiledForceField, epochs::Int, batchsize::Int)
    nbonded = length(cff.stretch.i) + length(cff.bend.i) + length(cff.proper.i) + length(cff.improper.i)
    npairs = cff.natoms * (cff.natoms - 1)   # vdW or hydrogen bond, and electrostatics
    max(1, epochs) * max(1, cld(nbonded + npairs, batchsize)) + 1
end


"""
    set_learning_rate!(solver_state, η)

Set the learning rate of a running optimizer to `η`. `solver_state` is the
solver-specific state passed to the callback as `opt_state.original`.

To use `lr_schedule` with another solver, add a method for that solver's state type.
"""
set_learning_rate!(solver_state, η) = throw(ArgumentError(
    "learning rate scheduling is not supported for solver state of type $(typeof(solver_state)); " *
    "add a method BiochemicalAlgorithms.set_learning_rate!(::$(typeof(solver_state)), η)"))

# Optimisers.jl: the state tree is mutable and the update happens after the callback
set_learning_rate!(solver_state::OptimizationOptimisers.Optimisers.Leaf, η) =
    OptimizationOptimisers.Optimisers.adjust!(solver_state, η)


function _epoch_minibatch_callback(
    opt_state,
    l,
    p::MiniBatchParams{T,Acc},
    iters_in_epoch::Base.RefValue{Int},
    epoch_steps::Base.RefValue{Int},
    done_epochs::Base.RefValue{Int},
    epochs::Int,
    batchsize::Int,
    base_seed::Base.RefValue{Int};
    force_rms_tol::Union{Nothing,Real}=nothing,
    force_max_tol::Union{Nothing,Real}=nothing,
    force_check_interval::Int=1,
    log_displacement::Bool=false
) where {T,Acc}
    iters_in_epoch[] += 1

    if iters_in_epoch[] >= epoch_steps[]
        done_epochs[] += 1
        log_displacement && @info "optimize_structure_mini!: epoch $(done_epochs[])" max_displacement=p.max_displacement safe_displacement=_safe_displacement(p) early_refreshes=p.early_refreshes
        p.max_displacement = zero(Acc)
        p.early_refreshes = 0
        done_epochs[] >= epochs && return true

        r0 = opt_state.u

        # Increment seed for each epoch
        epoch_seed = base_seed[] + done_epochs[]
        epoch_steps[] = _refresh_minibatches!(p, r0; batchsize=batchsize, seed=epoch_seed)
        iters_in_epoch[] = 0

        # `_refresh_minibatches!` has loaded the current coordinates and a valid pair list
        if (force_rms_tol !== nothing || force_max_tol !== nothing) &&
                done_epochs[] % force_check_interval == 0
            compute_forces!(p.cff)
            rms, fmax = _force_norms(p.cff)
            if (force_rms_tol === nothing || rms <= force_rms_tol) &&
                    (force_max_tol === nothing || fmax <= force_max_tol)
                @info "optimize_structure_mini!: forces converged" epoch=done_epochs[] rms_force=rms max_force=fmax
                return true
            end
        end
    end
    return false
end


# Root mean square of the force components over all unconstrained atoms, and the
# largest force on a single atom, for the forces in `cff.F`
function _force_norms(cff::CompiledForceField{T,Acc}) where {T,Acc}
    total = 0.0
    max2 = 0.0
    @inbounds for k in 1:cff.natoms
        cff.constrained_mask[k] && continue
        f2 = Float64(squared_norm(cff.F[k]))
        total += f2
        # `max` keeps NaN, so non-finite forces never count as converged
        max2 = max(max2, f2)
    end
    nfree = count(!, cff.constrained_mask)
    (sqrt(total / max(1, 3 * nfree)), sqrt(max2))
end


_is_host_backend(cff::CompiledForceField) = cff.backend isa Union{SerialBackend, ThreadedBackend}

# Mini-batch evaluation for device backends (energy / forces of the interactions
# in one `InteractionBatch`); implemented by the GPU extension.
_batch_energy(cff::CompiledForceField, batch) = throw(ArgumentError(
    "optimize_structure_mini!: no mini-batch evaluation for backend $(typeof(cff.backend))"))
_batch_forces!(cff::CompiledForceField, batch) = throw(ArgumentError(
    "optimize_structure_mini!: no mini-batch evaluation for backend $(typeof(cff.backend))"))


function _partition_range(count::Integer, nbatches::Integer, batch::Integer)
    count <= 0 && return 1:0
    nbatches <= 1 && return 1:count

    base = div(count, nbatches)
    rem = count % nbatches
    start = 1
    for b in 1:nbatches
        size = base + (b <= rem ? 1 : 0)
        if b == batch
            return start:(start+size-1)
        end
        start += size
    end
    return 1:0
end


function _refresh_minibatches!(p::MiniBatchParams{T,Acc}, r0; batchsize::Int, seed::Int=42) where {T,Acc}
    prepare_eval!(p.cff, r0)
    p.batches = create_interaction_batches!(p.cff, batchsize; seed, pair_buffer=p.pair_buffer)
    p.current_batch_idx = 1
    copyto!(p.r_at_refresh, p.cff.r)
    return max(1, length(p.batches))
end


# Largest displacement since the last refresh for which no pair outside of the batches
# can have reached an interaction cutoff: two atoms approach each other by at most twice
# the displacement.
_safe_displacement(p::MiniBatchParams) = p.pair_buffer / 2


# Load the coordinates `r` for evaluating the current batch. The pair list must not be
# rebuilt on its own here: a rebuild re-lowers lj/hb/es in reference order, which
# corrupts the ranges of the current batches. If atoms moved too far for the current
# batches or the pair list, both are refreshed together instead.
function _load_positions!(p::MiniBatchParams{T,Acc}, r::AbstractVector) where {T,Acc}
    cff = p.cff
    set_positions_flat!(cff, r)

    displacement = _max_displacement(cff.r, p.r_at_refresh)
    p.max_displacement = max(p.max_displacement, displacement)
    if displacement > _safe_displacement(p) || _max_displacement(cff) > cff.max_displacement
        _refresh_minibatches!(p, r; batchsize=p.batchsize, seed=p.refresh_seed)
        p.refresh_seed += 1
        p.early_refreshes += 1
    end
    nothing
end


function _compute_energy_loss(r::AbstractVector, p::MiniBatchParams{T,Acc}) where {T,Acc}
    _load_positions!(p, r)
    batch = p.batches[p.current_batch_idx]
    r_coords = p.cff.r

    _is_host_backend(p.cff) || return Float64(_batch_energy(p.cff, batch))

    if p.cff.backend == BiochemicalAlgorithms.SerialBackend()
        stretchp = isempty(batch.stretch_range) ? zero(Acc) : _sum_stretch(r_coords, p.cff.stretch, first(batch.stretch_range), last(batch.stretch_range))
        bendp = isempty(batch.bend_range) ? zero(Acc) : _sum_bend(r_coords, p.cff.bend, first(batch.bend_range), last(batch.bend_range))
        properp = isempty(batch.torsion_range) ? zero(Acc) : _sum_torsion(r_coords, p.cff.proper, first(batch.torsion_range), last(batch.torsion_range))
        improperp = isempty(batch.improper_range) ? zero(Acc) : _sum_torsion(r_coords, p.cff.improper, first(batch.improper_range), last(batch.improper_range))
        vdwp = isempty(batch.ljp_range) ? zero(Acc) : _sum_lj(r_coords, p.cff.lj, p.cff.vdw_sw, p.cff.box, first(batch.ljp_range), last(batch.ljp_range))
        hbp = isempty(batch.hb_range) ? zero(Acc) : _sum_hb(r_coords, p.cff.hb, p.cff.vdw_sw, p.cff.box, first(batch.hb_range), last(batch.hb_range))
        esp = isempty(batch.es_range) ? zero(Acc) : _sum_es(r_coords, p.cff.es, p.cff.es_sw, p.cff.distance_dependent_dielectric, p.cff.es_prefactor, p.cff.box, first(batch.es_range), last(batch.es_range))

        return Float64(stretchp + bendp + properp + improperp + vdwp + hbp + esp)
    end

    nt = Threads.nthreads()
    stretchp = zeros(Acc, nt)
    bendp = zeros(Acc, nt)
    properp = zeros(Acc, nt)
    improperp = zeros(Acc, nt)
    vdwp = zeros(Acc, nt)
    hbp = zeros(Acc, nt)
    esp = zeros(Acc, nt)

    Threads.@threads :static for t in 1:nt
        sr = _chunk_range(batch.stretch_range, nt, t)
        if !isempty(sr)
            stretchp[t] = _sum_stretch(r_coords, p.cff.stretch, first(sr), last(sr))
        end

        br = _chunk_range(batch.bend_range, nt, t)
        if !isempty(br)
            bendp[t] = _sum_bend(r_coords, p.cff.bend, first(br), last(br))
        end

        pr = _chunk_range(batch.torsion_range, nt, t)
        if !isempty(pr)
            properp[t] = _sum_torsion(r_coords, p.cff.proper, first(pr), last(pr))
        end

        ir = _chunk_range(batch.improper_range, nt, t)
        if !isempty(ir)
            improperp[t] = _sum_torsion(r_coords, p.cff.improper, first(ir), last(ir))
        end

        vr = _chunk_range(batch.ljp_range, nt, t)
        if !isempty(vr)
            vdwp[t] = _sum_lj(r_coords, p.cff.lj, p.cff.vdw_sw, p.cff.box, first(vr), last(vr))
        end

        hr = _chunk_range(batch.hb_range, nt, t)
        if !isempty(hr)
            hbp[t] = _sum_hb(r_coords, p.cff.hb, p.cff.vdw_sw, p.cff.box, first(hr), last(hr))
        end

        er = _chunk_range(batch.es_range, nt, t)
        if !isempty(er)
            esp[t] = _sum_es(r_coords, p.cff.es, p.cff.es_sw, p.cff.distance_dependent_dielectric,
                p.cff.es_prefactor, p.cff.box, first(er), last(er))
        end
    end

    return Float64(sum(stretchp) + sum(bendp) + sum(properp) + sum(improperp) + sum(vdwp) + sum(hbp) + sum(esp))
end


function _compute_grad!(grad::AbstractVector, r::AbstractVector, p::MiniBatchParams{T,Acc}) where {T,Acc}
    _load_positions!(p, r)
    batch = p.batches[p.current_batch_idx]

    if !_is_host_backend(p.cff)
        _batch_forces!(p.cff, batch)
        gradient_flat!(grad, p.cff)
        return nothing
    end

    F = p.cff.F
    fill!(F, zero(Vector3{Acc}))
    r = p.cff.r

    if p.cff.backend == BiochemicalAlgorithms.SerialBackend()
        if !isempty(batch.stretch_range)
            _accum_stretch!(F, r, p.cff.stretch, first(batch.stretch_range), last(batch.stretch_range))
        end
        if !isempty(batch.bend_range)
            _accum_bend!(F, r, p.cff.bend, first(batch.bend_range), last(batch.bend_range))
        end
        if !isempty(batch.torsion_range)
            _accum_torsion!(F, r, p.cff.proper, first(batch.torsion_range), last(batch.torsion_range))
        end
        if !isempty(batch.improper_range)
            _accum_torsion!(F, r, p.cff.improper, first(batch.improper_range), last(batch.improper_range))
        end
        if !isempty(batch.ljp_range)
            _accum_lj!(F, r, p.cff.lj, p.cff.vdw_sw, p.cff.box, first(batch.ljp_range), last(batch.ljp_range))
        end
        if !isempty(batch.hb_range)
            _accum_hb!(F, r, p.cff.hb, p.cff.vdw_sw, p.cff.box, first(batch.hb_range), last(batch.hb_range))
        end
        if !isempty(batch.es_range)
            _accum_es!(F, r, p.cff.es, p.cff.es_sw, p.cff.distance_dependent_dielectric,
                p.cff.es_prefactor_force, p.cff.box, first(batch.es_range), last(batch.es_range))
        end
    else
        nt = Threads.nthreads()
        Threads.@threads :static for t in 1:nt
            Ft = p.cff.F_threads[t]
            fill!(Ft, zero(Vector3{Acc}))

            sr = _chunk_range(batch.stretch_range, nt, t)
            if !isempty(sr)
                _accum_stretch!(Ft, r, p.cff.stretch, first(sr), last(sr))
            end

            br = _chunk_range(batch.bend_range, nt, t)
            if !isempty(br)
                _accum_bend!(Ft, r, p.cff.bend, first(br), last(br))
            end

            pr = _chunk_range(batch.torsion_range, nt, t)
            if !isempty(pr)
                _accum_torsion!(Ft, r, p.cff.proper, first(pr), last(pr))
            end

            ir = _chunk_range(batch.improper_range, nt, t)
            if !isempty(ir)
                _accum_torsion!(Ft, r, p.cff.improper, first(ir), last(ir))
            end

            vr = _chunk_range(batch.ljp_range, nt, t)
            if !isempty(vr)
                _accum_lj!(Ft, r, p.cff.lj, p.cff.vdw_sw, p.cff.box, first(vr), last(vr))
            end

            hr = _chunk_range(batch.hb_range, nt, t)
            if !isempty(hr)
                _accum_hb!(Ft, r, p.cff.hb, p.cff.vdw_sw, p.cff.box, first(hr), last(hr))
            end

            er = _chunk_range(batch.es_range, nt, t)
            if !isempty(er)
                _accum_es!(Ft, r, p.cff.es, p.cff.es_sw, p.cff.distance_dependent_dielectric,
                    p.cff.es_prefactor_force, p.cff.box, first(er), last(er))
            end
        end

        @inbounds for t in 1:nt
            Ft = p.cff.F_threads[t]
            for k in 1:p.cff.natoms
                F[k] += Ft[k]
            end
        end
    end

    _apply_constraints!(p.cff)
    gradient_flat!(grad, p.cff)
    nothing
end


function _chunk_range(range::UnitRange{Int}, nt::Int, t::Int)
    isempty(range) && return 1:0
    nt <= 1 && return range

    len = length(range)
    base = div(len, nt)
    rem = len % nt
    offset = (t - 1) * base + min(t - 1, rem)
    size = base + (t <= rem ? 1 : 0)

    start = first(range) + offset
    stop = start + size - 1
    return start:stop
end
