export
    CompiledForceField,
    compile,
    finalize_optimization!,
    rebuild_pairlist!,
    shuffle_interactions!

# ============================================================================
#  Cached, struct-of-arrays (SoA), index-based evaluator for a `ForceField`.
#
#  Rationale: the reference path in `optimize_structure!` rebuilds
#  the entire nonbonded interaction list on *every* energy evaluation and
#  accesses atom coordinates/forces through `Atom{T}` row-views (each a
#  `Dict{Int,Int}` lookup). This evaluator lowers the already-correct output of
#  `setup!`/`update!` into flat arrays indexed by *row number* into contiguous
#  coordinate/force buffers, so per-evaluation cost is a tight allocation-free
#  loop. The pair list is rebuilt only on demand (BALL-style), not every eval.
#
#  The existing per-component `compute_energy!`/`compute_forces!`/`update!`
#  remain the slow *reference* path. Both paths share the energy/force formulas
#  in ff_compute.jl.
# ============================================================================

# --- evaluation backends -----------------------------------------------------
abstract type EvalBackend end
struct SerialBackend   <: EvalBackend end
struct ThreadedBackend <: EvalBackend
    nthreads::Int
end

# --- per-component SoA payloads (row numbers into r/F buffers) ---------------
struct StretchArrays{Acc}
    i::Vector{Int32}
    j::Vector{Int32}
    r0::Vector{Acc}
    k::Vector{Acc}
end
StretchArrays{Acc}() where Acc = StretchArrays{Acc}(Int32[], Int32[], Acc[], Acc[])

struct BendArrays{Acc}
    i::Vector{Int32}   # a1
    j::Vector{Int32}   # a2 (center)
    l::Vector{Int32}   # a3
    θ0::Vector{Acc}
    k::Vector{Acc}
end
BendArrays{Acc}() where Acc = BendArrays{Acc}(Int32[], Int32[], Int32[], Acc[], Acc[])

# Torsions have a variable number of Fourier terms; store CSR-flattened.
struct TorsionArrays{Acc}
    i::Vector{Int32}
    j::Vector{Int32}
    k::Vector{Int32}
    l::Vector{Int32}
    term_offset::Vector{Int32}   # length nt+1, CSR offsets into V/ϕ0/f/div
    V::Vector{Acc}
    ϕ0::Vector{Acc}
    f::Vector{Int32}
    div::Vector{Int32}
end
TorsionArrays{Acc}() where Acc =
    TorsionArrays{Acc}(Int32[], Int32[], Int32[], Int32[], Int32[1], Acc[], Acc[], Int32[], Int32[])

# vdW (12-6) and hydrogen bonds (12-10) share this layout; `es_*` carries the
# matching electrostatic contribution so a pair contributes both in one pass is
# *not* assumed here — electrostatics are kept in their own array to mirror the
# reference exactly.
struct PairLJArrays{Acc}
    i::Vector{Int32}
    j::Vector{Int32}
    A::Vector{Acc}
    B::Vector{Acc}
    scaling::Vector{Acc}
end
PairLJArrays{Acc}() where Acc = PairLJArrays{Acc}(Int32[], Int32[], Acc[], Acc[], Acc[])

struct PairESArrays{Acc}
    i::Vector{Int32}
    j::Vector{Int32}
    q1q2::Vector{Acc}
    scaling::Vector{Acc}
end
PairESArrays{Acc}() where Acc = PairESArrays{Acc}(Int32[], Int32[], Acc[], Acc[])

# Relationship of an atom pair in the exclusion table (`NonbondedTables.excl_kind`).
const EXCL_NONE    = 0x00
const EXCL_BOND    = 0x01   # 1-2: excluded
const EXCL_GEMINAL = 0x02   # 1-3: excluded
const EXCL_VICINAL = 0x03   # 1-4: scaled

# Lookup tables for the pair classification in `_build_nonbonded_soa!`, built
# once by `compile` from the `NonBondedComponent` caches. They replace the
# per-pair lookups in `Dict`s keyed by atom-type strings and in `Set{Pair}`s
# keyed by atom idx with integer-indexed array reads.
struct NonbondedTables{Acc}
    # atom type name -> index into the parameter matrices. The last index
    # (`size(lj_A, 1)`) stands for every type without parameters.
    type_index::Dict{String, Int32}
    # type index per atom row; refreshed at every pair-list build
    atom_type::Vector{Int32}

    # vdW parameters for types (t1, t2); valid where lj_has[t1, t2]
    lj_A::Matrix{Acc}
    lj_B::Matrix{Acc}
    lj_has::Matrix{Bool}
    # hydrogen-bond parameters, filled for both orders of each type pair
    hb_A::Matrix{Acc}
    hb_B::Matrix{Acc}
    hb_has::Matrix{Bool}

    # 1-2, 1-3 and 1-4 partners per atom row, CSR-flattened: the partners of
    # row i are excl_row[excl_offset[i]:excl_offset[i+1]-1], with their
    # relationship (EXCL_*) in excl_kind
    excl_offset::Vector{Int32}
    excl_row::Vector{Int32}
    excl_kind::Vector{UInt8}
end

function NonbondedTables{Acc}() where Acc
    NonbondedTables{Acc}(Dict{String, Int32}(), Int32[],
        zeros(Acc, 1, 1), zeros(Acc, 1, 1), fill(false, 1, 1),
        zeros(Acc, 1, 1), zeros(Acc, 1, 1), fill(false, 1, 1),
        Int32[1], Int32[], UInt8[])
end

# --- the compiled evaluator --------------------------------------------------
"""
    CompiledForceField{T, Acc, B}

Flattened, allocation-free representation of a `ForceField` produced by
[`compile`](@ref), used for fast energy and force evaluation.
"""
mutable struct CompiledForceField{T, Acc, B <: EvalBackend}
    ff::ForceField{T}
    backend::B

    # bonded (never rebuilt during minimization)
    stretch::StretchArrays{Acc}
    bend::BendArrays{Acc}
    proper::TorsionArrays{Acc}
    improper::TorsionArrays{Acc}

    # nonbonded (rebuilt on demand)
    lj::PairLJArrays{Acc}
    hb::PairLJArrays{Acc}
    es::PairESArrays{Acc}

    # cached nonbonded scalars
    vdw_sw::CubicSwitchingFunction{Acc}
    es_sw::CubicSwitchingFunction{Acc}
    es_prefactor::Acc
    es_prefactor_force::Acc
    distance_dependent_dielectric::Bool

    # coordinate / force scratch (row-indexed, Acc precision)
    r::Vector{Vector3{Acc}}
    F::Vector{Vector3{Acc}}

    # per-thread scratch for the ThreadedBackend (empty for SerialBackend)
    F_threads::Vector{Vector{Vector3{Acc}}}
    e_threads::Vector{Acc}

    # per-category energies (keys match ForceField reference path)
    energy::Dict{String,Acc}

    # idx <-> row bookkeeping
    idx2row::Dict{Int,Int32}
    natoms::Int

    # constrained atoms, as a per-row mask
    constrained_mask::Vector{Bool}

    # BALL-style pair-list rebuild policy
    update_frequency::Int
    max_displacement::Acc
    r_at_last_build::Vector{Vector3{Acc}}
    iters_since_build::Int

    # device-resident state for the GPU backend (nothing for CPU backends)
    gpu::Any
    # cached CellListMap in-place neighbor list (built once, updated in place)
    nl::Any

    # orthorhombic periodic box side lengths for minimum-image pair
    # displacements; zeros when the system is not periodic
    box::Vector3{Acc}

    # integer-indexed parameter and exclusion tables for the pair-list build
    nbt::NonbondedTables{Acc}
end

@inline accumulation_type(::CompiledForceField{T,Acc}) where {T,Acc} = Acc

function Base.show(io::IO, cff::CompiledForceField{T,Acc,B}) where {T,Acc,B}
    print(io, "CompiledForceField{$T, acc=$Acc, $(nameof(B))}: ",
        cff.natoms, " atoms, ",
        length(cff.stretch.k), " stretches, ",
        length(cff.bend.k), " bends, ",
        length(cff.proper.i), "+", length(cff.improper.i), " torsions, ",
        length(cff.lj.i), " vdW / ", length(cff.hb.i), " hbond / ",
        length(cff.es.i), " electrostatic pairs")
end

# ----------------------------------------------------------------------------
#  Compilation: lower the reference components into SoA arrays.
# ----------------------------------------------------------------------------
"""
    compile(ff::ForceField{T}; acc=T, backend=:serial, update_frequency=0, max_displacement=-1)

Build a [`CompiledForceField`](@ref) from `ff`: a cached, struct-of-arrays
evaluator suitable for repeated energy/force evaluation (e.g. inside
`optimize_structure!`). `acc` selects the accumulation precision (`Float32` or
`Float64`); `backend` selects `:serial`, `:threads` or `:gpu`.

Reads the current coordinates from the atom table and builds its own pair list.
`ff` itself is not modified: if atoms have moved, call `update!(ff)` before
comparing against `compute_energy!(ff)`. The atom topology (and therefore row
numbering) must not change for the lifetime of the returned object.

`max_displacement` is the largest per-atom move (Å) tolerated before the pair
list is rebuilt. The default (`-1`) derives the safe value
`(nonbonded_cutoff - max(vdw_cutoff, electrostatic_cutoff)) / 2`; larger explicit
values would let pairs enter the interaction range unnoticed and throw an
`ArgumentError`.

Throws an `ArgumentError` if `ff` has an unsupported component, if
`ff.constrained_atoms` holds an invalid row number, or if a periodic box side is
smaller than `2 * nonbonded_cutoff` (the pair list would then contain several
images of one pair, which minimum image would count as the nearest one each time).
"""
function compile(ff::ForceField{T};
    acc::Type{Acc}=T,
    backend::Symbol=:serial,
    update_frequency::Integer=0,
    max_displacement::Real=-1) where {T,Acc<:Real}

    b = _select_backend(Val(backend), ff, Acc)

    at = atoms(ff.system)
    natoms = length(at.idx)
    idx2row = Dict{Int,Int32}(idx => Int32(k) for (k, idx) in enumerate(at.idx))

    r = Vector{Vector3{Acc}}(undef, natoms)
    F = Vector{Vector3{Acc}}(undef, natoms)

    nthreads = b isa ThreadedBackend ? b.nthreads : 0
    F_threads = [Vector{Vector3{Acc}}(undef, natoms) for _ in 1:nthreads]
    e_threads = zeros(Acc, nthreads)

    constrained_mask = falses(natoms)
    for a in ff.constrained_atoms
        # `constrained_atoms` holds row positions into atoms(system); mirror the
        # reference path which indexes atoms(ff.system)[constrained_atoms].
        1 <= a <= natoms || throw(ArgumentError(
            "constrained atom $a is out of range: `constrained_atoms` holds row " *
            "numbers into atoms(system), which has $natoms rows"))
        constrained_mask[a] = true
    end

    cff = CompiledForceField{T,Acc,typeof(b)}(
        ff, b,
        StretchArrays{Acc}(), BendArrays{Acc}(), TorsionArrays{Acc}(), TorsionArrays{Acc}(),
        PairLJArrays{Acc}(), PairLJArrays{Acc}(), PairESArrays{Acc}(),
        CubicSwitchingFunction{Acc}(zero(Acc), zero(Acc)),
        CubicSwitchingFunction{Acc}(zero(Acc), zero(Acc)),
        Acc(ES_Prefactor), Acc(ES_Prefactor_force), false,
        r, F, F_threads, e_threads,
        Dict{String, Acc}(),
        idx2row, natoms,
        constrained_mask,
        Int(update_frequency), Acc(max_displacement),
        Vector{Vector3{Acc}}(undef, natoms), 0,
        nothing, nothing, zero(Vector3{Acc}),
        NonbondedTables{Acc}(),
    )

    # Safe Verlet skin: a pair absent from the list was >= nonbonded_cutoff apart
    # at build time; it can only reach the (vdw/es) cutoff if atoms move more than
    # (nonbonded_cutoff - cutoff) / 2. An explicit threshold may not exceed it.
    nbc = _nonbonded_component(ff)
    if nbc === nothing
        # no pair list to protect, so atoms may move arbitrarily far
        cff.max_displacement = typemax(Acc)
    else
        nb  = Acc(ff.options[:nonbonded_cutoff])
        cut = max(Acc(ff.options[:vdw_cutoff]), Acc(ff.options[:electrostatic_cutoff]))
        safe = max(zero(Acc), (nb - cut) / 2)
        if max_displacement < 0
            cff.max_displacement = safe
        elseif Acc(max_displacement) > safe
            throw(ArgumentError(
                "max_displacement=$max_displacement exceeds the safe Verlet skin of $safe Å " *
                "(half the gap between nonbonded_cutoff=$nb and the largest interaction " *
                "cutoff=$cut); pairs outside the neighbor list could move into range " *
                "without a rebuild. Use a smaller value or increase nonbonded_cutoff."))
        end

        if _periodic_box_too_small(nbc)
            throw(ArgumentError(
                "periodic box sides $(nbc.cache.periodic_box) must be at least " *
                "2 * nonbonded_cutoff = $(2 * nb) Å; otherwise the pair list holds several " *
                "images of one pair. Use a larger box or a smaller nonbonded_cutoff."))
        end

        cff.nbt = _build_nonbonded_tables(cff, nbc)
    end

    _lower_bonded!(cff)
    sync_positions_from_table!(cff)   # fill cff.r from the table FIRST
    rebuild_pairlist!(cff)            # then lower nonbonded + snapshot positions
    _backend_init!(cff)               # GPU extensions allocate/upload device state here
    cff
end

_select_backend(::Val{:serial}, ::ForceField, ::Type) = SerialBackend()
_select_backend(::Val{:threads}, ::ForceField, ::Type) = ThreadedBackend(Threads.nthreads())
function _select_backend(::Val{:gpu}, ff::ForceField, ::Type{Acc}) where Acc
    hasmethod(_make_gpu_backend, Tuple{ForceField, Type}) || throw(ArgumentError(
        "the :gpu backend needs `using KernelAbstractions` plus a device package " *
        "(`using Metal` on Apple Silicon, or `using CUDA`)"))
    _make_gpu_backend(ff, Acc)
end
_select_backend(::Val{B}, ::ForceField, ::Type) where B =
    throw(ArgumentError("unknown backend :$B (available: :serial, :threads, :gpu)"))

# Implemented by the KernelAbstractions extension (BiochemicalAlgorithmsGPUExt).
function _make_gpu_backend end

# GPU device registry. Filled by the Metal/CUDA package extensions when loaded;
# the device-agnostic KernelAbstractions kernels live in the GPU extension.
const _GPU_DEVICE = Ref{Any}(nothing)

"""
    _register_gpu_device!(device; supports_f64)

Called by the Metal/CUDA package extensions on load to register a
KernelAbstractions device for the `:gpu` backend.
"""
function _register_gpu_device!(device; supports_f64::Bool)
    _GPU_DEVICE[] = (device=device, f64=supports_f64)
    nothing
end

# Hooks specialized in BiochemicalAlgorithmsGPUExt (no-ops for CPU backends).
_backend_init!(::CompiledForceField) = nothing        # called at end of compile
_backend_upload_pairs!(::CompiledForceField) = nothing # called at end of rebuild_pairlist!

@inline _row(cff::CompiledForceField, atom) = cff.idx2row[atom.idx]

# --- bonded lowering (done once) --------------------------------------------
function _lower_bonded!(cff::CompiledForceField{T,Acc}) where {T,Acc}
    for c in cff.ff.components
        _lower_component!(cff, c)
    end
    cff
end

_lower_component!(::CompiledForceField, c::AbstractForceFieldComponent) =
    throw(ArgumentError("unsupported force field component: $(typeof(c))"))

# whether `compile` can lower this component; keep in sync with `_lower_component!`
_is_compilable(::AbstractForceFieldComponent) = false
_is_compilable(::Union{NonBondedComponent, QuadraticStretchComponent, QuadraticBendComponent, TorsionComponent}) = true

# lowered separately by `_build_nonbonded_soa!` (pair lists are rebuilt on demand)
_lower_component!(::CompiledForceField, ::NonBondedComponent) = nothing

function _lower_component!(cff::CompiledForceField{T,Acc}, c::QuadraticStretchComponent{T}) where {T,Acc}
    s = cff.stretch
    for qbs in c.stretches
        push!(s.i, _row(cff, qbs.a1));
        push!(s.j, _row(cff, qbs.a2))
        push!(s.r0, Acc(qbs.r0));
        push!(s.k, Acc(qbs.k))
    end
    nothing
end

function _lower_component!(cff::CompiledForceField{T,Acc}, c::QuadraticBendComponent{T}) where {T,Acc}
    b = cff.bend
    for qab in c.bends
        push!(b.i, _row(cff, qab.a1));
        push!(b.j, _row(cff, qab.a2));
        push!(b.l, _row(cff, qab.a3))
        push!(b.θ0, Acc(qab.θ₀));
        push!(b.k, Acc(qab.k))
    end
    nothing
end

function _lower_component!(cff::CompiledForceField{T,Acc}, c::TorsionComponent{T}) where {T,Acc}
    _lower_torsions!(cff, cff.proper, c.proper_torsions)
    _lower_torsions!(cff, cff.improper, c.improper_torsions)
    nothing
end

function _lower_torsions!(cff::CompiledForceField{T,Acc}, t::TorsionArrays{Acc}, torsions) where {T,Acc}
    for ct in torsions
        push!(t.i, _row(cff, ct.a1));
        push!(t.j, _row(cff, ct.a2))
        push!(t.k, _row(cff, ct.a3));
        push!(t.l, _row(cff, ct.a4))
        for n in eachindex(ct.V)
            push!(t.V, Acc(ct.V[n]));
            push!(t.ϕ0, Acc(ct.ϕ₀[n]))
            push!(t.f, Int32(ct.f[n]));
            push!(t.div, Int32(ct.div[n]))
        end
        push!(t.term_offset, Int32(length(t.V) + 1))
    end
    nothing
end

# --- nonbonded lowering (rebuilt on demand) ---------------------------------
# Diagnostic: how many full pair-list rebuilds have happened. Rebuilds are serial
# and O(#pairs), so a high count during minimization explains poor thread-scaling
# (each `prepare_eval!` past the Verlet skin triggers one). Reset/read around a run.
const _REBUILD_COUNT = Ref(0)
reset_rebuild_count!() = (_REBUILD_COUNT[] = 0; nothing)
rebuild_count() = _REBUILD_COUNT[]

"""
    rebuild_pairlist!(cff::CompiledForceField)

Recompute the cached nonbonded pair list (vdW / hydrogen-bond / electrostatic)
from the evaluator's own coordinates `cff.r`, not from the atom table. This is
the expensive operation; during minimization it is invoked only periodically
(see `update_frequency` / `max_displacement`).
"""
function rebuild_pairlist!(cff::CompiledForceField{T, Acc}) where {T, Acc}
    _REBUILD_COUNT[] += 1
    # snapshot positions for the displacement check
    resize!(cff.r_at_last_build, cff.natoms)
    @inbounds for k in 1:cff.natoms
        cff.r_at_last_build[k] = cff.r[k]
    end
    cff.iters_since_build = 0

    ff = cff.ff
    nbc = _nonbonded_component(ff)
    nbc === nothing && return cff

    cff.vdw_sw = _convert_sw(Acc, nbc.cache.vdw_switching_function)
    cff.es_sw = _convert_sw(Acc, nbc.cache.es_switching_function)
    cff.distance_dependent_dielectric = ff.options[:distance_dependent_dielectric]::Bool

    # Build the SoA pair arrays directly from a cached in-place neighbor list,
    # reusing the exclusion/classification caches that `setup!(nbc)` produced.
    # This avoids the reference `update!`'s fresh `neighborlist` allocation and
    # its Deque-of-row-view reconstruction. `setup!` (run by the AmberFF
    # constructor) must have populated `nbc.cache`.
    _build_nonbonded_soa!(cff, nbc)

    _backend_upload_pairs!(cff)   # GPU extensions re-upload the new pair arrays
    cff
end

function _nonbonded_component(ff::ForceField)
    nbc = nothing
    for c in ff.components
        c isa NonBondedComponent && (nbc = c)
    end
    nbc
end

# largest atomic displacement since the last pair-list build
_max_displacement(cff::CompiledForceField) = _max_displacement(cff.r, cff.r_at_last_build)

# largest distance between corresponding positions in `r` and `r_ref`
function _max_displacement(r::Vector{Vector3{Acc}}, r_ref::Vector{Vector3{Acc}}) where {Acc}
    maxd2 = zero(Acc)
    @inbounds for k in eachindex(r, r_ref)
        d2 = squared_norm(r[k] - r_ref[k])
        d2 > maxd2 && (maxd2 = d2)
    end
    sqrt(maxd2)
end

"""
    maybe_rebuild!(cff::CompiledForceField) -> Bool

Rebuild the nonbonded pair list if atoms have drifted past the Verlet skin
(`max_displacement`) since the last build, or — when `update_frequency > 0` —
every `update_frequency` calls. Returns `true` if a rebuild happened. This is
the BALL-style decoupling of pair-list maintenance from per-evaluation cost.
"""
function maybe_rebuild!(cff::CompiledForceField{T,Acc}) where {T,Acc}
    need = _max_displacement(cff) > cff.max_displacement
    if cff.update_frequency > 0
        cff.iters_since_build += 1
        need |= cff.iters_since_build >= cff.update_frequency
    end
    need && rebuild_pairlist!(cff)
    need
end

"""
    prepare_eval!(cff, r)

Load the flat optimizer coordinate vector `r` into the evaluator and refresh the
pair list if necessary. Call before `compute_energy!`/`compute_forces!`.
"""
@inline function prepare_eval!(cff::CompiledForceField, r::AbstractVector)
    set_positions_flat!(cff, r)
    maybe_rebuild!(cff)
    cff
end

# Mirrors the missing-parameter branch of `_try_assign_vdw!` (nonbonded_component.jl).
function _record_unassigned_lj!(nbc::NonBondedComponent{T}, at::AtomTable{T}, i::Int, j::Int) where T
    ff = nbc.ff
    a1 = at[i]; a2 = at[j]
    push!(nbc.unassigned_lj_interactions, (a1, a2))
    push!(ff.unassigned_atoms, a1)
    push!(ff.unassigned_atoms, a2)
    if length(ff.unassigned_atoms) > ff.options[:max_number_of_unassigned_atoms]::Int32
        throw(TooManyErrors())
    end
    nothing
end

_convert_sw(::Type{Acc}, sw::CubicSwitchingFunction) where Acc =
    CubicSwitchingFunction{Acc}(Acc(sw.cutoff), Acc(sw.cuton))

# Build the vdW / hydrogen-bond / electrostatic SoA arrays directly from a
# cached in-place neighbor list. This is a faithful port of `update!(nbc)`
# (nonbonded_component.jl): same exclusions (bond/geminal), same HB-vs-vdW
# classification, same 1-4 scaling — but it emits the row-indexed SoA arrays
# directly and reuses the neighbor list across rebuilds. The neighbor search
# runs on `cff.r` (no atom-table round-trip). Validated against the reference
# Deque path by test_compiled_amberff.jl.
function _build_nonbonded_soa!(cff::CompiledForceField{T, Acc}, nbc::NonBondedComponent{T}) where {T, Acc}
    ff = cff.ff
    c  = nbc.cache
    cutoff = Acc(c.nonbonded_cutoff)
    pbc = ff.options[:periodic_boundary_conditions]::Bool

    cff.box = Vector3{Acc}(_minimum_image_box(nbc))
    if cff.nl === nothing
        cff.nl = pbc ?
            CellListMap.InPlaceNeighborList(positions=cff.r, cutoff=cutoff, unitcell=Acc.(c.periodic_box)) :
            CellListMap.InPlaceNeighborList(positions=cff.r, cutoff=cutoff)
    elseif pbc
        CellListMap.update!(cff.nl; positions=cff.r, unitcell=Acc.(c.periodic_box))
    else
        CellListMap.update!(cff.nl; positions=cff.r)
    end
    # concrete type annotations: cff.nl is stored as Any and atoms(...) is not
    # inferred, so without these the 634k-iteration loop boxes every access.
    pairs::Vector{Tuple{Int, Int, Acc}} = CellListMap.neighborlist!(cff.nl)

    at    = atoms(ff.system)::AtomTable{T}
    chgc  = at.charge
    s_es  = Acc(c.scaling_es_1_4)
    s_vdw = Acc(c.scaling_vdw_1_4)

    # atom types may change between builds; parameters per type pair may not
    nbt = cff.nbt
    _refresh_atom_types!(nbt, at.atom_type)
    tyc = nbt.atom_type

    lj = cff.lj; hb = cff.hb; es = cff.es
    empty!(lj.i); empty!(lj.j); empty!(lj.A); empty!(lj.B); empty!(lj.scaling)
    empty!(hb.i); empty!(hb.j); empty!(hb.A); empty!(hb.B); empty!(hb.scaling)
    empty!(es.i); empty!(es.j); empty!(es.q1q2); empty!(es.scaling)
    empty!(nbc.unassigned_lj_interactions)

    @inbounds for cand in pairs
        i = cand[1]::Int; j = cand[2]::Int
        # exclude 1-2 (bond) and 1-3 (geminal) interactions
        kind = _exclusion_kind(nbt, i, j)
        (kind == EXCL_BOND || kind == EXCL_GEMINAL) && continue
        vicinal = kind == EXCL_VICINAL

        q1q2 = Acc(chgc[i]) * Acc(chgc[j])
        if q1q2 != zero(Acc)
            push!(es.i, Int32(i)); push!(es.j, Int32(j))
            push!(es.q1q2, q1q2); push!(es.scaling, vicinal ? s_es : one(Acc))
        end

        t1 = tyc[i]; t2 = tyc[j]
        if !vicinal && nbt.hb_has[t1, t2]
            push!(hb.i, Int32(i)); push!(hb.j, Int32(j))
            push!(hb.A, nbt.hb_A[t1, t2]); push!(hb.B, nbt.hb_B[t1, t2]); push!(hb.scaling, one(Acc))
        elseif nbt.lj_has[t1, t2]
            # 1-4 (torsion) pairs get scaled vdW
            push!(lj.i, Int32(i)); push!(lj.j, Int32(j))
            push!(lj.A, nbt.lj_A[t1, t2]); push!(lj.B, nbt.lj_B[t1, t2])
            push!(lj.scaling, vicinal ? s_vdw : one(Acc))
        else
            _record_unassigned_lj!(nbc, at, i, j)
        end
    end
    nothing
end

# Relationship (EXCL_*) between atom rows i and j. A row has at most a few
# dozen 1-2/1-3/1-4 partners, so a linear scan beats any hashing.
@inline function _exclusion_kind(nbt::NonbondedTables, i::Integer, j::Integer)
    jj = Int32(j)
    @inbounds for p in nbt.excl_offset[i]:(nbt.excl_offset[i + 1] - Int32(1))
        nbt.excl_row[p] == jj && return nbt.excl_kind[p]
    end
    EXCL_NONE
end

function _refresh_atom_types!(nbt::NonbondedTables, types::AbstractVector{<:AbstractString})
    unknown = Int32(size(nbt.lj_A, 1))
    resize!(nbt.atom_type, length(types))
    @inbounds for k in eachindex(types)
        nbt.atom_type[k] = get(nbt.type_index, types[k], unknown)
    end
    nbt
end

# Lower the NonBondedComponent caches (set up by `setup!(nbc)`) into integer
# tables. The lookups they replace in `_build_nonbonded_soa!` must give the
# same answers:
#  - vdW parameters for (t1, t2) come from lj_combinations[(t1, t2)] only;
#  - hydrogen-bond parameters for (t1, t2) come from
#    hydrogen_bond_combinations[(t1, t2)], or else from [(t2, t1)];
#  - the bond, geminal and vicinal sets are disjoint and hold both orders of
#    each pair, so every pair has at most one relationship.
function _build_nonbonded_tables(cff::CompiledForceField{T, Acc}, nbc::NonBondedComponent{T}) where {T, Acc}
    c   = nbc.cache
    ljc = c.lj_combinations
    hbc = c.hydrogen_bond_combinations

    type_index = Dict{String, Int32}()
    for k in Iterators.flatten((keys(ljc), keys(hbc))), name in (k.I, k.J)
        get!(type_index, name, Int32(length(type_index) + 1))
    end
    n = length(type_index) + 1   # last index: types without parameters

    lj_A = zeros(Acc, n, n); lj_B = zeros(Acc, n, n); lj_has = fill(false, n, n)
    for (k, p) in ljc
        a = type_index[k.I]; b = type_index[k.J]
        lj_A[a, b] = Acc(p.A_ij); lj_B[a, b] = Acc(p.B_ij); lj_has[a, b] = true
    end

    hb_A = zeros(Acc, n, n); hb_B = zeros(Acc, n, n); hb_has = fill(false, n, n)
    for (k, h) in hbc
        a = type_index[k.I]; b = type_index[k.J]
        hb_A[a, b] = Acc(h.A); hb_B[a, b] = Acc(h.B); hb_has[a, b] = true
    end
    # reverse order only where that order has no entry of its own
    for (k, h) in hbc
        a = type_index[k.I]; b = type_index[k.J]
        if !hb_has[b, a]
            hb_A[b, a] = Acc(h.A); hb_B[b, a] = Acc(h.B); hb_has[b, a] = true
        end
    end

    # exclusion table in CSR form, keyed by atom row instead of atom idx
    natoms = cff.natoms
    sets   = (c.bond_cache, c.geminal_cache, c.vicinal_cache)
    kinds  = (EXCL_BOND, EXCL_GEMINAL, EXCL_VICINAL)
    count  = zeros(Int32, natoms)
    for s in sets, (a, _) in s
        count[cff.idx2row[a]] += Int32(1)
    end
    excl_offset = Vector{Int32}(undef, natoms + 1)
    excl_offset[1] = 1
    for k in 1:natoms
        excl_offset[k + 1] = excl_offset[k] + count[k]
    end
    excl_row  = Vector{Int32}(undef, excl_offset[end] - 1)
    excl_kind = Vector{UInt8}(undef, excl_offset[end] - 1)
    next = excl_offset[1:natoms]
    for (s, kind) in zip(sets, kinds), (a, b) in s
        ra = cff.idx2row[a]
        p = next[ra]
        excl_row[p] = cff.idx2row[b]; excl_kind[p] = kind
        next[ra] = p + Int32(1)
    end

    NonbondedTables{Acc}(type_index, Int32[], lj_A, lj_B, lj_has, hb_A, hb_B, hb_has,
        excl_offset, excl_row, excl_kind)
end

# ----------------------------------------------------------------------------
#  Coordinate / force synchronisation with the canonical atom table.
#  The hot loop never touches the table; these run only at sync points
#  (notify callbacks, end of optimization).
# ----------------------------------------------------------------------------
function sync_positions_from_table!(cff::CompiledForceField{T,Acc}) where {T,Acc}
    at = atoms(cff.ff.system)
    @inbounds for k in 1:cff.natoms
        cff.r[k] = Vector3{Acc}(at.r[k])
    end
    cff
end

"""
    sync_to_table!(cff; forces=true)

Write the evaluator's coordinates (and, by default, forces) back into the
canonical atom table so the rest of the library and any registered observables
see consistent state.
"""
function sync_to_table!(cff::CompiledForceField{T,Acc}; forces::Bool=true) where {T,Acc}
    at = atoms(cff.ff.system)
    @inbounds for k in 1:cff.natoms
        at.r[k] = Vector3{T}(cff.r[k])
    end
    if forces
        @inbounds for k in 1:cff.natoms
            at.F[k] = Vector3{T}(cff.F[k])
        end
    end
    cff
end

# pull positions from a flat optimizer vector (Float64) into the Acc SoA buffer
function set_positions_flat!(cff::CompiledForceField{T,Acc}, r::AbstractVector) where {T,Acc}
    @inbounds for k in 1:cff.natoms
        b = 3 * (k - 1)
        cff.r[k] = Vector3{Acc}(Acc(r[b+1]), Acc(r[b+2]), Acc(r[b+3]))
    end
    cff
end

# write the negative force (= energy gradient) into a flat optimizer vector
function gradient_flat!(grad::AbstractVector, cff::CompiledForceField{T,Acc}) where {T,Acc}
    @inbounds for k in 1:cff.natoms
        b = 3 * (k - 1)
        Fk = cff.F[k]
        grad[b+1] = -Fk[1];
        grad[b+2] = -Fk[2];
        grad[b+3] = -Fk[3]
    end
    grad
end


function _permute_rows!(v::AbstractVector, perm::AbstractVector{<:Integer})
    n = length(v)
    n == 0 && return v
    newv = similar(v)
    @inbounds for (dst, src) in enumerate(perm)
        newv[dst] = v[src]
    end
    copyto!(v, newv)
    v
end

function _permute_torsion_rows!(torsion::TorsionArrays{Acc}, perm::AbstractVector{<:Integer}) where {Acc}
    n = length(torsion.i)
    n == 0 && return torsion

    _permute_rows!(torsion.i, perm)
    _permute_rows!(torsion.j, perm)
    _permute_rows!(torsion.k, perm)
    _permute_rows!(torsion.l, perm)

    old_offsets = copy(torsion.term_offset)
    new_offsets = Vector{Int32}(undef, n + 1)
    new_offsets[1] = 1
    @inbounds for dst in 1:n
        src = Int(perm[dst])
        start = Int(old_offsets[src])
        stop = Int(old_offsets[src+1]) - 1
        new_offsets[dst+1] = new_offsets[dst] + Int32(stop - start + 1)
    end
    copyto!(torsion.term_offset, new_offsets)

    nterms = length(torsion.V)
    new_V = similar(torsion.V, nterms)
    new_ϕ0 = similar(torsion.ϕ0, nterms)
    new_f = similar(torsion.f, nterms)
    new_div = similar(torsion.div, nterms)

    pos = 1
    @inbounds for dst in 1:n
        src = Int(perm[dst])
        start = Int(old_offsets[src])
        stop = Int(old_offsets[src+1]) - 1
        len = stop - start + 1
        if len > 0
            copyto!(view(new_V, pos:(pos+len-1)), view(torsion.V, start:stop))
            copyto!(view(new_ϕ0, pos:(pos+len-1)), view(torsion.ϕ0, start:stop))
            copyto!(view(new_f, pos:(pos+len-1)), view(torsion.f, start:stop))
            copyto!(view(new_div, pos:(pos+len-1)), view(torsion.div, start:stop))
        end
        pos += len
    end

    copyto!(torsion.V, new_V)
    copyto!(torsion.ϕ0, new_ϕ0)
    copyto!(torsion.f, new_f)
    copyto!(torsion.div, new_div)

    torsion
end

# Shuffled copy of the pairs `p`, with the pairs within `cutoff` first, and the number of
# those. The pairs are only copied once: selecting them just decides where their index goes
# in the permutation. Pairs beyond `cutoff` are not used in batches and not shuffled.
function _shuffled_pairs(cff::CompiledForceField{T,Acc}, p::P, cutoff::Acc) where {T,Acc,P<:Union{PairLJArrays{Acc},PairESArrays{Acc}}}
    n = length(p.i)
    r = cff.r
    sq_cutoff = cutoff^2

    perm = Vector{Int}(undef, n)
    nnear = 0
    nfar = 0
    @inbounds for k in 1:n
        near = squared_norm(_disp(r[p.i[k]], r[p.j[k]], cff.box)) <= sq_cutoff
        perm[ifelse(near, nnear + 1, n - nfar)] = k
        nnear += near
        nfar += !near
    end
    Random.shuffle!(view(perm, 1:nnear))

    P(ntuple(f -> getfield(p, f)[perm], Val(fieldcount(P)))...), nnear
end

function shuffle_interactions!(cff::CompiledForceField{T,Acc}; seed::Int=42) where {T,Acc}
    
    _shuffle_interactions!(cff; seed)
    cff
end

# Shuffle all interactions. The pairs within the interaction cutoff + `pair_buffer` come
# first in the pair arrays; returns their number for vdW, hydrogen bonds and electrostatics.
function _shuffle_interactions!(cff::CompiledForceField{T,Acc}; seed::Int=42, pair_buffer::Real=Inf) where {T,Acc}
    Random.seed!(seed)
    n = length(cff.stretch.i)
    if n > 0
        perm = randperm(n)
        _permute_rows!(cff.stretch.i, perm)
        _permute_rows!(cff.stretch.j, perm)
        _permute_rows!(cff.stretch.r0, perm)
        _permute_rows!(cff.stretch.k, perm)
    end

    n = length(cff.bend.i)
    if n > 0
        perm = randperm(n)
        _permute_rows!(cff.bend.i, perm)
        _permute_rows!(cff.bend.j, perm)
        _permute_rows!(cff.bend.l, perm)
        _permute_rows!(cff.bend.θ0, perm)
        _permute_rows!(cff.bend.k, perm)
    end

    n = length(cff.proper.i)
    if n > 0
        perm = randperm(n)
        _permute_torsion_rows!(cff.proper, perm)
    end

    n = length(cff.improper.i)
    if n > 0
        perm = randperm(n)
        _permute_torsion_rows!(cff.improper, perm)
    end

    buffer = Acc(pair_buffer)
    cff.lj, nlj = _shuffled_pairs(cff, cff.lj, cff.vdw_sw.cutoff + buffer)
    cff.hb, nhb = _shuffled_pairs(cff, cff.hb, cff.vdw_sw.cutoff + buffer)
    cff.es, nes = _shuffled_pairs(cff, cff.es, cff.es_sw.cutoff + buffer)
    nlj, nhb, nes
end

function finalize_optimization!(cff::CompiledForceField{T,Acc}, u::AbstractVector) where {T,Acc}
    set_positions_flat!(cff, u)
    rebuild_pairlist!(cff)
    compute_forces!(cff)
    sync_to_table!(cff; forces=true)
    update!(cff.ff)
    true
end
include("ff_kernels.jl")
