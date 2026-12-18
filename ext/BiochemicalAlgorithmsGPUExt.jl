module BiochemicalAlgorithmsGPUExt

# ============================================================================
#  GPU backend for the CompiledForceField (device-agnostic).
#
#  Loaded automatically when KernelAbstractions + Atomix are available (which
#  the Metal / CUDA package extensions pull in). A single kernel source thus
#  runs on any KernelAbstractions device; the Metal/CUDA extensions only need to
#  register their device via `_register_gpu_device!`.
#
#  Layout: scalar struct-of-arrays on the device (rx/ry/rz, Fx/Fy/Fz, pair
#  arrays). Nonbonded forces use atomic scatter-add (with the i side summed per
#  workgroup first, see `_k_force_lj!`); the cheap, irregular bonded terms run
#  on the host. The per-pair math is exactly the `_f_*_factor` /
#  `_e_*_pair` helpers used by the CPU loops, so results match within Float32
#  rounding.
# ============================================================================

using BiochemicalAlgorithms
using KernelAbstractions
using KernelAbstractions: @kernel, @index, @Const
import Atomix

import BiochemicalAlgorithms:
    CompiledForceField, EvalBackend, ForceField, Vector3,
    _GPU_DEVICE, _make_gpu_backend, _backend_init!, _backend_upload_pairs!,
    compute_energy!, compute_forces!,
    _finish_energy!, _force_bonded!, _apply_constraints!,
    _f_lj_factor, _f_hb_factor, _f_es_factor, _e_lj_pair, _e_hb_pair, _e_es_pair,
    _batch_energy, _batch_forces!,
    _sum_stretch, _sum_bend, _sum_torsion, _accum_stretch!, _accum_bend!, _accum_torsion!

const _KA = KernelAbstractions

# Workgroup size of all kernels. The force kernels size their local memory with
# it, which has to be known at compile time, so they are always launched with it.
const _WG = 256

struct KAGPUBackend{Dev} <: EvalBackend
    device::Dev
    workgroupsize::Int
end

function _make_gpu_backend(::ForceField, ::Type{Acc}) where Acc
    reg = _GPU_DEVICE[]
    reg === nothing && throw(ArgumentError(
        "the :gpu backend needs a GPU package loaded — run `using Metal` " *
        "(Apple Silicon) or `using CUDA`"))
    (Acc === Float64 && !reg.f64) && throw(ArgumentError(
        "this GPU device does not support Float64; use accumulation=Float32"))
    KAGPUBackend(reg.device, _WG)
end

# device-resident mirror + host staging buffers (allocation-free per eval)
mutable struct GPUState{FV, IV, HV}
    rx::FV; ry::FV; rz::FV
    Fx::FV; Fy::FV; Fz::FV
    lj_i::IV; lj_j::IV; lj_A::FV; lj_B::FV; lj_s::FV; lj_e::FV
    hb_i::IV; hb_j::IV; hb_A::FV; hb_B::FV; hb_s::FV; hb_e::FV
    es_i::IV; es_j::IV; es_q::FV; es_s::FV; es_e::FV
    hx::HV; hy::HV; hz::HV         # host staging for positions
    hFx::HV; hFy::HV; hFz::HV      # host staging for forces
end

@inline _dev(cff::CompiledForceField{T, Acc, <:KAGPUBackend}) where {T, Acc} = cff.backend.device
@inline _wg(cff::CompiledForceField{T, Acc, <:KAGPUBackend}) where {T, Acc} = cff.backend.workgroupsize

_dalloc(dev, ::Type{E}, n) where E = _KA.allocate(dev, E, n)

# ---- (re)allocate + upload the nonbonded pair arrays -----------------------
function _upload_pairs!(cff::CompiledForceField{T, Acc, <:KAGPUBackend}) where {T, Acc}
    dev = _dev(cff)
    g = cff.gpu::GPUState
    up_i(host) = (d = _dalloc(dev, Int32, length(host)); copyto!(d, host); d)
    up_f(host) = (d = _dalloc(dev, Acc, length(host)); copyto!(d, Acc.(host)); d)
    g.lj_i = up_i(cff.lj.i); g.lj_j = up_i(cff.lj.j)
    g.lj_A = up_f(cff.lj.A); g.lj_B = up_f(cff.lj.B); g.lj_s = up_f(cff.lj.scaling)
    g.lj_e = _dalloc(dev, Acc, length(cff.lj.i))
    g.hb_i = up_i(cff.hb.i); g.hb_j = up_i(cff.hb.j)
    g.hb_A = up_f(cff.hb.A); g.hb_B = up_f(cff.hb.B); g.hb_s = up_f(cff.hb.scaling)
    g.hb_e = _dalloc(dev, Acc, length(cff.hb.i))
    g.es_i = up_i(cff.es.i); g.es_j = up_i(cff.es.j)
    g.es_q = up_f(cff.es.q1q2); g.es_s = up_f(cff.es.scaling)
    g.es_e = _dalloc(dev, Acc, length(cff.es.i))
    nothing
end

function _backend_init!(cff::CompiledForceField{T, Acc, <:KAGPUBackend}) where {T, Acc}
    dev = _dev(cff); n = cff.natoms
    FV = typeof(_dalloc(dev, Acc, 0)); IV = typeof(_dalloc(dev, Int32, 0))
    pos() = _dalloc(dev, Acc, n)
    cff.gpu = GPUState{FV, IV, Vector{Acc}}(
        pos(), pos(), pos(), pos(), pos(), pos(),
        _dalloc(dev, Int32, 0), _dalloc(dev, Int32, 0), _dalloc(dev, Acc, 0), _dalloc(dev, Acc, 0), _dalloc(dev, Acc, 0), _dalloc(dev, Acc, 0),
        _dalloc(dev, Int32, 0), _dalloc(dev, Int32, 0), _dalloc(dev, Acc, 0), _dalloc(dev, Acc, 0), _dalloc(dev, Acc, 0), _dalloc(dev, Acc, 0),
        _dalloc(dev, Int32, 0), _dalloc(dev, Int32, 0), _dalloc(dev, Acc, 0), _dalloc(dev, Acc, 0), _dalloc(dev, Acc, 0),
        Vector{Acc}(undef, n), Vector{Acc}(undef, n), Vector{Acc}(undef, n),
        Vector{Acc}(undef, n), Vector{Acc}(undef, n), Vector{Acc}(undef, n),
    )
    _upload_pairs!(cff)
    nothing
end

_backend_upload_pairs!(cff::CompiledForceField{T, Acc, <:KAGPUBackend}) where {T, Acc} =
    (cff.gpu isa GPUState && _upload_pairs!(cff); nothing)

function _upload_positions!(cff::CompiledForceField{T, Acc, <:KAGPUBackend}) where {T, Acc}
    g = cff.gpu::GPUState
    # `cff.gpu` is untyped, so the host array types have to be asserted here (see
    # `_backend_init!`). Otherwise, every element access is dispatched dynamically.
    hx = g.hx::Vector{Acc}; hy = g.hy::Vector{Acc}; hz = g.hz::Vector{Acc}
    r = cff.r
    @inbounds for k in 1:cff.natoms
        rk = r[k]; hx[k] = rk[1]; hy[k] = rk[2]; hz[k] = rk[3]
    end
    copyto!(g.rx, g.hx); copyto!(g.ry, g.hy); copyto!(g.rz, g.hz)
    nothing
end

# ---------------------------------------------------------------------------
#  Kernels (one source; per-pair math shared with the CPU loops)
# ---------------------------------------------------------------------------
@inline function _kdisp(dx, dy, dz, Lx, Ly, Lz)
    Lx > zero(Lx) || return (dx, dy, dz)
    (dx - Lx * round(dx / Lx), dy - Ly * round(dy / Ly), dz - Lz * round(dz / Lz))
end

# The pairs are grouped by i, so most threads of a workgroup share their i atom.
# Atomics on that one address would run one after another. Instead, each force
# kernel stores i and its pair force in local memory, and the first thread of
# each run of equal i adds up the run and does a single atomic per component.
# The j side is scattered and keeps its per-pair atomics. A run that crosses a
# workgroup boundary becomes two runs, so the result does not depend on the
# grouping, only the summation order changes.
#
# Variables do not survive `@synchronize` on the CPU backend, so this reads i
# back from local memory. Padding threads never write theirs, so `last` (the
# local index of the last valid pair in this workgroup) bounds the scan.
@inline function _add_i_runs!(Fx, Fy, Fz, li, lx, ly, lz, t, last)
    @inbounds begin
        i = li[t]
        t == 1 || li[t - 1] != i || return nothing
        sx = lx[t]; sy = ly[t]; sz = lz[t]
        k = t + 1
        while k <= last && li[k] == i
            sx += lx[k]; sy += ly[k]; sz += lz[k]
            k += 1
        end
        Atomix.@atomic Fx[i] += sx; Atomix.@atomic Fy[i] += sy; Atomix.@atomic Fz[i] += sz
    end
    nothing
end

@kernel function _k_force_lj!(Fx, Fy, Fz, @Const(rx), @Const(ry), @Const(rz),
        @Const(I), @Const(J), @Const(A), @Const(B), @Const(S), sw, Lx, Ly, Lz, n0, N)
    k = @index(Global, Linear); t = @index(Local, Linear)
    li = @localmem Int32 (_WG,)
    lx = @localmem eltype(Fx) (_WG,); ly = @localmem eltype(Fx) (_WG,); lz = @localmem eltype(Fx) (_WG,)
    if k <= N
        @inbounds begin
            n = n0 + k
            i = I[n]; j = J[n]
            dx, dy, dz = _kdisp(rx[i] - rx[j], ry[i] - ry[j], rz[i] - rz[j], Lx, Ly, Lz)
            factor = _f_lj_factor(dx*dx + dy*dy + dz*dz, A[n], B[n], S[n], sw)
            fx = factor*dx; fy = factor*dy; fz = factor*dz
            Atomix.@atomic Fx[j] -= fx; Atomix.@atomic Fy[j] -= fy; Atomix.@atomic Fz[j] -= fz
            li[t] = i; lx[t] = fx; ly[t] = fy; lz[t] = fz
        end
    end
    @synchronize
    k <= N && _add_i_runs!(Fx, Fy, Fz, li, lx, ly, lz, t, min(_WG, t + (N - k)))
end

@kernel function _k_force_hb!(Fx, Fy, Fz, @Const(rx), @Const(ry), @Const(rz),
        @Const(I), @Const(J), @Const(A), @Const(B), @Const(S), sw, Lx, Ly, Lz, n0, N)
    k = @index(Global, Linear); t = @index(Local, Linear)
    li = @localmem Int32 (_WG,)
    lx = @localmem eltype(Fx) (_WG,); ly = @localmem eltype(Fx) (_WG,); lz = @localmem eltype(Fx) (_WG,)
    if k <= N
        @inbounds begin
            n = n0 + k
            i = I[n]; j = J[n]
            dx, dy, dz = _kdisp(rx[i] - rx[j], ry[i] - ry[j], rz[i] - rz[j], Lx, Ly, Lz)
            factor = _f_hb_factor(dx*dx + dy*dy + dz*dz, A[n], B[n], S[n], sw)
            fx = factor*dx; fy = factor*dy; fz = factor*dz
            Atomix.@atomic Fx[j] -= fx; Atomix.@atomic Fy[j] -= fy; Atomix.@atomic Fz[j] -= fz
            li[t] = i; lx[t] = fx; ly[t] = fy; lz[t] = fz
        end
    end
    @synchronize
    k <= N && _add_i_runs!(Fx, Fy, Fz, li, lx, ly, lz, t, min(_WG, t + (N - k)))
end

@kernel function _k_force_es!(Fx, Fy, Fz, @Const(rx), @Const(ry), @Const(rz),
        @Const(I), @Const(J), @Const(Q), @Const(S), sw, ddd, pref, Lx, Ly, Lz, n0, N)
    k = @index(Global, Linear); t = @index(Local, Linear)
    li = @localmem Int32 (_WG,)
    lx = @localmem eltype(Fx) (_WG,); ly = @localmem eltype(Fx) (_WG,); lz = @localmem eltype(Fx) (_WG,)
    if k <= N
        @inbounds begin
            n = n0 + k
            i = I[n]; j = J[n]
            dx, dy, dz = _kdisp(rx[i] - rx[j], ry[i] - ry[j], rz[i] - rz[j], Lx, Ly, Lz)
            factor = _f_es_factor(dx*dx + dy*dy + dz*dz, Q[n], S[n], sw, ddd, pref)
            fx = factor*dx; fy = factor*dy; fz = factor*dz
            Atomix.@atomic Fx[j] -= fx; Atomix.@atomic Fy[j] -= fy; Atomix.@atomic Fz[j] -= fz
            li[t] = i; lx[t] = fx; ly[t] = fy; lz[t] = fz
        end
    end
    @synchronize
    k <= N && _add_i_runs!(Fx, Fy, Fz, li, lx, ly, lz, t, min(_WG, t + (N - k)))
end

@kernel function _k_energy_lj!(E, @Const(rx), @Const(ry), @Const(rz),
        @Const(I), @Const(J), @Const(A), @Const(B), @Const(S), sw, Lx, Ly, Lz, n0, N)
    k = @index(Global)
    if k <= N
        @inbounds begin
            n = n0 + k
            i = I[n]; j = J[n]
            dx, dy, dz = _kdisp(rx[i] - rx[j], ry[i] - ry[j], rz[i] - rz[j], Lx, Ly, Lz)
            E[n] = _e_lj_pair(dx*dx + dy*dy + dz*dz, A[n], B[n], S[n], sw)
        end
    end
end

@kernel function _k_energy_hb!(E, @Const(rx), @Const(ry), @Const(rz),
        @Const(I), @Const(J), @Const(A), @Const(B), @Const(S), sw, Lx, Ly, Lz, n0, N)
    k = @index(Global)
    if k <= N
        @inbounds begin
            n = n0 + k
            i = I[n]; j = J[n]
            dx, dy, dz = _kdisp(rx[i] - rx[j], ry[i] - ry[j], rz[i] - rz[j], Lx, Ly, Lz)
            E[n] = _e_hb_pair(dx*dx + dy*dy + dz*dz, A[n], B[n], S[n], sw)
        end
    end
end

@kernel function _k_energy_es!(E, @Const(rx), @Const(ry), @Const(rz),
        @Const(I), @Const(J), @Const(Q), @Const(S), sw, ddd, pref, Lx, Ly, Lz, n0, N)
    k = @index(Global)
    if k <= N
        @inbounds begin
            n = n0 + k
            i = I[n]; j = J[n]
            dx, dy, dz = _kdisp(rx[i] - rx[j], ry[i] - ry[j], rz[i] - rz[j], Lx, Ly, Lz)
            E[n] = _e_es_pair(dx*dx + dy*dy + dz*dz, Q[n], S[n], sw, ddd, pref)
        end
    end
end

# ---------------------------------------------------------------------------
#  GPU evaluation entry points
# ---------------------------------------------------------------------------
function compute_energy!(cff::CompiledForceField{T, Acc, <:KAGPUBackend}) where {T, Acc}
    dev = _dev(cff); wg = _wg(cff); g = cff.gpu::GPUState
    _upload_positions!(cff)
    nlj = length(cff.lj.i); nhb = length(cff.hb.i); nes = length(cff.es.i)
    nlj > 0 && _k_energy_lj!(dev, wg)(g.lj_e, g.rx, g.ry, g.rz, g.lj_i, g.lj_j, g.lj_A, g.lj_B, g.lj_s, cff.vdw_sw, cff.box[1], cff.box[2], cff.box[3], 0, nlj; ndrange=nlj)
    nhb > 0 && _k_energy_hb!(dev, wg)(g.hb_e, g.rx, g.ry, g.rz, g.hb_i, g.hb_j, g.hb_A, g.hb_B, g.hb_s, cff.vdw_sw, cff.box[1], cff.box[2], cff.box[3], 0, nhb; ndrange=nhb)
    nes > 0 && _k_energy_es!(dev, wg)(g.es_e, g.rx, g.ry, g.rz, g.es_i, g.es_j, g.es_q, g.es_s, cff.es_sw, cff.distance_dependent_dielectric, cff.es_prefactor, cff.box[1], cff.box[2], cff.box[3], 0, nes; ndrange=nes)
    _KA.synchronize(dev)
    vdw   = nlj > 0 ? Acc(sum(g.lj_e)) : zero(Acc)
    hbond = nhb > 0 ? Acc(sum(g.hb_e)) : zero(Acc)
    es    = nes > 0 ? Acc(sum(g.es_e)) : zero(Acc)
    _finish_energy!(cff, vdw, hbond, es)
end

function compute_forces!(cff::CompiledForceField{T, Acc, <:KAGPUBackend}) where {T, Acc}
    dev = _dev(cff); g = cff.gpu::GPUState
    _upload_positions!(cff)
    fill!(g.Fx, zero(Acc)); fill!(g.Fy, zero(Acc)); fill!(g.Fz, zero(Acc))
    nlj = length(cff.lj.i); nhb = length(cff.hb.i); nes = length(cff.es.i)
    # whole workgroups, so every thread is live at `@synchronize`; the kernels
    # skip the padding pairs (n > N) themselves
    nlj > 0 && _k_force_lj!(dev, _WG)(g.Fx, g.Fy, g.Fz, g.rx, g.ry, g.rz, g.lj_i, g.lj_j, g.lj_A, g.lj_B, g.lj_s, cff.vdw_sw, cff.box[1], cff.box[2], cff.box[3], 0, nlj; ndrange=cld(nlj, _WG) * _WG)
    nhb > 0 && _k_force_hb!(dev, _WG)(g.Fx, g.Fy, g.Fz, g.rx, g.ry, g.rz, g.hb_i, g.hb_j, g.hb_A, g.hb_B, g.hb_s, cff.vdw_sw, cff.box[1], cff.box[2], cff.box[3], 0, nhb; ndrange=cld(nhb, _WG) * _WG)
    nes > 0 && _k_force_es!(dev, _WG)(g.Fx, g.Fy, g.Fz, g.rx, g.ry, g.rz, g.es_i, g.es_j, g.es_q, g.es_s, cff.es_sw, cff.distance_dependent_dielectric, cff.es_prefactor_force, cff.box[1], cff.box[2], cff.box[3], 0, nes; ndrange=cld(nes, _WG) * _WG)
    _KA.synchronize(dev)
    copyto!(g.hFx, g.Fx); copyto!(g.hFy, g.Fy); copyto!(g.hFz, g.Fz)
    F = cff.F
    # asserted for the same reason as in `_upload_positions!`
    hFx = g.hFx::Vector{Acc}; hFy = g.hFy::Vector{Acc}; hFz = g.hFz::Vector{Acc}
    @inbounds for k in 1:cff.natoms
        F[k] = Vector3{Acc}(hFx[k], hFy[k], hFz[k])
    end
    _force_bonded!(F, cff)     # cheap, irregular -> host
    _apply_constraints!(cff)
    nothing
end

# ---------------------------------------------------------------------------
#  Mini-batch evaluation (optimize_structure_mini!)
#
#  `b` holds index ranges into the (shuffled) interaction arrays. The device
#  pair arrays are re-uploaded after every shuffle (`create_interaction_batches!`
#  calls `_backend_upload_pairs!`), so host ranges index the device arrays
#  directly. Nonbonded ranges run on the GPU, bonded ranges on the host, as in
#  the full evaluation.
# ---------------------------------------------------------------------------
@inline _lo(rg) = first(rg) - 1     # kernel offset n0 for a range

function _batch_energy(cff::CompiledForceField{T, Acc, <:KAGPUBackend}, b) where {T, Acc}
    dev = _dev(cff); wg = _wg(cff); g = cff.gpu::GPUState
    _upload_positions!(cff)
    nlj = length(b.ljp_range); nhb = length(b.hb_range); nes = length(b.es_range)
    nlj > 0 && _k_energy_lj!(dev, wg)(g.lj_e, g.rx, g.ry, g.rz, g.lj_i, g.lj_j, g.lj_A, g.lj_B, g.lj_s, cff.vdw_sw, cff.box[1], cff.box[2], cff.box[3], _lo(b.ljp_range), nlj; ndrange=nlj)
    nhb > 0 && _k_energy_hb!(dev, wg)(g.hb_e, g.rx, g.ry, g.rz, g.hb_i, g.hb_j, g.hb_A, g.hb_B, g.hb_s, cff.vdw_sw, cff.box[1], cff.box[2], cff.box[3], _lo(b.hb_range), nhb; ndrange=nhb)
    nes > 0 && _k_energy_es!(dev, wg)(g.es_e, g.rx, g.ry, g.rz, g.es_i, g.es_j, g.es_q, g.es_s, cff.es_sw, cff.distance_dependent_dielectric, cff.es_prefactor, cff.box[1], cff.box[2], cff.box[3], _lo(b.es_range), nes; ndrange=nes)

    # bonded terms on the host while the kernels run
    r = cff.r
    e = zero(Acc)
    isempty(b.stretch_range)  || (e += _sum_stretch(r, cff.stretch, first(b.stretch_range), last(b.stretch_range)))
    isempty(b.bend_range)     || (e += _sum_bend(r, cff.bend, first(b.bend_range), last(b.bend_range)))
    isempty(b.torsion_range)  || (e += _sum_torsion(r, cff.proper, first(b.torsion_range), last(b.torsion_range)))
    isempty(b.improper_range) || (e += _sum_torsion(r, cff.improper, first(b.improper_range), last(b.improper_range)))

    _KA.synchronize(dev)
    nlj > 0 && (e += Acc(sum(view(g.lj_e, b.ljp_range))))
    nhb > 0 && (e += Acc(sum(view(g.hb_e, b.hb_range))))
    nes > 0 && (e += Acc(sum(view(g.es_e, b.es_range))))
    e
end

function _batch_forces!(cff::CompiledForceField{T, Acc, <:KAGPUBackend}, b) where {T, Acc}
    dev = _dev(cff); g = cff.gpu::GPUState
    _upload_positions!(cff)
    fill!(g.Fx, zero(Acc)); fill!(g.Fy, zero(Acc)); fill!(g.Fz, zero(Acc))
    nlj = length(b.ljp_range); nhb = length(b.hb_range); nes = length(b.es_range)
    nlj > 0 && _k_force_lj!(dev, _WG)(g.Fx, g.Fy, g.Fz, g.rx, g.ry, g.rz, g.lj_i, g.lj_j, g.lj_A, g.lj_B, g.lj_s, cff.vdw_sw, cff.box[1], cff.box[2], cff.box[3], _lo(b.ljp_range), nlj; ndrange=cld(nlj, _WG) * _WG)
    nhb > 0 && _k_force_hb!(dev, _WG)(g.Fx, g.Fy, g.Fz, g.rx, g.ry, g.rz, g.hb_i, g.hb_j, g.hb_A, g.hb_B, g.hb_s, cff.vdw_sw, cff.box[1], cff.box[2], cff.box[3], _lo(b.hb_range), nhb; ndrange=cld(nhb, _WG) * _WG)
    nes > 0 && _k_force_es!(dev, _WG)(g.Fx, g.Fy, g.Fz, g.rx, g.ry, g.rz, g.es_i, g.es_j, g.es_q, g.es_s, cff.es_sw, cff.distance_dependent_dielectric, cff.es_prefactor_force, cff.box[1], cff.box[2], cff.box[3], _lo(b.es_range), nes; ndrange=cld(nes, _WG) * _WG)
    _KA.synchronize(dev)
    copyto!(g.hFx, g.Fx); copyto!(g.hFy, g.Fy); copyto!(g.hFz, g.Fz)
    F = cff.F; r = cff.r
    hFx = g.hFx::Vector{Acc}; hFy = g.hFy::Vector{Acc}; hFz = g.hFz::Vector{Acc}
    @inbounds for k in 1:cff.natoms
        F[k] = Vector3{Acc}(hFx[k], hFy[k], hFz[k])
    end
    isempty(b.stretch_range)  || _accum_stretch!(F, r, cff.stretch, first(b.stretch_range), last(b.stretch_range))
    isempty(b.bend_range)     || _accum_bend!(F, r, cff.bend, first(b.bend_range), last(b.bend_range))
    isempty(b.torsion_range)  || _accum_torsion!(F, r, cff.proper, first(b.torsion_range), last(b.torsion_range))
    isempty(b.improper_range) || _accum_torsion!(F, r, cff.improper, first(b.improper_range), last(b.improper_range))
    _apply_constraints!(cff)
    nothing
end

end # module
