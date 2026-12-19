# Nonbonded force kernels of the GPU extension, run on the KernelAbstractions
# CPU backend, so no GPU is needed:
#
#     julia --project=test/gpu test/gpu/kernels.jl
#
# The pair list is grouped by i, so many consecutive pairs add their force to
# the same atom. These tests compare the force kernels against a plain host loop
# over the pair list, for pair layouts that stress how such runs of equal i are
# combined: runs that span or cross workgroups, runs of length one, and partial
# last workgroups. `runtests.jl` also includes this file.

using Test
using BiochemicalAlgorithms
using BiochemicalAlgorithms: CubicSwitchingFunction, _f_lj_factor, _f_hb_factor, _f_es_factor
import KernelAbstractions as KA

const KGPUExt = Base.get_extension(BiochemicalAlgorithms, :BiochemicalAlgorithmsGPUExt)
const WG = KGPUExt._WG

# atoms on a jittered grid with 2 Å spacing (no overlaps), inside a 12 Å box
function kernel_positions(::Type{T}, natoms) where T
    side = ceil(Int, cbrt(natoms))
    r = [T.(2 .* (Tuple(c) .- 1) .+ 0.4 .* (rand(3) .- 0.5))
         for c in CartesianIndices((side, side, side))][1:natoms]
    getindex.(r, 1), getindex.(r, 2), getindex.(r, 3)
end

# a partner for each i within 7 Å (inside the 8 Å cutoff), never i itself
function partners(I, rx, ry, rz)
    near(i) = [j for j in eachindex(rx)
               if j != i && (rx[i] - rx[j])^2 + (ry[i] - ry[j])^2 + (rz[i] - rz[j])^2 < 49]
    [rand(near(i)) for i in I]
end

# runs of equal i with the given lengths, i ascending as in the pair list
runs(lengths, natoms) = Int32.(vcat((fill(mod1(k, natoms), l) for (k, l) in enumerate(lengths))...))

function random_runs(N, natoms)
    lengths = Int[]
    while sum(lengths; init = 0) < N
        push!(lengths, rand(1:80))
    end
    runs(lengths, natoms)[1:N]
end

const NATOMS = 300
const LAYOUTS = [
    "same i everywhere (spans workgroups)" => () -> fill(Int32(1), 4WG + 17),
    "i changes on every pair"              => () -> Int32.(mod1.(1:3WG + 5, NATOMS)),
    "run crosses position $WG"             => () -> runs([WG - 40, 100, 30, WG + 3], NATOMS),
    "run ends exactly at position $WG"     => () -> runs([WG - 1, 1, WG, 5], NATOMS),
    "N = 1"                                => () -> random_runs(1, NATOMS),
    "N = $(WG - 1)"                        => () -> random_runs(WG - 1, NATOMS),
    "N = $WG"                              => () -> random_runs(WG, NATOMS),
    "N = $(WG + 1)"                        => () -> random_runs(WG + 1, NATOMS),
    "N = $(WG + 1), last pair a new i"     => () -> runs([WG, 1], NATOMS),
    "random runs, N = 5000"                => () -> random_runs(5000, NATOMS),
]

function host_forces(factor, rx, ry, rz, I, J, box)
    T = eltype(rx)
    Fx = zeros(T, length(rx)); Fy = zeros(T, length(rx)); Fz = zeros(T, length(rx))
    for n in eachindex(I)
        i = I[n]; j = J[n]
        dx, dy, dz = KGPUExt._kdisp(rx[i] - rx[j], ry[i] - ry[j], rz[i] - rz[j], box...)
        f = factor(n, dx*dx + dy*dy + dz*dz)
        Fx[i] += f*dx; Fy[i] += f*dy; Fz[i] += f*dz
        Fx[j] -= f*dx; Fy[j] -= f*dy; Fz[j] -= f*dz
    end
    Fx, Fy, Fz
end

function kernel_forces(launch, natoms, ::Type{T}) where T
    Fx = zeros(T, natoms); Fy = zeros(T, natoms); Fz = zeros(T, natoms)
    launch(Fx, Fy, Fz)
    KA.synchronize(KA.CPU())
    Fx, Fy, Fz
end

function rel_err(F, Fref)
    scale = maximum(maximum(abs, Fref[c]) for c in 1:3)
    scale > 0 || error("reference forces are all zero")
    maximum(maximum(abs, F[c] .- Fref[c]) for c in 1:3) / scale
end

@testset "force kernels match a host loop" begin
    dev = KA.CPU()
    for T in (Float32, Float64), periodic in (false, true), (name, layout) in LAYOUTS
        rtol = T === Float32 ? 1e-5 : 1e-12
        rx, ry, rz = kernel_positions(T, NATOMS)
        box = periodic ? (T(12), T(12), T(12)) : (zero(T), zero(T), zero(T))
        I = layout(); J = Int32.(partners(I, rx, ry, rz)); N = length(I)
        A = T.(1e3 .* (1 .+ rand(N))); B = T.(10 .* (1 .+ rand(N)))
        S = T.(rand((0.5, 1.0), N)); Q = T.(rand(N) .- 0.5)
        sw = CubicSwitchingFunction{T}(T(8), T(6))
        pref = T(332); ddd = rand(Bool)

        # exact, and padded to whole workgroups as `compute_forces!` launches them
        @testset "$T, periodic = $periodic, $name, ndrange = $nd" for nd in (N, cld(N, WG) * WG)
            ref = host_forces((n, sq) -> _f_lj_factor(sq, A[n], B[n], S[n], sw), rx, ry, rz, I, J, box)
            got = kernel_forces(NATOMS, T) do Fx, Fy, Fz
                KGPUExt._k_force_lj!(dev, WG)(Fx, Fy, Fz, rx, ry, rz, I, J, A, B, S, sw, box..., 0, N; ndrange = nd)
            end
            @test rel_err(got, ref) < rtol

            ref = host_forces((n, sq) -> _f_hb_factor(sq, A[n], B[n], S[n], sw), rx, ry, rz, I, J, box)
            got = kernel_forces(NATOMS, T) do Fx, Fy, Fz
                KGPUExt._k_force_hb!(dev, WG)(Fx, Fy, Fz, rx, ry, rz, I, J, A, B, S, sw, box..., 0, N; ndrange = nd)
            end
            @test rel_err(got, ref) < rtol

            ref = host_forces((n, sq) -> _f_es_factor(sq, Q[n], S[n], sw, ddd, pref), rx, ry, rz, I, J, box)
            got = kernel_forces(NATOMS, T) do Fx, Fy, Fz
                KGPUExt._k_force_es!(dev, WG)(Fx, Fy, Fz, rx, ry, rz, I, J, Q, S, sw, ddd, pref, box..., 0, N; ndrange = nd)
            end
            @test rel_err(got, ref) < rtol
        end
    end
end
