# GPU backend tests

Tests for `compile(ff; backend = :gpu)` and `optimize_structure!(ff; backend = :gpu)`.
They are **not** part of `Pkg.test()`: CI runners have no GPU, so these tests
have their own environment and must be run by hand on a machine with a GPU.

```sh
julia --project=test/gpu -e 'using Pkg; Pkg.instantiate()'
julia --project=test/gpu test/gpu/runtests.jl
```

The tests check that:

- the evaluator is backed by `KAGPUBackend`, with its buffers in device memory,
  and `compute_energy!`/`compute_forces!` dispatch to the GPU extension;
- the GPU kernels actually launch, both for direct evaluation and inside
  `optimize_structure!` (via `CUDA.@profile`; CUDA only);
- energies and forces match the `:serial` backend (Float32, plus Float64 if the
  device supports it), including periodic boxes, pair-list rebuilds and
  constrained atoms;
- invalid requests (Float64 on a device without it, uncompilable force fields)
  raise errors and never fall back to the CPU;
- the nonbonded force kernels match a host loop for pair layouts that stress
  how runs of pairs with the same `i` atom are combined
  ([`kernels.jl`](kernels.jl)). These run on the KernelAbstractions
  CPU backend, so they need no GPU:
  `julia --project=test/gpu test/gpu/kernels.jl`.

## Device selection

`BA_GPU_PACKAGE=CUDA` (default on Linux/Windows) or `BA_GPU_PACKAGE=Metal`
(default on macOS). For Metal, first add it to this environment:
`julia --project=test/gpu -e 'using Pkg; Pkg.add("Metal")'`.

## Older NVIDIA GPUs

CUDA 13 dropped support for GPUs below compute capability 7.5 (e.g. Maxwell
and Pascal cards). `CUDA.functional()` still returns `true` there, but every
kernel launch fails with "Compute capability … is not supported by CUDA 13".
To fix this, pin a CUDA 12 runtime for this environment:

```sh
julia --project=test/gpu -e 'using CUDA; CUDA.set_runtime_version!(v"12.9")'
```

This writes `test/gpu/LocalPreferences.toml`. That file is machine-specific and
ignored by git.
