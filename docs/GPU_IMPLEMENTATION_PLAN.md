# GPU Implementation Status

This document is the current maintainer tracker for GPU-facing work in
`Proper.jl`. Historical slice notes are archived in
[`archive/GPU_IMPLEMENTATION_PLAN_2026-03-17.md`](https://github.com/DarrylGamroth/Proper.jl/blob/main/docs/archive/GPU_IMPLEMENTATION_PLAN_2026-03-17.md).

## Current Contract

CUDA is the reference implementation. AMDGPU exercises portability. The
separate test environments pin CUDA 6.6.0 and AMDGPU 2.13.1, both with
KernelAbstractions 0.10.9 and AcceleratedKernels 0.5.15. The package retains
the broader compatibility ranges and both reduction APIs from
[D-0079](compat_decisions.md#D-0079:-Separate-Accelerator-Dependency-Cohorts).
The [dispatch review](GPU_DISPATCH_REVIEW.md) records the observed graph
sizes and the limits of the hardware checks.

- CUDA and AMDGPU are optional package extensions.
- GPU performance work targets shared `Proper.jl` propagation and helper paths.
  The optional [WFIRST Phase B CUDA path](WFIRST_PHASEB_CONFIG_MATRIX.md)
  uses those primitives in the standalone reference module.
- The intended performance surface is explicit `RunContext` plus mutating `!`
  APIs after warmup.
- Allocating convenience wrappers remain valid user APIs, but are not the
  zero-allocation benchmark target.
- FITS I/O remains host-backed; callers should treat host/device transfer at I/O
  boundaries as explicit.

## Completed Work
- cuFFT.jl 6.6 forward and backward plans share one context-owned work area
- unit illumination, centered amplitude and OPD form the entrance in one pass
- prepared scalar trains combine consecutive joins across identity transforms
- compact and full WFIRST Phase B paths support fixed-wavelength CUDA replay
- same-precision disjoint device maps combine centered reads and field updates
- centered output combines conversion, shifting and cropping in a single kernel
- signed WTS/STW FFT execution shares one implementation, with normalization
  fused into the following GPU phase when present
- backend traits route CPU, CUDA, AMDGPU, FFT, interpolation, and shift behavior
- CUDA and AMDGPU extensions provide backend-native propagation workspaces
- warmed propagation allocation gates cover core GPU propagation operations
- hidden host fallback was removed from GPU-visible hot paths that previously
  materialized through `Matrix(...)`
- CPU/CUDA/AMDGPU benchmark lanes use warmed steady-state `BenchmarkTools`
  measurements and report skipped GPU backends instead of failing when hardware
  is absent
- CPU/CUDA/AMDGPU prepared-call latency lanes verify against a CPU oracle before
  timing, synchronize GPU completion inside each sample, and retain raw
  HdrHistogram logs
- prepared vector-of-runs execution supports multi-wavelength throughput
- explicit `Float32` prepared execution is documented and benchmarked
- optional [CUDA Graph preparation](PREPARED_EXECUTION_GUIDE.md#CUDA-Graph-Execution)
  can capture and asynchronously replay a prepared optical call with zero
  host bytes per warmed launch on the current or an explicit stream
- optional HIP Graph preparation can capture and asynchronously replay warmed
  ROCFFT optical paths, including distinct-stream launch and same-stream
  downstream ordering, with zero host allocation per launch on AMDGPU.jl 2.8+
- backend-native coordinate-grid cubic convolution supports arbitrary map
  projection on CUDA and AMDGPU arrays, with explicit failure for unsupported
  scalar point sampling

## Active Follow-Up Candidates
- tighten GPU allocation thresholds as CUDA.jl and AMDGPU.jl expose more stable
  allocation accounting
- expand backend-native support for map-heavy helper paths where real workloads
  justify it
- keep benchmark reports split by steady-state runtime, cold-start / TTFx,
  precision, and batch throughput
- collect prepared-call latency distributions on representative dedicated GPU
  runners before defining any device-specific percentile regression gate
- evaluate one application-owned graph spanning AO state update, the uncaptured
  Proper operation, and detector work; do not compose it through nested capture
- validate optional self-hosted CUDA/AMDGPU CI runners when those runners become
  part of the project infrastructure

## RTC / HIL DM-To-Pixels Plan
The near-real-time use case is receiving raw deformable-mirror actuator commands
from an RTC and returning detector pixels. The preferred design is to keep
actuator-to-surface reconstruction outside the generic PROPER compatibility
surface when a dedicated AO package can do that job.

Recommended data path:
1. RTC emits raw actuator commands.
2. `AdaptiveOpticsSim.jl` or an application-specific reconstructor converts
   actuator commands into a wavefront-sampled DM surface.
3. `Proper.jl` receives a typed payload through ordinary Julia keywords. Use
   `prop_add_phase(wf, opd_map)` when the AO runtime provides total sampled
   OPD, or `prop_dm(wf, dm_surface)` when the Proper prescription intentionally
   owns the sampled DM surface.
4. Prepared `Proper.jl` execution performs propagation and detector-plane
   sampling with preallocated contexts.

This keeps `Proper.jl` focused on wave-optics propagation and avoids making the
upstream-compatible `prop_dm` actuator/influence-function adapter the real-time
hot path.

Implementation priorities:
1. Profile representative map-heavy and RTC workloads before expanding the GPU
   surface. Synthetic microbenchmarks alone do not justify a new kernel family.
2. Keep full actuator-space `prop_dm` as an upstream-compatibility/CPU adapter.
   For HIL work, reconstruct or preproject the actuator surface once in the AO
   layer and send a wavefront-sampled map to `prop_dm(wf, dm_map)` or
   `prop_add_phase`.
3. GPU Zernike map generation only if per-frame Zernike updates are part of a
   real workload.
4. Keep FITS I/O, PSD map generation, fitting routines, plotting, and
   calibration-style helpers host-side unless profiling shows they are inside a
   repeated run loop.

Status:
- Core propagation and prepared batch execution are GPU-capable.
- GPU-native coordinate-grid cubic convolution is implemented for backend
  arrays with explicit failure for unsupported scalar point sampling.
- Full actuator-space `prop_dm` remains a compatibility adapter, not the
  recommended HIL hot path.

The user-facing integration contract is documented in
[`ADAPTIVE_OPTICS_INTEGRATION.md`](ADAPTIVE_OPTICS_INTEGRATION.md).

## Benchmark Commands
```bash
./scripts/benchmark_cpu_gpu.sh
./scripts/profile_core_cpu_gpu.sh
./scripts/benchmark_thread_topology.sh
PROPER_THREAD_TOPOLOGY_WORKLOAD=batch ./scripts/benchmark_thread_topology.sh
./scripts/benchmark_latency.sh cpu
./scripts/benchmark_latency.sh amdgpu
./scripts/benchmark_latency.sh cuda
```

The latency commands use preallocated prepared execution, enforce numerical
equivalence before timing, and include device synchronization in GPU samples.
See [`LATENCY_BENCHMARKING.md`](LATENCY_BENCHMARKING.md) for the full load model,
percentile support rule, and artifact contract.

Run the hardware suites in their respective instantiated test environments.
The backend argument enables the prepared propagation and phase replay tests.

```bash
julia --startup-file=no --project=test/cuda test/runtests.jl --cuda
julia --startup-file=no --project=test/amdgpu test/runtests.jl --amdgpu
```

For Python-baseline parity plus the full Python-vs-Julia benchmark lane, run:

```bash
PYPROPER_ROOT=/path/to/proper_v3.3.4_python ./scripts/benchmark_all.sh
```
