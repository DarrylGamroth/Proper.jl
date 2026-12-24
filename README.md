# Proper.jl

[![CI](https://github.com/DarrylGamroth/Proper.jl/actions/workflows/ci.yml/badge.svg)](https://github.com/DarrylGamroth/Proper.jl/actions/workflows/ci.yml)
[![Validation](https://github.com/DarrylGamroth/Proper.jl/actions/workflows/validation.yml/badge.svg)](https://github.com/DarrylGamroth/Proper.jl/actions/workflows/validation.yml)
[![codecov](https://codecov.io/gh/DarrylGamroth/Proper.jl/graph/badge.svg)](https://codecov.io/gh/DarrylGamroth/Proper.jl)
[![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl)

Julia port of John Krist's PROPER optical propagation library.

PROPER is a diffraction propagation toolkit for exploring wave-optics behavior
in optical systems. It is not a ray-tracing system and is not intended to
replace detailed optical design tools. `Proper.jl` keeps the familiar public
`prop_*` API while using Julia-native internals, explicit runtime state, and a
prepared execution layer for repeated runs.

## Start Here If You Already Know PROPER

If you are coming from PROPER for Python or MATLAB, the intended on-ramp is:

1. write the prescription in Julia with the familiar `prop_*` calls
2. run it with `prop_run(...)`
3. prefer explicit Julia keywords for stable model options
4. keep `PASSVALUE` only when you actually need upstream-style compatibility
5. move to prepared execution only after the plain prescription is correct

The one primary migration document is:
- [docs/MIGRATION_GUIDE.md](docs/MIGRATION_GUIDE.md)

The minimum supporting docs after that are:
- [docs/API_EXAMPLES.md](docs/API_EXAMPLES.md)
- [docs/PREPARED_EXECUTION_GUIDE.md](docs/PREPARED_EXECUTION_GUIDE.md)

You should not need to search the repository to figure out how to port a normal
upstream prescription.

## Project Status
- public `prop_*` routine naming preserved for migration familiarity
- Python PROPER 3.3.4 is the executable parity baseline
- MATLAB PROPER 3.3.1 is used as a semantic reference, especially for
  column-major correctness questions
- broad CPU parity coverage is in place, including WFIRST Phase B reference
  workloads
- prepared execution (`PreparedPrescription`, `PreparedBatch`,
  `PreparedModel`) is available for repeated and parallel runs
- `prepare_run(...)` resolves one stable single-run call shape for low-latency
  loops without exposing a separate execution function

## Quick Migration Example

Upstream Python PROPER users usually start from a prescription like this:

```python
def simple_prescription(lam, n, PASSVALUE=None):
    wf = proper.prop_begin(1.0, lam, n)
    proper.prop_circular_aperture(wf, 0.5)
    proper.prop_define_entrance(wf)
    return proper.prop_end(wf)
```

The direct Julia shape is:

```julia
using Proper

function simple_prescription(λm, n; aperture_radius=0.5)
    wf = prop_begin(1.0, λm, n)
    prop_circular_aperture(wf, aperture_radius)
    prop_define_entrance(wf)
    return prop_end(wf)
end

psf, sampling = prop_run(simple_prescription, 0.55, 128; aperture_radius=0.5)
```

That is the default migration path. Start there before introducing prepared
execution, explicit contexts, or GPU backends.

`PASSVALUE` is still accepted for upstream-style ports and parity workflows,
but Julia-native prescriptions should prefer ordinary keywords and symbols such
as `occulter=:gaussian` over string selector dictionaries.

## Running A Prescription

The familiar execution contract is preserved:

```julia
(psf, sampling) = prop_run(prescription, wavelength_microns, grid_size; kwargs...)
```

where:
- `prescription` is a function or globally resolvable name
- `wavelength_microns` is the wavelength in microns at the public boundary
- `grid_size` is the computational grid dimension

### Minimal Example
```julia
using Proper

function simple_prescription(λm, n)
    wf = prop_begin(1.0, λm, n)
    prop_circular_aperture(wf, 0.5)
    prop_define_entrance(wf)
    return prop_end(wf)
end

psf, sampling = prop_run(simple_prescription, 0.55, 128)
```

## Choose The Right Execution Surface

### Use `prop_run(...)` First
Use plain `prop_run` when:
- porting or validating a prescription
- comparing behavior against upstream Python or MATLAB references
- running a prescription occasionally

```julia
psf, sampling = prop_run(simple_prescription, 0.55, 128)
```

### Use `prepare_prescription(...)` When Runs Repeat
Use `PreparedPrescription` when the prescription shape stays fixed and you want
to reuse normalized execution state.

```julia
prepared = prepare_prescription(simple_prescription, 0.55, 128)
psf, sampling = prop_run(prepared)
```

You can request an explicit prepared execution precision when you want the
repeated execution surface to stay on `Float32` or `Float64`:

```julia
prepared = prepare_prescription(simple_prescription, 0.55f0, 128; precision=Float32)
psf, sampling = prop_run(prepared)
```

### Use `prepare_prescription_batch(...)` For Repeated Parallel Work
Use `PreparedBatch` when you want reusable per-slot contexts for repeated or
parallel execution.

```julia
batch = prepare_prescription_batch(simple_prescription, 0.55, 128; pool_size=2)
stack, samplings = prop_run_multi(batch; PASSVALUE=[nothing, nothing])
```

For wavelength sweeps or mixed prepared execution objects, pass a vector of
prepared runs directly:

```julia
runs = [
    prepare_prescription(simple_prescription, 0.50f0, 128; precision=Float32),
    prepare_prescription(simple_prescription, 0.55f0, 128; precision=Float32),
    prepare_prescription(simple_prescription, 0.60f0, 128; precision=Float32),
]

stack, samplings = prop_run_multi(runs)
```

This vector-of-prepared-runs form is the intended throughput surface for fixed
wavelength sweeps. It is the same API used by the batch-throughput benchmark
lane.

### Use `prepare_model(...)` When Assets Or Naming Matter
Use `PreparedModel` when you want a named execution object and optional cached
assets layered on top of prepared contexts.

For users coming from upstream PROPER, `PreparedModel` should be read as the
Julia reusable execution object for one configured prescription, not as a
different optical model type.

```julia
model = prepare_model(:simple_model, simple_prescription, 0.55, 128; pool_size=2)
psf, sampling = prop_run(model; slot=1)
```

When the slot, assets, payload, and keyword shape are all stable, resolve them
once and continue using the standard run interface:

```julia
prepared = prepare_run(model; slot=1, payload=payload)
psf, sampling = prop_run(prepared)
```

For a fuller explanation of prepared execution, see
`docs/PREPARED_EXECUTION_GUIDE.md`.

### Use CUDA Graphs For A Stable Device-Resident Optical Path

CUDA.jl is an optional dependency. When it is loaded, a prepared optical path
with stable device buffers, plans, and control flow can be captured once and
launched without rebuilding the host-side kernel submission sequence:

```julia
using CUDA
using Proper

# `prepared_path` owns all device inputs, outputs, plans, and scratch arrays.
graph = prepare_cuda_graph(propagate_optical_path!, prepared_path; warmup=10)

# Update existing input arrays in place for each frame.
copyto!(prepared_path.opd_m, next_opd_m)
launch_cuda_graph!(graph)  # asynchronous on the current CUDA stream
```

This API captures the complete callable operation, so it can cover an entire
prepared coronagraph, SCC, or LLOWFS propagation rather than one PROPER kernel.
After warmup, graph launch allocates zero host bytes on the current stream
or an explicitly supplied stream. Synchronize only when the host must
observe completion.
Same-stream device work is ordered after the graph automatically.

Do not allocate or replace device buffers during capture. Host-side mutations
inside `propagate_optical_path!` occur only while capturing and are not replayed.
Recapture after changing the grid, FFT plans, buffer identities, or control-flow
topology. If an application wants one larger AOS-to-detector graph, capture the
ordinary `propagate_optical_path!` call in that outer graph instead of launching
an already prepared graph from inside another capture.

See [`examples/cuda_graph_prepared.jl`](examples/cuda_graph_prepared.jl) for a
standalone optical path with unit illumination. One kernel forms the FFT-order
field from centered amplitude and OPD maps. A second writes the centered
device output. Reuse the returned graph and update its input arrays in place.
Run it with the CUDA test environment.

```bash
julia --project=test/cuda examples/cuda_graph_prepared.jl
```

### Use HIP Graphs On AMD GPUs

AMDGPU.jl activates the corresponding HIP Graph API for allocation-stable
prepared paths:

```julia
using AMDGPU
using Proper

graph = prepare_hip_graph(propagate_optical_path!, prepared_path; warmup=10)

# Update stable ROCArray buffers with capture-compatible device kernels.
prepared_path.pupil_amplitude .= next_amplitude
prepared_path.opd_m .= next_opd_m
launch_hip_graph!(graph)  # asynchronous on the current HIP stream
```

`launch_hip_graph!(graph, stream)` accepts an explicit `AMDGPU.HIPStream` and
preserves normal same-stream ordering. On the supported AMDGPU.jl 2 path,
device-to-device `copyto!` may use a HIP operation that cannot be captured;
use kernel assignment such as `.=` inside the captured operation. ROCFFT plans
are supported after warmup and must keep stable identities until recapture.

See [`examples/amdgpu_graph_prepared.jl`](examples/amdgpu_graph_prepared.jl)
for a complete ROCFFT-backed example. Run it with the AMDGPU test environment:

```bash
julia --project=test/amdgpu examples/amdgpu_graph_prepared.jl
```

## Compatibility Notes
- Python PROPER 3.3.4 is the executable parity baseline
- MATLAB PROPER 3.3.1 remains the semantic reference when investigating likely
  translation defects
- accepted behavior choices are recorded in `docs/compat_decisions.md`
- no runtime compatibility-mode flags are exposed; behavior decisions are
  documented and tested directly

Important current examples:
- `prop_rotate` defaults to linear interpolation; request cubic explicitly with
  `METH="cubic"` or `CUBIC=true`
- `prop_magnify` defaults to the damped-sinc `prop_szoom` path; `QUICK=true`
  selects cubic interpolation
- `prop_pixellate` follows the upstream PROPER detector-integration API:
  `prop_pixellate(image, sampling_in, sampling_out, n_out=0)`

## Examples And Reference Workloads
- `examples/` contains ported example prescriptions and smoke examples
- [`examples/migration_dm_fits.jl`](examples/migration_dm_fits.jl) is the
  concrete migration example for a `PASSVALUE` + FITS errormap + DM map
  workflow
- the WFIRST Phase B reference port is included as a broad correctness and
  benchmarking workload
- the WFIRST reference model lives under `reference_models/wfirst_phaseb_proper`.
  See [WFIRST Phase B on CUDA](docs/WFIRST_PHASEB_CONFIG_MATRIX.md) for
  device-resident full and compact prescriptions and graph replay.

## Benchmark And Parity Summary
- The live parity gate targets the patched Python 3.3.4 baseline and currently
  covers 16 numerical cases plus all 23 upstream example-source mappings; see
  [the parity harness contract](docs/parity_harness_contract.md)
- [The parity closure report](docs/PARITY_CLOSURE.md) is a dated historical
  snapshot, not the source of current suite counts
- MATLAB/manual semantic reconciliation is complete for the identified hotspot
  semantics: see [docs/SEMANTIC_RECONCILIATION.md](docs/SEMANTIC_RECONCILIATION.md)
- The WFIRST Phase B reference port is used as a broad correctness and
  benchmarking workload, not as a separate optimized execution path
- Current benchmark policy separates steady-state runtime from Julia cold-start /
  TTFx (`D-0029`)
- Prepared CPU/CUDA/AMDGPU latency distributions have a correctness-first,
  sample-count-aware protocol; see
  [the latency benchmarking guide](docs/LATENCY_BENCHMARKING.md)

## CI And Validation Layout
Benchmarking and WFIRST validation stay in this repository for traceability,
but they are separated from the always-on package CI:

- `CI` runs package tests, coverage, Codecov upload, and lightweight
  Python-baseline parity on pushes and pull requests
- `Validation` runs benchmark reports and the heavy WFIRST Phase B parity
  matrix on pushes to `main`, weekly schedule, or manual `workflow_dispatch`;
  prepared latency runs on the weekly schedule or manual dispatch
- manual `Validation` runs can disable benchmark reports, prepared latency, or
  WFIRST parity, and can override `wfirst_cases` for a targeted WFIRST subset
- external baselines are fetched into CI caches rather than vendored into the
  repository

This keeps normal pull request feedback focused on regressions while preserving
the full benchmark/WFIRST validation surface in the same commit history as the
implementation.

## Coverage
Run the local coverage lane with:

```bash
./scripts/coverage_lcov.sh
```

This runs the package tests with Julia coverage enabled and writes `lcov.info`.
CI uploads the same report to Codecov using GitHub OIDC, not a shared upload
secret.

## Validation Workflows
The full benchmark and WFIRST lanes are intentionally not required for every
pull request. To run them locally:

```bash
./scripts/setup_python_baseline.sh
./scripts/setup_wfirst_models_baseline.sh
./scripts/setup_parity_venv.sh

# Benchmark reports without WFIRST.
PYTHON_BIN=.venv-parity/bin/python BENCH_INCLUDE_WFIRST_CPU=0 ./scripts/benchmark_all.sh

# Heavy WFIRST parity matrix.
PYTHON_BIN=.venv-parity/bin/python WFIRST_PARITY_ONLY=1 ./scripts/benchmark_wfirst_phaseb_cpu.sh --parity-only
```

Ordinary Julia benchmark dependencies live in `bench/Project.toml`, not the core
package environment. The pinned HdrHistogram overlay lives separately in
`bench/latency/`. The benchmark scripts automatically make both environments
available before running latency code.

Optional GPU benchmark backends are isolated from the core package environment
in their checked-in benchmark projects. Instantiate the one available on the
host:

```bash
julia --project=bench/cuda -e 'using Pkg; Pkg.instantiate()'
julia --project=bench/amdgpu -e 'using Pkg; Pkg.instantiate()'
```

For a targeted WFIRST check:

```bash
PYTHON_BIN=.venv-parity/bin/python \
WFIRST_PARITY_ONLY=1 \
WFIRST_CASES=full_none,full_hlc \
./scripts/benchmark_wfirst_phaseb_cpu.sh --parity-only
```

### Julia CPU vs GPU Benchmarks
Run the dedicated Julia CPU/GPU comparison lane with:

```bash
./scripts/benchmark_cpu_gpu.sh
```

For large multicore CPUs, measure Julia/FFTW topology with a correctness oracle
before selecting thread counts:

```bash
./scripts/benchmark_thread_topology.sh
PROPER_THREAD_TOPOLOGY_WORKLOAD=batch ./scripts/benchmark_thread_topology.sh
```

Those topology commands write
`bench/reports/julia_thread_topology_cpu_core.json` and
`bench/reports/julia_thread_topology_cpu_batch.json` by default. BLAS remains at
one thread unless a measured workload demonstrates meaningful BLAS work.

Ordinary CPU propagation can split quadratic phase products and FFT
normalization across disjoint columns of dense `ComplexF32` and
`ComplexF64` matrices with at least 131,072 samples. Configure
`prop_fftw_threads(n)` before warming a context. On first eligible use
the phase workspace takes the smaller of that setting, the default Julia
thread count and four. The count includes the caller. Reset or recreate
the workspace to change it. The cap leaves FFTW's own plans unchanged.

The helpers share existing field and phase storage and join before the
next transform. Small fields, views, prepared quadrant construction and
outer-threaded `prop_run_multi` use the serial field loop. Independent
concurrent calls still need separate contexts. The
[paired replay](bench/julia/steady_state/optical_field_columns.jl)
compares the serial and parallel field loops at fixed FFTW settings.

For ordinary waist-to-spherical and spherical-to-waist propagation, a
measured 1024 × 1024 `ComplexF32` FFT on x86-64 can use eight workers
for the transform and its output operations. Use FFTW.jl's FFTW provider,
eight FFTW threads and at least eight default Julia threads.
For example, with an existing waist wavefront `wf` and a
distance `dz` in metres, prepare once and reuse the context.

```julia
prop_fftw_threads(8)
ctx = Proper.RunContext(wf; fft_planning=Proper.FFTMeasureStyle())
prop_wts(wf, dz, ctx)
```

FFTW completes the strided axis first. Each Julia worker then transforms
64 contiguous columns at a time using a single-thread FFTW plan and
immediately normalizes them, including any output curvature. The two
axes run in sequence, so eight workers suffice. This changes floating-point
rounding. The four extra plans share disposable planning storage, and the
seven helpers start on first use. Export wisdom after planning to retain
the axis plans. With inner parallelism disabled or an outer-parallel
policy, the ordinary dense transform still runs. Prepared trains and
planar-to-planar steps retain their existing transform execution.

The [paired CPU benchmark](bench/julia/steady_state/signed_fft_columns.jl)
checks both SPIDERS cameras against dense FFTs with the same phase worker
budget. Its reference and candidate use separate contexts. On a Ryzen
9 9950X3D with native FFTW workers, the median across 200 paired source
ticks fell from 25.30 to 24.55 ms. Preparing the additional plans took
about 90 ms with the original dense wisdom and 0.34 ms when the axis
plans were also cached. See [#22](https://github.com/DarrylGamroth/Proper.jl/issues/22)
for the test conditions and precision checks.

For ordinary and prepared CPU Fresnel propagation on square `ComplexF32` grids
of side 512, 1024, 3072 or 4096,
single-worker x86-64 FFTW estimates can be sensitive to the column stride.
PROPER uses a padded transform buffer when FFTW reports the same forward and
backward decompositions as for the dense field. Each active workspace reuses
2.09, 8.19, 72.56 or 128.75 MiB of additional memory, respectively.
All pupil samples pass through the optical train.

FFTW wisdom from earlier planning can change the layout selected for a new
workspace. For repeatable execution, prepare both directions before unrelated
planning and reuse the workspace. Resetting the FFT workspace discards its
plans. Use `JULIA_DEBUG=Proper` to see planning flags, worker count and the
first reason padding was declined. A `:matching` decision selects padding.

Run the [planning history experiment](bench/julia/core/fft_planning_history.jl)
in a separate Julia process. It clears process-wide wisdom between cases,
compares both strides and checks the original plans after each change.

```sh
JULIA_DEBUG=Proper julia --startup-file=no -t1 --project=. bench/julia/core/fft_planning_history.jl
```

For correctness-gated prepared-call latency distributions and raw HdrHistogram
logs:

```bash
./scripts/benchmark_latency.sh cpu
./scripts/benchmark_latency.sh amdgpu
./scripts/benchmark_latency.sh cuda
```

The latency lane synchronizes GPU work inside the timed boundary and reports
only percentiles supported by its sample count. See
[the measurement contract](docs/LATENCY_BENCHMARKING.md) before interpreting
tail latency.

This generates:
- `bench/reports/julia_cpu_gpu_summary.md`
- `bench/reports/julia_cpu_gpu_steady_state.csv`
- `bench/reports/julia_cpu_gpu_batch_throughput.csv`
- `bench/reports/julia_cpu_gpu_precision_split.csv`
- `bench/reports/julia_cpu_gpu_core_propagation_tail.csv`
- `bench/reports/julia_cpu_gpu_supported_kernels.csv`

The script uses the Julia steady-state CPU lane plus any available GPU lanes.
It does not depend on the Python parity environment. If a GPU backend or
supported device is unavailable, it records that backend as skipped instead of
failing the whole run. GPU benchmark lanes use the checked-in `bench/cuda/` and
`bench/amdgpu/` environments on the machine running the benchmark.

The summary includes both:
- the standard steady-state workload
- prepared batch throughput for repeated prepared runs
- FP64/FP32 precision comparisons for supported backends
- a synthetic core propagation-tail workload derived from the repeated
  lens/propagate sequence identified during hotspot analysis

Do not treat checked-in timing numbers as portable hardware claims. Run the
harness on the target machine; its generated reports identify available GPU
backends, precision, batch shape, runtime versions, and thread configuration.
[GPU dispatch measurements](docs/GPU_DISPATCH_REVIEW.md) cover CUDA graph
replay and AMDGPU portability checks.

For profiling the shared core workload directly, run:

```bash
./scripts/profile_core_cpu_gpu.sh
```

This writes backend-specific text profiles under `bench/reports/` and keeps GPU
optimization work tied to shared propagation code rather than model-specific
wrappers.

For Python-baseline parity and Python-vs-Julia benchmark runs, prepare the
accepted, source-hash-pinned Python PROPER 3.3.4 snapshot first. The setup
script reconstructs it reproducibly from the checksum-pinned official 3.3.5
archive because SourceForge no longer publishes the historical archive. It
also requires a C compiler: parity runs compile and require PROPER's native
cubic-convolution and sinc-zoom kernels rather than silently using SciPy's
numerically different fallback. For WFIRST/Roman Phase B comparisons, also
install the upstream `proper-models` source tree:

```bash
./scripts/setup_python_baseline.sh
./scripts/setup_wfirst_models_baseline.sh
./scripts/setup_parity_venv.sh
PYTHON_BIN=.venv-parity/bin/python ./scripts/benchmark_all.sh
```

Set `PYPROPER_ROOT=/path/to/proper_v3.3.4_python` if the baseline lives outside
the default sibling checkout path. Set `WFIRST_MODELS_ROOT=/path/to/proper-models`
if the WFIRST/Roman model checkout lives outside the default sibling path. The
WFIRST Phase B Python source does not require Git LFS assets; for a full
`proper-models` checkout with LFS assets, run
`WFIRST_MODELS_LFS=1 ./scripts/setup_wfirst_models_baseline.sh`.
Requested WFIRST rows are hard correctness gates, including their full complex
fields and output sampling; a comparison report is not considered successful
merely because it was produced.

### GPU Usage Contract
- The intended GPU performance surface is:
  - mutating `!` APIs
  - explicit `RunContext`
  - prepared execution for repeated runs
- Allocating wrappers remain available for convenience, but they are not the
  steady-state performance contract.
- `BenchmarkTools` results in the benchmark lanes are warmed steady-state
  numbers, not cold-start / TTFx numbers.

Examples:

```julia
ctx = RunContext(typeof(wf.field))
prop_resamplemap!(out, wf, dmap, opts, ctx)
prop_magnify!(out, image_in, mag, ctx; QUICK=true)
```

Current GPU support is strongest for:
- propagation core (`prop_qphase`, `prop_ptp`, `prop_wts`, `prop_stw`, `prop_end!`)
- same-backend map application (`prop_add_phase`, `prop_multiply`, `prop_divide`)
- promoted map/error-map paths (`prop_readmap`, `prop_errormap`, `prop_psd_errormap`)

Unsupported GPU combinations fail explicitly instead of silently falling back to
host materialization. See [docs/backend_traits.md](docs/backend_traits.md) for
the current support matrix.

## Requirements
- Julia 1.13 or newer
- `FITSIO.jl` for FITS input/output

Package dependencies are declared in `Project.toml` and resolved through Julia's
package manager.

## Installation

### Use As A Project Dependency
From Julia:

```julia
import Pkg
Pkg.add(path="/path/to/proper.jl")
```

Or for development:

```julia
import Pkg
Pkg.develop(path="/path/to/proper.jl")
```

### Use Without Installing Globally
Activate the project and run Julia with `--project=.`:

```bash
julia --project=.
```

Then in Julia:

```julia
using Proper
```

## Visualizing Output

Plotting is intentionally not part of the core `Proper.jl` runtime dependency
set, and `Proper` does not export plotting functions. Example scripts use
`Plots.jl` through `examples/Project.toml`, while applications can pass the
returned arrays directly to Plots, Makie, or another visualization package.

By default, `prop_end` returns a centered real intensity matrix and the sampling
in meters per pixel. With `noabs=true`, it returns the centered complex field
instead. Display scaling is a presentation choice and does not change either
output contract.

For local examples from a checkout:

```bash
julia --project=examples -e 'using Pkg; Pkg.develop(path=pwd()); Pkg.instantiate()'
julia --project=examples examples/simple_prescription.jl
```

With `Plots.jl`, a typical log-scaled PSF display is:

```julia
using Plots

image = psf
# For a CUDA or AMDGPU result, make the visualization boundary explicit instead:
# image = Array(psf)

log_psf = log10.(max.(image, eps(eltype(image))))
heatmap(log_psf; aspect_ratio=:equal, color=:grays, title="PSF")
```

The same `image` or `log_psf` matrix can be passed directly to Makie's
`heatmap`; no Proper-specific adapter is required. For a complex field, use
`abs2.(field)` to display intensity or `angle.(field)` to display phase. Keep
these transformations outside numerical comparisons and correctness tests,
which should operate on the unscaled returned arrays.

## Writing FITS Output

```julia
prop_fits_write("example.fits", psf)
```

Map-oriented output can be written with PROPER-compatible metadata using
`prop_writemap`.

## Documentation
- [Documentation index](docs/README.md)
- [API contract](docs/api_contract.md)
- [Migration guide](docs/MIGRATION_GUIDE.md)
- [Prescription authoring guide](docs/PRESCRIPTION_AUTHORING_GUIDE.md)
- [Contributor porting checklist](docs/PORTING_CHECKLIST.md)
- [Prepared execution guide](docs/PREPARED_EXECUTION_GUIDE.md)
- [Runnable API examples](docs/API_EXAMPLES.md)
- [Numerics contract](docs/numerics_contract.md)
- [Compatibility decisions](docs/compat_decisions.md)
