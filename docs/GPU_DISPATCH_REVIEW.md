# GPU dispatch in Proper.jl

Reviewed 2026-12-11 at `751164245c157f74d0d8170c16d549e05acc62d4` on
`main` (clean). Experiments ran in `/tmp/proper-gpu-review.5uwjuO/Proper.jl`
on `codex/gpu-dispatch-review-5uwjuO`. CUDA is the reference GPU. AMDGPU
checks portability. This review covers the Julia library, extensions, prepared
execution and representative prescriptions. The experiments left package
source and tests unchanged.

## Capture and optical trains on 2026-12-12

This follow-up continued in the existing `main` worktrees. Proper was at
`7511642` with the earlier GPU and Julia 1.13 changes below. AOS began at
`9555cac5` with unrelated calibration edits and advanced to `1e3c7eb1`
without changing the two optical extensions in this review. The simulation
worktree at `321af0d` had local changes and was used read-only. Measurements
used Julia 1.13.4, CUDA.jl 6.6.0 and an RTX 3080 with 10 GB of memory.

**GPU-10 · Capture memory, high severity, confirmed and fixed.** A 4096²
ComplexF64 forward/backward pair originally allocated 512 MiB at capture.
The graph retained the field and two temporary buffers. With the same
test it allocated zero bytes at capture and retained the field and a
single 256 MiB work area allocated during planning. All nine sizes tested
from 32² through 4096² captured without new device allocation. The plans
share the larger of their two scratch requirements. Keep separate contexts
for simultaneous work. The CUDA extension uses cuFFT.jl plan internals,
so recheck layout, locking and stream ownership on library upgrades.

**GPU-11 · Entrance and join passes, confirmed improvement.** One kernel
now samples the centered pupil, writes the FFT-order field and refreshes
both padded AOS maps, including the border a live DM may have changed.
The standalone CUDA example captures two kernels including output.
The AOS extension uses the original path on CPU and with older Proper
versions. The prepared scalar path combines up to three consecutive
joins without crossing an FFT, live update, fork or observable output.
Odd and even grids, both precisions, changing inputs and reset were
checked against the original ordered single-join arithmetic.

The table compares one warmed standalone graph before and after this
follow-up. Counts are graph nodes for fitted LLOWFS and CUPTI device
activities for the other rows. The paired SCC variants gave equal counts.

| Application | Before | After |
| --- | ---: | ---: |
| SPIDERS fitted LLOWFS, ordinary | 94 | 90 |
| SPIDERS fitted LLOWFS, prepared | 76 | 68 |
| SPIDERS LLOWFS reference | 73 | 65 |
| SPIDERS nominal SCC reference | 71 | 62 |
| SPIDERS nominal SCC camera | 74 | 65 |
| SPIDERS compiled fitted SCC | 1,612 | 1,612 |
| GPI2 science, split DM and PWFS relay components | 118 / 126 / 85 | 114 / 122 / 81 |
| CAL2 1024² Float64 SCC and LLOWFS | 293 / 243 | 289 / 239 |
| CAL2 C-RED 2 Float32 SCC and LLOWFS | 255 / 206 | 251 / 202 |
| CAL2 C-RED 2 3072² Float64 SCC | 357 | 353 |
| CAL2 C-RED 2 4096² Float64 LLOWFS | Capture exhausted memory | 290 |

Each camera ran separately. Counts do not add across shared branches.
The compiled fitted SCC has its own entrance and no adjacent scalar
joins. AOS still reads validation status after replay. These probes
exercise optical simulation with changing inputs and reset. They exclude
controller and detector hardware, simultaneous cameras and calibration.
The previously failing 4096² Float64 LLOWFS camera captured at its original
precision. The pupil OPD update changed the image by 0.457 in relative L2
and reset restored the first image within 10⁻⁵.

The fitted LLOWFS driver passed 27 checks. Median synchronized replay
over 64 samples was 2.589 ms ordinary and 1.913 ms prepared. Other tests
shared the machine, so these samples cannot isolate a timing improvement.
Preparation and Julia compilation are excluded. The 512² and 1024²
synthetic join probes both dropped from 11 to 7 nodes. The all-FFT
control remained at 19. For 1024², direct Julia enqueue allocations went
from 3,072 to 2,624 host bytes with fusion and to 3,136 in the control.
These are separate from the zero-host-allocation graph launch checks.

**GPU-12 · WFIRST device execution, implemented.** A separate
[CUDA preparation](WFIRST_PHASEB_CONFIG_MATRIX.md) reuses the full and
compact prescriptions. Propagation publishes the FFT scratch as the live
field, so reusing a separate wavefront allocation still required staging.
Forming the entrance directly in FFT scratch also lets the next stage
reuse the field on same-size serial handoffs. The
shaped-pupil matrix Fourier transform uses a strided crop and retained
cuBLAS scalars. This removed a crop copy and 128 device bytes per warmed
prescription. Independent review found a CPU MFT constructor regression
for `BigFloat` spacing. The typed CPU constructor again converts both
matrices to ComplexF64, with a regression test.

Seven CPU cases at three wavelengths passed against the cached Python
3.3.4 fields with worst relative L2 error 1.57 × 10⁻¹³ and exact sampling.
The CUDA comparison used every configuration in `phaseb_case_definitions()`,
each of its three wavelengths and a normalized entrance multiplier sequence
of 1, 0.8 + 0.3im, 1. The same public-data alias applies to `hlc_erkin`.
All 75 case and wavelength pairs met the Python thresholds. Across the
three replays the largest relative L2 error was 4.34 × 10⁻¹³, largest
absolute field error 2.01 × 10⁻¹⁶ and largest sampling difference
1.69 × 10⁻²¹ m. CUDA reported zero new device bytes for warmed direct
execution and graph launch. Inspection of each graph found zero explicit
memory-copy nodes. These checks exclude setup, the input update and the
test's final host readback. Compared with staging the field separately,
starting in FFT scratch saved one node for compact models, three for full
HLC, four for full SPC and five for the full pupil-only model.

Local comparison drivers and logs are in the ignored `build/revised/` and
`build/graph-scope/` directories. The CUDA suite includes synthetic fixtures
and an opt-in real-data comparison against the Julia CPU prescription.

The full CPU, CUDA and AMDGPU suites passed on Julia 1.13.4. The AOS
CUDA optical-train suite passed 798 assertions, including sampled-grid
capture and live DM cases. A first HIP run failed on a test-only
`copyto!` that called `hipMemcpyWithStream` inside capture. The existing
device broadcast pattern fixed the fixture. All 36 consecutive-join checks
then passed on each GPU with no change to HIP execution policy.

**Release checks.** On macOS and Windows, the Float32 sinc weights from
the paired OpenCL kernel also showed small differences from the Julia
loop. The output images passed the original checks. The table test now
compares identical axes in the same kernel exactly and checks each weight
against Julia with relative tolerance `4eps(Float32)` and zero absolute
tolerance. The interpolation, image and Python parity criteria are unchanged.

## Implementation and verification on 2026-12-11

The follow-up used the original `main` workspace at the same revision.
Only this review was present when implementation started. The tests used
CUDA 6.6.0 on an RTX 3080 and AMDGPU 2.13.1 on gfx1030 with local ROCm 7.2.1.
Both test environments pin KernelAbstractions 0.10.9 and AcceleratedKernels
0.5.15. The measurements below used Julia 1.13.4 with scalar indexing disabled.
The earlier review and prototype measurements follow separately. Its source
line numbers refer to revision `7511642`.

| Finding | Disposition and evidence |
| --- | --- |
| GPU-01 | Fixed. Full and cropped reads now agree with forward centering. Python 3.3.4 comparisons on six shapes passed for complex fields and intensity on CPU and CUDA. Integer crops use independent FFTW references. |
| GPU-02, GPU-03 | Fixed for the tested wrappers. Single-point cubic interpolation and physical pixel integration reject wrapped device inputs. Both GPUs passed stepped-view tests for workspaces, FFT writeback, interpolation, rotation, zoom, cropping and unsafe output rejection. |
| GPU-04 | Implemented. CUDA traces show one kernel each for amplitude, phase, addition, multiplication, division and complex multiplication after propagation. Same-precision disjoint device inputs bypass shifted scratch. The earlier example with an independent complex entrance now takes three kernels and a copy. The unit-illumination example eliminates that copy as well. |
| GPU-05, GPU-07 | Implemented shared signed FFT execution and shared GPU PTP execution. Normalization precedes the spatial phase or small-grid frequency phase in the same kernel. The two 512² workloads now launch six and 38 kernels respectively. Restoring the benchmark snapshot still requires one device copy. |
| GPU-06 | Implemented. Two 256² Float32 runs now show only two fills and two output kernels. Both 262,144-byte self-copies disappeared. Distinct buffers and different planes still require a copy. |
| GPU-08, GPU-09 | Implemented shared device policy and cubic routing. Zoom tests cover the paired production tables. Removed unused single-table, square-zoom and rectangle kernels. |

The [CUDA example](https://github.com/DarrylGamroth/Proper.jl/blob/main/examples/cuda_graph_prepared.jl) returns the live device
output. A profile at 256² found exactly three kernels and no copies in both
direct execution and replay. Device allocation counters were zero for warmed
replay, same-precision OPD application, complex multiplication after PTP and
caller-owned complex output. The [replay test](https://github.com/DarrylGamroth/Proper.jl/blob/main/test/test_cuda_graph_example.jl)
also checks two changing, asymmetric 17² inputs. The entry point assumes unit
illumination. Independent complex entrance fields still need initialization.

**Host allocations.** CUDA 6.6.0 on Julia 1.12.7 used 64 host bytes per
default-stream launch and 48 with an explicit stream. The same measurement
on `CUDA.launch` gave identical counts. Julia's allocation profiler traced the
default case to four 16-byte `Some` objects in the CUDA capture-scope reads.
Proper now requires Julia 1.13. The CUDA tests require zero host bytes per
warmed launch on both the current and explicitly supplied streams.

**AOS and SPIDERS.** The fitted LLOWFS test used the same local
`AdaptiveOpticsSim.jl` (`2d7b1e8292`) and `adaptive-optics-simulations/spiders`
(`321af0da72`) working trees before and after. Both contained existing local
changes and were left untouched. With the same CUDA environment, the ordinary
train graph went from 115 to 94 nodes and the prepared train from 88 to 76.
The prepared field still shared FFT scratch. Three changing pupil states and
reset/replay passed all 27 checks. The largest relative field error against
ordinary execution was 5.19 × 10⁻⁷. The AOS optical-train suite passed
798 assertions including its runtime OPD tests. The same 324 OPD assertions
also passed in a standalone process.
Node counts include the surrounding AOS operations.

**Julia 1.13 validation.** On Julia 1.13.4 the full CPU, CUDA and AMDGPU
suites passed 4,577, 4,996 and 5,002 assertions respectively. Both CUDA
launch forms allocated zero host bytes after warmup. The standalone latency
harness passed all 49 checks.

**Where SPIDERS spends time.** With `--benchmark` on the fitted driver,
ordinary and prepared graph replay took 2.637 ms and 2.053 ms respectively
at the median on the RTX 3080. Each had 64 timed samples over eight blocks
with alternating order. These are warmed, synchronized wall times including
camera status handling. Both used the same revision. This comparison measures
the choice of execution path and cannot isolate the speedup from this patch.

A separate CUPTI trace of 16 warmed prepared replays found the same 76
graph activities each time. The 102² pupil feeds a 1024² complex field.
The table shows median summed device durations within each replay.

| Activity | Nodes | Time per replay | Share of device activity |
| --- | ---: | ---: | ---: |
| cuFFT | 40 | 986 µs | 48.5% |
| Propagation joins | 23 | 818 µs | 40.3% |
| Entrance preparation | 5 | 87 µs | 4.3% |
| Remaining operations | 8 | 140 µs | 6.9% |

No array crossed the host boundary inside the graph. AOS read one four-byte
pixel validation status after each launch. The trace excludes a one-time
eight-byte profiler setup upload.

**Original fusion proposal.** Two groups of three consecutive join kernels occupied
192 µs in total. In `_propagate_inplace_continue!`, a transform with
`direction == 0` skips the FFT but still dispatches a join. Prototype one
ordered field pass per group. This would save four dispatches and four
full-field read/write passes. The 192 µs includes required arithmetic and
is not a savings estimate. Preserve the order of all masks, scaling and
phase operations, including precision at each former store. Compare with
the existing path on even and odd grids, then rerun capture, changing
inputs, reset and the synchronized SPIDERS benchmark.

To repeat the application checks, use a Julia environment containing both
local packages, the AOS CUDA test dependencies, YAML and FITSIO. Run these
drivers from the Proper repository root. The fitted case needs the generated
optics and bindings under the SPIDERS application directory.

```bash
julia --startup-file=no --project="$AOS_ENV" ../AdaptiveOpticsSim.jl/test/cuda_proper_train_fitted.jl ../adaptive-optics-simulations/spiders --benchmark
julia --startup-file=no --project="$AOS_ENV" ../AdaptiveOpticsSim.jl/test/cuda_proper_optical_train.jl
julia --startup-file=no --project="$AOS_ENV" ../AdaptiveOpticsSim.jl/test/cuda_proper_runtime_opd.jl
```

**Numerical check.** An intermediate combined spatial/frequency kernel
changed which term CUDA contracted in x² + y². In the 512² Float32 WTS case
56,404 factors differed, with relative error 5.48 × 10⁻⁴. Restoring the single
spatial spacing and original expression gave bitwise agreement with the old
kernel and the prepared factors in all five affected cases. All 1,358 CUDA
prepared propagation checks passed with the original tolerances.

FITS decoding and validation of total entrance power still require the host.
Prepare fixed data outside capture. Overlapping field maps may need a snapshot,
and mixed precision preserves the previous workspace conversion. Further
fusion of quick magnification and device-only dynamic reductions is deferred.
Local drivers and diagnostic logs for the implementation are in the ignored
`build/dispatch/` directory.

## Optical graph survey before the 2026-12-12 changes

CUDA graph capture and AOS's prepared scalar train are independent choices.
The local AOS CUDA extension enables that train for a 1024² ComplexF32
field, compute capability 8.6, 5 MiB L2 and default CUDA math. Preparation
also requires propagation, a live field sharing FFT scratch and at most
128 MiB of retained acceleration data. Other scalar trains can still capture
the ordinary sequence. Device and shape restrictions belong to AOS's current
selection policy.

I checked standalone camera graphs from `adaptive-optics-simulations` on
the RTX 3080 with scalar indexing disabled. Each probe changed the input
between captured replays and checked that reset plus the original input
reproduced the first image. These counts refer to adjacent calls to
`_propagation_join_kernel!` within a single warmed replay.

| SPIDERS graph | Scalar joins | Consecutive group lengths | Candidate passes eliminated |
| --- | ---: | --- | ---: |
| LLOWFS reference and LLOWFS camera | 23 | 3, 3 | 4 |
| Nominal SCC, both Lyot stops, with or without camera integration | 23 | 3, 3, 2 | 5 |
| Fitted SCC, fringed | 288 | None | 0 |
| Fitted SCC, unfringed | 318 | None | 0 |

The fitted paths use `compiled_optical_paths_f32` with centered and batched
transforms. The fringed trace also contained 15 batch joins. Both returned
24 bytes of input validation flags to the host. This is a separate check
from the four-byte pixel status on the camera graphs. Moving either check
requires preserving the point at which AOS rejects invalid output.

These counts cannot be added across cameras. AOS can execute a shared
prefix once and continue each branch from the saved field. Its
`_enqueue_shared_train!` path uses ordinary propagation at the fork.
Never combine field passes across a required FFT, live OPD update, branch
checkpoint or output observation.

### GPI2 and CAL2

I isolated GPI2's Proper components using the frozen Zemax prescription
and default 240² pupil and 480² field. The science reference, separate DM
planes and PWFS relay captured and replayed with 118, 126 and 85 device
activities respectively. All used ordinary propagation with zero join
kernels. The production graph omits the Proper relay. These checks exclude
the rest of the AO loop, detector transport and controller.

A later complete GPI2 optical-reference capture (AdaptiveOpticsSim
a7c3ec2b, simulations e849bfd, Proper ccd3e31) used 11 transfer kernels
and 32 transforms per frame on the 480² grid. Unlike the isolated
components above, it also launched propagation joins. The two cuFFT
kernel families alone averaged 392 µs per frame over ten frames.
Separately timed relay replay took 513 µs.

[Relay layout benchmark](../bench/julia/cuda/relay_fft_layout.jl)
compares a native 480² ComplexF32 transfer pair against contiguous
one-axis transforms with two transposes. Both captures include input
restoration, transfer multiplication and normalization. With Julia
1.13.5, CUDA.jl 6.6.0 and an RTX 3080, 201 alternating warmed event
samples gave medians of 37.89 and 55.30 µs respectively. Relative
errors against FFTW were 3.58 × 10⁻⁷ or less for native and
3.80 × 10⁻⁷ or less for split. Splitting also required another
1,843,200 bytes for the spectrum. Retain native transforms for
this pair. These timings exclude planning and capture.

The three 1024² Float64 CAL2 reference graphs and the three Float32
C-RED 2 cameras also captured without joins. The 3072² Float64 SCC
cameras did too. All successful captures were checked with a changing
pupil OPD and reset. These were individual camera graphs with synthetic
pupils, with no claim about combined memory use or physical calibration.

Entrance fusion has wider scope. Both ordinary and prepared trains call
`_form_entrance_field!`. GPI2's separate DM and PWFS relays first
interpolate a sampled pupil. The other tested scalar trains pad the pupil.
Keep those input mappings distinct and preserve the OPD border reset when
a live mirror can write beyond the pupil. The compiled fitted SCC uses its
own entrance mapping.

### Capture memory on large grids

The 4096² Float64 CAL2 C-RED 2 LLOWFS graph failed during CUDA capture
on the 10 GB RTX 3080. The same graph ran in stream mode and passed the
input change and reset checks. In the capture stack, `mul!` called cuFFT
6.6.0's `execute!`, which requested a further 256 MiB via `with_workspace`.
Reusing a plan does not reuse this temporary memory across captured FFTs.

I warmed a single in-place two-dimensional forward plan, then captured
repeated `mul!(field, plan, field)` calls on the same stream. CUDA's device
allocation counter and the graph's retained buffer count gave these results.

| Field | Captured FFTs | Workspace allocated during capture | Retained buffers including the field |
| --- | ---: | ---: | ---: |
| 1024² ComplexF32 | 1, 2, 4 | 0 | 1 each |
| 4096² ComplexF64 | 1 | 256 MiB | 2 |
| 4096² ComplexF64 | 2 | 512 MiB | 3 |
| 4096² ComplexF64 | 4 | 1 GiB | 5 |

The warmed Float64 stream step allocated 12 GiB cumulatively. Stream
execution permits reuse as operations finish. A captured graph retains
the recorded buffers for later replay, so even a graph that allocates
nothing on replay can be too large to capture. For large grids, first
test a cuFFT workspace owned by the execution context and reused across
serialized transforms. Concurrent streams or overlapping graphs must retain
independent workspaces. Verify capture memory, replay and the original
precision before changing execution policy.

### WFIRST Phase B

The reference prescriptions use `PreparedModel` to reuse CPU assets.
`prepare_phaseb_models` creates ordinary `RunContext()` objects and
`run_phaseb_case` collects host `Matrix{ComplexF64}` fields. Full and compact
prescriptions call `prop_propagate` directly. Neither uses the prepared
in-place train joins or AOS camera validation. A CUDA implementation would
also need device-resident workspaces, entrance normalization and a path for
the SPC matrix Fourier transforms.

On Julia 1.13.4, seven cases passed the [Phase B parity thresholds](WFIRST_PHASEB_CONFIG_MATRIX.md)
against existing Python PROPER 3.3.4 fields at three wavelengths each.
The cases were `compact_hlc`, `full_hlc`, `compact_spc_spec_long`,
`full_spc_spec_long`, `full_none`, `compact_hlc_dm_pair` and `full_hlc_errors`.
Worst relative L2 error was 1.64 × 10⁻¹³, maximum absolute error was
3.35 × 10⁻¹⁶ and sampling matched exactly. This verifies CPU parity only.

## Original CUDA measurements at 7511642

The workload in [cuda_graph_prepared.jl](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/examples/cuda_graph_prepared.jl#L12)
copies a complex entrance field, applies an amplitude map and an optical path
difference (OPD) map, and writes a centered complex field. I used asymmetric
inputs and retained the same entrance copy, two arithmetic steps and final
output in all variants.

| Variant at 256 × 256, ComplexF32 | Direct kernels | Direct median | Graph replay median |
| --- | ---: | ---: | ---: |
| Current Julia methods | 11 | 68.4 µs | 44.8 µs |
| Use the existing shift kernel twice | 5 | 47.4 µs | 34.9 µs |
| Read centered samples inside each operation | 3 | 33.5 µs | 25.0 µs |

The direct traces also contain one 512 KiB device copy. Each replay submits
one `cuGraphLaunch`. CUPTI reports the entrance copy as a separate
`memcpy32_post` kernel during replay. Fusing the map reads reduced median
replay time by **44%** at 256², **24%** at 512² (97.3 → 73.8 µs) and
**15%** at 1024² (304.0 → 259.2 µs). These are local results for this
map-heavy example. The FFT-heavy workloads below show smaller gains.

## Correctness findings

### GPU-01 · High · Odd-sized final images are displaced

**Confirmed on CPU, CUDA and AMDGPU.** The [public output contract](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/docs/api_contract.md#5-return-value-contract)
and [centering convention](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/docs/numerics_contract.md#3-centering-convention)
require centered output. Put a unit impulse at raw index `[1,1]` of a 17²
field. `prop_get_wavefront` peaks at `[9,9]`, while `prop_end` peaks at
`[10,10]` and `prop_end(wf; extract=1)` returns zero. All three agree at 16².

[The full and cropped copies](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_end.jl#L17) and the KA
[complex](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/core/ka_kernels.jl#L1224) and
[intensity](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/core/ka_kernels.jl#L1735) calls read source index
`output + fld(n,2)` with wrapping. A forward **write** shift of
`+fld(n,2)` requires a **read** offset of `+cld(n,2)`. The difference is
one sample on each odd axis. The generic crop already uses the forward shift.

**Recommendation.** Use one output-to-source mapping for full images and crops,
parameterized by `identity` or `abs2`. Retain a CPU quadrant fast path with
the same mapping. Test asymmetric 7×8, 8×7, 7×7 and even controls against
`circshift(raw, fld.(size(raw), 2))` and independently slice the result.
Include a one-pixel crop. The [existing odd crop check](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/test/test_phase9_semantic_reconciliation.jl#L428)
only checks size. This corrects visible odd-grid values. Keep the opposite
mapping for reading a centered input into a raw field.

### GPU-02 · High · Wrappers can bypass GPU support boundaries

**Confirmed.** [Backend detection](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/core/traits.jl#L7) defaults to CPU.
For `transpose(A)` and `adjoint(A)` of a CUDA matrix, KernelAbstractions
identified CUDA while Proper selected CPU. With scalar indexing disabled,
`prop_cubic_conv(transpose(A), 3f0, 3f0)` copied the entire 256² Float32
input to the host (262,144 bytes) to answer one point.
`prop_pixellate(adjoint(A), 1f0, 1f0, 256)` also copied the input and
returned a CPU matrix. Both operations should reject GPU input under
[D-0052](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/docs/compat_decisions.md#d-0052-gpu-visible-hot-paths-must-not-silently-fallback-to-host-execution).
The host conversions are in [cubic sampling](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_cubic_conv.jl#L377)
and [pixel integration](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_pixellate.jl#L7).

**Recommendation.** Resolve storage location through known wrappers before
testing layout or operation support. Preserve the wrapper's logical indexing.
Reject unsupported GPU operations before materializing anything. Check both
the error type and absence of host transfers. This intentionally removes a
silent CPU fallback.

### GPU-03 · High · Views can get a GPU tag with CPU storage or loops

**Confirmed.** For `v = @view A[1:2:end, :]` over a CUDA ComplexF32 matrix,
`RunContext(typeof(v))` reported `CUDABackend()` with `FFTWStyle()`, a
host FFT matrix and host interpolation vectors. `prop_begin(...; context=ctx)`
then produced a host field. [Workspace construction](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/core/workspace.jl#L514)
uses the wrapper type directly. Only some [traits](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/core/traits.jl#L108)
forward to its parent.

With a dense GPU field and strided GPU **output**, cropped `prop_end!`
(complex and intensity) and `prop_szoom!` attempted scalar indexing.
Rotation and cubic interpolation rejected the view explicitly. Directly
selecting the existing device kernels succeeded on the tested strided views
and preserved the untouched rows. The crop comparison used the dense result,
so GPU-01 still applies.

**Recommendation.** Resolve the dense storage family once when constructing
a context. Route device operations by backend first and use layout to decide
which implementations are safe. Keep the actual views as kernel arguments.
Reject unsupported outputs, including repeated-index destinations, before
launch. A view-backed live `WaveFront` needs a separate ownership decision
because ordinary FFT propagation rebinds its concretely typed `field` to
scratch. Forwarding just `fft_style` would leave that problem in place.

## Dispatch reductions

### GPU-04 · High impact · Eliminate standalone map shifts

**Measured.** Both `CuMatrix` and its stepped view matched the more specific
[`StridedMatrix` method](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_shift_center.jl#L33). It bypasses
`_shift_center_exec_style` and performs [four quadrant broadcasts](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/core/centered_ops.jl#L139).
The [routing tests](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/test/test_r2_trait_routing.jl#L697) check the helper
and the values. Both pass even when the public call bypasses the helper.
One shift took four kernels. The existing `ka_shift_copy!` took one.

1. Make the strided quadrant copy a CPU choice inside a single dispatch path.
   Keep `prop_shift_center!` for callers that actually need a shifted array.
2. For disjoint same-device maps, reuse [shifted mask multiplication](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/core/ka_kernels.jl#L161)
   for matching real precision. Give [ordinary OPD](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_add_phase.jl#L8)
   the same wrapped read inside its pointwise calculation. Preserve the
   promoted angle and complex product. The prototype used these two kernels.
3. Extend the pattern to division, complex multiplication, addition and
   prepared phase updates only with coverage for their individual semantics.
   Keep the conversion currently performed by scratch for mixed precision.
   When map and field may overlap, stage the map safely. After PTP, the live
   field can be complex FFT scratch. A 256² complex multiplier then allocated
   a 512 KiB temporary in the current path. Preserve the
   [scratch alias regression](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/test/test_complex_map_scratch_alias.jl#L18).
4. Reuse the corrected output mapping from GPU-01 for `abs` and `angle`.
   Each accessor currently takes five kernels and materializes a full
   intermediate. One mapped copy should suffice. This last step is unmeasured.

The prototype matched existing map arithmetic exactly on the tested inputs,
including changed OPD buffers after capture, both precisions and mixed-parity
rectangles. The odd-size comparison tested the raw field independently of
finalization. The raw sampled `prop_dm` overload has different input ordering
and should retain it.

### GPU-05 · Medium impact · Combine STW normalization and phase

**Measured for nonzero Float32 spherical-to-waist (STW) steps.**
[STW](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_stw.jl#L27) normalizes the FFT result in one pass, then
[applies quadratic phase](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_stw.jl#L108) in another. The CUDA
prototype evaluated `(field * inv(T(n))) * cis(angle)` per pixel. It kept
the original FFT direction, coordinate expression, updated sampling and
carrier handling. Both 512² workloads produced identical final fields,
sampling, axial positions and reference surfaces.

| Julia workload | Direct kernels | Synchronized graph replay median |
| --- | ---: | ---: |
| [Preallocated prescription](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/bench/common/prepared_execution_workloads.jl#L59) | 7 → 6 | 50.1 → 47.0 µs |
| [Propagation sequence](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/bench/common/core_propagation_tail.jl#L7) | 43 → 38 | 589.2 → 571.7 µs |

The sequence also restores the field with one device copy in both cases.
Keep scaling when the resolved curvature is zero. Test both signs, the
zero-distance waist sentinel, carrier tracking, odd grids and the Float64
separable path. Scaling the phase factors first changes multiplication order.
The reverse WTS operation puts the phase **before** the FFT.

Two smaller candidates merit profiling after STW. Below the separable
threshold, [PTP](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_qphase.jl#L104) scales directly before the
frequency phase kernel. At 128² both launches were visible. For
[quick magnification](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_magnify.jl#L42) with conservation the
trace showed axis fill, interpolation and division. Compute affine coordinates
on demand and apply conservation before the final store, retaining the
intermediate conversion to output precision. Neither saving was timed.

### GPU-06 · Medium impact · Skip copying an output plane onto itself

**Confirmed.** [Multi-run storage](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_run_multi.jl#L152) recognizes
an exact plane only when its type is `SubArray`. A contiguous
`@view stack[:, :, i]` was a `CuArray` over the target address. A two-run
`prop_run_multi!` trace showed a 262,144-byte device copy after **each**
256² Float32 output was already written into its destination.

**Recommendation.** Recognize exact dense CUDA plane bindings at preparation
or through a specialized identity check covering device, storage, byte offset,
shape, element type and strides. Keep the copy for independent outputs.
Exercise a non-first plane, a different plane in the same allocation and an
unrelated buffer. Mere overlap is insufficient.

### Where the existing implementation already removes work

For fixed geometry, use the [prepared tuple executor](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/core/propagation.jl#L354)
and its ordered input multipliers. A prepared planar-to-planar (PTP)
transform took seven kernels at 256². A pair used thirteen, with a single
join replacing the middle unpack and pack. The prepared form keeps different
state and aliasing contracts from ordinary propagation. Retain those contracts.

The [eighth-order mask](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_8th_order_mask.jl#L177) already reduces
both extrema together and fuses normalization with application. The remaining
host dependency was an 8-byte result between two reduction kernels and the
application kernel. [Entrance normalization](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_define_entrance.jl#L18)
read back 4 bytes to validate power. For fixed pupils or masks, prepare and
reuse validated device data outside replay. For changing inputs, retain the
public error on invalid power. A device-only reduction for a changing mask
needs separate measurement and capture tests.

## Julia simplifications

* **GPU-07 · High confidence, maintainability.** The first four FFT methods in
  [WTS](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_wts.jl#L2) and [STW](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_stw.jl#L2) are identical
  apart from their names. Share one signed FFT step with a separate post-FFT
  policy for GPU-05. Share [PTP's GPU sequence](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_ptp.jl#L36) too,
  keeping the vendor plan invocation behind a small method. Retain the CPU
  padded FFT policy, separate geometry transitions and public files. Keep
  cuFFT plan types and device-specific tuning in the CUDA extension.
* **GPU-08 · High confidence, maintainability.** The two extensions repeat
  [seven nonempty-grid checks](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/ext/ProperCUDAExt.jl#L113) and the two phase
  predicates. Give supported GPU backends common defaults with explicit
  overrides. Resolve grid and coordinate-grid interpolation through one
  [execution-style selector](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_cubic_conv.jl#L41). Preserve CPU
  thresholds, thread policy, custom interpolation styles and rejection of
  mixed backends. Removing Julia methods alone has no demonstrated time saving.
* **GPU-09 · Confirmed test gap.** The production [sinc zoom](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/prop_szoom.jl#L137)
  fills both tables together. The routing suite checks the standalone
  [single-table kernel](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/src/core/ka_kernels.jl#L902) instead. Test the
  paired entry point directly with the same exact assertions. The old
  square-only apply kernel at line 981 and rectangle kernel at line 676
  have no in-tree launch sites. The current wrappers use the rectangular
  and full-grid implementations. Retire unused private paths after checking
  downstream use. This reduces maintenance and test drift.

## Measurement and validation limits

* CUDA reference was an RTX 3080, SM 8.6, driver 620.70.06, runtime 13.4,
  Julia 1.13.4, CUDA.jl and cuFFT.jl 6.4.2, KernelAbstractions 0.9.45 and
  AcceleratedKernels 0.4.3. One Julia thread and one task stream were used.
  CUDA.jl CUPTI traces counted device work separately from timing. The
  shifted map and scaled phase kernels used 16 × 16 workgroups.
* Timings are warmed wall-clock medians including stream synchronization
  after each call. Map variants used 201 interleaved samples each. STW
  used 200 alternating samples each. Inputs were restored per call.
  Compilation, plan creation and graph setup were excluded. This was a shared
  workstation with dynamic clocks. No tail-latency, production HIL or
  cross-device speed claim follows.
* CUDA routing passed 227/227 and complex scratch alias checks passed 15/15.
  The map prototype passed 24/24 checks on each device with scalar indexing
  disabled. AMDGPU 2.9.2 on gfx1030 with Julia 1.12.7, KernelAbstractions
  0.10.1 and AcceleratedKernels 0.5.11 passed 203/203 optional device
  assertions and 15/15 alias checks. STW timing and fusion were CUDA-only.
* The AMD environment's full routing file had 234 passes and **three CPU
  failures** at [lines 924, 939 and 940](https://github.com/DarrylGamroth/Proper.jl/blob/751164245c157f74d0d8170c16d549e05acc62d4/test/test_r2_trait_routing.jl#L923).
  With no GPU package loaded, the POCL single-table calculation differed
  from the loop by at most 5.96 × 10⁻⁸ on Julia 1.12.7 and 1.13.4. The paired
  production kernel matched exactly on both 128 × 128 and 120 × 96 cases.
  The cause of single-table rounding remains open. No tolerance was changed.
  Full package and Python parity suites were outside this focused review.

Local experimental drivers and logs are in the ignored directory
`build/gpu-dispatch-review-7511642/` of the original checkout. Run the drivers
from the root of a clean checkout of the reviewed revision with its pinned
`test/cuda` environment instantiated. Pass the driver's absolute path to
`julia +1.13 --startup-file=no --project=test/cuda`. Use `record.jl` for
the map comparison, `optical.jl` for STW, `multi.jl` for the plane copy and
`extra.jl` for transfers. The raw profiler tables in `record.log` include
an 8-byte setup upload before the first profiler synchronization, excluded
from the counts above. `guard.jl cuda` compares the map kernels before and
after changing captured buffers. `views.jl cuda` probes wrapper behavior.
