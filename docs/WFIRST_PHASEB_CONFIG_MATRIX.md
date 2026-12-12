# WFIRST Phase B Config Matrix

Representative configuration-matrix coverage for the Julia reference port and the Python parity harness.

| Area | Axis | Permutations | Evidence | Status | Notes |
| --- | --- | --- | --- | --- | --- |
| Coronagraph family | `cor_type` | `hlc`, `hlc_erkin`, `spc-spec_short`, `spc-spec_long`, `spc-ifs_short`, `spc-ifs_long`, `spc-wide`, `none` | `scripts/verify_wfirst_phaseb_matrix.sh` | Covered | `hlc_erkin` is validated on a documented public-data compatibility alias derived from `hlc_20190210b`, not the unavailable original private `hlc_20190206_v3` tree. |
| Model size | prescription path | `compact`, `full` | `scripts/verify_wfirst_phaseb_matrix.sh` | Covered | Matrix includes both compact and full runs for HLC and SPC. |
| Source offset | source tilt | zero, nonzero lambda-D | `compact_hlc_source_offset`, `full_hlc_source_offset` | Covered | HLC source-offset parity now matches at machine precision on both compact and full rows. |
| Source offset conversion | mas to `lambda/D` | zero, nonzero mas | `test/test_wfirst_phaseb_reference.jl` | Covered | Helper-level coverage; not yet a separate Python-vs-Julia parity row. |
| Polarization | `polaxis` | `0`, `10` | `full_hlc_polaxis_10` | Covered | Full HLC polarization-aberration row now matches the Python baseline at machine precision. |
| Zernikes | `zindex`, `zval_m` | default, nonzero coefficients | `full_hlc_zernike` | Covered | Full HLC injected-Zernike row now matches the Python baseline at machine precision. |
| HLC field stop | `use_field_stop` | `1`, `0` | `full_hlc`, `full_hlc_no_field_stop` | Covered | Full HLC path only. |
| SPC pupil mask | `use_pupil_mask` | `1`, `0` | `full_spc_spec_long`, `full_spc_spec_long_no_pupil_mask` | Covered | Spec-long branch only. |
| Coronagraph bypass | `use_fpm` / `none` | normal coronagraph, bypassed optics | `full_none` | Covered | `full_none` exercises the pupil-only path. |
| Error maps | `use_errors` | `0`, `1` | `full_hlc_errors`, `full_spc_spec_long_errors` | Covered | Error-enabled parity now runs on the shared public-data compatibility root, with Julia applying WFIRST error maps in the same Python-order convention as the executable baseline. |
| DMs | `use_dm1`, `use_dm2`, explicit maps | off, on with supplied maps | `compact_hlc_dm_pair`, `full_hlc_dm_pair` | Covered | The corrected tilted-DM coordinate-grid path matches the native Python reference at machine precision; the former `4.13e-3` discrepancy is now a hard regression failure. |
| SPC family variants | SPC branch | `spc-spec_short`, `spc-spec_long`, `spc-ifs_short`, `spc-ifs_long`, `spc-wide` | `scripts/verify_wfirst_phaseb_matrix.sh` | Covered | Current public-data matrix validates both spec and IFS aliases. |
| HLC variant | `hlc_erkin` | default, alt HLC branch | `compact_hlc_erkin`, `full_hlc_erkin` | Covered | Validated on the shared public-data compatibility root synthesized from `hlc_20190210b` into the legacy `hlc_20190206_v3` layout expected by the Python baseline. |

## Implementation Note

The WFIRST reference port reads Phase B FITS assets in Python array order inside
the standalone `WFIRSTPhaseBProper` reference-model module instead of using raw FITSIO axis order directly. This is an
internal compatibility detail needed to keep Julia field placement and parity
metrics aligned with the Python executable baseline.

## CUDA graph execution

Use the repository root, the `test/cuda` environment and the same Phase B
assets as the CPU matrix. Set `WFIRST_PHASEB_DATA_ROOT` before including the
reference module if the assets are outside the default cache.

```julia
using CUDA, Proper
include("reference_models/wfirst_phaseb_proper/__init__.jl")
using .WFIRSTPhaseBProper

CUDA.allowscalar(false)
case = phaseb_case_definitions()["full_spc_spec_long"]
path = prepare_phaseb_device(CUDA.CuMatrix{ComplexF64}, case, 2)
output, sampling_m = run_phaseb_device!(path)
graph = prepare_cuda_graph(run_phaseb_device!, path; warmup=1)

fill!(path.entrance_multiplier, 0.8 + 0.3im)
launch_cuda_graph!(graph)
intensity = abs2.(output)  # consumed on the same stream
```

The index selects one wavelength. Preparation reads the fixed optics,
normalizes the entrance on the host, uploads the prepared samples and
warms the device plans. Update the complex FFT-order multiplier in place.
Unity restores the original field. The multiplier acts after normalization,
so its amplitude changes throughput. Each launch overwrites `path.output`.
Synchronize before accessing results from another stream or the host.

Use separate paths for different wavelengths, optical settings, DM commands,
grids or concurrent executions. Stage timers are unavailable during device
preparation. The existing `prepare_phaseb_models` and `run_phaseb_case` keep
their CPU behavior. The CUDA path uses the same full and compact prescriptions.

The CUDA suite includes synthetic pupil and shaped-pupil matrix Fourier
transform tests. With the FITS data present, compare real cases at every
wavelength against the CPU path. Select a comma-separated list or `all`.

```bash
PROPER_WFIRST_CUDA_CASES=compact_hlc,full_spc_spec_long \
  julia --project=test/cuda test/test_wfirst_device.jl
```

## Standard Verification

Run the representative parity matrix without timing loops:

```bash
JULIA_NUM_THREADS=4 ./scripts/verify_wfirst_phaseb_matrix.sh
```

The comparison exits nonzero if a requested case is missing, non-finite, or
exceeds relative L2 `1e-10`, maximum absolute error `1e-12`, or sampling error
`1e-15`. The JSON report records each threshold, failure, and pass result.

Run the full WFIRST CPU benchmark with timings:

```bash
JULIA_NUM_THREADS=4 ./scripts/benchmark_wfirst_phaseb_cpu.sh
```

Select a subset or parity-only mode directly:

```bash
JULIA_NUM_THREADS=4 ./scripts/benchmark_wfirst_phaseb_cpu.sh \
  --cases compact_hlc,compact_hlc_source_offset,full_none \
  --parity-only
```
