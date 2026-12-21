# Compatibility Decisions

This log records decisions when Python 3.3.4, MATLAB 3.3.1, and manual intent diverge.

## D-0001: Reference Implementation and Parity Baseline
- Date: 2026-03-04
- Status: Accepted
- Context:
  - MATLAB 3.3.1 appears closer to intent in some routines, but is not executable in this environment.
  - Python 3.3.4 is executable and can be used for automated numeric comparisons.
- Decision:
  - Use Python 3.3.4 as the primary executable baseline for parity/regression tests.
  - Use MATLAB 3.3.1 and the PROPER manual as semantic references to identify likely translation defects and intended behavior.
- Consequences:
  - Automated golden-data generation and CI parity checks run against Python outputs.
  - Divergences from Python must be documented in this file with justification and tests.
  - Behavior changes are tracked by decisions/tests rather than runtime compatibility mode flags.

## D-0002: FITS Library Selection
- Date: 2026-03-04
- Status: Accepted
- Context:
  - The port requires robust FITS read/write support for maps, headers, and parity artifacts.
  - A concrete library choice avoids interface churn during implementation.
- Decision:
  - Use `FITSIO.jl` (https://github.com/JuliaAstro/FITSIO.jl) for FITS file handling in Julia.
- Consequences:
  - `FITSIO.jl` is treated as a required dependency for FITS-related modules (`prop_fits_read`, `prop_fits_write`, `prop_writemap`, `prop_readmap`, error-map workflows).
  - Any alternate FITS backend would require a new compatibility decision and migration plan.

## D-0003: Default Plotting Package
- Date: 2026-03-04
- Status: Accepted
- Context:
  - Ported examples and demos need a consistent default plotting interface.
  - A single default avoids fragmented plotting code across examples.
- Decision:
  - Use `Plots.jl` as the default plotting package for PROPER Julia examples/demos.
- Consequences:
  - Example ports should target `Plots.jl` APIs by default.
  - Alternate plotting stacks (e.g., Makie/PyPlot) are optional and out of
    default scope unless explicitly requested.
  - Plotting remains an example/application concern rather than a core runtime
    dependency or exported `Proper` API.
  - Public propagation results remain arrays plus sampling and can be passed
    directly to the caller's plotting stack.

## D-0004: Package and Module Naming
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Canonical package/module name is `Proper` (idiomatic Julia).
  - Preserve PROPER familiarity by keeping `prop_*` function names unchanged.
  - Provide a lightweight compatibility alias path for `proper` naming where practical.

## D-0005: Public API Compatibility Surface
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Keep public routine names as `prop_*` for familiarity.
  - Accept uppercase compatibility keywords and idiomatic lowercase keyword aliases.
  - Preserve Python return conventions for key entry points (`prop_run`, `prop_end`, `prop_run_multi`), while using concrete Julia types.

## D-0006: Default Compatibility Mode
- Date: 2026-03-04
- Status: Superseded by D-0035
- Decision:
  - Historical: default mode `:python334`, optional `:corrected`.
  - Current: runtime compatibility modes removed; use patched baseline parity policy (D-0035).

## D-0007: Numerical Convention Contract
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Match Python 3.3.4 normalization and centering behavior.
  - Freeze coordinate/pixel-center conventions per PROPER behavior and test them explicitly (even/odd sizes).
  - Expose all numerically meaningful deviations via explicit decisions and tests.

## D-0008: GPU Scope for Phase 1
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - GPU-ready in Phase 1: core field algebra and FFT-based propagation kernels.
  - CPU-first in early phases: FITS I/O, complex interpolation/rotation/DM fitting paths.
  - Enforce `CUDA.allowscalar(false)` in GPU tests.

## D-0009: Backend Traits and Interfaces
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Define trait-dispatched backends for FFT, interpolation/resampling, and RNG.
  - Keep map I/O on `FITSIO.jl` with explicit host/device adaptation boundaries.
  - Require stable internal interfaces before heavy kernel porting begins.

## D-0010: Golden Data Workflow
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Generate baselines from Python 3.3.4 using reproducible scripts.
  - Store compact baseline artifacts + provenance metadata under `test/parity/`.
  - Keep full-size optional artifacts out of the default git path unless explicitly approved.

## D-0011: RNG Determinism Policy
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Library runtime default remains non-deterministic (familiar behavior).
  - Tests/parity runs must use explicit seeds.
  - For cross-backend parity, generate random phases deterministically on CPU and transfer when needed.

## D-0012: `prop_run_multi` Execution Semantics
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - CPU runs use shared-memory threading (Julia `Threads`) when their run
    contexts and workspaces are independent.
  - Accelerator and unknown backends use ordered serial host submission by
    default. Device kernels remain asynchronous where supported, but multiple
    Julia tasks do not concurrently submit whole prescriptions to one device.
  - Optional distributed execution may be added behind explicit keyword.
  - Output ordering must match input ordering deterministically.

## D-0013: Performance Targets
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Core elementwise operations (`prop_add_phase`, `prop_multiply`, `prop_divide`) should be allocation-free in steady state.
  - Propagation kernels should use preallocated workspace in benchmark paths.
  - Initial acceptance target: no worse than 1.5x Python baseline on CPU for representative workloads, then optimize downward.

## D-0014: CI and Support Matrix
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - D-0084 raises the original Julia 1.10 minimum to Julia 1.13.
  - Required CI: Linux CPU (parity + unit).
  - Optional CI: additional Julia version, macOS smoke, nightly GPU parity job.
  - Amendment (2026-07-14): CUDA integration targets CUDA.jl 6; CUDA.jl 5 is
    no longer in the supported compatibility range.
  - Amendment (2026-07-16): Dependabot checks all maintained Julia environments
    and GitHub Actions weekly; ordinary updates remain subject to the existing
    CI, parity, and validation gates. Julia update pull requests remain
    ungrouped until its community-maintained Dependabot updater supports grouped
    full-unlock resolution. Local and unregistered pinned dependencies are
    excluded from automated updates, along with standard libraries whose
    versions are owned by the Julia runtime.

## D-0015: Legal and Fixture Policy
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Keep source licensing files and attribution intact.
  - Commit only fixtures/artifacts that are legally redistributable and size-appropriate.
  - Keep large/generated parity products outside default repository history unless explicitly approved.

## D-0016: Scope for MATLAB-Only Utilities
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Implement `prop_hex_aperture` and `prop_version` for user familiarity.
  - Treat MATLAB internals (`propcommon`, `prop_free_threads`) as non-portable implementation details.
  - Treat plotting helpers (`figarray`, `figplace`) as out-of-core optional examples.

## D-0017: `compat_mode` Evaluation Policy
- Date: 2026-03-04
- Status: Superseded by D-0035
- Context:
  - Repeated `compat_mode` branching inside inner loops adds overhead and increases behavioral complexity.
  - Mode decisions should be deterministic and easy to audit.
- Decision:
  - Historical: accepted mode exactly once in constructor and passed typed policy internally.
  - Current: compatibility modes removed; no mode dispatch remains.
- Consequences:
  - Public `prop_*` APIs and context constructors have no compatibility-mode parameters.
  - Behavior differences are represented by explicit code paths and decision-log entries.

## D-0018: API Layering With Mutating Kernels
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Keep user-facing `prop_*` routines for familiarity.
  - Implement performance-critical internals as mutating `*_!` kernels.
  - Use `prop_*` wrappers for argument normalization and contract checks.

## D-0019: Typed Run Context
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Introduce a typed run context carrying backend traits, RNG, and workspace handles.
  - Pass context explicitly through call chains instead of using module-global state.

## D-0020: One-Time Option Normalization
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Parse/normalize compatibility keywords and PASSVALUE inputs once at API boundary.
  - Convert dynamic containers to typed option structs or `NamedTuple`s before hot-path execution.

## D-0021: Preallocated Workspace Policy
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Use reusable workspace buffers for propagation and interpolation routines.
  - Avoid per-call temporary allocations in steady-state workloads.

## D-0022: FFT Plan Caching Policy
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Use cached FFT plans (CPU/GPU) via backend traits.
  - Do not build FFT plans inside inner loops.

## D-0023: Type-Stable Core Structs
- Date: 2026-03-04
- Status: Accepted
- Context:
  - High-frequency propagation kernels are sensitive to inference loss.
  - Type instability causes allocations and hidden dynamic dispatch.
- Decision:
  - Core structs use concrete/parametric fields only.
  - Avoid abstractly typed fields in hot-path state containers.
  - Avoid `Any`-typed intermediates in hot-path kernels.
- Consequences:
  - New hot-path code must include type-stability validation in tests/bench checks.
  - Abstract field usage requires explicit justification and should remain out of inner loops.

## D-0024: Optional Input Representation
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Accept legacy dynamic input forms for compatibility.
  - Normalize to typed options / `NamedTuple` once, then dispatch on typed values.

## D-0025: RNG Injection Policy
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Support explicit RNG injection through context/options.
  - Keep runtime default non-deterministic, but require seeded RNG for tests/parity.

## D-0026: Backend-Agnostic First, Specialize By Profiling
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Implement backend-agnostic `AbstractArray` paths first.
  - Add backend-specialized methods only where profiling shows measurable need.

## D-0027: Internal Namespace Organization
- Date: 2026-03-04
- Status: Accepted
- Decision:
  - Keep one-to-one `src/prop_*.jl` compatibility files.
  - Place reusable internals in structured submodules (e.g., `src/core/`) and call them from compatibility files.

## D-0028: Dynamic Dispatch Minimization
- Date: 2026-03-04
- Status: Accepted
- Context:
  - Repeated runtime dispatch in tight loops harms throughput and predictability.
  - Dispatch is still useful at API boundaries and for coarse-grained backend selection.
- Decision:
  - Limit dynamic dispatch to API/adapter boundaries.
  - Inner-loop kernels should run on concretely inferred types and policy/trait-dispatched methods.
  - Mode/backend/options branching should be resolved before entering hot loops.
- Consequences:
  - Performance checks should include dispatch/inference inspection for hot kernels.
  - New features should prefer pre-resolved typed contexts over runtime symbol/dict branching.

## D-0029: Benchmark Methodology And TTFx Policy
- Date: 2026-03-04
- Status: Accepted
- Context:
  - We need fair Python-vs-Julia runtime comparisons and actionable optimization data.
  - Julia compilation latency (TTFx) can dominate first-run timings and obscure steady-state performance.
- Decision:
  - Primary performance comparisons use steady-state timings and explicitly exclude Julia TTFx.
  - Julia benchmarks must run after warmup/compilation and in a persistent process.
  - Track TTFx separately as an independent metric for startup/precompile work.
  - Use benchmark results to drive precompile statements/workloads.
  - Do not require `PrecompileTools.jl` by default; rely on modern Julia startup behavior unless TTFx data indicates targeted precompile directives are needed.
- Consequences:
  - Benchmark reports include two sections:
    - steady-state throughput/latency (Python vs Julia)
    - Julia cold-start/TTFx diagnostics (not mixed into steady-state comparison)
  - Precompile improvements are evaluated against the separate TTFx metric.

## D-0030: Final Parity Goal Definition
- Date: 2026-03-04
- Status: Superseded-in-part by D-0031
- Context:
  - Exact bit-level Python equivalence is not required when differences are numerically negligible in deep-null regions.
  - MATLAB 3.3.1 is a useful style/semantic reference even though runtime comparison is unavailable in this environment.
- Decision:
  - Final target is:
    - algorithm structure semantically comparable to upstream PROPER behavior,
    - numerical behavior physics-equivalent to Python 3.3.4 for executable parity workflows.
  - Parity acceptance must use both relative and absolute error criteria (not relative-only) for high-contrast/null outputs.
- Consequences:
  - Remaining parity closure focuses on physically meaningful agreement and documented threshold criteria.
  - MATLAB remains a semantic reference; Python remains the executable numeric baseline.
  - Implementation style guidance is defined by D-0031 (idiomatic Julia, not MATLAB style mirroring).

## D-0031: Implementation Style Clarification
- Date: 2026-03-04
- Status: Accepted
- Context:
  - The project should not target MATLAB coding style directly.
  - We still want algorithmic comparability with upstream implementations while preserving Julia quality.
- Decision:
  - Prefer idiomatic Julia implementation patterns (multiple dispatch, concrete types, traits, type-stable kernels).
  - Validate that algorithms are semantically similar to upstream PROPER implementations.
  - Keep parity target as physics-equivalent behavior to Python 3.3.4 (with documented absolute/relative acceptance criteria).
- Consequences:
  - MATLAB is treated as semantic reference material only, not a style template.
  - Code review criteria prioritize Julia idioms and performance constraints over direct stylistic mirroring.

## D-0032: Current Corrected-Mode Divergence Policy
- Date: 2026-03-04
- Status: Superseded by D-0035
- Context:
  - Historical policy before runtime compatibility mode removal.
- Decision:
  - Historical: `:corrected` tracked as behavior-equivalent to `:python334`.
- Consequences:
  - Replaced by single baseline policy in D-0035.

## D-0033: Semantic Hotspot Reconciliation Outcomes
- Date: 2026-03-04
- Status: Accepted
- Context:
  - Final parity closure requires explicit reconciliation of known Python translation defects using MATLAB/manual semantics where justified.
- Decision:
  - `prop_resamplemap`: keep independent `xshift`/`yshift` semantics.
  - `prop_end`: keep integer-safe centered extraction semantics (do not preserve Python float-slice defect).
  - `prop_state`: restore full wavefront state fields in-place (do not preserve Python local-rebind defect).
  - `prop_psd_errormap`: keep explicit Julia FFT path without backend-toggle side effects; retain documented parity quirks only where needed for executable parity.
- Consequences:
  - Reconciled behaviors are test-covered in `test/test_phase9_semantic_reconciliation.jl`.
  - Future changes to these hotspots require decision-log updates and parity evidence.

## D-0034: Parity Baseline Patch For `prop_resamplemap`
- Date: 2026-03-04
- Status: Accepted
- Context:
  - Python 3.3.4 source included a `prop_resamplemap` Y-shift defect (`y += yc - xshift/pixscale`) that disagreed with MATLAB and intended semantics.
  - Project direction is to match upstream behavior after applying this known fix, not preserve the historical defect.
- Decision:
  - Patch the local Python parity baseline to use `y += yc - yshift/pixscale`.
  - Regenerate parity artifacts from the patched baseline and treat that output as canonical executable reference in this repository.
  - Keep Julia `prop_resamplemap` on independent `xshift`/`yshift` semantics.
- Consequences:
  - Removes ambiguity around preserving the historical Y-shift coupling defect.
  - Parity comparisons stay executable and reproducible while aligned with intended semantics.

## D-0035: Remove Runtime Compatibility Modes
- Date: 2026-03-04
- Status: Accepted
- Context:
  - `compat_mode` no longer provided real behavioral coverage and added maintenance/documentation overhead.
  - Project direction is to keep one executable baseline and track intentional divergences explicitly.
- Decision:
  - Remove runtime `compat_mode` support from context/config/public APIs.
  - Remove compatibility policy types and mode-based dispatch plumbing.
  - Keep parity anchored to the patched Python 3.3.4 executable baseline.
- Consequences:
  - Supersedes D-0006, D-0017, and D-0032.
  - Future behavior changes require decision-log entries + tests instead of mode branches.

## D-0036: `prop_dm`/`prop_cubic_conv` Indexing Reconciliation (MATLAB/Python)
- Date: 2026-03-04
- Status: Accepted
- Context:
  - `prop_dm` was materially diverging in DM-corrected coronagraph behavior despite passing coarse parity summaries.
  - MATLAB reference (`prop_dm.m`) uses 1-based interpolation coordinates (`xc_inf = floor(nx/2)+1`, actuator grid origins with `+1` index offsets).
  - Python translation maps those coordinates into 0-based cubic-convolution coordinates.
- Decision:
  - Align `libcconv` with upstream `cubic_conv_c.c` semantics (rounding, support window, edge clamping).
  - In Julia `prop_dm`, keep interpolation-coordinate math in upstream 0-based space while converting only array indexing operations to 1-based.
  - Apply DM phase using transposed internal map layout to match current wavefront-array orientation in this codebase.
- Consequences:
  - `run_coronagraph_dm` with deterministic map input now matches Python 3.3.4 executable outputs for no-error, error-only, and DM-corrected cases.
  - Added regression coverage to prevent reintroduction of DM correction divergence.

## D-0037: WFIRST SPC Public-Data Compatibility Mapping
- Date: 2026-03-14
- Status: Accepted
- Context:
  - The executable Python WFIRST Phase B baseline in `../proper-models/wfirst_cgi/models_phaseb/python` expects legacy SPC data directories (`spc_20190130`, `spc_20181220`) that are not present in this checkout.
  - The public Roman preflight archive used by this repository contains redistributable SPC assets, but under newer 2020 directory/file names.
- Decision:
  - The local compatibility-data builder may alias public Roman SPC assets into the legacy Phase B compatibility layout used by the Python baseline.
  - Python-vs-Julia WFIRST SPC comparison harnesses in this repository compare both implementations against the same aliased compatibility root rather than the unavailable original private SPC data tree.
- Consequences:
  - SPC comparison runs remain executable and reproducible in this repository.
  - These SPC harnesses validate Julia-vs-Python parity on the shared public-data compatibility root, not historical bitwise equivalence to the unavailable original SPC datasets.

## D-0038: MATLAB As Column-Major Semantic Reference
- Date: 2026-03-16
- Status: Accepted
- Context:
  - Python 3.3.4 remains the executable parity baseline, but several recent WFIRST parity defects were caused by array-order and centering assumptions rather than optical-model logic.
  - Julia and MATLAB are both column-major, while the executable Python baseline is row-major/NumPy-oriented.
  - The repository contains both the core MATLAB PROPER reference in `../proper_v3.3.1_matlab` and the WFIRST MATLAB reference tree alongside the Python WFIRST model.
- Decision:
  - Keep Python 3.3.4 as the only executable baseline for automated parity and golden-data generation.
  - When debugging centering, transpose, cropping, indexing, or other array-order-sensitive behavior, explicitly consult the MATLAB implementations as the semantic reference for column-major correctness:
    - core PROPER: `../proper_v3.3.1_matlab`
    - WFIRST model: `../proper-models/wfirst_cgi/models_phaseb/matlab`
  - Use MATLAB selectively as a tie-breaker for semantics, not as a second runtime parity target.
- Consequences:
  - Future array-order-sensitive bugs should be evaluated against both the Python executable baseline and the MATLAB column-major reference before changing core semantics.
  - Python-order accommodations should remain local to compatibility layers or model-specific loaders unless a core PROPER routine is shown to be semantically wrong.

## D-0039: `prop_rotate` Follows Python Cubic-Interpolation Coordinates
- Date: 2026-03-16
- Status: Superseded by D-0040
- Context:
  - MATLAB `prop_rotate` delegates to `interp2` with the default one-based image-coordinate convention and centers at `fix(nx/2)+1`, `fix(ny/2)+1`.
  - The executable Python 3.3.4 baseline uses `prop_cubic_conv`, which in turn uses the upstream `cubic_conv_c.c` zero-based coordinate convention. That makes the cubic `prop_rotate` path semantically different from MATLAB on small synthetic arrays even at `theta = 0`.
  - Julia `prop_resamplemap` already matches the MATLAB source formulation, but `prop_rotate` must choose one executable convention.
- Decision:
  - Keep `prop_rotate` aligned with the executable Python baseline for both CPU and KA cubic/linear rotate kernels.
  - Document the MATLAB difference explicitly instead of trying to force both behaviors through one implementation.
  - Continue to use MATLAB as the semantic reference for column-major-sensitive routines, but not when that would break the accepted executable Python baseline without a broader compatibility decision.
- Consequences:
  - `prop_rotate` regression tests should encode the Python baseline behavior, not MATLAB `interp2` identity expectations on tiny arrays.
  - `prop_resamplemap` remains a separate MATLAB-aligned path and should not be conflated with `prop_rotate` coordinate semantics.

## D-0040: `prop_rotate` Follows MATLAB Semantics
- Date: 2026-03-16
- Status: Accepted
- Context:
  - Julia, MATLAB, and IDL are column-major, while the executable Python baseline is row-major.
  - The previous `prop_rotate` implementation mixed MATLAB-style centers with Python-style cubic-convolution sampling, which was internally inconsistent and did not cleanly match either upstream.
  - For array-order-sensitive core semantics, the project now prefers the MATLAB/IDL interpretation unless there is a stronger accepted compatibility reason not to.
- Decision:
  - `prop_rotate` follows the MATLAB `prop_rotate.m` interface and linear-path semantics:
    - default interpolation method is `linear`
    - default centers remain `fix(nx/2)+1`, `fix(ny/2)+1`
    - `MISSING` / `EXTR` controls the extrapolated fill value
    - out-of-bounds samples are not edge-clamped on the linear rotate path
  - The explicit cubic rotate path remains available and uses the upstream PROPER cubic-convolution kernel with an explicit conversion from MATLAB/Julia 1-based rotate coordinates to the kernel's 0-based coordinate space.
- Consequences:
  - `prop_rotate(a, 0)` is again an identity transform for ordinary matrices under the default settings.
  - Existing callers that relied on the previous implicit cubic default must request `METH="cubic"` or `CUBIC=true` explicitly.
  - Python executable parity is no longer the deciding baseline for the default `prop_rotate` path; MATLAB semantics are.
  - The cubic branch is now a coherent column-major translation of the upstream PROPER cubic kernel, but it is still not separately validated against executable MATLAB `interp2(..., 'cubic')`.

## D-0041: WFIRST Error-Map Public-Data Compatibility Uses Local Python-Order Loading
- Date: 2026-03-16
- Status: Accepted
- Context:
  - The executable Python WFIRST Phase B baseline applies optical error maps from legacy `wfirst_phaseb_*` FITS filenames under `data_phaseb/maps/`.
  - The public Roman preflight archive used in this repository contains redistributable error maps, but under newer `roman_phasec_*` names.
  - The first direct Julia `use_errors=1` port using that shared public-data root diverged materially while the no-error rows were already matching, which isolated the issue to error-map data interpretation rather than general branch logic.
- Decision:
  - Extend the local compatibility-data builder to alias the newer public Roman error-map FITS files into the legacy `wfirst_phaseb_*` names expected by the Python baseline.
  - Keep the array-order accommodation local to the WFIRST reference model: its error-map application path reads those FITS maps in Python order before resampling/applying them.
  - Do not change core `prop_errormap` semantics based on this WFIRST-specific parity issue alone.
- Consequences:
  - Representative `use_errors=1` HLC and SPC rows now match the executable Python baseline on the shared public-data compatibility root at the same numerical-fidelity scale as the rest of the WFIRST matrix.
  - The repository remains explicit that this is parity against the executable Python baseline on shared public data, not historical bitwise equivalence to the unavailable original private error-map tree.
  - Any future core `prop_errormap` semantic change still requires core PROPER evidence and should not be inferred from WFIRST alone.

## D-0042: WFIRST `hlc_erkin` Uses A Public-Data Compatibility Alias
- Date: 2026-03-16
- Status: Accepted
- Context:
  - The executable Python WFIRST Phase B baseline includes an `hlc_erkin` branch that expects a private legacy asset tree under `hlc_20190206_v3/` with `dsn17d_run2_pup310_fpm2048_*` filenames.
  - That original private dataset is not available in this repository, so direct historical parity against the original `hlc_erkin` files is not possible here.
  - The same repository already uses explicit public-data compatibility mappings for SPC and WFIRST error-map validation when the original private trees are unavailable.
- Decision:
  - Extend the local compatibility-data builder to synthesize the legacy `hlc_20190206_v3/` layout expected by the Python baseline from the nearest public HLC asset family available in the Roman preflight archive, `hlc_20190210b`.
  - Validate Julia-vs-Python `hlc_erkin` parity against that shared public-data compatibility root rather than the unavailable original private `hlc_20190206_v3` dataset.
  - Document this explicitly as a feature-parity and numeric-fidelity result on the shared alias, not as a claim of bitwise recovery of the private historical asset set.
- Consequences:
  - `compact_hlc_erkin` and `full_hlc_erkin` are executable and numerically matched in this repository using the same public-data compatibility root for both Python and Julia.
  - The WFIRST configuration matrix can mark `hlc_erkin` as covered for this repository's shared public-data baseline.
  - Future availability of the original private `hlc_20190206_v3` tree would justify a separate historical-parity check, but it is not required for the current public, reproducible validation surface.

## D-0043: `prop_szoom`/`prop_pixellate` Follow MATLAB Core Semantics
- Date: 2026-03-16
- Status: Accepted
- Context:
  - The current Julia `prop_szoom` implementation used a ceil/floor rounding rule inherited from the Python pure fallback, while the MATLAB reference and upstream `prop_szoom_c.c` both use nearest-integer rounding.
  - The current Julia `prop_pixellate` surface was only an integer box-downsampling helper, not the upstream PROPER PSF-integration API defined by MATLAB and Python (`prop_pixellate(image, sampling_in, sampling_out, n_out)`).
  - Julia is column-major like MATLAB/IDL, and this audit is explicitly using MATLAB as the semantic reference for core array operations unless there is a stronger accepted reason not to.
- Decision:
  - Change `prop_szoom` to use the MATLAB/C nearest-integer rounding rule.
  - Change `prop_magnify` default output sizing to use `fix` semantics for positive magnifications.
  - Add the real upstream `prop_pixellate(image, sampling_in, sampling_out, n_out=0)` overload.
  - Demote the simple integer-factor pixellation helper to an internal-only helper for tests/benchmarks instead of keeping it as a public `prop_pixellate` overload.
- Consequences:
  - Core magnification and detector-pixel integration paths now match the MATLAB formulas more closely.
  - The public `prop_pixellate` surface now matches upstream semantics instead of exposing an extra non-upstream overload.
  - The old integer-factor helper remains available only as an internal benchmark/test utility.
  - Future parity/debug work for magnification and detector-integration behavior should treat the MATLAB formulas as the semantic source unless a later accepted decision says otherwise.

## D-0044: `prop_errormap` Follows Upstream Mirror-Surface And Rotate Semantics
- Date: 2026-03-16
- Status: Accepted
- Context:
  - MATLAB and Python both apply mirror-surface maps as `exp(-4πi map / λ)`, reflecting the sign convention for reflected optical path delay.
  - MATLAB and Python both rotate error maps through the explicit cubic interpolation path after centering the map.
  - Julia had drifted on both points:
    - mirror-surface maps were applied with the wrong sign in `prop_errormap` and `prop_psd_errormap`
    - rotated error maps were using the new default linear `prop_rotate` path instead of explicit cubic semantics
- Decision:
  - Apply mirror-surface phase with negative sign in both `prop_errormap` and `prop_psd_errormap`.
  - Make the `ROTATEMAP` path in `prop_errormap` call `prop_rotate(...; METH=\"cubic\", MISSING=0.0)` explicitly.
- Consequences:
  - Core error-map application is again aligned with upstream PROPER semantics.
  - The project can keep the MATLAB-aligned default `prop_rotate` behavior while still preserving upstream `prop_errormap` behavior through an explicit cubic call.

## D-0045: `prop_8th_order_mask` Uses MATLAB Center Coordinates
- Date: 2026-03-16
- Status: Accepted
- Context:
  - MATLAB defines the 8th-order mask coordinate axes with `([1:n] - (fix(n/2)+1)) * dxld`.
  - The Julia implementation had used `(0:n-1) - n/2`, which matches the even-grid case but drifts on odd grids.
  - This routine is column-major core optics code, so MATLAB is the right semantic reference here.
- Decision:
  - Generate `prop_8th_order_mask` axes using the MATLAB center convention `fix(n/2)+1` for both linear and radial variants.
- Consequences:
  - Odd-grid 8th-order masks now match MATLAB semantics.
  - Existing even-grid results remain unchanged.

## D-0046: `prop_writemap` Header Centers Use PROPER/MATLAB Coordinates
- Date: 2026-03-16
- Status: Accepted
- Context:
  - `prop_writemap` writes `XC_PIX` / `YC_PIX` metadata that users may inspect or feed to external PROPER tooling.
  - MATLAB writes these center coordinates as `floor(n/2)+1`, while the Julia implementation was writing `n÷2`.
  - The difference is visible on odd and non-square maps and is user-facing metadata, not an internal interpolation detail.
- Decision:
  - Write `XC_PIX` and `YC_PIX` using the PROPER/MATLAB convention `floor(n/2)+1`.
- Consequences:
  - FITS maps written by Julia now expose center metadata consistent with PROPER/MATLAB expectations.
  - This does not change the accepted internal `prop_resamplemap` coordinate contract; it only fixes exported metadata.

## D-0047: `prop_fit_dm` Uses MATLAB `conv2(..., "same")` Semantics
- Date: 2026-03-16
- Status: Accepted
- Context:
  - `prop_fit_dm` is a core DM-fitting helper used by `prop_dm`.
  - MATLAB implements it with `conv2(dmzc, infk, "same")`, which is zero-padded outside the array bounds.
  - Julia had drifted to a reflect-boundary convolution, which is neither the MATLAB semantics nor an accepted compatibility decision.
  - The direct Julia-only helper `prop_dm(wf, dm_map; mirror=true)` should also follow the established mirror-surface phase sign already used in `prop_errormap` and `prop_psd_errormap`.
- Decision:
  - `prop_fit_dm` uses zero-padded same-size convolution semantics matching MATLAB `conv2(..., "same")`.
  - `prop_dm(wf, dm_map; mirror=true)` applies mirror-surface phase with negative reflection sign `-4π/λ`.
- Consequences:
  - DM fitting now follows the MATLAB-first core-semantics policy instead of the previous non-upstream reflect-edge behavior.
  - Existing callers that relied on reflect-edge fitting were relying on a Julia-only behavior and now follow PROPER semantics.
- Regression coverage:
  - `test/test_phase9_semantic_reconciliation.jl` checks `prop_fit_dm` against a direct MATLAB-style zero-padded reference implementation.
  - `test/test_phase2_core.jl` checks that the direct mirror helper applies negative reflection phase.

## D-0048: `prop_readmap` Keeps Executable-Baseline Center Coordinates
- Date: 2026-03-16
- Status: Accepted
- Context:
  - `prop_writemap` now writes FITS `XC_PIX` / `YC_PIX` metadata using PROPER/MATLAB `floor(n/2)+1`.
  - `prop_readmap` does not consume those header center coordinates; like the Python executable baseline, it derives default map centers from array size and passes them into `prop_resamplemap`.
  - The accepted `prop_resamplemap` contract is the executable-baseline contract used by `prop_cubic_conv`, not a MATLAB `interp2` one-based coordinate space.
  - Changing `prop_readmap` defaults to the FITS one-based metadata convention would silently change existing executable-baseline behavior in all map-reading callers.
- Decision:
  - Keep `prop_readmap` / `prop_resamplemap` center-coordinate semantics aligned with the executable baseline.
  - Keep the MATLAB-style FITS header metadata from `prop_writemap` as exported metadata only; it does not redefine the internal resampling coordinate contract.
- Consequences:
  - FITS metadata and internal readmap-center coordinates intentionally use different conventions.
  - This is awkward but traceable, and it matches the current precedence rule: Python executable baseline for behavior, MATLAB for semantics when there is a clear translation defect.
  - Future cleanup should only change this if the full map pipeline is migrated together under a new accepted decision.
- Regression coverage:
  - `test/test_phase9_semantic_reconciliation.jl` checks the default odd-grid `prop_readmap` result against the explicit executable-baseline coordinate formula and confirms it is not the same as a plain `ifftshift` roundtrip.
  - `test/test_phase2_core.jl` checks exact FITS read/write data roundtrips on non-square odd-sized maps.

## D-0049: Core FITS IO Uses External Image Orientation
- Date: 2026-03-16
- Status: Accepted
- Context:
  - The prior `prop_fits_read` / `prop_fits_write` behavior preserved Julia/FITSIO storage order rather than external image orientation.
  - As a result, a Julia-written `3x5` image was read by Astropy as shape `(5, 3)`, and a Python-written `(5, 3)` image arrived in Julia as `3x5`.
  - WFIRST and reporting code had accumulated local `permutedims(...)` workarounds purely to compensate for that core defect.
- Decision:
  - `prop_fits_read` and `prop_fits_write` reverse dimension order for arrays with `ndims > 1` so that Julia array shape matches external FITS readers and writers.
  - Remove local WFIRST/reporting workarounds that were only compensating for the old core behavior.
- Consequences:
  - Julia, Astropy, and MATLAB/IDL-style FITS users now see the same 2-D image orientation.
  - Existing Julia-only FITS roundtrips remain stable because the read and write paths changed together.
  - Model-local Python-order FITS adapters should only remain where they encode real model semantics, not FITSIO storage quirks.

## D-0050: `prop_magnify(...; QUICK=true)` Supports Non-Square Output Sizing
- Date: 2026-03-16
- Status: Accepted
- Context:
  - MATLAB `prop_magnify(..., 'quick')` explicitly supports non-square inputs and, when `size_out` is omitted, computes output height and width independently.
  - Julia had kept a square-only public result even on the `QUICK=true` path, which is a semantic drift from the MATLAB reference.
  - The default damped-sinc path still depends on `prop_szoom`, which remains square-only.
- Decision:
  - When `QUICK=true` and `size_out` is omitted, `prop_magnify` computes rectangular output sizes independently from input height and width.
  - This decision changes output sizing only. The interpolation-coordinate contract remains the accepted executable-baseline cubic-convolution contract.
  - The default non-QUICK path remains square-only until `prop_szoom` itself is generalized.
- Consequences:
  - Quick cubic magnification now matches MATLAB behavior on non-square arrays.
  - This decision established the first non-square magnify path before `prop_szoom` itself was generalized.

## D-0051: `prop_szoom` Supports MATLAB Non-Square Output Semantics
- Date: 2026-03-16
- Status: Accepted
- Context:
  - MATLAB `prop_szoom` accepts independent `nox` / `noy` output dimensions and supports non-square inputs and outputs.
  - Julia had remained square-only in both the public `prop_szoom` API and the default non-`QUICK` `prop_magnify` path.
  - This was a real remaining semantic gap after `D-0050`.
- Decision:
  - Generalize `prop_szoom!` and `prop_szoom` to support rectangular inputs and independent output dimensions.
  - Support MATLAB-style `NOX` / `NOY` keywords in the public wrapper.
  - Allow the default non-`QUICK` `prop_magnify` path to compute rectangular output sizes independently once it routes through the generalized `prop_szoom`.
- Consequences:
  - Core damped-sinc magnification now matches MATLAB behavior on non-square arrays instead of only on square inputs.
  - `prop_magnify(...; QUICK=false)` no longer needs a square-input restriction when `size_out` is omitted.
  - Backend kernels must preserve the same rectangular semantics as the loop reference path.

## D-0052: GPU-Visible Hot Paths Must Not Silently Fallback To Host Execution
- Date: 2026-03-17
- Status: Accepted
- Context:
  - Some public helpers were still executing on GPU-visible arrays by
    materializing `Matrix(...)` temporaries on the CPU and copying results back.
  - This affected interpolation/rotation helpers and implicit cross-backend
    extraction through `prop_end!`.
  - Silent host fallback hides the actual backend support boundary and produces
    misleading GPU benchmark numbers.
- Decision:
  - GPU-visible hot paths must either execute natively on the active backend or
    throw an explicit `ArgumentError`.
  - CPU-only generic fallback remains acceptable for CPU array layouts.
  - `prop_end!` requires output and wavefront field to use the same backend;
    callers perform host/device transfer explicitly when needed.
- Consequences:
  - Unsupported GPU combinations now fail loudly instead of paying hidden
    host-materialization costs.
  - The backend support matrix becomes more honest and easier to benchmark.
  - Callers that need CPU materialization from a GPU result must request it
    explicitly at the call site.

## D-0053: Remove Inert Compatibility-Only Helper Exports
- Date: 2026-03-19
- Status: Accepted
- Context:
  - The package preserves familiar PROPER `prop_*` names for real optical and
    execution entry points.
  - A small set of upstream-shaped helper names remained only as inert wrappers
    or constant-return stubs: `prop_execute_multi`, `prop_table`, `prop_fftw`,
    `prop_ffti`, `prop_use_fftw`, and `prop_use_ffti`.
  - Keeping those names in the public surface makes the API broader than the
    Julia package actually supports and implies a compatibility layer that is
    not part of the intended design.
- Decision:
  - Remove those inert compatibility-only helper names from `Proper`.
  - Keep the real operational `prop_*` API and the still-useful
    compatibility-oriented constant table helper `prop_dftidefs`.
- Consequences:
  - The public package surface is smaller and more honest.
  - Upstream users still get familiar PROPER routine names for actual work, but
    not no-op stub exports.
  - API contract docs and tests should treat those names as absent, not as part
    of a supported compatibility layer.

## D-0054: WFIRST Phase B Python Baseline Comes From Upstream `proper-models`
- Date: 2026-04-28
- Status: Accepted
- Context:
  - The WFIRST Phase B reference model is a comprehensive external test case
    for the PROPER port, not core library code.
  - Local sibling checkouts are convenient for development but are not a stable
    CI provenance source.
  - The upstream Python WFIRST/Roman model source is hosted at
    `https://github.com/ajeldorado/proper-models.git`.
- Decision:
  - CI and benchmark/parity harnesses fetch and cache the WFIRST Phase B Python
    model source from `proper-models`.
  - The model source path is configurable with `WFIRST_MODELS_ROOT` or
    `WFIRST_MODELS_PYTHON_ROOT`.
  - CI uses a code-only checkout because the Phase B Python source does not
    require the repository's Git LFS assets; full local LFS checkout is
    available with `WFIRST_MODELS_LFS=1`.
- Consequences:
  - WFIRST Python-vs-Julia parity no longer depends on a developer-specific
    `../proper-models` checkout.
  - Benchmark reports retain source-root provenance for both Python PROPER and
    WFIRST model code.
  - Public Roman preflight compatibility data remains cached separately from
    model source.

## D-0055: Julia-Native Prescriptions Prefer Keywords And Typed Selectors
- Date: 2026-04-30
- Status: Accepted
- Context:
  - Upstream MATLAB and Python prescriptions commonly accept a positional
    `passvalue` / `PASSVALUE` structure or dictionary.
  - That shape is useful for direct migration and parity harnesses, but it is
    less idiomatic and less type-friendly than Julia keyword arguments.
  - Some example selectors were represented as strings, such as
    `"GAUSSIAN"`, `"SOLID"`, and `"8TH_ORDER"`.
- Decision:
  - Julia-native prescriptions should expose explicit keyword arguments for
    stable model options.
  - `PASSVALUE` remains a compatibility adapter for upstream-style calls and
    parity workflows.
  - At the `prop_run` boundary, dictionary and `NamedTuple` `PASSVALUE` values
    are normalized into keyword arguments before calling the prescription.
  - Semantic selectors should normalize strings/symbols at API boundaries and
    use concrete singleton selector types internally when dispatch improves
    clarity; `Val(:selector)` is not the default implementation interface.
- Consequences:
  - Native examples should show calls such as `occulter=:gaussian` while still
    accepting `PASSVALUE=Dict("occulter_type" => "GAUSSIAN")`.
  - Dynamic dictionaries and strings may allocate during compatibility
    normalization, but that work belongs outside hot propagation kernels.
  - Prepared and benchmark paths should avoid repeated dictionary lookup or
    string comparison inside the steady-state propagation path.

## D-0056: GPU Phase Factorization Uses Device-Native Workspace
- Date: 2026-07-12
- Status: Accepted
- Context:
  - CPU quadratic-phase paths already factor a two-dimensional phase into
    reusable one-dimensional x/y vectors, reducing transcendental evaluations
    from `O(nx*ny)` to `O(nx+ny)`.
  - GPU paths evaluated `cis` independently at every pixel, and GPU
    `QPhaseWorkspace` vectors were accidentally allocated as host `Vector`s.
- Decision:
  - CUDA and AMDGPU contexts allocate quadratic-phase vectors on the device.
  - Planar-to-planar frequency phase uses the separable path from 256×256 and
    folds its existing normalization scale into the phase-application kernel.
  - Direct quadratic phase retains the single-kernel FP32 path; FP64 uses the
    separable path from 128×128, where measured transcendental cost outweighs
    the additional launch.
- Consequences:
  - Large GPU propagation reuses context-owned buffers and performs fewer
    transcendental evaluations and kernel launches than the previous sequence.
  - Factorization changes floating-point operation ordering but follows the
    existing CPU algorithm and remains covered by backend parity tests.

## D-0057: Public Wavefront Accessors Use Centered External Ordering
- Date: 2026-07-13
- Status: Accepted
- Context:
  - PROPER stores the live wavefront in FFT ordering, but Python and MATLAB
    public accessors return centered arrays.
  - Python `prop_add_wavefront` applies its one-way, floor-sized center shift to
    array inputs. That shift is not the inverse of its accessor shift on odd
    grids.
  - MATLAB's `prop_shift_center` provides an explicit `ifftshift` branch and
    documents it as the odd-grid correction. However, MATLAB
    `prop_add_wavefront` passes numeric `1` while that branch expects the string
    `'inv'`; this appears to be a caller typo rather than executable evidence
    for the inverse path.
- Decision:
  - Keep `WaveFront.field` in raw FFT ordering internally.
  - `prop_get_wavefront`, `prop_get_amplitude`, and `prop_get_phase` return
    centered, backend-preserving arrays; the complex-field accessor returns a
    copy rather than exposing mutable internal storage.
  - `prop_add_wavefront` accepts scalars directly and converts centered matrix
    inputs to internal ordering with the true inverse shift.
  - On odd grids, intentionally follow the frozen true-inverse centering
    contract and MATLAB's documented inverse facility, correcting both Python's
    non-invertible shift quirk and the apparent MATLAB caller typo.
- Consequences:
  - Public field extraction and reinsertion compose correctly for even and odd
    grids without changing internal propagation ordering.
  - Code that intentionally needs mutable raw storage continues to use
    `wf.field`; public accessor results cannot mutate it by aliasing.
  - CPU regression tests cover asymmetric fields and both grid parities;
    accelerator tests additionally enforce backend preservation. Both cover
    scalar and centered-matrix addition.

## D-0058: Lazy Prepared Asset Pools Require A Concrete Asset Type
- Date: 2026-07-13
- Status: Accepted
- Context:
  - `PreparedAssetPool` lazily constructs per-slot assets, including factories
    that depend on the eventual `PreparedModel`.
  - The previous cache used `Vector{Any}`, so every slot lookup lost the asset
    type and introduced dynamic dispatch into prepared model execution.
  - A model-dependent lazy factory cannot be evaluated safely during pool
    construction merely to discover its return type.
- Decision:
  - Require callers to provide a concrete asset type when constructing a lazy
    prepared asset pool.
  - Store slots as `Vector{Union{Nothing,A}}`, where `A` is that declared asset
    type, and reject non-concrete asset types or mismatched factory results.
  - Keep heterogeneous dictionaries only at explicit compatibility and metadata
    boundaries; they are not the storage model for prepared execution caches.
- Consequences:
  - The constructor is now `prepare_asset_pool(factory, AssetType; ...)`, with
    `prepare_asset_pool(AssetType; ...) do ... end` as the do-block form.
  - Existing callers must name their asset bundle type, but factories remain
    lazy and are not executed during setup.
  - Prepared asset lookup preserves a small concrete `Union{Nothing,A}` until
    initialization and returns `A` thereafter.

## D-0059: Prepared Calls Preserve Their Active Run Context
- Date: 2026-07-13
- Status: Accepted
- Context:
  - Prepared prescriptions install a task-local `RunContext`, but several
    convenience propagation and map methods immediately reconstructed
    `RunContext(wf)`.
  - Reconstruction retained the wavefront workspace but silently reset FFT
    planning, RNG, verbosity, and future typed policies.
  - `prop_psd_errormap` separately defaulted to the task-global RNG and ignored
    the seeded RNG and FFT planning policy already carried by the active
    context.
- Decision:
  - Wavefront convenience methods reuse the active context only when its
    workspace is identical to `wf.workspace`; otherwise they construct a safe
    wavefront-local context.
  - PSD generation uses the matching context RNG and planning policy unless an
    explicit `rng` / `RNG` keyword overrides the RNG.
  - Prepared child contexts retain all typed policies while receiving distinct
    deterministic child RNG streams.
- Consequences:
  - Seeded prepared PSD runs are reproducible and independent of thread
    scheduling, while standalone runtime defaults remain non-deterministic.
  - An unrelated active context can never lend foreign scratch storage or RNG
    state to a wavefront.
  - Resetting a prepared batch resets reusable workspaces; it does not rewind
    RNG streams. Reproducible replay requires reconstructing or explicitly
    reseeding contexts.

## D-0060: Carrier Phase Is An Opt-In Typed Run Policy
- Date: 2026-07-13
- Status: Accepted
- Context:
  - Python and MATLAB PROPER optionally multiply `prop_ptp`, `prop_wts`, and
    `prop_stw` results by `exp(+im*2π*dz/λ)` for coherent interferometer arms.
  - Julia had no equivalent. `PHASE_OFFSET` was forwarded to prescriptions and
    either caused a `MethodError` or was silently ignored.
  - Intensity-only tests cannot detect the missing uniform complex phase, but a
    FAST-SCC/reference-arm recombination depends on it.
- Decision:
  - `RunContext` carries either `EnvelopeOnly()` or `TrackCarrierPhase()` as a
    concrete policy. `EnvelopeOnly()` remains the default, matching upstream.
  - `PHASE_OFFSET` and `phase_offset` are reserved at run/prepared-run
    boundaries, accept Bool or integer compatibility values, and reject
    conflicting aliases. They are never forwarded to the prescription.
  - Carrier phase uses the upstream positive sign and reduces `dz` modulo the
    wavelength before `cispi` evaluation to improve numerical accuracy over
    very long optical paths.
- Consequences:
  - Coherent multi-arm models must explicitly enable carrier tracking, for
    example with `phase_offset=true` or a `TrackCarrierPhase()` context.
  - Default envelope propagation and intensity results remain unchanged.
  - Complex-field and destructive-interference regressions cover direct,
    prepared, threaded, CPU, and optional accelerator execution.

## D-0061: FFTW Planning Never Uses Live Wavefront Storage
- Date: 2026-07-13
- Status: Accepted
- Context:
  - FFTW may overwrite its input while constructing non-`ESTIMATE` plans.
  - The Julia planned propagation path created `MEASURE` plans directly on the
    workspace scratch, which can already be the live `WaveFront.field`.
  - The result was a zeroed or corrupted field even though the transform plans
    themselves were valid.
- Decision:
  - Build CPU FFTW plans on disposable dense storage with the same layout as
    the package-owned scratch, then transactionally install both completed
    plans in the workspace cache.
  - Treat FFT planning as setup work; preserving numerical state takes
    precedence over avoiding this one-time allocation.
- Consequences:
  - `ESTIMATE` and `MEASURE` produce numerically equivalent PTP/WTS/STW fields,
    including policy changes after the wavefront aliases FFT scratch.
  - Saved FFTW wisdom cannot mask the destructive-planning regression because
    the test explicitly clears wisdom before the critical replan.

## D-0062: Fully Prepared Single Runs Use The Standard Run Interface
- Date: 2026-07-13
- Status: Accepted
- Context:
  - The Julia-only `PreparedHotCall`, `prepare_hot_call`, and `prop_run_hot`
    names exposed implementation and performance terminology rather than the
    object’s semantics.
  - The object represents one prescription whose context, model assets, slot,
    and native Julia keyword arguments have already been resolved.
- Decision:
  - Construct this object with `prepare_run(...)` and execute it with the
    ordinary `prop_run(...)` generic.
  - Keep the concrete `PreparedRun` type unexported so callers depend on the
    behavioral interface rather than its representation.
  - Remove the old names without aliases while the package is at version
    `0.1.0`.
- Consequences:
  - Repeated single-run execution composes with the same `prop_run` interface
    as prescriptions, batches, and models.
  - `prepare_run` remains restricted to native Julia keyword prescriptions;
    upstream `PASSVALUE` adaptation remains on the compatibility-facing
    `prop_run` paths.
  - Tests assert execution, context policy, and export behavior instead of the
    concrete prepared-run type.

## D-0063: PROPER Propagation Requires A Square Wavefront Grid
- Date: 2026-07-13
- Status: Accepted
- Context:
  - `WaveFront` intentionally accepts rectangular matrices so centered access,
    map, and array helpers can preserve general `AbstractMatrix` inputs.
  - PTP, WTS, and STW nevertheless used the first dimension as their unitary
    FFT normalization and represented sampling with one scalar. On a `4x6`
    field, PTP changed total power by a factor of `2.25` without an error.
  - Upstream PROPER propagation is defined on the square grid created by
    `prop_begin`; inventing independent x/y sampling would be a new optical
    model rather than a compatibility fix.
- Decision:
  - Require a non-empty square field at every public propagation entry point,
    including zero-distance calls, and reject unsupported shapes before
    mutating wavefront state.
  - Continue allowing rectangular `WaveFront` storage for non-propagating
    helpers that already have explicit two-axis semantics.
  - Validate PTP/WTS/STW direction and normalization against a small direct DFT
    implemented independently of FFTW, in addition to executable Python parity.
- Consequences:
  - Rectangular propagation now fails clearly instead of returning a
    numerically plausible but power-incorrect result.
  - Supporting rectangular physical propagation in the future requires an
    explicit two-axis sampling model and a separate compatibility decision.
  - Direct-DFT, power-conservation, inverse-roundtrip, coordinate, and unit
    regressions make transform and convention drift visible without relying on
    the implementation's FFT library as its own oracle.

## D-0064: Entrance Normalization Rejects Undefined Total Power
- Date: 2026-07-13
- Status: Accepted
- Context:
  - Python and MATLAB divide the entrance field by the square root of its total
    intensity without validating that intensity. A zero or nonfinite pupil
    therefore produces NaNs or Infs rather than a normalized optical state.
  - Julia previously skipped normalization when total intensity was zero,
    silently returning a field whose documented unit-power invariant was false.
  - AMDGPU's generic `sum(abs2, field)` path fails to compile on the available
    hardware, while `AcceleratedKernels.mapreduce` executes without scalar
    indexing and returns the required host scalar.
- Decision:
  - Preserve CPU summation behavior for valid inputs and use the portable
    AcceleratedKernels reduction for CUDA and AMDGPU arrays.
  - Require finite, strictly positive total intensity and throw `DomainError`
    before changing the field when a finite normalization does not exist.
  - Normalize in place with a backend-preserving broadcast.
- Consequences:
  - Valid CPU results retain their previous numerical ordering, and accelerator
    prescriptions can include `prop_define_entrance` without falling back to
    scalar indexing or host storage.
  - Invalid inputs now fail at the source of the optical error instead of
    propagating NaNs or an unnormalized zero field. This is an intentional
    correctness divergence from both upstream's unchecked division and the
    earlier Julia no-op.
  - CPU and optional CUDA/AMDGPU tests cover unit power, field values, backend
    identity, disabled scalar indexing, and invalid zero input.

## D-0065: DM Fitting Requires An Influence Kernel
- Date: 2026-07-13
- Status: Accepted
- Context:
  - Python and MATLAB define `prop_fit_dm(dm_map, inf_kernel)` because actuator
    commands cannot be fitted without the deformable mirror's influence
    function.
  - Julia also exposed a one-argument placeholder that copied the requested map
    and returned a scalar zero. Its result shape was incompatible with the real
    routine, it performed no fit, and no package caller used it.
- Decision:
  - Remove the one-argument placeholder while the package is at version
    `0.1.0`; callers must provide both the target surface and influence kernel.
  - Keep the familiar public `prop_fit_dm` name and the parity-tested two-input
    implementation unchanged.
- Consequences:
  - A missing influence kernel now produces Julia's ordinary `MethodError`
    instead of a plausible-looking but physically meaningless result.
  - API tests assert that the one-input call is inapplicable and the upstream
    two-input call remains available.

## D-0066: Mutating Multi-Run Execution Uses Caller-Owned Typed Storage
- Date: 2026-07-13
- Status: Accepted
- Context:
  - `prop_run_multi` must allocate its returned three-dimensional stack and
    sampling vector. Even fully prepared prescriptions therefore paid for a
    second full output stack and serial post-run assembly.
  - Repeated AO, HIL, and wavelength-sweep workloads already know their output
    shapes and can own stable wavefront, output, and sampling buffers.
  - Arena and bump allocators obscure array lifetime, aliasing, and device
    placement while providing little benefit for these few large, long-lived
    buffers.
- Decision:
  - Add `prop_run_multi!(stack, samplings, ...)` with exact output shape,
    element-type, and backend checks, and return the caller's same objects.
  - Accept vectors produced by `prepare_run` in both allocating and mutating
    multi-run APIs. Fully prepared runs resolve native Julia keywords before
    execution and therefore reject late `PASSVALUE` or execution keywords.
  - Run independent CPU contexts concurrently only when destinations are dense
    strided storage. Use serial execution for packed/custom storage and for
    accelerator host submission, preserving `D-0012` and avoiding shared-word
    races without atomics.
  - Treat zero allocation as a warmed single-run storage-path contract. The
    threaded path has a bounded host-allocation budget for Julia task and
    backend wrapper overhead, not a false universal zero-allocation claim.
- Consequences:
  - On the local Julia 1.12 CPU at 256x256 with four prepared optical runs and
    one FFTW thread, the reproducible warmed benchmark remained bit-identical,
    improved from `12.69 ms` to `5.17 ms` (`2.46x`), and reduced host
    allocation from `8.40 MB` to `12.7 KB` (`99.85%`).
  - The focused single-run fixture allocates zero warmed bytes; the four-run
    threaded scheduling fixture allocates about `3.1 KB` on the same runtime.
    Regression tests use a small cross-version budget for thread machinery.
  - Callers that need the allocating convenience surface keep
    `prop_run_multi`; callers with stable buffers can eliminate full-frame
    output churn without introducing an allocator subsystem.

## D-0067: CPU Thread Topology Is Measured, Not Chosen Globally
- Date: 2026-07-13
- Status: Accepted
- Context:
  - Julia task threads, FFTW threads, and BLAS threads are independent pools.
    Large values in more than one pool can oversubscribe cores and memory
    bandwidth, while the best division depends on grid size and the number of
    independent prescriptions.
  - Changing FFTW thread count after a prepared context has planned its FFTs
    does not retune those existing plans.
- Decision:
  - Keep thread configuration caller-controlled and never select a machine-wide
    topology inside the package.
  - Provide fresh-process single-prescription and preallocated-batch benchmark
    matrices over Julia and FFTW thread counts, with BLAS fixed explicitly and
    full environment metadata in every case.
  - Require every matrix case to match one common output reference within tight
    Float64 tolerances before reporting its timing.
- Consequences:
  - In one local Ryzen 7 6800H run at 512x512, an eight-sample diagnostic matrix
    produced zero elementwise error in every case. The single-prescription
    workload improved from `61.08 ms` at Julia/FFTW `1/1` to `12.09 ms` at
    `1/12` (`5.05x`), while `1/16` regressed to `44.72 ms`.
  - For four caller-owned prepared runs on the same machine, Julia/FFTW `4/1`
    improved from `117.32 ms` at `1/1` to `24.92 ms` (`4.71x`). Hybrid `2/4`
    was slower at `44.42 ms`, demonstrating that the serial and batch optima
    are different even for the same grid and prescription.
  - Threadripper and workstation deployments can compare serial-outer,
    outer-parallel, and hybrid configurations without conflating warmed runtime
    with package load or first-call compilation.
  - Benchmarking a new topology recreates FFT plans, so reported results reflect
    the requested FFTW count instead of stale prepared workspace state.
  - Correctness failure aborts the matrix; a faster but numerically unacceptable
    configuration is never selected as the reported best case.

## D-0068: Multi-Run Examples Preserve Upstream Actuator-Space DM Semantics
- Date: 2026-07-13
- Status: Accepted
- Context:
  - The initial Julia `multi_example` port treated `dm` as an already-sampled
    wavefront-grid map, while Python PROPER treats it as a `48 x 48`
    actuator-space surface with a 1 mm actuator pitch.
  - `testmulti1` and `testmulti2` were not executed by CI, indexed Julia named
    tuples with strings, and constructed wavefront-sized DM arrays. The
    broadband example also omitted upstream's intensity-conserving magnification.
- Decision:
  - Restore the upstream actuator-space `prop_dm` call and require a `48 x 48`
    command map in `multi_example`.
  - Keep the direct sampled-map `prop_dm(wf, dm_map)` API available for native
    Julia callers, but do not substitute it inside an upstream parity example.
  - Let Julia runner functions return their computed arrays for testing and
    composition, while preserving their zero-argument command-line behavior.
  - Gate the two multi-run examples against Python-generated numerical metrics,
    including broadband resampling and all three ripple patterns.
- Consequences:
  - The examples now exercise the same influence-function projection, actuator
    centering, reflection phase, and flux-conserving resampling as Python 3.3.4.
  - Reduced-size keyword controls are available for deterministic CI smoke
    tests without changing the upstream-sized defaults.

## D-0069: Complex Python `prop_szoom_c` Unwritten Borders Are Zero
- Date: 2026-07-13
- Status: Accepted
- Context:
  - Python 3.3.4 allocates complex `prop_magnify` C-path output with
    `numpy.empty`, while `prop_szoom_c.c` intentionally skips output pixels
    whose full 13-sample interpolation support extends beyond the input.
  - Those skipped complex pixels therefore contain uninitialized memory. Their
    values change across runs and caused broadband integrated-flux metrics to
    disagree even though every fully supported pixel matched Julia.
  - The Python real path, pure-Python fallback, MATLAB implementation, and Julia
    implementation all initialize skipped output pixels to zero.
- Decision:
  - The executable parity generator explicitly zeros only the complex output
    pixels that `prop_szoom_c.c` does not write before computing metrics.
  - Keep the compiled C result unchanged over its complete interpolation
    support; do not mask or relax any supported-pixel difference.
- Consequences:
  - `testmulti1` has deterministic full-frame flux metrics and compares the
    meaningful compiled-C interpolation result rather than allocator contents.
  - Baseline reproducibility checks can detect any future reintroduction of
    uninitialized edge data.

## D-0070: Example Validation Uses Tiered Evidence
- Date: 2026-07-13
- Status: Accepted
- Context:
  - The upstream example directory contains 23 source files, but one is the
    package marker and several are helper prescriptions or plotting wrappers
    without a distinct top-level numerical result.
  - Describing this as 23 numerical parity cases overstated the executable
    evidence and encouraged aggregate-only checks that can miss axis or
    centering errors.
- Decision:
  - Require one-to-one filename, load, and expected-entry-point coverage for all
    23 upstream sources: one package marker plus 22 executable/helper/demo
    modules.
  - Execute every user-facing runner headlessly on reduced grids in CI.
  - Apply Python/Julia numerical thresholds at meaningful prescription or
    runner output boundaries; cover helpers transitively and plotting-only
    wrappers with execution smoke when they have no distinct numerical return.
  - Include center values and asymmetric pixel probes alongside aggregate
    metrics for numerical example cases.
- Consequences:
  - The live matrix currently has 23/23 source mappings and 16 numerical cases,
    without claiming that a package marker or plot wrapper produces an
    independent parity artifact.
  - Documentation and CI must report mapping, execution, and numerical coverage
    as separate evidence tiers.

## D-0071: Python Parity Requires PROPER's Native Interpolation Kernels
- Date: 2026-07-13
- Status: Accepted
- Context:
  - Python PROPER selects its C cubic-convolution and sinc-zoom kernels only
    when precompiled shared libraries happen to exist beside the source.
  - Without them, deformable-mirror and quick-resampling paths silently use
    SciPy cubic B-spline interpolation. That algorithm is not numerically
    equivalent to PROPER's C implementation of the documented IDL-style
    cubic-convolution kernel.
  - This made local reference data depend on untracked shared libraries and
    made clean CI disagree specifically on the DM ripple cases while matching
    sampling, norms, and non-DM examples.
- Decision:
  - Every executable Python reference consumer compiles the three accepted
    3.3.4 C sources into process-owned temporary storage with recorded compiler
    identity, source hashes, and conservative floating-point flags.
  - Verify the required exported symbols and force all three native flags.
    Missing compilers, sources, symbols, or later flag mutation are hard errors;
    never widen numerical thresholds to admit the SciPy fallback.
  - Exercise serial/threaded cubic-convolution equivalence and poison the SciPy
    branch in a dedicated runtime contract test.
- Consequences:
  - Example, benchmark, and WFIRST Python reference runs use one explicit
    numerical implementation on both developer machines and clean CI runners.
  - Compilation occurs outside the baseline tree and outside timed steady-state
    regions, so the frozen source snapshot and benchmark contract remain clean.
  - Provenance schema version 2 records enough information to audit the native
    implementation used for each generated artifact.

## D-0072: Removed 3.3.4 Archive Is Reconstructed From a Pinned 3.3.5 Seed
- Date: 2026-07-13
- Status: Accepted
- Context:
  - SourceForge removed `proper_v3.3.4_python.zip` when 3.3.5 became current,
    leaving fresh CI caches and new contributors unable to obtain the accepted
    `D-0001` baseline.
  - The 3.3.5 executable tree differs from the accepted patched 3.3.4 snapshot
    in only the package version/export, the new rayleigh-factor API and
    propagator use, and the already accepted `D-0003` Y-shift correction.
- Decision:
  - Pin the official 3.3.5 seed archive by SHA-256, apply an audited reverse
    patch, remove the 3.3.5-only module/manual, and verify the deterministic
    executable-source snapshot before publishing the target directory.
  - Validate cached and user-supplied baseline roots against the same expected
    source snapshot. Refuse to replace an unexpected existing path.
  - Keep Python 3.3.4 as the executable baseline; the newer archive is only a
    reproducible transport for reconstructing those frozen sources.
- Consequences:
  - Cold-cache CI and fresh local setup work without vendoring the external
    PROPER distribution or silently changing the compatibility target.
  - Archive, reconstruction-patch, and final source hashes are all recorded and
    enforced, so upstream repacks or accidental local edits fail closed.

## D-0073: Tilted DM Projection Uses Correct Coordinate-Grid Semantics
- Date: 2026-07-13
- Status: Accepted
- Context:
  - The Python threaded cubic-convolution routine caches one X interpolation
    kernel per output column. That optimization is valid for tensor-product
    grids and separable single-axis tilts, but not for combined-axis DM
    projection where X also varies by output row.
  - Julia's private DM projection also used an index/axis ordering that happened
    to pass zero-tilt examples but produced the former `4.13e-3` WFIRST DM-pair
    discrepancy once the Python native kernel was selected consistently.
  - The Julia `prop_dm` return exposed its internal transposed wavefront-storage
    orientation instead of the image orientation returned by Python/MATLAB.
- Decision:
  - Route two-dimensional Python `GRID=False` parity requests through the
    serial version of the same accepted native C kernel; keep threaded native C
    for tensor-product and one-dimensional pointwise requests.
  - Correct the private Julia tilted-DM coordinate-grid index/axis mapping.
  - Keep the transposed DM map internal for efficient raw wavefront application,
    but return a materialized upstream-oriented matrix from the public API.
  - Gate an asymmetric off-center fixture pixel by pixel for the returned
    zero-tilt surface, returned combined-X/Y/Z-tilt surface, and applied
    centered wavefront.
- Consequences:
  - Combined-axis projection no longer depends on a threaded-kernel assumption
    that its coordinate topology violates.
  - `prop_dm(...; NO_APPLY=true)` now has the familiar upstream image
    orientation, while internal storage remains an implementation detail.
  - The focused fixture matches within `2.4e-24` on either surface and
    `1.1e-17` on the centered complex field on the local validation runtime.

## D-0074: WFIRST Phase B Comparisons Are Numerical Gates
- Date: 2026-07-13
- Status: Accepted
- Context:
  - `compare_wfirst_phaseb_outputs.py` previously printed relative and absolute
    differences but exited successfully for every finite value.
  - Documentation consequently labeled a `4.13e-3` explicit-DM relative error
    as comparable fidelity even though the mismatch was a correctable core
    coordinate-order defect.
- Decision:
  - Fail requested WFIRST rows that are unavailable, non-finite, above relative
    L2 `1e-10`, above maximum absolute error `1e-12`, or above sampling error
    `1e-15`.
  - Record thresholds, per-row failures, row pass state, and overall pass state
    in the machine-readable comparison report.
  - Unit-test the gate with machine-precision, historical-DM-error,
    unavailable, and non-finite synthetic rows.
- Consequences:
  - Validation can no longer be green while merely reporting a known numerical
    failure.
  - The corrected compact/full HLC DM-pair rows match at relative L2
    `6.4e-16`/`2.4e-15` locally. All 23 representative WFIRST rows pass; the
    worst relative L2 is `2.2e-13` and every sampling difference is zero,
    leaving substantial margin to the enforced thresholds.

## D-0075: Prepared Tail Latency Uses Correctness-Gated Raw Histograms
- Date: 2026-07-13
- Status: Accepted
- Context:
  - Existing warmed `BenchmarkTools` trials are useful for typical runtime and
    allocation comparisons, but small trial counts cannot support p90, p99, or
    p99.9 claims.
  - GPU launch timing without an explicit synchronization measures submission,
    not completed optical propagation.
  - Shared GitHub-hosted runners vary enough that a percentile regression gate
    would conflate code changes with host placement and load.
- Decision:
  - Add a benchmark-only, exact-revision-pinned `HdrHistogram.jl` environment.
    D-0084 replaces its Julia-version-specific manifests with a project source pin.
  - Measure the caller-owned, preallocated `PreparedRun` surface only after an
    allocating CPU oracle, target repeatability, output identity, and sampling
    checks pass.
  - Use a closed-loop, single-outstanding load model. End CPU samples at
    return-ready output and CUDA/AMDGPU samples after explicit device
    synchronization. Exclude preparation, correctness transfers, histogram
    recording, cooldown, and export from the per-operation boundary.
  - Apply no coordinated-omission correction because this harness does not
    model an external arrival schedule. Preserve tagged raw histogram logs and
    report only percentiles with at least 100 observations in their tail.
  - Keep cold start / TTFx separate. Allow scheduled shared CI to enforce the
    harness and numerical contracts and collect artifacts, but require a stable
    dedicated runner before defining percentile regression thresholds.
- Consequences:
  - CPU, CUDA, and AMDGPU distributions share one explicit measurement and
    correctness contract; unavailable GPU backends are recorded as skipped.
  - p90 requires 1,000 samples, p99 requires 10,000, and p99.9 requires 100,000
    samples per reported histogram under the default support rule.
  - FAST-SCC arrival schedules, queueing, frame deadlines, bursts, and overload
    remain application- or `AdaptiveOpticsSim.jl`-level benchmarks rather than
    implicit claims made by this closed-loop package harness.

## D-0076: Reusable Example Prescriptions Do Not Plot
- Date: 2026-07-14
- Status: Accepted
- Context:
  - Upstream Python/MATLAB plotting is confined to four example families, but
    the Python and MATLAB `coronagraph` helper opens figures from inside the
    optical propagation sequence.
  - The Julia ports had expanded eager `Plots.jl` imports to fourteen example
    files, including reusable prescriptions whose display code only ran when
    the file was executed as a script.
  - Embedded plotting adds package-load latency, prevents plotting-stack choice,
    and can introduce an implicit GPU synchronization without contributing to
    numerical parity.
- Decision:
  - Keep eager `Plots.jl` imports only in explicit demo and test code. Directly
    executed prescription scripts may load Plots inside their command-line
    block, but including the prescription must not load a plotting package.
  - Remove plotting side effects and plotting keywords from the reusable
    `coronagraph` example. Optional caller-owned `CoronagraphDiagnostics`
    buffers capture centered, unscaled amplitude at the post-occulter and
    pre-Lyot planes without changing the final propagated output.
  - Return computed profile data from the Talbot demos so callers may render it
    with Plots, Makie, or another stack.
  - Validate numerical behavior before display transforms and keep one
    headless rendering smoke test in the examples environment.
- Consequences:
  - Core, benchmark, and backend-test environments no longer need Plots; the
    dependency remains in `examples/Project.toml` where it is consumed.
  - Example runners are headless by construction unless an explicit demo or
    direct-execution block requests rendering.
  - Capturing diagnostics allocates caller-visible buffers only when requested;
    the default coronagraph path performs no diagnostic copies.

## D-0077: CUDA Graph Capture Is A General Prepared-Execution Facility
- Date: 2026-08-31
- Status: Accepted
- Context:
  - A prepared SPIDERS optical path repeatedly submitted the same CUDA kernels,
    FFTs, buffer addresses, and control-flow topology while changing device
    input contents in place.
  - Capturing that path in the HIL integration layer reduced a synchronized
    launch from about 139 KiB of host allocation to only the small allocation
    attributable to CUDA.jl synchronization, but standalone Proper and SPIDERS
    users could not use the facility without depending on AdaptiveOpticsSim.
  - CUDA Graph ownership inside one optical prescription must not prevent an
    application from instead capturing a larger AO-to-detector device graph.
- Decision:
  - Provide `PreparedCUDAGraph`, `prepare_cuda_graph`, and
    `launch_cuda_graph!` through Proper's optional CUDA extension.
  - Capture an arbitrary positional callable and retain both the callable and
    arguments as lifetime roots. Do not restrict the facility to `prop_run`,
    SCC, LLOWFS, or another specific prescription.
  - Keep launch asynchronous, with an optional explicit stream. Exclude
    synchronization from the zero-host-allocation launch contract.
  - Preserve the original uncaptured operation so an outer application can
    capture the complete device pipeline instead of nesting graph capture.
- Consequences:
  - Standalone Proper and instrument packages can remove repeated CUDA launch
    construction without importing AdaptiveOpticsSim or its HIL adapter.
  - Device buffer contents may vary between launches, but buffer identities,
    shapes, plans, and device-work topology remain fixed until recapture.
  - Host-side mutations performed by the operation during capture do not replay
    and must not represent per-frame state.

## D-0078: HIP Graph Capture Mirrors CUDA With Backend-Specific Entry Points
- Date: 2026-09-01
- Status: Accepted
- Context:
  - AMDGPU.jl 2 exposes public HIP Graph capture, instantiation, asynchronous
    launch, active-stream detection, and explicit-stream launch primitives.
  - Proper's AMDGPU backend already owns reusable ROCFFT plans and device
    workspaces suitable for stable graph replay.
  - HIP stream capture does not accept every ordinary ROCArray operation. In
    particular, AMDGPU.jl's device-to-device `copyto!` may route through
    `hipMemcpyWithStream`, which ROCm rejects during capture, while equivalent
    device-kernel assignment is capture-compatible.
- Decision:
  - Provide `PreparedHIPGraph`, `prepare_hip_graph`, and `launch_hip_graph!`
    through Proper's optional AMDGPU extension.
  - Keep the HIP and CUDA public names explicit because arbitrary positional
    callables do not provide a reliable backend-dispatch argument.
  - Match CUDA's lifecycle and ownership contract: warm, synchronize, capture,
    instantiate, prime, retain the callable and arguments, and launch
    asynchronously on the current or an explicit stream.
  - Require HIP-capture-compatible operations and document device-kernel
    assignment as the stable-buffer copy path for AMDGPU.jl 2.
- Consequences:
  - Proper can replay warmed ROCFFT optical paths on AMD GPUs without rebuilding
    the host-side submission sequence for every frame.
  - Graph replay remains functional on AMDGPU.jl 2.7, where a launch may incur
    a small dependency-owned host allocation. The warmed launch, excluding
    synchronization, has a zero-host-allocation contract on validated
    AMDGPU.jl 2.8+ configurations.
  - Buffer, plan, workspace, shape, and device-work topology identities remain
    fixed until recapture; host-side mutations still do not replay.

## D-0079: Separate Accelerator Dependency Cohorts
- Date: 2026-10-28
- Status: Accepted
- Context:
  - AMDGPU 2.9.2 requires the KernelAbstractions 0.10 dependency cohort.
  - AcceleratedKernels 0.5.11 replaces reduction `temp`/`block_size` keywords
    with a typed reusable `Workspace` API.
  - Broad library compatibility does not qualify every backend/dependency pair.
- Decision:
  - Retain exact CUDA 6.4.2 / KernelAbstractions 0.9.45 / AcceleratedKernels
    0.4.3 pins in `test/cuda/Project.toml`. Keep separate exact AMDGPU 2.9.2 /
    KernelAbstractions 0.10.1 / AcceleratedKernels 0.5.11 pins in
    `test/amdgpu/Project.toml`.
  - Select the reduction API once at module loading. Preserve raw scratch on
    AcceleratedKernels 0.4 and retain a typed workspace per mask workspace on
    0.5. Rebuild it when reduction length changes; fixed-size calls reuse it
    independently of FFT scratch.
- Consequences:
  - CPU tests exercise both reduction APIs and retained-storage reuse without
    loading a GPU package. Numerical formulas and public optical APIs do not
    change.
  - CUDA on KernelAbstractions 0.10 remains unqualified here. AMDGPU numerical,
    allocation, graph-capture and latency evidence remain separate gates; new
    dependency pins do not establish those results.
- Validation:
  - Julia 1.13.3 CPU checks pass 227 assertions for each pinned AK/KA cohort,
    including reductions, entrance normalization, workspace reuse and FFT alias
    regression checks, without loading a GPU package.
  - The existing optional AMDGPU routing subset passes 203 assertions on
    gfx1030 with the pinned 2.9.2/0.10.1/0.5.11 cohort, including HIP replay,
    mask numerics, retained workspace identity and its warmed allocation gates.
    CUDA was not loaded or executed. No latency distribution was measured.

## D-0080: Prepared Fixed-Geometry Field Propagation
- Date: 2026-11-02
- Status: Accepted
- Context: Repeated fixed optical paths incurred separate field shifts, phase
  evaluation, scaling and multiplication around each FFT, including adjacent
  transformations using the same scratch.
- Decision: Add `PreparedPropagation`, `prepare_propagation` and `propagate!`
  for envelope-only PTP/WTS/STW field transforms. Snapshot phase factors with
  the ordinary backend arithmetic, share the context's FFT plans/scratch, and
  fuse centered mapping with neighboring multiplication and scaling. Support
  a pair of adjacent transforms without an intermediate centered field pass.
  Preserve signed distances, the STW zero-distance waist sentinel, odd/even
  shifts, precision, FFT normalization and each multiplier's position. The
  caller supplies the correct reference-surface transition; preparation does
  not evolve a wavefront's geometric state. Carrier tracking is rejected.
- Consequences: Geometry/backend changes require fresh preparation. Execution
  requires external serialization of shared scratch and stable arrays during
  capture. Backend fusion and cached phase evaluation can change roundoff;
  ordinary routines and captured replay remain separate correctness oracles.
  This is an additional explicit prepared API, not a compatibility mode or a
  change to the ordinary Python-parity execution path.
- Storage continuation (2026-11-03): Retain quadratic factors by exact even-axis
  reflection, including odd grids and the unique even-grid Nyquist coordinate.
  A separately measured CUDA 512² ComplexF32 path on SM 8.6 with 5 MiB L2
  evaluates spatial chirps using the original expression inside field kernels;
  frequency factors remain cached. Other combinations retain compact caches.
  This preparation-time policy changes neither model parameters nor precision.
  Computing every factor regressed captured fitted propagation, so it is not
  selected. The application investigation records the matched measurements.
- AMDGPU preparation (2026-12-15) forms separable cached phases directly in
  the retained quadrant. Both axes still use the original FFT length and
  geometry precision. The existing scale and multiplication order apply
  before the factor is stored. This removes one temporary full plane per
  prepared factor. At 4096² with ComplexF32 fields the saving was 128 MiB
  for each of PTP, WTS and STW on the Radeon 680M with AMDGPU 2.13.1.
  Direct, nonseparable phases keep the full-grid preparation path.
- CPU preparation (2026-12-15) also builds only the retained quadrant.
  The strided loop uses the full FFT length for both axes, including the
  Nyquist coordinate. Ordinary and prepared propagation share the same
  coefficient conversion, scaling and complex multiplication order.
  Compared with `9f6fa15`, all 27 phase tables matched byte for byte
  across PTP, WTS and STW, sides 257, 512 and 1024, and all three supported
  Float32/Float64 field and geometry combinations. With warm plans the
  1024² mixed-precision PTP preparation fell from 10,494,288 to 2,105,592
  allocated bytes.
- Separable phase storage (2026-12-15). `prepare_propagation` accepts
  `phase_storage=:axes` for applications that reuse fixed optical trains.
  Each axis owns `fld(n, 2) + 1` phasors in field precision. Sampling and
  the signed Nyquist coordinate still refer to the original grid. The
  frequency scale multiplies the rounded horizontal phasor before the
  two axes are combined. The unit complex multiplier retains the eager
  result's signed zeros. CPU axes use the same geometry-precision
  coefficient as the ordinary CPU FFT loop, including Float32 geometry.
  Nonseparable backends keep their ordinary phase
  representation. The default policy remains `:quadrant`.
  On the Radeon 680M, a 4096² ComplexF32 transform with Float64 geometry
  allocated 32,784 device bytes for axes versus 33,587,208 for a quadrant.
  All coefficients matched for PTP, WTS and STW at 1024², 3072² and 4096².
- CPU FFT execution (2026-12-15) shares one padded buffer between ordinary
  and prepared transforms in the same workspace. A single-threaded x86-64
  FFTW estimate for square ComplexF32 grids of side 512, 1024, 3072 or
  4096 qualifies only when the dense and padded plan decompositions match
  in both directions. Each FFT copies back into the original dense field.
  The buffer holds `(n + 24) * n` complex samples. Dense CPU destinations
  with whole groups of 256 rows use contiguous column segments for
  pointwise kernels. Other layouts keep the 16 × 16 workgroups.
  The [CPU benchmark](https://github.com/DarrylGamroth/Proper.jl/blob/main/bench/julia/core/prepared_fft_layout.jl) compares
  FFT layouts, native Julia loops and the ordinary CPU route. On a Ryzen 7
  6800H with Julia 1.13.5, FFTW.jl 1.10.0 and one thread, alternating the
  original and revised layouts reduced median Float32 PTP time from 25.62
  to 4.31 ms at 512² and from 109.29 to 22.04 ms at 1024². All 13 field
  digests matched the `cc156f3` baseline through 4096². The three-transform
  raw train went from 128 to zero allocated bytes after eliminating the
  closures used to validate empty multiplier tuples.
- FFT planning history (2026-12-21, [#4](https://github.com/DarrylGamroth/Proper.jl/issues/4)).
  Keep the two-direction equivalence check and dense fallback. FFTW wisdom
  can change the decompositions chosen by a new estimate. Prepare and retain
  the workspace before unrelated planning. For long runs, benchmark the
  existing `FFTMeasureStyle()` for both directions. Proper leaves global
  wisdom alone. For diagnostics, enable `JULIA_DEBUG=Proper` during preparation.
  The [history experiment](https://github.com/DarrylGamroth/Proper.jl/blob/main/bench/julia/core/fft_planning_history.jl)
  runs in a disposable process. On a Ryzen 9 9950X3D with Julia 1.13.5,
  FFTW.jl 1.10.0 and FFTW 3.3.11 on CPU 8, measuring just the 1024² dense
  forward transform caused a forward mismatch. The dense backward estimate
  then took 32.53–36.55 ms versus 3.40–3.46 ms with fresh padding
  (two processes, 17 warmed calls each). Importing wisdom for both forward
  strides reproduced the mismatch. Clearing wisdom restored padding. The
  480² control stayed dense. Previously prepared plans stayed bound.
  In the [AOS WP41 replay](https://github.com/DarrylGamroth/AdaptiveOpticsSim.jl/blob/43a3b464/benchmarks/cpu/fft.jl),
  fresh, dense forward-only and dense bidirectional planning histories gave
  median nominal SPIDERS frames of 86.10, 233.23 and 56.39 ms and GPI2
  frames of 122.73, 115.18 and 107.64 ms respectively (seven warmed frames).
  Priming both directions on both grids cost 1.12 s. Including graph setup,
  that cost was recovered after about 24 pairs of frames against fresh
  estimates on this host. These workloads do not establish a general cutoff.
- Transform continuation (2026-11-03): Extend adjacent prepared pairs to
  nonempty homogeneous tuples and ordered sampled input multipliers. Retain
  every transform's gain, scaling and multiplier order while keeping fields
  in raw FFT order between transforms. Reject invalid outer multiplier
  collection types before enqueueing work. This does not change ordinary
  propagation or introduce instrument configuration into the package.

- Multiplier storage continuation (2026-11-03): Prepared field transforms also
  accept real sampled input multipliers at the field's component precision.
  Dense, strided and indexed views retain the same shape/backend/one-based-axis
  requirements and FFT-scratch alias rejection. This allows an exactly
  reconstructed real multiplier to replace complex storage without changing
  ordinary propagation or reducing arithmetic precision.
- Independent-field continuation (2026-11-03): Add private two-field
  pack/join/transfer/unpack kernels for callers that establish identical prepared
  geometry, two square planes, matching precision/backend and independent
  outputs. Reuse each common phase evaluation across both fields, preserving
  the scalar multiplication order and per-plane FFT normalization. FFTs must
  transform only axes `(1,2)`. Scheduling, scratch ownership and checkpoint
  dependency validation remain the caller's responsibility. Scalar routines and
  public APIs are unchanged. Focused tests compare against scalar kernels on
  odd/even grids in Float32/Float64, including captured CUDA replay.
- Fixed-train continuation (2026-11-03): A private propagation visitor observes
  primitive calls while ordinary routines advance nominal geometry. A private
  raw-order executor permits the live field to be exactly the shared FFT scratch,
  with zero shifts and ordered fixed multipliers. Public alias requirements and
  ordinary propagation remain unchanged. Callers retain serialization, stable
  bindings and responsibility for restoring the prepared scalar geometry.

- Terminal transfer continuation (2026-11-04): A private transfer/unpack kernel
  consumes a paired terminal PTP's raw forward-FFT field without storing the
  transferred intermediate. Preserve transfer-product precision, then scale,
  after-phase and gain in their existing order. Factor order is checked against
  the retained paired executor because compiler FMA contraction can differ from
  scalar transfer. The caller must establish disjoint output/raw storage and
  terminal dependency ownership. Nonterminal FFTs, checkpoints and ordinary
  public propagation remain unchanged; no additional field storage is required.

## D-0081: Prepared Float32 Runtime Phase Updates
- Date: 2026-11-04
- Status: Accepted for the separately qualified prepared executor
- Context: Float32 OPD maps use a promoted Float64 angle, trigonometric
  evaluation and complex product in ordinary `prop_add_phase`. The expensive
  trigonometric path remains visible in captured fixed-train execution.
- Decision: Keep ordinary `prop_add_phase` unchanged. A private prepared phase
  update retains the original Float64 angle and splits it into Float32 high
  and residual parts. Evaluate Float32 sine/cosine of the high part and apply
  the residual using explicit FMA. Limit the fast domain to a finite rounded
  high part of magnitude at most 1024, residual magnitude at most 2^-13, and
  finite zero or normal-range field magnitudes bounded by `floatmax(Float32)/4`.
  Outside this domain retain the complete original Float64 phasor and complex
  product.
- Consequences: First-order residual correction contributes at most about
  2^-27 phasor truncation error; ordinary Float32 trig and product roundoff
  remain separate validation obligations. This is bounded roundoff, not
  bitwise equivalence. No model coefficient, storage precision, calibration,
  normalization or public parity routine changes. A separate cold backend
  qualification selects the policy; other devices retain ordinary arithmetic.
  Future devices require numerical and captured performance qualification.
  The application investigation records fitted-model and full-source evidence.

## D-0082 — Centered output and device map updates

Accepted 2026-12-11. This applies D-0052 and D-0057 to full and cropped
outputs, device views and centered field updates.

- Python 3.3.4 shifts the origin forward by ⌊n/2⌋ on each axis. To implement
  that permutation by reading the source for each output, add ⌈n/2⌉ and wrap.
  The old full and cropped paths used ⌊n/2⌋ for the read and displaced odd
  axes by one sample. Centered input maps use the inverse permutation.
- Apply the crop in centered coordinates. An extraction of one sample returns
  the original origin. Python's unpatched floating-point slice bounds do not
  define a usable crop, so the existing Julia integer bounds remain in force.
- Preserve the device through supported wrappers. Require independent writable
  elements and disjoint shift, output and interpolation buffers. Overlapping
  field maps retain snapshot semantics. Mixed precision retains the existing
  conversions. Single-point cubic sampling and physical pixel integration
  reject GPU input through wrappers, consistent with dense device input.
- GPU normalization precedes phase multiplication. Preserve the original
  single-spacing spatial expression and separate frequency coordinates so
  CUDA contracts the same terms as the prepared phase calculation.

## D-0083 — GPU validation versions

Accepted 2026-12-11. This replaces the validation pins in D-0079. Separate
test environments now use CUDA 6.6.0 and AMDGPU 2.13.1 with KernelAbstractions
0.10.9 and AcceleratedKernels 0.5.15. CUDA is the performance reference and
AMDGPU verifies portability. Retain the package compatibility ranges for
existing consumers. The GPU CI jobs explicitly select the prepared propagation
and phase capture tests. See the [dispatch review](GPU_DISPATCH_REVIEW.md)
for device and application evidence.

With CUDA 6.6.0 on Julia 1.12.7, direct `CUDA.launch` allocated four 16-byte
objects while reading the capture scope. The Proper wrapper allocated the
same 64 bytes. D-0084 retires this Julia version and its allocation allowance.

## D-0084 — Julia 1.13 minimum and CUDA graph launch allocations

Accepted 2026-12-11. Proper, its auxiliary environments and CI now require
Julia 1.13 or newer. This aligns the minimum with the SPIDERS, GPI2 and CAL2
simulation environments. Existing Julia 1.10 through 1.12 environments
must upgrade Julia to resolve this revision.

Enforce the D-0077 zero-host-byte requirement after warmup on both forms
of `launch_cuda_graph!`. Keep CUDA.jl in charge of stream ordering and memory
ownership. Exclude synchronization from the allocation measurement.

The latency environment pins the same HdrHistogram commit through `[sources]`
in `bench/latency/Project.toml`. Its tests verify the resolved revision.
The Julia 1.10 and 1.12 latency manifests are retired.

## D-0085 — Serial FFT scratch and device-resident optical paths

Accepted 2026-12-12. To bound capture memory, cuFFT.jl 6.6 plans share
one work area per serial FFT workspace. Use separate contexts for concurrent
work. The new `prop_begin!` overload combines centered amplitude and OPD
for unit illumination. Scalar joins preserve order and precision across
identity transforms. See the [GPU dispatch review](GPU_DISPATCH_REVIEW.md).

[WFIRST CUDA](WFIRST_PHASEB_CONFIG_MATRIX.md) fixes the wavelength, optics
and DM commands at preparation. Its FFT-order multiplier acts after entrance
normalization. CPU defaults and Python parity thresholds are unchanged.

## D-0086 — Independent reference geometry precision

2026-12-13. The field form of `prop_begin!` accepts `geometry_type=Float64`
with a `ComplexF32` field. The default remains the field component type.
Axial positions, reference surfaces, sampling and phase coefficients use
the geometry type. FFT plans, arrays, phase tables and normalization use
the field type. Reset preserves this choice. Host snapshots retain both
types. Use the same build for saving and restoring serialized state.

The regression in `test_wavefront_geometry.jl` follows a short focus after a
long path, comparing every surface with scalar Float64 geometry and the
complex field with a Float64 propagation.

For a centered circular aperture with odd subsampling, scale both axes
by the number of subcells per pixel. Subcell centers are then integers.
The accelerated mixed-precision path compares their squared distance
with the floor of the scaled Float64 radius squared. It uses the ordinary
floating-point calculation if the coordinates could overflow Int32.
Shifted circles keep the floating-point geometry.

The CPU ellipse and device circle both apply the existing 1e-10 allowance
to normalized squared distance. Previously the circle expanded the radius
before squaring it, admitting an extra subcell at 1 − 7.5e-11 pixel radius.
