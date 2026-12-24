abstract type PTPExecStyle end
struct PTPPlannedExecStyle <: PTPExecStyle end
struct PTPKAExecStyle <: PTPExecStyle end
struct PTPROCFFTExecStyle <: PTPExecStyle end
struct PTPGenericExecStyle <: PTPExecStyle end

@inline ptp_exec_style(::StridedLayout, ::CPUBackend, ::FFTWStyle) = PTPPlannedExecStyle()
@inline ptp_exec_style(::ArrayLayoutStyle, ::CUDABackend, ::CUFFTStyle) = PTPKAExecStyle()
@inline ptp_exec_style(::ArrayLayoutStyle, ::AMDGPUBackend, ::ROCFFTStyle) = PTPROCFFTExecStyle()
@inline ptp_exec_style(::ArrayLayoutStyle, ::BackendStyle, ::FFTStyle) = PTPGenericExecStyle()

function _prop_ptp_fft!(
    ::PTPPlannedExecStyle,
    wf::WaveFront,
    ctx::RunContext,
    ws::FFTWorkspace,
    n::Int,
    ny::Int,
    nx::Int,
    dx,
    kphase,
)
    f = prepare_fft_field!(ws, wf.field, ny, nx)
    pfft, pbfft = ensure_fft_plans!(ws, ny, nx, fft_planning_style(ctx))
    padded = _padded_propagation_ffts!(ws, pfft, pbfft)
    _propagation_fft!(f, pfft, padded)
    T = real(eltype(f))
    _apply_fft_quadratic_phase_strided!(f, kphase, dx, qphase_workspace(ctx), inv(T(n)))

    _propagation_fft!(f, pbfft, padded)
    _normalize_fft_field!(f, inv(T(n)), qphase_workspace(ctx))
    wf.field = f
    return wf
end

function _prop_ptp_fft!(
    ::Union{PTPKAExecStyle,PTPROCFFTExecStyle},
    wf::WaveFront,
    ctx::RunContext,
    ws::FFTWorkspace,
    n::Int,
    ny::Int,
    nx::Int,
    dx,
    kphase,
)
    f = prepare_fft_field!(ws, wf.field, ny, nx)
    pfft, pbfft = ensure_fft_plans!(ws, ny, nx, fft_planning_style(ctx))
    T = real(eltype(f))
    _device_fft!(fft_style(ctx), f, pfft)
    _apply_fft_quadratic_phase_ka!(f, kphase, dx, qphase_workspace(ctx), inv(T(n)))
    _device_fft!(fft_style(ctx), f, pbfft)
    ka_scale_field!(f, inv(T(n)))
    return _publish_device_fft!(wf, f)
end

function _prop_ptp_fft!(
    ::PTPGenericExecStyle,
    wf::WaveFront,
    ctx::RunContext,
    ws::FFTWorkspace,
    n::Int,
    ny::Int,
    nx::Int,
    dx,
    kphase,
)
    _ = ctx
    f = fft(wf.field) ./ length(wf.field)
    f .*= n

    # The FFT workspace caches frequency coordinates at field precision.
    rho2 = typeof(dx) === real(eltype(f)) ? ensure_rho2_map!(ws, ny, nx, dx) :
        fft_order_rho2_map(ny, nx, dx)
    f .*= cis.(kphase .* backend_adapt(f, rho2))

    wf.field .= ifft(f) .* length(wf.field)
    wf.field ./= n
    return wf
end

@inline function _prop_ptp!(wf::OpticalSurfaceState, dz::Real, ctx, ws)
    n = _require_square_propagation_grid(wf, :prop_ptp)
    abs(dz) < 1e-12 && return wf
    wf.reference_surface === PLANAR || throw(ArgumentError("PTP: input reference surface must be PLANAR"))
    wf.z_m += float(dz)
    _ptp_field!(wf, dz, ctx, ws, n)
    return wf
end

@inline _ptp_phase_coefficient(wf, dz) = -pi * wf.wavelength_m * float(dz)

@inline function _ptp_field!(wf::WaveFrontGeometry{T}, dz, ::Nothing, ::Nothing, n) where {T}
    spacing = inv(T(n) * wf.sampling_m)
    return _check_fft_order_axis_phase(n, spacing, T(_ptp_phase_coefficient(wf, dz)))
end

@inline function _ptp_field!(wf::WaveFront, dz, ctx::RunContext, ws::FFTWorkspace, n)
    dx = wf.sampling_m
    ny, nx = size(wf.field)
    kphase = _ptp_phase_coefficient(wf, dz)
    sty = ptp_exec_style(array_layout_style(typeof(wf.field)), ctx.backend, fft_style(ctx))
    _prop_ptp_fft!(sty, wf, ctx, ws, n, ny, nx, dx, kphase)
    return apply_carrier_phase!(wf, dz, ctx)
end

"""Planar-to-planar Fresnel propagation while keeping planar reference."""
@inline prop_ptp(wf::WaveFront, dz::Real, ctx::RunContext, ws::FFTWorkspace) =
    _prop_ptp!(wf, dz, ctx, ws)

@inline prop_ptp(wf::WaveFrontGeometry, dz::Real) = _prop_ptp!(wf, dz, nothing, nothing)

@inline function prop_ptp(wf::WaveFront, dz::Real, ctx::RunContext)
    return prop_ptp(wf, dz, ctx, fft_workspace(ctx))
end

@inline function prop_ptp(wf::WaveFront, dz::Real)
    return prop_ptp(wf, dz, resolve_run_context(wf))
end
