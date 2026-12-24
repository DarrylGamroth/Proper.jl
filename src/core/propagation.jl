@inline _device_fft!(::CUFFTStyle, field, plan) = LinearAlgebra.mul!(field, plan, field)
@inline _device_fft!(::ROCFFTStyle, field, plan) = plan * field

@inline function _publish_device_fft!(wf::WaveFront{T,A}, field) where {T,A}
    # Dense wavefronts reuse the plan buffer. A wrapped field must keep its
    # original storage and cannot be rebound to the dense scratch matrix.
    if field isa A
        wf.field = field
    else
        copyto!(wf.field, field)
    end
    return wf
end

# Both transforms normalize the signed FFT by 1/n. Only STW applies
# curvature after the transform, at the updated sampling.
@inline function _signed_fft_step!(
    ::FFTWStyle,
    wf::WaveFront{T,<:StridedMatrix{Complex{T}}},
    d::Real,
    n::Int,
    ctx::RunContext,
    ws::FFTWorkspace{T},
    curvature,
) where {T<:AbstractFloat}
    ny, nx = size(wf.field)
    f = prepare_fft_field!(ws, wf.field, ny, nx)
    pfft, pbfft = ensure_fft_plans!(ws, ny, nx, fft_planning_style(ctx))
    plans = _signed_ffts!(ws)
    if !isnothing(plans)
        return _signed_columns!(wf, f, plans, d >= zero(T), curvature, qphase_workspace(ctx))
    end
    padded = _padded_propagation_ffts!(ws, pfft, pbfft)

    if d >= zero(T)
        _propagation_fft!(f, pfft, padded)
    else
        _propagation_fft!(f, pbfft, padded)
    end

    # STW can normalize each sample on the way into its phase product.
    # WTS already applied the phase before the FFT.
    wf.field = f
    scale = inv(T(n))
    if curvature === nothing
        _normalize_fft_field!(f, scale, qphase_workspace(ctx))
        return wf
    end
    return _prop_qphase_strided!(wf, curvature, qphase_workspace(ctx), scale)
end

# Complete the strided axis before handing disjoint columns to the
# workers. WTS needs only normalization. STW uses the updated sampling.
function _signed_columns!(wf, field, plans, forward, curvature, ws)
    strided = forward ? plans.strided_forward : plans.strided_backward
    columns = forward ? plans.column_forward : plans.column_backward
    mul!(field, strided, field)
    wf.field = field
    n = size(field, 1)
    scale = inv(Float32(n))
    team = something(plans.team)
    if isnothing(curvature) || iszero(curvature)
        _apply_field!(team, field, nothing, nothing, scale, nothing, columns)
    else
        dx = wf.sampling_m
        x, y = _quadratic_phase_axes!(ws, (n, n), dx, dx, _spatial_phase_coefficient(wf, curvature))
        _apply_field!(team, field, x, y, 1f0, scale, columns)
    end
    return wf
end

@inline function _signed_fft_step!(
    style::Union{CUFFTStyle,ROCFFTStyle},
    wf::WaveFront{T},
    d::Real,
    n::Int,
    ctx::RunContext,
    ws::FFTWorkspace,
    curvature,
) where {T}
    ny, nx = size(wf.field)
    f = prepare_fft_field!(ws, wf.field, ny, nx)
    forward, backward = ensure_fft_plans!(ws, ny, nx, fft_planning_style(ctx))
    if d >= 0
        _device_fft!(style, f, forward)
    else
        _device_fft!(style, f, backward)
    end
    _publish_device_fft!(wf, f)
    if curvature === nothing
        ka_scale_field!(wf.field, inv(T(n)))
        return wf
    end
    return _prop_qphase_ka!(wf, curvature, ctx, inv(T(n)))
end

@inline function _signed_fft_step!(
    ::FFTStyle,
    wf::WaveFront,
    d::Real,
    n::Int,
    ctx::RunContext,
    ::FFTWorkspace,
    curvature,
)
    if d >= 0
        f = fft(wf.field) ./ length(wf.field)
        wf.field .= f .* n
    else
        invf = ifft(wf.field) .* length(wf.field)
        wf.field .= invf ./ n
    end
    return curvature === nothing ? wf : prop_qphase(wf, curvature, ctx)
end

"""
    PreparedPropagation

A fixed-sampling, envelope-only PTP, WTS or STW complex-field transform.
Construct with `prepare_propagation`. Derived phase factors are run-immutable;
FFT scratch and plans are retained execution storage. Inputs and outputs are
caller-owned. This object does not advance a `WaveFront`'s geometric state.
"""
struct PreparedPropagation{T,A,Q,R,F,B}
    before::Q
    transfer::R
    after::Q
    field::A
    forward::F
    backward::B
    direction::Int8 # 0: identity, 1: forward, -1: backward, 2: PTP pair
    scale::T
end

@inline _require_envelope_propagation(::EnvelopeOnly) = nothing
@inline _require_envelope_propagation(::CarrierPhaseStyle) =
    throw(ArgumentError("prepared field propagation requires EnvelopeOnly"))

"""
    prepare_propagation(wf, dz, ctx; kind=:ptp, phase_storage=:quadrant)

Prepare the field arithmetic of `prop_ptp`, `prop_wts` or `prop_stw` at `wf`'s
wavelength, sampling, precision and square grid. `kind` selects `:ptp`, `:wts`
or `:stw`; STW assumes spherical input and resolves zero distance to the waist.
Distance is converted to the precision of the reference geometry.
The wavefront is not changed. Cached phase factors use the ordinary backend
arithmetic outside capture. A qualified direct spatial-phase path instead retains
its coefficients and evaluates the same expression during execution. The context's FFT
scratch/plans are shared: callers must serialize all users of that storage.
Use a new preparation when geometry or backend changes.
With `phase_storage=:axes`, separable phases retain two independent folded
axes. Other phases use their usual backend representation. The default
`:quadrant` keeps the existing compact lookup and direct-phase policies.
"""
function prepare_propagation(wf::WaveFront{T}, dz::Real, ctx::RunContext;
        kind::Symbol=:ptp, phase_storage::Symbol=:quadrant) where {T}
    phase_storage in (:axes, :quadrant) ||
        throw(ArgumentError("unknown phase storage: $phase_storage"))
    kind in (:ptp, :wts, :stw) || throw(ArgumentError("unknown propagation kind: $kind"))
    _require_envelope_propagation(carrier_phase_style(ctx))
    workspace_float_type(ctx.workspace) === T && typeof(ctx.backend) === typeof(backend_style(typeof(wf.field))) ||
        throw(ArgumentError("prepared propagation context precision/backend differs from wavefront"))
    n = _require_square_propagation_grid(wf, :prepare_propagation)
    d = oftype(wf.z_m, dz)
    kind === :stw && iszero(d) && (d = wf.z_w0_m - wf.z_m)
    isfinite(d) && isfinite(wf.sampling_m) && wf.sampling_m > 0 &&
        isfinite(wf.wavelength_m) && wf.wavelength_m > 0 ||
        throw(ArgumentError("prepared propagation requires finite geometry and positive sampling/wavelength"))
    ws = fft_workspace(ctx)
    field = ensure_fft_scratch!(ws, n, n)
    # FFTW.MEASURE can overwrite its planning storage. Preserve a live field
    # when the caller deliberately invalidated plans on an existing scratch.
    saved = field === wf.field && !ws.plans_valid ? copy(wf.field) : nothing
    forward, backward = try
        ensure_fft_plans!(ws, n, n, fft_planning_style(ctx))
    finally
        saved === nothing || copyto!(wf.field, saved)
    end
    use_axes = phase_storage === :axes && _separable_phase(ctx.backend, field, wf.sampling_m, kind)
    empty = use_axes ? PhaseAxes(similar(field, 0), similar(field, 0)) : similar(field, 0, 0)
    # Direct factors are for backend-qualified spatial phases at field precision.
    phase_style = Val(typeof(wf.sampling_m) === T && _direct_spatial_phase_enabled(field))
    before = after = use_axes ? empty : _empty_spatial_phase(phase_style, field)
    transfer = empty
    scale = inv(T(n))
    direction = Int8(d >= 0 ? 1 : -1)
    if kind === :ptp
        direction = abs(d) < 1e-12 ? Int8(0) : Int8(2)
        if direction != 0
            kphase = _ptp_phase_coefficient(wf, d)
            transfer = use_axes ?
                _phase_axes(ctx.backend, field, kphase, inv(n * wf.sampling_m), scale) :
                _frequency_phase(field, kphase, wf.sampling_m, ctx, scale)
        end
    elseif !(kind === :wts && iszero(d))
        dx = kind === :stw ? wf.wavelength_m * abs(d) / (n * wf.sampling_m) : wf.sampling_m
        phase = if use_axes
            k = iszero(d) ? zero(dx) : _spatial_phase_coefficient(wf, d)
            _phase_axes(ctx.backend, field, k, dx, one(T))
        else
            _prepare_spatial_phase(phase_style, field, wf, d, ctx, dx)
        end
        if kind === :wts
            before = phase
        else
            after = phase
        end
    else
        direction = Int8(0)
    end
    direction == 0 && (scale = one(T))
    # Bind both directions even for identities so every step in a shared train
    # has the same concrete plan type. Device plans pass through unchanged.
    padded = _padded_propagation_ffts!(ws, forward, backward)
    return PreparedPropagation(before, transfer, after, field,
        _propagation_plan(forward, padded), _propagation_plan(backward, padded),
        direction, scale)
end

# The stored axes own their samples. The FFT wrap point still belongs to the
# full grid. Round each phasor to field precision before scaling the x axis.
struct PhaseAxes{T,V<:AbstractVector{T}} <: AbstractMatrix{T}
    x::V
    y::V
end
Adapt.@adapt_structure PhaseAxes
Base.size(p::PhaseAxes) = (length(p.y), length(p.x))
Base.sizeof(p::PhaseAxes) = sizeof(p.x) + sizeof(p.y)
# The eager path starts with a unit complex field. The leading multiply
# also determines the sign of a zero imaginary component at the origin.
Base.@propagate_inbounds Base.getindex(p::PhaseAxes{T}, i::Int, j::Int) where {T} =
    one(T) * (p.x[j] * p.y[i])

_separable_phase(::CPUBackend, field, dx, kind) = true
_separable_phase(::BackendStyle, field, dx, kind) = kind === :ptp ?
    _separable_frequency_phase(field, dx) : _separable_spatial_phase(field, dx)

function _phase_axes(backend, field, k, spacing, scale)
    n = size(field, 1)
    m = fld(n, 2) + 1
    x, y = similar(field, m), similar(field, m)
    _fill_phase_axes!(backend, x, y, n, spacing, k, scale)
    return PhaseAxes(x, y)
end

function _fill_phase_axes!(::CPUBackend, x, y, n, spacing, k, scale)
    # Match the CPU FFT phase loop. In particular, -pi promotes the PTP
    # coefficient even when the wavefront geometry is Float32.
    _fill_fft_order_axis_phase!(x, n, spacing, oftype(spacing, k))
    copyto!(y, x)
    rmul!(x, scale)
    return nothing
end

function _fill_phase_axes!(::BackendStyle, x, y, n, spacing, k, scale)
    ka_fill_fft_order_axis_phases!(x, y, k, spacing, spacing, (n, n), scale)
    return nothing
end

_prepare_phase_quadrant(::BackendStyle) = false
_prepare_phase_quadrant(::AMDGPUBackend) = true

# Start at complex one, as in the full-plane reference. Only the stored
# quadrant is multiplied, but both axes retain the original grid length.
function _unit_phase_quadrant(field)
    m = fld(size(field, 1), 2) + 1
    return fill!(similar(field, m, m), one(eltype(field)))
end

function _separable_phase_quadrant(field, k, spacing, ctx, scale)
    phase = _unit_phase_quadrant(field)
    return _apply_separable_quadratic_phase_ka!(phase, k, spacing, spacing,
        qphase_workspace(ctx), scale, nothing, size(field))
end

# Strided storage alone does not permit host indexing. Device matrices can
# also be strided, so both loop specializations require a CPU context.
function _frequency_phase(field::StridedMatrix, k, dx, ctx::RunContext{<:Any,CPUBackend},
    scale)
    return _apply_fft_quadratic_phase_strided!(_unit_phase_quadrant(field), k, dx,
        qphase_workspace(ctx), scale, size(field))
end

function _frequency_phase(field, k, dx, ctx, scale)
    if _prepare_phase_quadrant(ctx.backend) && _separable_frequency_phase(field, dx)
        return _separable_phase_quadrant(field, k, inv(size(field, 1) * dx), ctx, scale)
    end
    phase = fill!(similar(field), one(eltype(field)))
    _prepare_frequency_phase!(ctx.backend, phase, k, dx, ctx, scale)
    return _compact_propagation_phase(phase)
end

function _prepare_frequency_phase!(::CPUBackend, phase::AbstractMatrix{Complex{T}}, k, dx, ctx, scale) where {T}
    return _apply_fft_quadratic_phase_strided!(phase, k, dx, qphase_workspace(ctx), scale)
end
function _prepare_frequency_phase!(::BackendStyle, phase, k, dx, ctx, scale)
    return _apply_fft_quadratic_phase_ka!(phase, k, dx, qphase_workspace(ctx), scale)
end

# Direct Float32 spatial chirps are cheaper to recompute on the qualified
# CUDA path than to read from a large cache. Keep frequency-domain factors
# cached: their separable Float64 angle evaluation has a different cost.
struct DirectPhaseFactors{T}
    k::T
    dx::T
    active::Bool
end
Base.isempty(phase::DirectPhaseFactors) = !phase.active
_direct_spatial_phase_enabled(::AbstractArray) = false
_empty_spatial_phase(::Val{false},field) = similar(field,0,0)
_empty_spatial_phase(::Val{true},::AbstractMatrix{Complex{T}}) where {T} =
    DirectPhaseFactors(zero(T),one(T),false)

function _prepare_spatial_phase(::Val{false}, field::StridedMatrix{Complex{T}},
    wf, d, ctx::RunContext{<:Any,CPUBackend}, dx) where {T}
    phase = _unit_phase_quadrant(field)
    iszero(d) && return phase
    return _apply_quadratic_phase_strided!(phase, _spatial_phase_coefficient(wf, d),
        dx, dx, qphase_workspace(ctx), one(T), size(field))
end

function _prepare_spatial_phase(::Val{false},field,wf,d,ctx,dx)
    if _prepare_phase_quadrant(ctx.backend) && !iszero(d) && _separable_spatial_phase(field, dx)
        k = _spatial_phase_coefficient(wf, d)
        return _separable_phase_quadrant(field, k, dx, ctx, one(real(eltype(field))))
    end
    phase=similar(field)
    fill!(phase,one(eltype(field)))
    phase_wf=WaveFront(phase,wf.wavelength_m,dx,zero(dx),wf.beam_diameter_m)
    prop_qphase(phase_wf,d,ctx)
    return _compact_propagation_phase(phase)
end
function _prepare_spatial_phase(::Val{true},::AbstractMatrix{Complex{T}},wf,d,ctx,dx) where {T}
    k=iszero(d) ? zero(T) : T(pi/(wf.wavelength_m*d))
    return DirectPhaseFactors(k,T(dx),!iszero(d))
end
@inline function _propagation_phase(phase::DirectPhaseFactors{T},y,x,ny,nx) where {T}
    xx=T(_ka_shifted_index_0based(x-1,nx))*phase.dx
    yy=T(_ka_shifted_index_0based(y-1,ny))*phase.dx
    return one(Complex{T})*cis(phase.k*(xx*xx+yy*yy))
end
_propagation_phase_storage(::DirectPhaseFactors) = nothing

# Quadratic phase is even in each raw FFT coordinate separately. Retain the
# nonnegative magnitudes, including the unique even-grid Nyquist coordinate.
# This copies already evaluated factors; no trig, precision or grouping changes.
_propagation_phase_storage(phase::AbstractMatrix) = phase

function _compact_propagation_phase(phase)
    isempty(phase) && return phase
    ny,nx=size(phase)
    return copy(view(phase,1:fld(ny,2)+1,1:fld(nx,2)+1))
end

# Dense factors are retained as the numerical/performance reference. Compact
# quadratic factors use raw-coordinate magnitude; neither changes values.
@inline function _propagation_phase(phase::AbstractMatrix,y,x,ny,nx)
    iy = size(phase,1)==ny ? y : min(y,ny-y+2)
    ix = size(phase,2)==nx ? x : min(x,nx-x+2)
    @inbounds return phase[iy,ix]
end

@kernel function _propagation_transfer_kernel!(field,phase)
    y,x=@index(Global,NTuple)
    ny,nx=size(field)
    if y<=ny && x<=nx
        @inbounds field[y,x] *= _propagation_phase(phase,y,x,ny,nx)
    end
end

@inline _propagation_input(value, ::Nothing, y, x) = value
@inline _propagation_input(value, multiplier, y, x) = value * multiplier[y, x]
@inline _propagation_input(value, ::Tuple{}, y, x) = value
@inline _propagation_input(value, multipliers::Tuple, y, x) =
    _propagation_input(_propagation_input(value, first(multipliers), y, x),
        Base.tail(multipliers), y, x)

# Checked equal one-based shapes and a single wrap bound every access. Phase
# arrays are empty or the reflected half-axis shape constructed above.
@kernel function _propagation_pack_kernel!(field, input, multiplier, phase, shift)
    y, x = @index(Global, NTuple)
    ny, nx = size(field)
    if y <= ny && x <= nx
        sy, sx = y + shift, x + shift
        sy > ny && (sy -= ny)
        sx > nx && (sx -= nx)
        @inbounds begin
            value = _propagation_input(input[sy, sx], multiplier, sy, sx)
            field[y, x] = isempty(phase) ? value : value * _propagation_phase(phase,y,x,ny,nx)
        end
    end
end

@kernel function _propagation_unpack_kernel!(out, field, phase, scale, multiplier, shift)
    y, x = @index(Global, NTuple)
    ny, nx = size(field)
    if y <= ny && x <= nx
        sy, sx = y + shift, x + shift
        sy > ny && (sy -= ny)
        sx > nx && (sx -= nx)
        @inbounds begin
            value = field[sy, sx] * scale
            value = isempty(phase) ? value : value * _propagation_phase(phase,sy,sx,ny,nx)
            out[y, x] = value * multiplier
        end
    end
end

# Terminal PTP consumers can use the transferred field without materializing it.
# Keep the intermediate field precision and the original transfer → scale →
# after-phase → gain order. Output storage must be disjoint from the raw field.
@kernel function _propagation_transfer_unpack_kernel!(out, field, transfer, phase, scale, multiplier, shift)
    y, x = @index(Global, NTuple)
    ny, nx = size(field)
    if y <= ny && x <= nx
        sy, sx = y + shift, x + shift
        sy > ny && (sy -= ny)
        sx > nx && (sx -= nx)
        @inbounds begin
            # Factor order is guarded by the paired-executor contraction tests.
            value = convert(eltype(field), _propagation_phase(transfer, sy, sx, ny, nx) * field[sy, sx])
            value *= scale
            value = isempty(phase) ? value : value * _propagation_phase(phase, sy, sx, ny, nx)
            out[y, x] = value * multiplier
        end
    end
end

# Independent field batches retain the scalar kernels' multiplication order.
# The third axis labels fields, not a Fourier coordinate. Callers validate
# exactly two square planes and tuple entries, precision/backend and disjoint outputs;
# FFT plans must transform only axes (1,2). Common phase factors are evaluated
# once per coordinate and reused across the independent planes.
@kernel function _propagation_batch_pack_kernel!(field, inputs, masks, edge, before, shift)
    y, x = @index(Global, NTuple)
    n = size(field, 1)
    if y <= n && x <= n
        sy, sx = y + shift, x + shift
        sy > n && (sy -= n)
        sx > n && (sx -= n)
        phase = isempty(before) ? one(eltype(field)) : _propagation_phase(before, y, x, n, n)
        @inbounds for z in 1:2
            value = _propagation_input(inputs[z][sy, sx], masks[z], sy, sx)
            value = _propagation_input(value, edge, sy, sx)
            field[y, x, z] = isempty(before) ? value : value * phase
        end
    end
end
@kernel function _propagation_batch_join_kernel!(field, after, scale, gain, masks, edge, before, shift)
    y, x = @index(Global, NTuple)
    n = size(field, 1)
    if y <= n && x <= n
        sy, sx = y + shift, x + shift
        sy > n && (sy -= n)
        sx > n && (sx -= n)
        post = isempty(after) ? one(eltype(field)) : _propagation_phase(after, y, x, n, n)
        pre = isempty(before) ? one(eltype(field)) : _propagation_phase(before, y, x, n, n)
        @inbounds for z in 1:2
            value = field[y, x, z] * scale
            value = isempty(after) ? value : value * post
            value *= gain
            value = _propagation_input(value, masks[z], sy, sx)
            value = _propagation_input(value, edge, sy, sx)
            field[y, x, z] = isempty(before) ? value : value * pre
        end
    end
end
@kernel function _propagation_batch_transfer_kernel!(field, transfer)
    y, x = @index(Global, NTuple)
    n = size(field, 1)
    if y <= n && x <= n
        phase = _propagation_phase(transfer, y, x, n, n)
        @inbounds for z in 1:2
            field[y, x, z] *= phase
        end
    end
end
@kernel function _propagation_batch_unpack_kernel!(outputs, field, after, scale, gain, shift)
    y, x = @index(Global, NTuple)
    n = size(field, 1)
    if y <= n && x <= n
        sy, sx = y + shift, x + shift
        sy > n && (sy -= n)
        sx > n && (sx -= n)
        phase = isempty(after) ? one(eltype(field)) : _propagation_phase(after, sy, sx, n, n)
        @inbounds for z in 1:2
            value = field[sy, sx, z] * scale
            value = isempty(after) ? value : value * phase
            outputs[z][y, x] = value * gain
        end
    end
end

# On the CPU a complete group can follow a contiguous run of the first
# dimension. Keep the tiled layout for devices, views and partial columns.
@inline _column_groups(field) = false
@inline _column_groups(field::Matrix) = iszero(size(field, 1) % 256)

@inline function _launch_propagation!(kernel, dest, args...)
    backend = get_backend(dest)
    if _column_groups(dest)
        kernel(backend, (256, 1))(dest, args...; ndrange=size(dest))
    else
        kernel(backend, (16, 16))(dest, args...; ndrange=size(dest))
    end
    return nothing
end

"""
    propagate!(out, prepared, input; centered=false, input_multiplier=nothing,
               output_multiplier=1)

Enqueue one prepared field transform. `centered=true` accepts and returns
centered `(y,x)` fields; otherwise both use raw FFT order. Optional input and
output multipliers run before and after the transform, respectively. The sequence of edge,
quadratic phase, FFT scaling and output multiplication is retained; backend
fusion and cached phase evaluation can differ from ordinary execution by roundoff. Input/output may alias each other, but must not alias FFT scratch.
All arrays must have the prepared shape, backend and one-based axes. Input
multipliers may be real or complex at the field's component precision.
Output storage must be a dense matrix or strided view, with independent writable
elements. Structurally mutable storage and indexed output views are rejected.
Synchronize at the caller's completion boundary; do not overlap shared scratch.
"""
function propagate!(out, p::PreparedPropagation{T}, input;
    centered::Bool=false, input_multiplier=nothing, output_multiplier=one(Complex{T})) where {T}
    _check_propagation_fields(out, input, p)
    _check_propagation_multiplier(input_multiplier, input, p.field)
    n = size(p.field, 1)
    _launch_propagation!(_propagation_pack_kernel!, p.field, input, input_multiplier,
        p.before, centered ? fld(n, 2) : 0)
    _propagation_fft!(p)
    _launch_propagation!(_propagation_unpack_kernel!, out, p.field, p.after, p.scale,
        Complex{T}(output_multiplier), centered ? cld(n, 2) : 0)
    return out
end

@inline _check_propagation_multiplier(::Nothing, input, scratch) = nothing
@inline _check_propagation_multiplier(::Tuple{}, input, scratch) = nothing
@inline function _check_propagation_multiplier(multipliers::Tuple, input, scratch)
    _check_propagation_multiplier(first(multipliers), input, scratch)
    return _check_propagation_multiplier(Base.tail(multipliers), input, scratch)
end
@inline function _check_propagation_multiplier(multiplier, input, scratch)
    Base.mightalias(multiplier,scratch) && throw(ArgumentError("prepared propagation multiplier aliases FFT scratch"))
    axes(multiplier) == axes(input) || throw(DimensionMismatch("prepared propagation multiplier axes differ"))
    eltype(multiplier) in (eltype(input),real(eltype(input))) &&
        typeof(get_backend(multiplier)) === typeof(get_backend(input)) ||
        throw(ArgumentError("prepared propagation multiplier precision/backend differs"))
    return nothing
end

# Join adjacent transforms while their scratch remains in raw FFT order.
# Each arithmetic step matches an unpack followed by the next pack. The shifted
# multiplier is read at the corresponding centered coordinate, including odd n.
Base.@propagate_inbounds function _propagation_join_value(value, after, scale, gain,
    input_multiplier, before, y, x, sy, sx, ny, nx)
    value *= scale
    value = isempty(after) ? value : value * _propagation_phase(after,y,x,ny,nx)
    value *= gain
    value = _propagation_input(value, input_multiplier, sy, sx)
    return isempty(before) ? value : value * _propagation_phase(before,y,x,ny,nx)
end

@kernel function _propagation_join_kernel!(field, after, scale, output_multiplier,
    input_multiplier, before, shift)
    y, x = @index(Global, NTuple)
    ny, nx = size(field)
    if y <= ny && x <= nx
        sy, sx = y + shift, x + shift
        sy > ny && (sy -= ny)
        sx > nx && (sx -= nx)
        @inbounds field[y,x] = _propagation_join_value(field[y,x], after, scale,
            output_multiplier, input_multiplier, before, y, x, sy, sx, ny, nx)
    end
end

@inline _propagation_join_values(value, ::Tuple{}, y, x, sy, sx, ny, nx) = value
Base.@propagate_inbounds function _propagation_join_values(value, joins::Tuple, y, x, sy, sx, ny, nx)
    after, scale, gain, input, before = first(joins)
    # Carry field precision across each boundary where a single join would store.
    next_value = convert(typeof(value),
        _propagation_join_value(value, after, scale, gain, input, before, y, x, sy, sx, ny, nx))
    return _propagation_join_values(next_value, Base.tail(joins), y, x, sy, sx, ny, nx)
end

@kernel function _propagation_fused_joins_kernel!(field, joins, shift)
    y, x = @index(Global, NTuple)
    ny, nx = size(field)
    if y <= ny && x <= nx
        sy, sx = y + shift, x + shift
        sy > ny && (sy -= ny)
        sx > nx && (sx -= nx)
        @inbounds field[y,x] = _propagation_join_values(field[y,x], joins, y, x, sy, sx, ny, nx)
    end
end

"""
    propagate!(out, transforms::Tuple, input; centered=false,
        input_multipliers=map(_ -> nothing, transforms),
        output_multipliers=map(_ -> 1, transforms))

Execute adjacent prepared transforms using the same FFT scratch. This
preserves each transform's multiplications and scaling and combines successive
input and output mappings into raw-order field passes between FFTs.
An input multiplier may be a tuple of sampled multipliers, applied in order.
The outer input/output multiplier collections must be tuples.
Input/output and scratch contracts are the same as the single-transform method.
"""
function propagate!(out, transforms::Tuple{P,Vararg{P}}, input; centered::Bool=false,
    input_multipliers::Tuple=map(_ -> nothing,transforms),
    output_multipliers::Tuple=map(_ -> 1,transforms)) where {T,P<:PreparedPropagation{T}}
    length(input_multipliers)==length(output_multipliers)==length(transforms) ||
        throw(DimensionMismatch("prepared propagation multiplier counts differ"))
    initial=first(transforms)
    all(p -> p.field===initial.field,transforms) ||
        throw(ArgumentError("adjacent propagation requires shared FFT scratch"))
    _check_propagation_fields(out,input,initial)
    _check_propagation_multiplier(input_multipliers, input, initial.field)
    shift = centered ? fld(size(initial.field, 1), 2) : 0
    _launch_propagation!(_propagation_pack_kernel!, initial.field, input,
        first(input_multipliers), initial.before, shift)
    _propagation_fft!(initial)
    _propagation_continue!(out,initial,Base.tail(transforms),Base.tail(input_multipliers),
        output_multipliers,shift,())
    return out
end

@inline _propagation_gain(field, ::Nothing) = one(eltype(field))
@inline _propagation_gain(field, gains::Tuple) = eltype(field)(first(gains))
@inline _next_propagation_gains(::Nothing) = nothing
@inline _next_propagation_gains(gains::Tuple) = Base.tail(gains)

@inline _launch_propagation_joins!(field, ::Tuple{}, shift) = nothing
@inline function _launch_propagation_joins!(field, joins::Tuple{Tuple}, shift)
    after, scale, gain, input, before = first(joins)
    return _launch_propagation!(_propagation_join_kernel!, field, after, scale,
        gain, input, before, shift)
end
@inline function _launch_propagation_joins!(field, joins::Tuple, shift)
    return _launch_propagation!(_propagation_fused_joins_kernel!, field, joins, shift)
end

# Only identity transforms permit another join to use the current pass. Cap the
# group at three to bound the number of specialized kernel arguments and work.
# Keep recursive calls out of line so schedules do not inline every grouping.
@noinline function _propagation_continue!(destination, previous, remaining::Tuple, inputs, gains, shift, pending)
    next = first(remaining)
    field = previous.field
    joins = (pending..., (previous.after, previous.scale, _propagation_gain(field, gains), first(inputs), next.before))
    if next.direction != 0 || length(joins) == 3
        _launch_propagation_joins!(field, joins, shift)
        _propagation_fft!(next)
        return _propagation_continue!(destination, next, Base.tail(remaining), Base.tail(inputs),
            _next_propagation_gains(gains), shift, ())
    end
    return _propagation_continue!(destination, next, Base.tail(remaining), Base.tail(inputs),
        _next_propagation_gains(gains), shift, joins)
end

@inline function _propagation_continue!(out, previous, ::Tuple{}, ::Tuple{}, gains::Tuple, shift, pending)
    field = previous.field
    _launch_propagation_joins!(field, pending, shift)
    output_shift = iszero(shift) ? 0 : size(field,1) - shift
    return _launch_propagation!(_propagation_unpack_kernel!, out, field, previous.after,
        previous.scale, _propagation_gain(field, gains), output_shift)
end

@inline function _propagation_continue!(terminal, previous, ::Tuple{}, ::Tuple{}, ::Nothing, shift, pending)
    tail, empty = terminal
    field = previous.field
    joins = (pending..., (previous.after, previous.scale, one(eltype(field)), tail, empty))
    _launch_propagation_joins!(field, joins, shift)
    return nothing
end

function _check_propagation_fields(out, input, p)
    size(out) == size(input) == size(p.field) || throw(DimensionMismatch("prepared propagation field shapes differ"))
    Base.require_one_based_indexing(out, input)
    eltype(out) === eltype(input) === eltype(p.field) ||
        throw(ArgumentError("prepared propagation field precisions differ"))
    _check_parallel_output(out)
    typeof(get_backend(out)) === typeof(get_backend(input)) === typeof(get_backend(p.field)) ||
        throw(ArgumentError("prepared propagation field backends differ"))
    (Base.mightalias(out, p.field) || Base.mightalias(input, p.field)) &&
        throw(ArgumentError("prepared propagation requires separate FFT scratch"))
    return nothing
end

@inline function _propagation_fft!(p)
    if p.direction == 2
        p.forward * p.field
        _launch_propagation!(_propagation_transfer_kernel!, p.field, p.transfer)
        p.backward * p.field
    elseif p.direction == 1
        p.forward * p.field
    elseif p.direction == -1
        p.backward * p.field
    end
    return nothing
end

# Private raw-order train execution: the live wavefront is exactly the shared
# FFT scratch. Zero shifts make every elementwise in-place access independent.
# The public centered/input-output API deliberately keeps its stricter alias rule.
function _propagate_inplace!(prepared::Tuple{P,Vararg{P}},inputs::Tuple,tail::Tuple,empty) where {P<:PreparedPropagation}
    length(prepared)==length(inputs) || throw(ArgumentError("prepared train multiplier count differs"))
    initial=first(prepared);field=initial.field
    isempty(empty) || throw(ArgumentError("prepared train terminal before factors must be empty"))
    all(p->p.field===field,prepared) || throw(ArgumentError("prepared train requires identical FFT storage"))
    _check_propagation_multiplier(inputs, field, field)
    _check_propagation_multiplier(tail,field,field)
    if !isempty(first(inputs)) || !isempty(initial.before)
        _launch_propagation!(_propagation_pack_kernel!, field, field, first(inputs),
            initial.before, 0)
    end
    _propagation_fft!(initial)
    _propagation_continue!((tail,empty),initial,Base.tail(prepared),Base.tail(inputs),nothing,0,())
    return field
end
