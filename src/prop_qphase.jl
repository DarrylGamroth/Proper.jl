@inline function _shifted_index_0based(p::Int, n::Int)
    c = n ÷ 2
    cut = n - c - 1
    return p <= cut ? p : (p - n)
end

@inline function _apply_separable_phase!(field::AbstractMatrix{Complex{T}},
    xphase::AbstractVector{Complex{T}}, yphase::AbstractVector{Complex{T}},
    scale::T=one(T), prescale=nothing) where {T<:AbstractFloat}
    return _phase_columns!(field, xphase, yphase, scale, prescale, axes(field, 2))
end

function _phase_columns!(field, xphase, yphase, scale, prescale, columns)
    ny = size(field, 1)
    @inbounds for j in columns
        xj = scale * xphase[j]
        for i in 1:ny
            # Keep field normalization separate from phase scaling. Moving
            # it into xj changes rounding for non-power-of-two grids.
            value = field[i, j]
            prescale === nothing || (value *= prescale)
            field[i, j] = value * (xj * yphase[i])
        end
    end
    return field
end

# A worker only sees disjoint dense columns. Views, small fields and
# serial or outer-parallel executions keep the ordinary loop.
_field_workers!(ws, field) = nothing
function _field_workers!(ws::QPhaseWorkspace{T,Vector{Complex{T}},Vector{Complex{T}}},
        field::Matrix{Complex{T}}) where {T<:Union{Float32,Float64}}
    length(field) >= 131_072 || return nothing
    Threads.nthreads(:default) > 1 || return nothing
    policy = cpu_inner_kernel_policy()
    policy.enabled && !policy.outer_parallel && length(field) >= policy.min_elems || return nothing
    team = ws.team
    if ismissing(team)
        # Snapshot the planner budget once. In complete CPU replays the
        # last few workers cost more in tail latency than they saved.
        count = FFTW.@exclusive min(4, Threads.nthreads(:default), Int(FFTW.get_num_threads()))
        team = count > 1 ? _field_team(T, count) : nothing
        ws.team = team
    end
    return team
end

function _normalize_fft_field!(field, scale, ws)
    team = _field_workers!(ws, field)
    isnothing(team) && return rmul!(field, scale)
    return _apply_field!(team, field, nothing, nothing, scale, nothing)
end

@inline function _fill_fft_order_axis_phase!(phase::AbstractVector{Complex{T}}, n::Int, spacing::Real, k::Real) where {T<:AbstractFloat}
    @inbounds for p in eachindex(phase)
        x0 = _shifted_index_0based(p - 1, n) * spacing
        phase[p] = cis(k * x0 * x0)
    end
    return phase
end

@inline function _check_fft_order_axis_phase(n::Int, spacing, k)
    # The FFT-order grid includes this largest-magnitude coordinate. For a
    # finite coefficient and spacing, overflow of k*x*x is monotone in abs(x).
    # Nonfinite inputs either produce Inf here or produce no Inf across the
    # axis. Keep cis(NaN) admissible, as in the ordinary phase fill.
    x = -(n ÷ 2) * spacing
    phase = k * x * x
    isinf(phase) && cis(phase)
    return nothing
end

@inline _spatial_phase_coefficient(wf, curvature) =
    pi / (wf.wavelength_m * float(curvature))

@inline function _check_spatial_phase(wf::WaveFrontGeometry, curvature)
    iszero(curvature) && return nothing
    return _check_fft_order_axis_phase(wf.gridsize, wf.sampling_m,
        _spatial_phase_coefficient(wf, curvature))
end

@inline function _quadratic_phase_axes!(ws, grid, spacing_y, spacing_x, k)
    ny, nx = grid
    xphase, yphase = ensure_qphase_vectors!(ws, nx, ny)
    _fill_fft_order_axis_phase!(xphase, nx, spacing_x, k)
    if nx == ny && spacing_x === spacing_y
        copyto!(yphase, xphase)
    else
        _fill_fft_order_axis_phase!(yphase, ny, spacing_y, k)
    end
    return xphase, yphase
end

# The prepared field may hold only the leading quadrant. Generate the axes
# on the full grid so both the frequency pitch and the wrap point are unchanged.
@inline function _apply_quadratic_phase_strided!(field, k, spacing_y, spacing_x,
    ws, scale, grid=size(field), prescale=nothing)
    xphase, yphase = _quadratic_phase_axes!(ws, grid, spacing_y, spacing_x, k)
    # A prepared quadrant is built only once on the full-grid axes.
    team = size(field) == grid ? _field_workers!(ws, field) : nothing
    isnothing(team) && return _apply_separable_phase!(field, xphase, yphase, scale, prescale)
    return _apply_field!(team, field, xphase, yphase, scale, prescale)
end

@inline function _prop_qphase_strided!(wf::WaveFront, c::Real, ws::QPhaseWorkspace, prescale=nothing)
    T = float(real(eltype(wf.field)))
    if iszero(c)
        prescale === nothing || _normalize_fft_field!(wf.field, prescale, ws)
        return wf
    end
    dx = wf.sampling_m
    _apply_quadratic_phase_strided!(wf.field, _spatial_phase_coefficient(wf, c),
        dx, dx, ws, one(T), size(wf.field), prescale)
    return wf
end

@inline function _apply_fft_quadratic_phase_strided!(
    field::AbstractMatrix{Complex{T}},
    kphase::Real,
    dx::Real,
    ws::QPhaseWorkspace{T},
    scale::T=one(T),
    grid=size(field),
) where {T<:AbstractFloat}
    ny, nx = grid
    return _apply_quadratic_phase_strided!(field, oftype(dx, kphase),
        inv(ny * dx), inv(nx * dx), ws, scale, grid)
end

@inline _separable_frequency_phase(field, dx) =
    typeof(dx) !== real(eltype(field)) || ka_separable_phase_enabled(typeof(field), size(field)...)
@inline _separable_spatial_phase(field, dx) =
    typeof(dx) !== real(eltype(field)) || ka_separable_qphase_enabled(typeof(field), size(field)...)

@inline function _apply_separable_quadratic_phase_ka!(
    field::AbstractMatrix{Complex{T}},
    k::Real,
    spacing_y::Real,
    spacing_x::Real,
    ws::QPhaseWorkspace{T},
    scale::T=one(T),
    prescale=nothing,
    grid=size(field),
) where {T<:AbstractFloat}
    ny, nx = grid
    xphase, yphase = ensure_qphase_vectors!(ws, nx, ny)
    ka_fill_fft_order_axis_phases!(xphase, yphase, k, spacing_y, spacing_x)
    # A prepared quadrant uses the original grid's signed FFT coordinates.
    if size(field) != grid
        xphase = view(xphase, axes(field, 2))
        yphase = view(yphase, axes(field, 1))
    end
    ka_apply_separable_phase!(field, xphase, yphase, scale, prescale)
    return field
end

@inline function _apply_fft_quadratic_phase_ka!(
    field::AbstractMatrix{Complex{T}},
    kphase::Real,
    dx::Real,
    ws::QPhaseWorkspace{T},
    scale::T=one(T),
) where {T<:AbstractFloat}
    ny, nx = size(field)
    # Evaluate high-precision phases on two axes and round each phasor once
    # into the workspace. The full-grid multiplication stays at field precision.
    if _separable_frequency_phase(field, dx)
        inv_dy = inv(ny * dx)
        inv_dx = inv(nx * dx)
        return _apply_separable_quadratic_phase_ka!(field, kphase, inv_dy, inv_dx, ws, scale)
    end
    ka_apply_frequency_phase!(field, kphase, dx, scale)
    return field
end

@inline function _prop_qphase_generic!(wf::WaveFront, c::Real)
    c == 0 && return wf
    ny, nx = size(wf.field)
    rsqr = backend_adapt(wf.field, fft_order_rsqr_map(ny, nx, wf.sampling_m))
    wf.field .*= cis.((pi / (wf.wavelength_m * float(c))) .* rsqr)
    return wf
end

@inline function _prop_qphase_ka!(wf::WaveFront, c::Real, ctx::RunContext, prescale=nothing)
    if iszero(c)
        prescale === nothing || ka_scale_field!(wf.field, prescale)
        return wf
    end
    T = real(eltype(wf.field))
    k = _spatial_phase_coefficient(wf, c)
    dx = wf.sampling_m
    if _separable_spatial_phase(wf.field, dx)
        _apply_separable_quadratic_phase_ka!(wf.field, k, dx, dx, qphase_workspace(ctx), one(T), prescale)
    else
        ka_apply_qphase!(wf.field, k, dx, prescale)
    end
    return wf
end

abstract type QPhaseExecStyle end
struct QPhaseLoopExecStyle <: QPhaseExecStyle end
struct QPhaseKAExecStyle <: QPhaseExecStyle end
struct QPhaseBroadcastExecStyle <: QPhaseExecStyle end

@inline qphase_exec_style(::StridedLayout, ::CPUBackend) = QPhaseLoopExecStyle()
@inline qphase_exec_style(::ArrayLayoutStyle, ::CUDABackend) = QPhaseKAExecStyle()
@inline qphase_exec_style(::ArrayLayoutStyle, ::AMDGPUBackend) = QPhaseKAExecStyle()
@inline qphase_exec_style(::ArrayLayoutStyle, ::BackendStyle) = QPhaseBroadcastExecStyle()

@inline _prop_qphase!(::QPhaseLoopExecStyle, wf::WaveFront, c::Real, ctx::RunContext) = _prop_qphase_strided!(wf, c, qphase_workspace(ctx))
@inline _prop_qphase!(::QPhaseKAExecStyle, wf::WaveFront, c::Real, ctx::RunContext) = _prop_qphase_ka!(wf, c, ctx)
@inline _prop_qphase!(::QPhaseBroadcastExecStyle, wf::WaveFront, c::Real, ctx::RunContext) = _prop_qphase_generic!(wf, c)

"""Apply quadratic phase for curvature c (meters)."""
function prop_qphase(wf::WaveFront, c::Real, ctx::RunContext)
    sty = qphase_exec_style(array_layout_style(typeof(wf.field)), ctx.backend)
    return _prop_qphase!(sty, wf, c, ctx)
end

"""Apply quadratic phase for curvature c (meters)."""
function prop_qphase(wf::WaveFront, c::Real)
    return prop_qphase(wf, c, resolve_run_context(wf))
end
