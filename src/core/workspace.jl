@inline workspace_vector(::Type{A}, ::Type{T}, n::Integer=0) where {A<:AbstractArray,T<:AbstractFloat} =
    Vector{T}(undef, n)

@inline workspace_complex_vector(::Type{A}, ::Type{T}, n::Integer=0) where {A<:AbstractArray,T<:AbstractFloat} =
    Vector{Complex{T}}(undef, n)

@inline workspace_matrix(::Type{A}, ::Type{T}, ny::Integer=0, nx::Integer=0) where {A<:AbstractArray,T<:AbstractFloat} =
    Matrix{T}(undef, ny, nx)

@inline workspace_complex_matrix(::Type{A}, ::Type{T}, ny::Integer=0, nx::Integer=0) where {A<:AbstractArray,T<:AbstractFloat} =
    Matrix{Complex{T}}(undef, ny, nx)

@inline function _ensure_workspace_vector(a::Vector{T}, n::Integer) where {T}
    length(a) == n || resize!(a, n)
    return a
end

@inline function _ensure_workspace_vector(a::AbstractVector{T}, n::Integer) where {T}
    size(a, 1) == n && return a
    return similar(a, T, n)
end

@inline function _ensure_workspace_matrix(a::Matrix{T}, ny::Integer, nx::Integer) where {T}
    size(a) == (ny, nx) && return a
    return Matrix{T}(undef, ny, nx)
end

@inline function _ensure_workspace_matrix(a::AbstractMatrix{T}, ny::Integer, nx::Integer) where {T}
    size(a) == (ny, nx) && return a
    return similar(a, T, ny, nx)
end

@inline function _fft_shifted_index_0based(p::Int, n::Int)
    c = n ÷ 2
    cut = n - c - 1
    return p <= cut ? p : (p - n)
end

mutable struct InterpWorkspace{T<:AbstractFloat,VX<:AbstractVector{T},VY<:AbstractVector{T}}
    xcoords::VX
    ycoords::VY
end

InterpWorkspace(::Type{T}=Float64) where {T<:AbstractFloat} = InterpWorkspace(Matrix, T)

function InterpWorkspace(::Type{A}, ::Type{T}=Float64) where {A<:AbstractArray,T<:AbstractFloat}
    P = workspace_backend_array_type(A)
    P === A || return InterpWorkspace(P, T)
    xcoords = workspace_vector(A, T, 0)
    ycoords = workspace_vector(A, T, 0)
    return InterpWorkspace{T,typeof(xcoords),typeof(ycoords)}(xcoords, ycoords)
end

@inline function ensure_interp_axes!(ws::InterpWorkspace, nx::Integer, ny::Integer)
    ws.xcoords = _ensure_workspace_vector(ws.xcoords, nx)
    ws.ycoords = _ensure_workspace_vector(ws.ycoords, ny)
    return ws.xcoords, ws.ycoords
end

mutable struct MaskWorkspace{
    T<:AbstractFloat,
    M<:AbstractMatrix{T},
    VX<:AbstractVector{T},
    VY<:AbstractVector{T},
    RV<:AbstractVector{Complex{T}},
    RW,
}
    mask::M
    valid::Bool
    xverts::VX
    yverts::VY
    reduction_scratch::RV
    reduction_workspace::RW
    reduction_workspace_length::Int
end

MaskWorkspace(::Type{T}=Float64) where {T<:AbstractFloat} = MaskWorkspace(Matrix, T)

function MaskWorkspace(::Type{A}, ::Type{T}=Float64) where {A<:AbstractArray,T<:AbstractFloat}
    P = workspace_backend_array_type(A)
    P === A || return MaskWorkspace(P, T)
    mask = workspace_matrix(A, T, 0, 0)
    # Polygon/irregular-vertex setup still runs on the host, so these remain
    # CPU vectors even when the reusable mask buffer itself is backend-native.
    xverts = Vector{T}(undef, 0)
    yverts = Vector{T}(undef, 0)
    reduction_scratch = workspace_complex_vector(A, T, 0)
    reduction_workspace = _mask_reduction_workspace(mask)
    return MaskWorkspace{T,typeof(mask),typeof(xverts),typeof(yverts),typeof(reduction_scratch),typeof(reduction_workspace)}(
        mask,
        false,
        xverts,
        yverts,
        reduction_scratch,
        reduction_workspace,
        0,
    )
end

@inline function ensure_mask_buffer!(ws::MaskWorkspace{T}, ny::Integer, nx::Integer) where {T}
    if !(ws.valid && size(ws.mask) == (ny, nx))
        ws.mask = _ensure_workspace_matrix(ws.mask, ny, nx)
        ws.valid = true
    end
    return ws.mask
end

@inline function ensure_mask_vertices!(ws::MaskWorkspace{T}, nverts::Integer) where {T}
    ws.xverts = _ensure_workspace_vector(ws.xverts, nverts)
    ws.yverts = _ensure_workspace_vector(ws.yverts, nverts)
    return ws.xverts, ws.yverts
end

@inline function ensure_mask_reduction_scratch!(ws::MaskWorkspace{T}, n::Integer) where {T}
    if length(ws.reduction_scratch) < n
        ws.reduction_scratch = _ensure_workspace_vector(ws.reduction_scratch, n)
    end
    return ws.reduction_scratch
end

const FFTWFwdPlan2D{T} = FFTW.cFFTWPlan{Complex{T},-1,true,2,Tuple{Int,Int}}
const FFTWBwdPlan2D{T} = FFTW.cFFTWPlan{Complex{T},1,true,2,Tuple{Int,Int}}
const MaybeFFTWFwdPlan2D{T} = Union{Nothing,FFTWFwdPlan2D{T}}
const MaybeFFTWBwdPlan2D{T} = Union{Nothing,FFTWBwdPlan2D{T}}

# Ordinary and prepared propagation share a private execution buffer.
# The live wavefront and its dense FFT scratch keep their original identity.
struct PaddedPropagationFFTs
    storage::Matrix{ComplexF32}
    forward::FFTWFwdPlan2D{Float32}
    backward::FFTWBwdPlan2D{Float32}
end

mutable struct _SignedFFTs
    const strided_forward::_AxisFFT{-1}
    const strided_backward::_AxisFFT{1}
    const column_forward::_AxisFFT{-1}
    const column_backward::_AxisFFT{1}
    team::Union{Nothing,_FieldTeam{Float32}}
end

mutable struct FFTWorkspace{
    T<:AbstractFloat,
    RHO<:AbstractMatrix{T},
    SCR<:AbstractMatrix{Complex{T}},
    RS<:AbstractMatrix{T},
    FP,
    BP,
}
    rho2::RHO
    scratch::SCR
    real_scratch::RS
    forward_plan::FP
    backward_plan::BP
    nx::Int
    ny::Int
    dx::T
    plan_flags::UInt32
    valid::Bool
    scratch_valid::Bool
    real_scratch_valid::Bool
    plans_valid::Bool
    # missing marks an eligible pair awaiting its first ordinary propagation.
    padded::Union{Missing,Nothing,PaddedPropagationFFTs}
    signed::Union{Nothing,_SignedFFTs}
end

function FFTWorkspace(::Type{T}=Float64) where {T<:AbstractFloat}
    rho2 = Matrix{T}(undef, 0, 0)
    scratch = Matrix{Complex{T}}(undef, 0, 0)
    real_scratch = Matrix{T}(undef, 0, 0)
    return FFTWorkspace{T,typeof(rho2),typeof(scratch),typeof(real_scratch),MaybeFFTWFwdPlan2D{T},MaybeFFTWBwdPlan2D{T}}(
        rho2,
        scratch,
        real_scratch,
        nothing,
        nothing,
        0,
        0,
        zero(T),
        zero(UInt32),
        false,
        false,
        false,
        false,
        nothing,
        nothing,
    )
end

function FFTWorkspace(::Type{A}, ::Type{T}=Float64) where {A<:AbstractArray,T<:AbstractFloat}
    P = workspace_backend_array_type(A)
    P === A || return FFTWorkspace(P, T)
    rho2 = workspace_matrix(A, T, 0, 0)
    scratch = workspace_complex_matrix(A, T, 0, 0)
    real_scratch = workspace_matrix(A, T, 0, 0)
    return FFTWorkspace{T,typeof(rho2),typeof(scratch),typeof(real_scratch),MaybeFFTWFwdPlan2D{T},MaybeFFTWBwdPlan2D{T}}(
        rho2,
        scratch,
        real_scratch,
        nothing,
        nothing,
        0,
        0,
        zero(T),
        zero(UInt32),
        false,
        false,
        false,
        false,
        nothing,
        nothing,
    )
end

@inline function ensure_rho2_map!(ws::FFTWorkspace{T}, ny::Integer, nx::Integer, dx::Real) where {T}
    dxT = T(dx)
    if !(ws.valid && ws.nx == nx && ws.ny == ny && ws.dx == dxT)
        ws.rho2 = _ensure_workspace_matrix(ws.rho2, ny, nx)
        _fill_fft_order_rho2!(backend_style(typeof(ws.rho2)), ws.rho2, dxT)
        ws.nx = nx
        ws.ny = ny
        ws.dx = dxT
        ws.valid = true
    end
    return ws.rho2
end

@inline function ensure_fft_scratch!(ws::FFTWorkspace{T}, ny::Integer, nx::Integer) where {T}
    if !(ws.scratch_valid && size(ws.scratch) == (ny, nx))
        ws.scratch = _ensure_workspace_matrix(ws.scratch, ny, nx)
        ws.scratch_valid = true
        ws.plans_valid = false
    end
    return ws.scratch
end

@inline function prepare_fft_field!(ws::FFTWorkspace, field::AbstractMatrix, ny::Integer, nx::Integer)
    scratch = ensure_fft_scratch!(ws, ny, nx)
    if scratch !== field
        copyto!(scratch, field)
    end
    return scratch
end

@inline function ensure_fft_real_scratch!(ws::FFTWorkspace{T}, ny::Integer, nx::Integer) where {T}
    if !(ws.real_scratch_valid && size(ws.real_scratch) == (ny, nx))
        ws.real_scratch = _ensure_workspace_matrix(ws.real_scratch, ny, nx)
        ws.real_scratch_valid = true
    end
    return ws.real_scratch
end

@inline fftw_flags(::FFTEstimateStyle) = FFTW.ESTIMATE
@inline fftw_flags(::FFTMeasureStyle) = FFTW.MEASURE
@inline fftw_flags(::FFTPlanningStyle) = FFTW.ESTIMATE

abstract type FFTPlanExecStyle end
struct FFTPlanAvailableStyle <: FFTPlanExecStyle end
struct FFTPlanUnavailableStyle <: FFTPlanExecStyle end

@inline fft_plan_exec_style(::Type{<:StridedMatrix}) = FFTPlanAvailableStyle()
@inline fft_plan_exec_style(::Type{<:AbstractMatrix}) = FFTPlanUnavailableStyle()

@inline function _ensure_fft_plans!(
    ::FFTPlanAvailableStyle,
    ws::FFTWorkspace{T},
    ny::Integer,
    nx::Integer,
    planning::FFTPlanningStyle,
) where {T}
    ensure_fft_scratch!(ws, ny, nx)
    flags = fftw_flags(planning)
    if !(ws.plans_valid && ws.forward_plan !== nothing && ws.backward_plan !== nothing && ws.plan_flags == flags)
        _plan_dense_ffts!(ws, ny, nx, flags)
    end
    return ws.forward_plan::FFTWFwdPlan2D{T}, ws.backward_plan::FFTWBwdPlan2D{T}
end

# Keep planning out of the valid-plan path so its callers can inline the
# two plan accesses without allocating the returned tuple.
@noinline function _plan_dense_ffts!(ws::FFTWorkspace{T}, ny, nx, flags) where {T}
    # MEASURE may overwrite its input, which could otherwise be the live field.
    planning_scratch = similar(ws.scratch)
    fill!(planning_scratch, zero(eltype(planning_scratch)))
    # The dense plans retain the worker count selected while they are made.
    forward_plan, backward_plan, workers, signed = FFTW.@exclusive begin
        workers = FFTW.get_num_threads()
        forward = FFTW.plan_fft!(planning_scratch; flags)
        backward = FFTW.plan_bfft!(planning_scratch; flags)
        signed = _signed_fft_eligible(ws.scratch, flags, workers) ?
            _plan_signed_ffts!(planning_scratch) : nothing
        (forward, backward, workers, signed)
    end
    reason = _padding_eligibility(T, ny, nx, flags, workers)
    if reason !== :eligible
        @debug "Dense propagation FFT" reason T ny nx flags workers
    end
    ws.padded = reason === :eligible ? missing : nothing
    ws.signed = signed
    ws.forward_plan = forward_plan
    ws.backward_plan = backward_plan
    ws.plan_flags = flags
    ws.plans_valid = true
    return nothing
end

@inline function ensure_fft_plans!(ws::FFTWorkspace, ny::Integer, nx::Integer, planning::FFTPlanningStyle=FFTEstimateStyle())
    return _ensure_fft_plans!(fft_plan_exec_style(typeof(ws.scratch)), ws, ny, nx, planning)
end

# Bound this choice to the measured grid, precision and execution budget.
# Prepare both directions before the caller exports FFTW wisdom.
_signed_fft_eligible(field, flags, workers) = false
function _signed_fft_eligible(field::Matrix{ComplexF32}, flags, workers)
    return Sys.ARCH === :x86_64 && FFTW.fftw_provider == "fftw" &&
        flags == FFTW.MEASURE && size(field) == (1024, 1024) &&
        workers == 8 && Threads.nthreads(:default) >= 8
end

function _plan_signed_ffts!(scratch)
    pf = FFTW.plan_fft!(scratch, (2,); flags=FFTW.MEASURE)
    pb = FFTW.plan_bfft!(scratch, (2,); flags=FFTW.MEASURE)
    columns = view(scratch, :, 1:64)
    cf, cb = FFTW.set_num_threads(1) do
        (FFTW.plan_fft!(columns, (1,); flags=FFTW.MEASURE),
            FFTW.plan_bfft!(columns, (1,); flags=FFTW.MEASURE))
    end
    return _SignedFFTs(pf, pb, cf, cb, nothing)
end

@inline function _signed_ffts!(ws)
    plans = ws.signed
    isnothing(plans) && return nothing
    policy = cpu_inner_kernel_policy()
    policy.enabled && !policy.outer_parallel && length(ws.scratch) >= policy.min_elems ||
        return nothing
    # Only ordinary signed propagation needs these helpers.
    isnothing(plans.team) && (plans.team = _field_team(Float32, 8))
    return plans
end

function _padding_eligibility(T, ny, nx, flags, workers)
    T === Float32 || return :precision
    Sys.ARCH === :x86_64 || return :architecture
    FFTW.fftw_provider == "fftw" || return :provider
    ny == nx && ny in (512, 1024, 3072, 4096) || return :grid
    flags == FFTW.ESTIMATE || return :planning_flags
    workers == 1 || return :workers
    return :eligible
end

function _padding_reason(forward, backward)
    any(isempty, forward) && return :forward_unavailable
    first(forward) == last(forward) || return :forward_mismatch
    any(isempty, backward) && return :backward_unavailable
    first(backward) == last(backward) || return :backward_mismatch
    return :matching
end

# On these dense ComplexF32 grids the column stride is a multiple of 4096
# bytes. On x86 this stride can dominate single-threaded FFTW execution.
# Three extra cache lines separate adjacent columns in the execution buffer.
function _plan_padded_propagation_ffts(field::Matrix{ComplexF32}, forward, backward)
    ny, nx = size(field)
    storage = Matrix{ComplexF32}(undef, ny + 24, nx)
    scratch = view(storage, 1:ny, :)
    # This scoped setting takes FFTW's planner lock for both plans and their
    # printed decompositions, and restores the current process setting.
    pf, pb, reason = FFTW.set_num_threads(1) do
        pf = FFTW.plan_fft!(scratch; flags=FFTW.ESTIMATE)
        pb = FFTW.plan_bfft!(scratch; flags=FFTW.ESTIMATE)
        # Imported wisdom or different strides can change the arithmetic.
        reason = _padding_reason(
            (FFTW.sprint_plan(forward), FFTW.sprint_plan(pf)),
            (FFTW.sprint_plan(backward), FFTW.sprint_plan(pb)))
        (pf, pb, reason)
    end
    @debug "Propagation FFT layout" reason ny nx workers=1 flags=FFTW.ESTIMATE
    reason === :matching || return nothing
    return PaddedPropagationFFTs(storage, pf, pb)
end

_padded_propagation_ffts!(ws, forward, backward) = nothing

function _padded_propagation_ffts!(ws::FFTWorkspace{Float32,<:Any,Matrix{ComplexF32}},
        forward, backward)
    if ismissing(ws.padded)
        ws.padded = _plan_padded_propagation_ffts(ws.scratch, forward, backward)
    end
    return ws.padded::Union{Nothing,PaddedPropagationFFTs}
end

# Bind one direction to the shared buffer at preparation, outside the frame loop.
struct PaddedFFTPlan{P}
    storage::Matrix{ComplexF32}
    plan::P
end

@inline _propagation_plan(plan, ::Nothing) = plan
@inline _propagation_plan(::FFTWFwdPlan2D, p::PaddedPropagationFFTs) =
    PaddedFFTPlan(p.storage, p.forward)
@inline _propagation_plan(::FFTWBwdPlan2D, p::PaddedPropagationFFTs) =
    PaddedFFTPlan(p.storage, p.backward)

# Exactly one of these matrices is the padded workspace. Iterate each
# contiguous run directly, leaving the unused end of every column alone.
function _copy_fft_columns!(dest, src)
    axes(dest) == axes(src) || throw(DimensionMismatch("FFT field axes differ"))
    @inbounds for j in axes(src, 2)
        @simd for i in axes(src, 1)
            dest[i, j] = src[i, j]
        end
    end
    return dest
end

# Like FFTW's in-place plans, multiplication overwrites and returns the input.
function Base.:*(p::PaddedFFTPlan, field::Matrix{ComplexF32})
    scratch = view(p.storage, 1:size(p.plan, 1), :)
    _copy_fft_columns!(scratch, field)
    LinearAlgebra.mul!(scratch, p.plan, scratch)
    return _copy_fft_columns!(field, scratch)
end

@inline _propagation_fft!(field, plan, ::Nothing) = LinearAlgebra.mul!(field, plan, field)
@inline _propagation_fft!(field, plan, p::PaddedPropagationFFTs) =
    _propagation_plan(plan, p) * field

@inline function _ensure_fft_plans!(
    ::FFTPlanUnavailableStyle,
    ws::FFTWorkspace,
    ny::Integer,
    nx::Integer,
    planning::FFTPlanningStyle,
)
    _ = ws
    _ = ny
    _ = nx
    _ = planning
    throw(ArgumentError("FFT plans are only available for strided CPU workspaces"))
end

@inline function _fill_fft_order_rho2!(::CPUBackend, rho2::AbstractMatrix{T}, dx::T) where {T<:AbstractFloat}
    ny, nx = size(rho2)
    inv_dy = inv(T(ny) * dx)
    inv_dx = inv(T(nx) * dx)
    @inbounds for j in 1:nx
        fx = T(_fft_shifted_index_0based(j - 1, nx)) * inv_dx
        fx2 = fx * fx
        for i in 1:ny
            fy = T(_fft_shifted_index_0based(i - 1, ny)) * inv_dy
            rho2[i, j] = fx2 + fy * fy
        end
    end
    return rho2
end

@inline function _fill_fft_order_rho2!(::CUDABackend, rho2::AbstractMatrix{T}, dx::T) where {T<:AbstractFloat}
    return ka_fill_fft_order_rho2!(rho2, dx)
end

@inline function _fill_fft_order_rho2!(::AMDGPUBackend, rho2::AbstractMatrix{T}, dx::T) where {T<:AbstractFloat}
    return ka_fill_fft_order_rho2!(rho2, dx)
end

@inline function fill_affine_axis!(
    ::AxisFillLoopExecStyle,
    out::AbstractVector{T},
    origin::T,
    scale::T,
    offset::T,
) where {T<:AbstractFloat}
    @inbounds for i in eachindex(out)
        out[i] = (T(i - 1) - origin) * scale + offset
    end
    return out
end

@inline function fill_affine_axis!(
    ::AxisFillKAExecStyle,
    out::AbstractVector,
    origin,
    scale,
    offset,
)
    return ka_fill_affine_axis!(out, origin, scale, offset)
end

@inline function fill_affine_axes!(
    ::AxisFillLoopExecStyle,
    xout::AbstractVector{T},
    yout::AbstractVector{T},
    xorigin::T,
    yorigin::T,
    xscale::T,
    yscale::T,
    xoffset::T,
    yoffset::T,
) where {T<:AbstractFloat}
    fill_affine_axis!(AxisFillLoopExecStyle(), xout, xorigin, xscale, xoffset)
    fill_affine_axis!(AxisFillLoopExecStyle(), yout, yorigin, yscale, yoffset)
    return xout, yout
end

@inline function fill_affine_axes!(
    ::AxisFillKAExecStyle,
    xout::AbstractVector,
    yout::AbstractVector,
    xorigin,
    yorigin,
    xscale,
    yscale,
    xoffset,
    yoffset,
)
    return ka_fill_affine_axes!(xout, yout, xorigin, yorigin, xscale, yscale, xoffset, yoffset)
end

@inline function reset_workspace!(ws::InterpWorkspace)
    return ws
end

@inline function reset_workspace!(ws::MaskWorkspace)
    ws.valid = false
    ws.xverts = _ensure_workspace_vector(ws.xverts, 0)
    ws.yverts = _ensure_workspace_vector(ws.yverts, 0)
    return ws
end

@inline function reset_workspace!(ws::FFTWorkspace)
    ws.valid = false
    ws.scratch_valid = false
    ws.real_scratch_valid = false
    ws.plans_valid = false
    ws.padded = nothing
    ws.signed = nothing
    ws.forward_plan = nothing
    ws.backward_plan = nothing
    ws.nx = 0
    ws.ny = 0
    ws.dx = zero(eltype(ws.rho2))
    ws.plan_flags = zero(UInt32)
    return ws
end

mutable struct SamplingWorkspace{T<:AbstractFloat,MX<:AbstractMatrix{T},MY<:AbstractMatrix{T}}
    tablex::MX
    tabley::MY
end

SamplingWorkspace(::Type{T}=Float64) where {T<:AbstractFloat} = SamplingWorkspace(Matrix, T)

function SamplingWorkspace(::Type{A}, ::Type{T}=Float64) where {A<:AbstractArray,T<:AbstractFloat}
    P = workspace_backend_array_type(A)
    P === A || return SamplingWorkspace(P, T)
    tablex = workspace_matrix(A, T, 0, 0)
    tabley = workspace_matrix(A, T, 0, 0)
    return SamplingWorkspace{T,typeof(tablex),typeof(tabley)}(tablex, tabley)
end

@inline function ensure_sampling_tables!(ws::SamplingWorkspace{T}, nx::Integer, ny::Integer, k::Integer) where {T}
    ws.tablex = _ensure_workspace_matrix(ws.tablex, nx, k)
    ws.tabley = _ensure_workspace_matrix(ws.tabley, ny, k)
    return ws.tablex, ws.tabley
end

@inline function reset_workspace!(ws::SamplingWorkspace)
    return ws
end

mutable struct QPhaseWorkspace{T<:AbstractFloat,VX<:AbstractVector{Complex{T}},VY<:AbstractVector{Complex{T}}}
    xphase::VX
    yphase::VY
    # missing until the first eligible dense call, nothing for serial FFTW.
    team::Union{Missing,Nothing,_FieldTeam{T}}
end

QPhaseWorkspace(::Type{T}=Float64) where {T<:AbstractFloat} = QPhaseWorkspace(Matrix, T)

function QPhaseWorkspace(::Type{A}, ::Type{T}=Float64) where {A<:AbstractArray,T<:AbstractFloat}
    P = workspace_backend_array_type(A)
    P === A || return QPhaseWorkspace(P, T)
    xphase = workspace_complex_vector(A, T, 0)
    yphase = workspace_complex_vector(A, T, 0)
    return QPhaseWorkspace{T,typeof(xphase),typeof(yphase)}(xphase, yphase, missing)
end

@inline function ensure_qphase_vectors!(ws::QPhaseWorkspace{T}, nx::Integer, ny::Integer) where {T}
    ws.xphase = _ensure_workspace_vector(ws.xphase, nx)
    ws.yphase = _ensure_workspace_vector(ws.yphase, ny)
    return ws.xphase, ws.yphase
end

@inline function reset_workspace!(ws::QPhaseWorkspace)
    ws.team = missing
    return ws
end

mutable struct ProperWorkspace{
    T<:AbstractFloat,
    IW<:InterpWorkspace{T},
    MW<:MaskWorkspace{T},
    FW<:FFTWorkspace{T},
    SW<:SamplingWorkspace{T},
    QW<:QPhaseWorkspace{T},
}
    interp::IW
    mask::MW
    fft::FW
    sampling::SW
    qphase::QW
end

ProperWorkspace(::Type{T}=Float64) where {T<:AbstractFloat} = ProperWorkspace(Matrix, T)

function ProperWorkspace(::Type{A}, ::Type{T}=Float64) where {A<:AbstractArray,T<:AbstractFloat}
    P = workspace_backend_array_type(A)
    P === A || return ProperWorkspace(P, T)
    interp = InterpWorkspace(A, T)
    mask = MaskWorkspace(A, T)
    fft = FFTWorkspace(A, T)
    sampling = SamplingWorkspace(A, T)
    qphase = QPhaseWorkspace(A, T)
    return ProperWorkspace{T,typeof(interp),typeof(mask),typeof(fft),typeof(sampling),typeof(qphase)}(interp, mask, fft, sampling, qphase)
end

@inline function reset_workspace!(ws::ProperWorkspace)
    reset_workspace!(ws.interp)
    reset_workspace!(ws.mask)
    reset_workspace!(ws.fft)
    reset_workspace!(ws.sampling)
    reset_workspace!(ws.qphase)
    return ws
end

@inline workspace_backend_array_type(ws::ProperWorkspace) = workspace_backend_array_type(typeof(field_backend_template(ws)))

@inline function fresh_workspace(ws::ProperWorkspace{T}) where {T<:AbstractFloat}
    return ProperWorkspace(workspace_backend_array_type(ws), T)
end
