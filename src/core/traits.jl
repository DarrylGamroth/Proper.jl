abstract type BackendStyle end
struct CPUBackend <: BackendStyle end
struct CUDABackend <: BackendStyle end
struct AMDGPUBackend <: BackendStyle end
struct UnknownBackend <: BackendStyle end

const DeviceBackend = Union{CUDABackend,AMDGPUBackend}

# Views and lazy wrappers keep the parent's device. Scratch and FFT plans
# use the underlying storage type, independently of the wrapper's strides.
@inline workspace_backend_array_type(::Type{A}) where {A<:AbstractArray} = A
@inline workspace_backend_array_type(::Type{<:SubArray{T,N,P}}) where {T,N,P} = workspace_backend_array_type(P)
@inline workspace_backend_array_type(::Type{<:Transpose{T,P}}) where {T,P} = workspace_backend_array_type(P)
@inline workspace_backend_array_type(::Type{<:Adjoint{T,P}}) where {T,P} = workspace_backend_array_type(P)
@inline workspace_backend_array_type(::Type{<:Base.ReshapedArray{T,N,P}}) where {T,N,P} = workspace_backend_array_type(P)
@inline workspace_backend_array_type(::Type{<:Base.ReinterpretArray{T,N,S,P}}) where {T,N,S,P} = workspace_backend_array_type(P)
@inline workspace_backend_array_type(::Type{<:PermutedDimsArray{T,N,D,I,P}}) where {T,N,D,I,P} = workspace_backend_array_type(P)

function backend_style(::Type{A}) where {A<:AbstractArray}
    P = workspace_backend_array_type(A)
    return P === A ? CPUBackend() : backend_style(P)
end

@inline _device_array(::Type{A}) where {A<:AbstractArray} = backend_style(A) isa DeviceBackend

# Parallel writes require fixed storage with independent elements. Backend and
# shape agreement alone also admit sparse storage and repeated-index views.
function _check_parallel_output(out::StridedMatrix)
    isempty(out) && return nothing
    all(d -> size(out,d) <= 1 || !iszero(stride(out,d)), 1:2) ||
        throw(ArgumentError("parallel output requires independent writable elements"))
    return nothing
end
_check_parallel_output(out) =
    throw(ArgumentError("parallel output requires dense or strided storage"))

@inline function _check_device_output(out, inputs...)
    if _device_array(typeof(out))
        _check_parallel_output(out)
        for input in inputs
            Base.mightalias(out, input) && throw(ArgumentError("parallel output must not overlap the input"))
        end
    end
    return nothing
end

abstract type FeatureFlagStyle end
struct FeatureEnabled <: FeatureFlagStyle end
struct FeatureDisabled <: FeatureFlagStyle end

@inline feature_flag(enabled::Bool) = enabled ? FeatureEnabled() : FeatureDisabled()

abstract type ArrayLayoutStyle end
struct GenericLayout <: ArrayLayoutStyle end
struct StridedLayout <: ArrayLayoutStyle end

array_layout_style(::Type{<:AbstractArray}) = GenericLayout()
array_layout_style(::Type{<:StridedArray}) = StridedLayout()

abstract type FFTStyle end
struct FFTWStyle <: FFTStyle end
struct CUFFTStyle <: FFTStyle end
struct ROCFFTStyle <: FFTStyle end
struct GenericFFTStyle <: FFTStyle end

function fft_style(::Type{A}) where {A<:AbstractArray}
    P = workspace_backend_array_type(A)
    return P === A ? FFTWStyle() : fft_style(P)
end

abstract type FFTPlanningStyle end
struct FFTEstimateStyle <: FFTPlanningStyle end
struct FFTMeasureStyle <: FFTPlanningStyle end

abstract type CarrierPhaseStyle end
struct EnvelopeOnly <: CarrierPhaseStyle end
struct TrackCarrierPhase <: CarrierPhaseStyle end

abstract type InterpStyle end
struct GenericInterpStyle <: InterpStyle end
struct CubicInterpStyle <: InterpStyle end

interp_style(::Type{A}) where {A<:AbstractArray} = _device_array(A) ? CubicInterpStyle() : GenericInterpStyle()
interp_style(::Type{<:StridedMatrix}) = CubicInterpStyle()

abstract type RNGStyle end
struct GenericRNGStyle <: RNGStyle end

rng_style(::Type) = GenericRNGStyle()

abstract type ShiftKernelStyle end
struct ShiftLoopStyle <: ShiftKernelStyle end
struct ShiftKAStyle <: ShiftKernelStyle end

shift_kernel_style(::Type{A}) where {A<:AbstractArray} = _device_array(A) ? ShiftKAStyle() : ShiftLoopStyle()
shift_kernel_style(::Type{<:StridedMatrix}) = ShiftKAStyle()

const KA_MASK_MIN_ELEMS = 16_384
const KA_END_MIN_ELEMS = 200_000
const KA_SHIFT_MIN_ELEMS = typemax(Int)
const KA_SEPARABLE_PHASE_MIN_ELEMS = 65_536
const KA_SEPARABLE_QPHASE_MIN_ELEMS = 16_384

abstract type InterpKernelStyle end
struct InterpLoopStyle <: InterpKernelStyle end
struct InterpKAStyle <: InterpKernelStyle end

interp_kernel_style(::Type{A}) where {A<:AbstractArray} = _device_array(A) ? InterpKAStyle() : InterpLoopStyle()
interp_kernel_style(::Type{<:StridedMatrix}) = InterpKAStyle()

const KA_CUBIC_GRID_MIN_ELEMS = 16_384
const KA_ROTATE_MIN_ELEMS = 16_384
const CPU_INNER_KERNEL_POLICY_KEY = :Proper_CPU_INNER_KERNEL_POLICY

struct CPUInnerKernelPolicy
    enabled::Bool
    min_elems::Int
    outer_parallel::Bool
end

const DEFAULT_CPU_INNER_KERNEL_POLICY = CPUInnerKernelPolicy(true, 0, false)

@inline cpu_inner_kernel_policy() =
    get(task_local_storage(), CPU_INNER_KERNEL_POLICY_KEY, DEFAULT_CPU_INNER_KERNEL_POLICY)::CPUInnerKernelPolicy

@inline cpu_inner_kernel_parallelism_enabled() =
    cpu_inner_kernel_policy().enabled

@inline cpu_inner_kernel_min_elems() = cpu_inner_kernel_policy().min_elems

@inline function with_cpu_inner_kernel_policy(f::F, policy::CPUInnerKernelPolicy) where {F<:Function}
    return task_local_storage(CPU_INNER_KERNEL_POLICY_KEY, policy) do
        f()
    end
end

@inline function with_cpu_inner_kernel_parallelism(f::F, enabled::Bool) where {F<:Function}
    policy = CPUInnerKernelPolicy(enabled, 0, cpu_inner_kernel_policy().outer_parallel)
    return with_cpu_inner_kernel_policy(f, policy)
end

@inline cpu_interp_ka_min_elems(nthreads::Integer=Base.Threads.nthreads()) =
    max(KA_CUBIC_GRID_MIN_ELEMS, 2_048 * nthreads)

@inline ka_enabled(::ShiftKAStyle, ny::Integer, nx::Integer, min_elems::Int) = (ny * nx) >= min_elems
@inline ka_enabled(::InterpKAStyle, ny::Integer, nx::Integer, min_elems::Int) = (ny * nx) >= min_elems
@inline ka_enabled(::ShiftKernelStyle, ny::Integer, nx::Integer, min_elems::Int) = false
@inline ka_enabled(::InterpKernelStyle, ny::Integer, nx::Integer, min_elems::Int) = false

@inline function ka_mask_enabled(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray}
    _device_array(A) && return ny > 0 && nx > 0
    return ka_enabled(shift_kernel_style(A), ny, nx, KA_MASK_MIN_ELEMS)
end

@inline function ka_end_enabled(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray}
    _device_array(A) && return ny > 0 && nx > 0
    return ka_enabled(shift_kernel_style(A), ny, nx, KA_END_MIN_ELEMS)
end

@inline function ka_shift_enabled(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray}
    _device_array(A) && return ny > 0 && nx > 0
    return ka_enabled(shift_kernel_style(A), ny, nx, KA_SHIFT_MIN_ELEMS)
end

@inline ka_separable_phase_enabled(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray} =
    _device_array(A) && ny * nx >= KA_SEPARABLE_PHASE_MIN_ELEMS
@inline ka_separable_qphase_enabled(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray} =
    _device_array(A) && real(eltype(A)) === Float64 && ny * nx >= KA_SEPARABLE_QPHASE_MIN_ELEMS

abstract type GeometryKernelStyle end
struct GeometryLoopStyle <: GeometryKernelStyle end
struct GeometryKAStyle <: GeometryKernelStyle end

geometry_kernel_style(::Type{A}) where {A<:AbstractArray} = _device_array(A) ? GeometryKAStyle() : GeometryLoopStyle()

const KA_GEOMETRY_MIN_ELEMS = typemax(Int)

@inline ka_enabled(::GeometryKAStyle, ny::Integer, nx::Integer, min_elems::Int) = (ny * nx) >= min_elems
@inline ka_enabled(::GeometryKernelStyle, ny::Integer, nx::Integer, min_elems::Int) = false

@inline function ka_geometry_enabled(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray}
    _device_array(A) && return ny > 0 && nx > 0
    return ka_enabled(geometry_kernel_style(A), ny, nx, KA_GEOMETRY_MIN_ELEMS)
end

abstract type GeometryExecStyle end
struct GeometryLoopExecStyle <: GeometryExecStyle end
struct GeometryKAExecStyle <: GeometryExecStyle end

@inline geometry_exec_style(::FeatureEnabled) = GeometryKAExecStyle()
@inline geometry_exec_style(::FeatureDisabled) = GeometryLoopExecStyle()

@inline function geometry_exec_style(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray}
    return geometry_exec_style(feature_flag(ka_geometry_enabled(A, ny, nx)))
end

@inline function geometry_exec_style(image::AbstractMatrix)
    _check_device_output(image)
    return geometry_exec_style(typeof(image), size(image, 1), size(image, 2))
end

abstract type SamplingKernelStyle end
struct SamplingLoopStyle <: SamplingKernelStyle end
struct SamplingKAStyle <: SamplingKernelStyle end

sampling_kernel_style(::Type{A}) where {A<:AbstractArray} = _device_array(A) ? SamplingKAStyle() : SamplingLoopStyle()

const KA_SAMPLING_MIN_ELEMS = typemax(Int)

@inline ka_enabled(::SamplingKAStyle, ny::Integer, nx::Integer, min_elems::Int) = (ny * nx) >= min_elems
@inline ka_enabled(::SamplingKernelStyle, ny::Integer, nx::Integer, min_elems::Int) = false

@inline function ka_sampling_enabled(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray}
    _device_array(A) && return ny > 0 && nx > 0
    return ka_enabled(sampling_kernel_style(A), ny, nx, KA_SAMPLING_MIN_ELEMS)
end

abstract type SamplingExecStyle end
struct SamplingLoopExecStyle <: SamplingExecStyle end
struct SamplingKAExecStyle <: SamplingExecStyle end

@inline sampling_exec_style(::FeatureEnabled) = SamplingKAExecStyle()
@inline sampling_exec_style(::FeatureDisabled) = SamplingLoopExecStyle()

@inline function sampling_exec_style(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray}
    return sampling_exec_style(feature_flag(ka_sampling_enabled(A, ny, nx)))
end

@inline function ka_cubic_grid_enabled(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray}
    _device_array(A) && return ny > 0 && nx > 0
    nthreads = Base.Threads.nthreads()
    return nthreads > 1 &&
        cpu_inner_kernel_parallelism_enabled() &&
        ka_enabled(
            interp_kernel_style(A),
            ny,
            nx,
            max(cpu_interp_ka_min_elems(nthreads), cpu_inner_kernel_min_elems()),
        )
end

@inline function ka_rotate_enabled(::Type{A}, ny::Integer, nx::Integer) where {A<:AbstractArray}
    _device_array(A) && return ny > 0 && nx > 0
    nthreads = Base.Threads.nthreads()
    return nthreads > 1 &&
        cpu_inner_kernel_parallelism_enabled() &&
        ka_enabled(
            interp_kernel_style(A),
            ny,
            nx,
            max(KA_ROTATE_MIN_ELEMS, 2_048 * nthreads, cpu_inner_kernel_min_elems()),
        )
end

abstract type AxisFillExecStyle end
struct AxisFillLoopExecStyle <: AxisFillExecStyle end
struct AxisFillKAExecStyle <: AxisFillExecStyle end

@inline axis_fill_exec_style(::CPUBackend) = AxisFillLoopExecStyle()
@inline axis_fill_exec_style(::CUDABackend) = AxisFillKAExecStyle()
@inline axis_fill_exec_style(::AMDGPUBackend) = AxisFillKAExecStyle()
@inline axis_fill_exec_style(::BackendStyle) = AxisFillLoopExecStyle()

@inline same_backend_style(::B, ::B) where {B<:BackendStyle} = true
@inline same_backend_style(::BackendStyle, ::BackendStyle) = false
@inline same_backend_style(::Type{A}, ::Type{B}) where {A<:AbstractArray,B<:AbstractArray} =
    same_backend_style(backend_style(A), backend_style(B))

@inline function backend_adapt(template::AbstractArray, src::AbstractArray)
    if same_backend_style(typeof(template), typeof(src))
        return src
    end
    out = similar(template, eltype(src), size(src)...)
    copyto!(out, src)
    return out
end
