module ProperCUDAExt

using Proper
using CUDA
using CUDA.CUFFT
import LinearAlgebra: mul!

# cuBLAS in device pointer mode otherwise allocates two CuRefs per mul!.
# Keep both scalars alive with the caller's prepared dense products.
function _prepare_gemm(template::CUDA.CuMatrix{T}) where {T}
    alpha = fill!(similar(template, 1), one(T))
    beta = fill!(similar(template, 1), zero(T))
    return (out, a, b) -> CUDA.cuBLAS.gemm!('N', 'N', alpha, a, b, beta, out)
end

# cuFFT 6.6 removed the scratch-buffer type parameter from CuFFTPlan.
@static if Base.pkgversion(CUDA.CUFFT) >= v"6.6.0"
    # cuFFT 6.6 normally allocates a temporary work area per execution.
    # CUDA graphs lease each such allocation until the graph is destroyed.
    # These two dense plans already serialize on the same FFTWorkspace field,
    # so they can share a single work area with the same lifetime as the plans.
    struct WorkspacePlan{T,K}
        plan::CUDA.CUFFT.CuFFTPlan{Complex{T},Complex{T},K,true,2,2}
        workarea::Union{Nothing,CUDA.CuVector{UInt8,CUDA.DeviceMemory}}
    end
    const CUFFTFwdPlan2D{T} = WorkspacePlan{T,CUDA.CUFFT.CUFFT_FORWARD}
    const CUFFTBwdPlan2D{T} = WorkspacePlan{T,CUDA.CUFFT.CUFFT_INVERSE}

    function _workspace_plans(forward, backward)
        bytes = max(forward.workspace_size, backward.workspace_size)
        workarea = iszero(bytes) ? nothing : CUDA.CuVector{UInt8,CUDA.DeviceMemory}(undef, bytes)
        return WorkspacePlan(forward, workarea), WorkspacePlan(backward, workarea)
    end

    function mul!(out::CUDA.CuMatrix{Complex{T}}, prepared::WorkspacePlan{T,K},
                  field::CUDA.CuMatrix{Complex{T}}) where {T,K}
        plan = prepared.plan
        workarea = prepared.workarea
        (workarea === nothing || iszero(plan.workspace_size)) && return mul!(out, plan, field)
        # Preserve cuFFT's layout and alias checks and serialize setting the
        # handle's stream and workspace with enqueue. Passing the CuArrays to
        # the bindings lets CUDA track their use, including during capture.
        CUDA.CUFFT.assert_applicable(plan, field, out)
        GC.@preserve prepared field out @lock plan.lock begin
            CUDA.CUFFT.cufftSetStream(plan, CUDA.stream())
            CUDA.CUFFT.cufftSetWorkArea(plan, workarea)
            CUDA.CUFFT.cufftXtExec(plan, field, out, K)
        end
        return out
    end

    Base.:*(p::WorkspacePlan{T}, field::CUDA.CuMatrix{Complex{T}}) where {T} =
        mul!(field, p, field)
else
    const CUFFTFwdPlan2D{T} = CUDA.CUFFT.CuFFTPlan{Complex{T},Complex{T},CUDA.CUFFT.CUFFT_FORWARD,true,2,2,Nothing}
    const CUFFTBwdPlan2D{T} = CUDA.CUFFT.CuFFTPlan{Complex{T},Complex{T},CUDA.CUFFT.CUFFT_INVERSE,true,2,2,Nothing}
    _workspace_plans(forward, backward) = (forward, backward)
end
const MaybeCUFFTFwdPlan2D{T} = Union{Nothing,CUFFTFwdPlan2D{T}}
const MaybeCUFFTBwdPlan2D{T} = Union{Nothing,CUFFTBwdPlan2D{T}}

Proper.backend_style(::Type{<:CUDA.CuArray}) = Proper.CUDABackend()
Proper.fft_style(::Type{<:CUDA.CuArray}) = Proper.CUFFTStyle()
Proper.workspace_vector(::Type{<:CUDA.CuArray}, ::Type{T}, n::Integer=0) where {T<:AbstractFloat} = CUDA.CuVector{T}(undef, n)
Proper.workspace_complex_vector(::Type{<:CUDA.CuArray}, ::Type{T}, n::Integer=0) where {T<:AbstractFloat} = CUDA.CuVector{Complex{T}}(undef, n)
Proper.workspace_matrix(::Type{<:CUDA.CuArray}, ::Type{T}, ny::Integer=0, nx::Integer=0) where {T<:AbstractFloat} = CUDA.CuMatrix{T}(undef, ny, nx)
Proper.workspace_complex_matrix(::Type{<:CUDA.CuArray}, ::Type{T}, ny::Integer=0, nx::Integer=0) where {T<:AbstractFloat} = CUDA.CuMatrix{Complex{T}}(undef, ny, nx)
Proper.fft_plan_exec_style(::Type{<:CUDA.CuArray}) = Proper.FFTPlanAvailableStyle()

function Proper.prepare_cuda_graph(
    operation::F,
    args...;
    warmup::Integer=10,
) where {F}
    warmup >= 0 || throw(ArgumentError("warmup must be nonnegative"))
    CUDA.is_capturing() && throw(ArgumentError(
        "prepare_cuda_graph cannot run during an active CUDA stream capture",
    ))

    for _ in 1:warmup
        operation(args...)
    end
    CUDA.synchronize()

    graph = CUDA.capture() do
        operation(args...)
    end
    executable = CUDA.instantiate(graph)
    prepared = Proper.PreparedCUDAGraph(
        graph,
        executable,
        operation,
        args,
    )
    CUDA.launch(executable)
    CUDA.synchronize()
    return prepared
end

@inline function Proper.launch_cuda_graph!(prepared::Proper.PreparedCUDAGraph)
    CUDA.launch(prepared.executable)
    return prepared
end

@inline function Proper.launch_cuda_graph!(
    prepared::Proper.PreparedCUDAGraph,
    stream::CUDA.CuStream,
)
    CUDA.launch(prepared.executable, stream)
    return prepared
end

function Proper.FFTWorkspace(::Type{<:CUDA.CuArray}, ::Type{T}=Float64) where {T<:AbstractFloat}
    rho2 = CUDA.CuMatrix{T}(undef, 0, 0)
    scratch = CUDA.CuMatrix{Complex{T}}(undef, 0, 0)
    real_scratch = CUDA.CuMatrix{T}(undef, 0, 0)
    return Proper.FFTWorkspace{T,typeof(rho2),typeof(scratch),typeof(real_scratch),MaybeCUFFTFwdPlan2D{T},MaybeCUFFTBwdPlan2D{T}}(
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

function Proper._ensure_fft_plans!(
    ::Proper.FFTPlanAvailableStyle,
    ws::Proper.FFTWorkspace{T,<:CUDA.CuMatrix{T},<:CUDA.CuMatrix{Complex{T}},<:CUDA.CuMatrix{T},MaybeCUFFTFwdPlan2D{T},MaybeCUFFTBwdPlan2D{T}},
    ny::Integer,
    nx::Integer,
    planning::Proper.FFTPlanningStyle,
) where {T<:AbstractFloat}
    _ = planning
    Proper.ensure_fft_scratch!(ws, ny, nx)
    if !(ws.plans_valid && ws.forward_plan !== nothing && ws.backward_plan !== nothing)
        forward = CUDA.CUFFT.plan_fft!(ws.scratch, (1, 2))
        backward = CUDA.CUFFT.plan_bfft!(ws.scratch, (1, 2))
        ws.forward_plan, ws.backward_plan = _workspace_plans(forward, backward)
        ws.plans_valid = true
    end
    return ws.forward_plan::CUFFTFwdPlan2D{T}, ws.backward_plan::CUFFTBwdPlan2D{T}
end

@inline function Proper._is_exact_output_slice(out::CUDA.CuMatrix{T}, stack::CUDA.CuArray{T,3}, i::Integer) where {T}
    return CUDA.device(out) == CUDA.device(stack) && Proper._is_dense_output_slice(out, stack, i)
end

# Qualified storage/compute tradeoff: other shapes, precisions and devices
# retain the portable cached-factor implementation until separately measured.
function Proper._direct_spatial_phase_enabled(field::CUDA.CuMatrix{ComplexF32})
    size(field)==(512,512) || return false
    device=CUDA.device(field)
    return CUDA.capability(device)==v"8.6" &&
        CUDA.attribute(device,CUDA.DEVICE_ATTRIBUTE_L2_CACHE_SIZE)==5*1024*1024
end

# Separate qualification from spatial-factor caching: new devices can tune
# either policy without enabling an unrelated execution change.
function Proper._phase_f32_enabled(field::CUDA.CuMatrix{ComplexF32})
    size(field) == (1024,1024) || return false
    device = CUDA.device(field)
    return CUDA.capability(device) == v"8.6" &&
        CUDA.attribute(device, CUDA.DEVICE_ATTRIBUTE_L2_CACHE_SIZE) == 5*1024*1024 &&
        CUDA.math_mode() == CUDA.DEFAULT_MATH
end

end
