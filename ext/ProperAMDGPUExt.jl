module ProperAMDGPUExt

using Proper
using AMDGPU
using FFTW

const ROCFFTFwdPlan2D{T} = AMDGPU.rocFFT.cROCFFTPlan{Complex{T},true,true,2,2,Nothing}
const ROCFFTBwdPlan2D{T} = AMDGPU.rocFFT.cROCFFTPlan{Complex{T},false,true,2,2,Nothing}
const MaybeROCFFTFwdPlan2D{T} = Union{Nothing,ROCFFTFwdPlan2D{T}}
const MaybeROCFFTBwdPlan2D{T} = Union{Nothing,ROCFFTBwdPlan2D{T}}

Proper.backend_style(::Type{<:AMDGPU.ROCArray}) = Proper.AMDGPUBackend()
Proper.fft_style(::Type{<:AMDGPU.ROCArray}) = Proper.ROCFFTStyle()
Proper.workspace_vector(::Type{<:AMDGPU.ROCArray}, ::Type{T}, n::Integer=0) where {T<:AbstractFloat} = AMDGPU.ROCVector{T}(undef, n)
Proper.workspace_complex_vector(::Type{<:AMDGPU.ROCArray}, ::Type{T}, n::Integer=0) where {T<:AbstractFloat} = AMDGPU.ROCVector{Complex{T}}(undef, n)
Proper.workspace_matrix(::Type{<:AMDGPU.ROCArray}, ::Type{T}, ny::Integer=0, nx::Integer=0) where {T<:AbstractFloat} = AMDGPU.ROCMatrix{T}(undef, ny, nx)
Proper.workspace_complex_matrix(::Type{<:AMDGPU.ROCArray}, ::Type{T}, ny::Integer=0, nx::Integer=0) where {T<:AbstractFloat} = AMDGPU.ROCMatrix{Complex{T}}(undef, ny, nx)
Proper.fft_plan_exec_style(::Type{<:AMDGPU.ROCArray}) = Proper.FFTPlanAvailableStyle()

function Proper.prepare_hip_graph(
    operation::F,
    args...;
    warmup::Integer=10,
) where {F}
    warmup >= 0 || throw(ArgumentError("warmup must be nonnegative"))
    AMDGPU.is_capturing() && throw(ArgumentError(
        "prepare_hip_graph cannot run during an active HIP stream capture",
    ))

    for _ in 1:warmup
        operation(args...)
    end
    AMDGPU.synchronize()

    graph = AMDGPU.capture() do
        operation(args...)
    end
    executable = AMDGPU.instantiate(graph)
    prepared = Proper.PreparedHIPGraph(
        graph,
        executable,
        operation,
        args,
    )
    AMDGPU.launch(executable)
    AMDGPU.synchronize()
    return prepared
end

@inline function Proper.launch_hip_graph!(prepared::Proper.PreparedHIPGraph)
    AMDGPU.launch(prepared.executable)
    return prepared
end

@inline function Proper.launch_hip_graph!(
    prepared::Proper.PreparedHIPGraph,
    stream::AMDGPU.HIPStream,
)
    AMDGPU.launch(prepared.executable, stream)
    return prepared
end

function Proper.FFTWorkspace(::Type{<:AMDGPU.ROCArray}, ::Type{T}=Float64) where {T<:AbstractFloat}
    rho2 = AMDGPU.ROCMatrix{T}(undef, 0, 0)
    scratch = AMDGPU.ROCMatrix{Complex{T}}(undef, 0, 0)
    real_scratch = AMDGPU.ROCMatrix{T}(undef, 0, 0)
    return Proper.FFTWorkspace{T,typeof(rho2),typeof(scratch),typeof(real_scratch),MaybeROCFFTFwdPlan2D{T},MaybeROCFFTBwdPlan2D{T}}(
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
    ws::Proper.FFTWorkspace{T,<:AMDGPU.ROCMatrix{T},<:AMDGPU.ROCMatrix{Complex{T}},<:AMDGPU.ROCMatrix{T},MaybeROCFFTFwdPlan2D{T},MaybeROCFFTBwdPlan2D{T}},
    ny::Integer,
    nx::Integer,
    planning::Proper.FFTPlanningStyle,
) where {T<:AbstractFloat}
    _ = planning
    Proper.ensure_fft_scratch!(ws, ny, nx)
    if !(ws.plans_valid && ws.forward_plan !== nothing && ws.backward_plan !== nothing)
        ws.forward_plan = plan_fft!(ws.scratch, (1, 2))
        ws.backward_plan = plan_bfft!(ws.scratch, (1, 2))
        ws.plans_valid = true
    end
    return ws.forward_plan::ROCFFTFwdPlan2D{T}, ws.backward_plan::ROCFFTBwdPlan2D{T}
end

@inline function Proper._is_exact_output_slice(out::AMDGPU.ROCMatrix{T}, stack::AMDGPU.ROCArray{T,3}, i::Integer) where {T}
    return AMDGPU.device(out) == AMDGPU.device(stack) && Proper._is_dense_output_slice(out, stack, i)
end

# Cache the host launch code for single-precision fields with double-precision
# reference geometry. Infer the default buffer and workspace types without
# allocating a device array or opening a HIP context during precompilation.
if Base.generating_output()
    let field = Base.promote_op(AMDGPU.ROCMatrix{ComplexF32}, UndefInitializer, Int, Int)
        context = Base.promote_op(Proper.RunContext, Type{field})
        if isconcretetype(field) && isconcretetype(context)
            wavefront = Proper.WaveFront{Float32,field,fieldtype(context, :workspace),Float64}
            precompile(Proper.prop_circular_aperture, (wavefront, Float64))
            precompile(Proper.prop_lens, (wavefront, Float64, context, String))
            precompile(Proper.prop_propagate, (wavefront, Float64, context, String))
        end
    end
end

end
