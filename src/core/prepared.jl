@inline resolve_prescription_routine(routine::F) where {F<:Function} = routine
@inline resolve_prescription_routine(routine::Symbol) = getfield(Main, routine)
@inline resolve_prescription_routine(routine::AbstractString) = getfield(Main, Symbol(routine))

function resolve_prescription_routine(routine)
    throw(ArgumentError("routine_name must be Function, Symbol, or String"))
end

struct PreparedPrescription{F,T<:AbstractFloat,CTX,KW,P}
    routine::F
    wavelength_m::T
    gridsize::Int
    context::CTX
    kwargs::KW
    passvalue::P
end

mutable struct PreparedBatch{P,CV<:AbstractVector}
    prepared::P
    contexts::CV
end

mutable struct PreparedAssetPool{A,F}
    factory::F
    cache::Vector{Union{Nothing,A}}

    function PreparedAssetPool{A,F}(
        factory::F,
        cache::Vector{Union{Nothing,A}},
    ) where {A,F}
        isconcretetype(A) || throw(ArgumentError(
            "PreparedAssetPool asset type must be concrete, got $(A)",
        ))
        A === Nothing && throw(ArgumentError("PreparedAssetPool asset type cannot be Nothing"))
        return new{A,F}(factory, cache)
    end
end

mutable struct PreparedModel{ID,P,B,A}
    name::ID
    prepared::P
    batch::B
    assets::A
end

"""
    PreparedCUDAGraph

Reusable CUDA Graph execution prepared by [`prepare_cuda_graph`](@ref).

The object owns the captured graph, executable graph, operation, and arguments
so device buffers referenced by the prepared optical path remain rooted for the
graph lifetime. Construct it with `prepare_cuda_graph`; do not construct it
directly.
"""
struct PreparedCUDAGraph{G,E,F,A}
    graph::G
    executable::E
    operation::F
    arguments::A
end

"""
    prepare_cuda_graph(operation, args...; warmup=10)

Prepare a reusable CUDA Graph for one allocation-stable optical operation.

CUDA.jl must be loaded so Proper's optional CUDA extension can provide this
method. Preparation calls `operation(args...)` `warmup` times, synchronizes,
captures the same call, instantiates its graph, and primes one graph launch.
Preparation, compilation, capture, and priming are therefore outside the
repeated execution boundary.

The operation must enqueue a fixed topology of device work using stable buffer
and plan identities. Buffer contents may change in place between launches.
Device allocation, buffer replacement, topology changes, or an enclosing CUDA
capture require a separately prepared graph. Host-side state changes made by
`operation` during capture are not replayed.

Use [`launch_cuda_graph!`](@ref) for asynchronous repeated execution. The
operation's ordinary uncaptured entry point remains available when an
application wants to capture a larger graph around the full device pipeline.
"""
function prepare_cuda_graph end

"""
    launch_cuda_graph!(prepared[, stream])

Launch a [`PreparedCUDAGraph`](@ref) asynchronously and return `prepared`.

Without an explicit CUDA stream, the currently active stream is used. Work
subsequently enqueued on the same stream observes the graph's output without a
host synchronization. Synchronize only at a required host completion boundary.
After warmup, launching on the current stream or an explicit stream allocates
zero host bytes. Synchronization is measured separately.
"""
function launch_cuda_graph! end

"""
    PreparedHIPGraph

Reusable HIP Graph execution prepared by [`prepare_hip_graph`](@ref).

The object owns the captured graph, executable graph, operation, and arguments
so device buffers referenced by the prepared optical path remain rooted for the
graph lifetime. Construct it with `prepare_hip_graph`; do not construct it
directly.
"""
struct PreparedHIPGraph{G,E,F,A}
    graph::G
    executable::E
    operation::F
    arguments::A
end

"""
    prepare_hip_graph(operation, args...; warmup=10)

Prepare a reusable HIP Graph for one allocation-stable optical operation.

AMDGPU.jl must be loaded so Proper's optional AMDGPU extension can provide this
method. Preparation calls `operation(args...)` `warmup` times, synchronizes,
captures the same call, instantiates its graph, and primes one graph launch.
Preparation, compilation, capture, and priming are therefore outside the
repeated execution boundary.

The operation must enqueue a fixed topology of HIP-capture-compatible device
work using stable buffer and plan identities. Buffer contents may change in
place between launches. Device allocation, buffer replacement, topology
changes, or an enclosing HIP capture require a separately prepared graph.
Host-side state changes made by `operation` during capture are not replayed.

Use [`launch_hip_graph!`](@ref) for asynchronous repeated execution. The
operation's ordinary uncaptured entry point remains available when an
application wants to capture a larger graph around the full device pipeline.
"""
function prepare_hip_graph end

"""
    launch_hip_graph!(prepared[, stream])

Launch a [`PreparedHIPGraph`](@ref) asynchronously and return `prepared`.

Without an explicit HIP stream, the currently active stream is used. Work
subsequently enqueued on the same stream observes the graph's output without a
host synchronization. Synchronize only at a required host completion boundary.
The warmed launch path has a zero-host-allocation contract on supported
AMDGPU.jl 2.8+ configurations.
"""
function launch_hip_graph! end

abstract type PreparedRunContextActivation end
struct PreparedRunContextActive <: PreparedRunContextActivation end
struct PreparedRunContextInactive <: PreparedRunContextActivation end

@inline prepared_run_context_activation(active::Bool) = active ? PreparedRunContextActive() : PreparedRunContextInactive()

struct PreparedRun{F,T<:AbstractFloat,CTX,KW,ACT<:PreparedRunContextActivation}
    routine::F
    wavelength_m::T
    gridsize::Int
    context::CTX
    kwargs::KW
end

@inline prepared_context(prepared::PreparedPrescription) = prepared.context
@inline prepared_prescription(batch::PreparedBatch) = batch.prepared
@inline prepared_prescription(model::PreparedModel) = model.prepared
@inline prepared_batch(model::PreparedModel) = model.batch
@inline prepared_assets(model::PreparedModel) = model.assets
@inline prepared_context(prepared::PreparedRun) = prepared.context

function prepared_context(batch::PreparedBatch, slot::Integer)
    slot > 0 || throw(ArgumentError("slot must be positive"))
    contexts = ensure_prepared_batch_contexts!(batch, slot)
    return contexts[slot]
end

prepared_context(model::PreparedModel, slot::Integer) = prepared_context(model.batch, slot)

@inline function _prepared_context_with_precision(
    context::Union{Nothing,RunContext},
    ::Nothing,
)
    return context
end

@inline function _prepared_context_with_precision(
    ::Nothing,
    precision::Type{T},
) where {T<:AbstractFloat}
    return RunContext(Matrix{T})
end

@inline function _prepared_context_with_precision(
    context::RunContext,
    precision::Type{T},
) where {T<:AbstractFloat}
    ctxT = workspace_float_type(context.workspace)
    ctxT === T || throw(ArgumentError("context workspace precision $(ctxT) does not match requested precision $(T)"))
    return context
end

"""
    prepare_asset_pool(factory, AssetType; pool_size=Threads.nthreads())

Create a lazy per-slot cache whose entries have concrete type `AssetType`.
The type is explicit because factories may depend on the eventual
`PreparedModel`, so evaluating or inferring their result during pool
construction would be unsound.
"""
function prepare_asset_pool(factory, ::Type{A}; pool_size::Integer=Base.Threads.nthreads()) where {A}
    pool_size > 0 || throw(ArgumentError("pool_size must be positive"))
    isconcretetype(A) || throw(ArgumentError("PreparedAssetPool asset type must be concrete, got $(A)"))
    A === Nothing && throw(ArgumentError("PreparedAssetPool asset type cannot be Nothing"))
    cache = Vector{Union{Nothing,A}}(undef, pool_size)
    fill!(cache, nothing)
    return PreparedAssetPool{A,typeof(factory)}(factory, cache)
end

function prepare_asset_pool(factory; pool_size::Integer=Base.Threads.nthreads())
    throw(ArgumentError(
        "prepare_asset_pool requires an explicit concrete asset type; " *
        "call prepare_asset_pool(factory, AssetType; pool_size=...)"
    ))
end

function prepared_contexts(prepared::PreparedPrescription, n::Integer)
    n >= 0 || throw(ArgumentError("n must be non-negative"))
    ctx = prepared.context
    ctx === nothing && return fill(nothing, n)
    n == 0 && return Vector{typeof(ctx)}()

    first_ctx = fresh_context(ctx; rng=fork_rng(ctx.rng, 1))
    contexts = Vector{typeof(first_ctx)}(undef, n)
    contexts[1] = first_ctx
    for i in 2:n
        contexts[i] = fresh_context(ctx; rng=fork_rng(ctx.rng, i))
    end
    return contexts
end

function prepare_prescription_batch(prepared::PreparedPrescription; pool_size::Integer=Base.Threads.nthreads())
    pool_size > 0 || throw(ArgumentError("pool_size must be positive"))
    return PreparedBatch(prepared, prepared_contexts(prepared, pool_size))
end

function prepare_prescription_batch(
    routine_name,
    lambda0_microns::Real,
    gridsize::Integer;
    pool_size::Integer=Base.Threads.nthreads(),
    precision::Union{Nothing,Type{<:AbstractFloat}}=nothing,
    kwargs...,
)
    prepared = prepare_prescription(routine_name, lambda0_microns, gridsize; precision=precision, kwargs...)
    return prepare_prescription_batch(prepared; pool_size=pool_size)
end

function ensure_prepared_batch_contexts!(batch::PreparedBatch, n::Integer)
    n >= 0 || throw(ArgumentError("n must be non-negative"))
    current = length(batch.contexts)
    current >= n && return batch.contexts

    resize!(batch.contexts, n)
    ctx = prepared_context(batch.prepared)
    if ctx === nothing
        @inbounds for i in current + 1:n
            batch.contexts[i] = nothing
        end
    else
        @inbounds for i in current + 1:n
            batch.contexts[i] = fresh_context(ctx; rng=fork_rng(ctx.rng, i))
        end
    end
    return batch.contexts
end

function ensure_prepared_asset_pool!(pool::PreparedAssetPool, n::Integer)
    n >= 0 || throw(ArgumentError("n must be non-negative"))
    current = length(pool.cache)
    current >= n && return pool.cache

    resize!(pool.cache, n)
    @inbounds for i in current + 1:n
        pool.cache[i] = nothing
    end
    return pool.cache
end

function reset_prepared_batch!(batch::PreparedBatch)
    for ctx in batch.contexts
        ctx === nothing && continue
        reset_workspace!(ctx.workspace)
    end
    return batch
end

function reset_prepared_assets!(pool::PreparedAssetPool)
    fill!(pool.cache, nothing)
    return pool
end

@inline reset_prepared_assets!(::Nothing) = nothing
@inline reset_prepared_assets!(assets) = assets

@inline function _invoke_asset_factory(factory, slot::Integer, model::PreparedModel)
    if applicable(factory, slot, model)
        return factory(slot, model)
    elseif applicable(factory, slot)
        return factory(slot)
    elseif applicable(factory, model)
        return factory(model)
    end
    return factory()
end

@inline _resolve_model_assets(::Nothing, ::PreparedModel, ::Integer) = nothing
@inline _resolve_model_assets(assets, ::PreparedModel, ::Integer) = assets

function _resolve_model_assets(pool::PreparedAssetPool{A}, model::PreparedModel, slot::Integer) where {A}
    slot > 0 || throw(ArgumentError("slot must be positive"))
    cache = ensure_prepared_asset_pool!(pool, slot)
    asset = cache[slot]
    asset === nothing || return asset

    created = _invoke_asset_factory(pool.factory, slot, model)
    created isa A || throw(ArgumentError(
        "PreparedAssetPool factory returned $(typeof(created)); expected $(A)"
    ))
    cache[slot] = created
    return created
end

@inline prepared_assets(model::PreparedModel, slot::Integer) = _resolve_model_assets(model.assets, model, slot)

function prepare_model(
    routine_name,
    lambda0_microns::Real,
    gridsize::Integer;
    name=routine_name,
    assets=nothing,
    pool_size::Integer=Base.Threads.nthreads(),
    precision::Union{Nothing,Type{<:AbstractFloat}}=nothing,
    kwargs...,
)
    prepared = prepare_prescription(routine_name, lambda0_microns, gridsize; precision=precision, kwargs...)
    batch = prepare_prescription_batch(prepared; pool_size=pool_size)
    return PreparedModel(name, prepared, batch, assets)
end

function prepare_model(
    name,
    routine_name,
    lambda0_microns::Real,
    gridsize::Integer;
    assets=nothing,
    pool_size::Integer=Base.Threads.nthreads(),
    precision::Union{Nothing,Type{<:AbstractFloat}}=nothing,
    kwargs...,
)
    prepared = prepare_prescription(routine_name, lambda0_microns, gridsize; precision=precision, kwargs...)
    batch = prepare_prescription_batch(prepared; pool_size=pool_size)
    return PreparedModel(name, prepared, batch, assets)
end

function prepare_model(
    prepared::PreparedPrescription;
    name=prepared.routine,
    assets=nothing,
    pool_size::Integer=Base.Threads.nthreads(),
)
    batch = prepare_prescription_batch(prepared; pool_size=pool_size)
    return PreparedModel(name, prepared, batch, assets)
end

function reset_prepared_model!(model::PreparedModel)
    reset_prepared_batch!(model.batch)
    reset_prepared_assets!(model.assets)
    return model
end

function prepare_prescription(
    routine_name,
    lambda0_microns::Real,
    gridsize::Integer;
    PASSVALUE=nothing,
    context::Union{Nothing,RunContext}=nothing,
    precision::Union{Nothing,Type{<:AbstractFloat}}=nothing,
    PHASE_OFFSET=nothing,
    phase_offset=nothing,
    kwargs...,
)
    WT = isnothing(precision) ? float(typeof(lambda0_microns)) : precision
    λm = WT(lambda0_microns) * WT(1e-6)
    fn = resolve_prescription_routine(routine_name)
    precision_context = _prepared_context_with_precision(context, precision)
    phase_override = kw_resolve_optional_bool(PHASE_OFFSET, phase_offset)
    ctx = context_with_phase_override(precision_context, phase_override, WT)
    return PreparedPrescription(fn, λm, Int(gridsize), ctx, (; kwargs...), PASSVALUE)
end

@inline function _prepare_run(
    ::ACT,
    prepared::PreparedPrescription,
    context,
    kwargs::NamedTuple,
) where {ACT<:PreparedRunContextActivation}
    prepared.passvalue === nothing ||
        throw(ArgumentError("prepare_run only supports native Julia keyword prescriptions; PASSVALUE remains supported through prop_run"))
    merged_kwargs = merge(prepared.kwargs, kwargs)
    return PreparedRun{typeof(prepared.routine),typeof(prepared.wavelength_m),typeof(context),typeof(merged_kwargs),ACT}(
        prepared.routine,
        prepared.wavelength_m,
        prepared.gridsize,
        context,
        merged_kwargs,
    )
end

"""
    prepare_run(prepared; context=prepared.context, activate_context=true, kwargs...)
    prepare_run(batch; slot=1, activate_context=true, kwargs...)
    prepare_run(model; slot=1, activate_context=true, kwargs...)

Prepare one reusable run for a native Julia prescription.

Unlike `prop_run(model; kwargs...)`, this resolves slot context, model assets,
and keyword merging once. Use it when the same prepared prescription is invoked
many times with stable payload and workspace objects. Execute the result with
`prop_run(prepared_run)`.

`PASSVALUE` compatibility is intentionally excluded from this API; use
`prop_run` for upstream-style compatibility adapters.

Set `activate_context=false` only when the prescription explicitly passes the
stored context to context-aware operations such as `prop_begin!(...;
context=...)`, `prop_lens(..., ctx)`, and `prop_propagate(..., ctx)`.
"""
function prepare_run(
    prepared::PreparedPrescription;
    context::Union{Nothing,RunContext}=prepared.context,
    activate_context::Bool=true,
    PHASE_OFFSET=nothing,
    phase_offset=nothing,
    kwargs...,
)
    phase_override = kw_resolve_optional_bool(PHASE_OFFSET, phase_offset)
    call_context = context_with_phase_override(context, phase_override, typeof(prepared.wavelength_m))
    return _prepare_run(
        prepared_run_context_activation(activate_context),
        prepared,
        call_context,
        (; kwargs...),
    )
end

function prepare_run(
    batch::PreparedBatch;
    slot::Integer=1,
    activate_context::Bool=true,
    kwargs...,
)
    slot > 0 || throw(ArgumentError("slot must be positive"))
    contexts = ensure_prepared_batch_contexts!(batch, slot)
    return prepare_run(batch.prepared; context=contexts[slot], activate_context=activate_context, kwargs...)
end

function prepare_run(
    model::PreparedModel;
    slot::Integer=1,
    activate_context::Bool=true,
    kwargs...,
)
    assets = prepared_assets(model, slot)
    merged_kwargs = assets === nothing ? (; kwargs...) :
        (assets isa NamedTuple ? merge(assets, (; kwargs...)) : merge((; assets=assets), (; kwargs...)))
    return prepare_run(model.batch; slot=slot, activate_context=activate_context, merged_kwargs...)
end
