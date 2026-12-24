const _AxisFFT{K} = FFTW.cFFTWPlan{ComplexF32,K,true,2,Tuple{Int}}

# CPU fields are column major. A helper owns all writes in its column
# range. Submitted data is borrowed only until the join.
mutable struct _FieldJob{T}
    field::Union{Nothing,Matrix{Complex{T}}}
    xphase::Union{Nothing,Vector{Complex{T}}}
    yphase::Union{Nothing,Vector{Complex{T}}}
    scale::T
    prescale::Union{Nothing,T}
    count::Int
    transform::Union{Nothing,_AxisFFT{-1},_AxisFFT{1}}
end

mutable struct _FieldSignal{T}
    start::Base.Event
    done::Base.Event
    job::Union{Nothing,_FieldJob{T}}
    failure::Union{Nothing,Base.CapturedException}
end

mutable struct _FieldTeam{T}
    const job::_FieldJob{T}
    const helpers::Vector{_FieldSignal{T}}
end

function _scale_columns!(field, scale, columns)
    ny = size(field, 1)
    @inbounds @simd for i in ((first(columns) - 1) * ny + 1):(last(columns) * ny)
        field[i] *= scale
    end
    return field
end

function _field_part!(job, index)
    field = something(job.field)
    nx = size(field, 2)
    columns = (fld((index - 1) * nx, job.count) + 1):fld(index * nx, job.count)
    transform = job.transform
    if isnothing(transform)
        return _finish_columns!(job, field, columns)
    end
    return _transform_columns!(job, field, columns, transform)
end

# Each plan executes on contiguous columns with one native FFTW thread.
# Consume the transformed block before advancing to the next one.
function _transform_columns!(job, field, columns, transform)
    width = size(transform, 2)
    for j in first(columns):width:last(columns)
        block = j:(j + width - 1)
        tile = view(field, :, block)
        mul!(tile, transform, tile)
        _finish_columns!(job, field, block)
    end
    return nothing
end

function _finish_columns!(job, field, columns)
    if isnothing(job.xphase)
        _scale_columns!(field, job.scale, columns)
    else
        _phase_columns!(field, something(job.xphase), something(job.yphase),
            job.scale, job.prescale, columns)
    end
    return nothing
end

@noinline function _field_helper!(signal, index)
    return _field_part!(something(signal.job), index)
end

function _serve_field!(signal, index)
    while true
        wait(signal.start)
        try
            _field_helper!(signal, index)
        catch err
            signal.failure = Base.CapturedException(err, catch_backtrace())
        finally
            signal.job = nothing
            notify(signal.done)
        end
    end
end

function _field_signal(::Type{T}, index) where {T}
    signal = _FieldSignal{T}(Base.Event(true), Base.Event(), nothing, nothing)
    notify(signal.done)
    Threads.@spawn _serve_field!(signal, index)
    return signal
end

function _field_team(::Type{T}, count) where {T}
    job = _FieldJob{T}(nothing, nothing, nothing, one(T), nothing, count, nothing)
    return _FieldTeam(job, [_field_signal(T, i) for i in 2:count])
end

function _join_field!(helpers)
    failure = nothing
    for helper in helpers
        wait(helper.done)
        isnothing(failure) && (failure = helper.failure)
        helper.failure = nothing
    end
    return failure
end

function _apply_field!(team, field, xphase, yphase, scale, prescale, transform=nothing)
    (; job, helpers) = team
    # A partial block could cross the next worker's column boundary.
    if !isnothing(transform) && !iszero(size(field, 2) % (job.count * size(transform, 2)))
        throw(DimensionMismatch("each FFT worker requires whole column blocks"))
    end
    job.field = field
    job.xphase = xphase
    job.yphase = yphase
    job.scale = scale
    job.prescale = prescale
    job.transform = transform
    failure = try
        Base.disable_sigint() do
            for helper in helpers
                helper.job = job
                reset(helper.done)
                notify(helper.start)
            end
        end
        _field_part!(job, 1)
        _join_field!(helpers)
    catch
        Base.disable_sigint() do
            _join_field!(helpers)
        end
        rethrow()
    finally
        job.field = nothing
        job.xphase = nothing
        job.yphase = nothing
        job.transform = nothing
    end
    isnothing(failure) || throw(failure)
    return field
end
