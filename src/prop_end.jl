@inline function _prop_end_extract_origin(ny::Int, nx::Int, extract::Int)
    extract > 0 || throw(ArgumentError("EXTRACT must be positive"))
    extract <= ny && extract <= nx || throw(ArgumentError("EXTRACT exceeds array size"))
    cy = ny ÷ 2
    cx = nx ÷ 2
    return cy - (extract ÷ 2) + 1, cx - (extract ÷ 2) + 1
end

@inline function _prop_end_layout(ny::Int, nx::Int, extract::Union{Nothing,Int})
    if extract === nothing
        return ny, nx, 1, 1
    end
    r0, c0 = _prop_end_extract_origin(ny, nx, extract)
    return extract, extract, r0, c0
end

@inline function _copy_centered_loop!(out, field, op::F, r0, c0) where {F}
    ny, nx = size(field)
    sy, sx = cld(ny, 2), cld(nx, 2)
    @inbounds for j in axes(out, 2)
        col = mod1(c0 + j - 1 + sx, nx)
        for i in axes(out, 1)
            row = mod1(r0 + i - 1 + sy, ny)
            out[i, j] = op(field[row, col])
        end
    end
    return out
end

@inline function _copy_centered!(out, field, op::F, r0, c0) where {F}
    Base.require_one_based_indexing(out, field)
    isempty(out) && return out
    _check_device_output(out)
    Base.mightalias(out, field) && throw(ArgumentError("centered output must not overlap the wavefront"))
    oy, ox = size(out)
    if ka_end_enabled(typeof(out), oy, ox)
        return ka_copy_centered!(out, field, op, r0, c0)
    elseif size(out) == size(field)
        return shift_copy!(out, field, oy ÷ 2, ox ÷ 2, op)
    end
    return _copy_centered_loop!(out, field, op, r0, c0)
end

@inline function _centered_real_map(wf::WaveFront{T}, op::F) where {T,F}
    out = similar(wf.field, T, size(wf.field))
    return _copy_centered!(out, wf.field, op, 1, 1)
end

"""
    prop_end!(out, wf; noabs=false, extract=nothing)

Finalize propagation into a caller-provided output buffer.

# Arguments
- `out`: destination array that does not overlap `wf.field`
- `wf`: input wavefront

# Keywords
- `noabs`: when `true`, write the complex field instead of intensity
- `extract`: optional centered crop size

# Notes
- `out` and `wf.field` must use the same backend. Host/device transfer is an
  explicit caller responsibility.
"""
function prop_end!(
    out::AbstractMatrix,
    wf::WaveFront;
    noabs::Bool=false,
    extract::Union{Nothing,Int}=nothing,
)
    same_backend_style(typeof(out), typeof(wf.field)) ||
        throw(ArgumentError("prop_end! requires output and wavefront to use the same backend; perform an explicit host/device transfer at the call site"))
    ny, nx = size(wf.field)
    oy, ox, r0, c0 = _prop_end_layout(ny, nx, extract)
    size(out) == (oy, ox) || throw(ArgumentError("output size must be ($(oy), $(ox))"))

    if noabs
        eltype(out) <: Complex || throw(ArgumentError("output eltype must be complex when noabs=true"))
        return _copy_centered!(out, wf.field, identity, r0, c0)
    end

    eltype(out) <: Number || throw(ArgumentError("output eltype must be numeric"))
    return _copy_centered!(out, wf.field, abs2, r0, c0)
end

"""
    prop_end(wf, out; noabs=false, extract=nothing)

Finalize propagation into a caller-provided buffer and return `(out, sampling)`.

# Notes
- `out` must use the same backend as `wf.field`.
"""
function prop_end(
    wf::WaveFront,
    out::AbstractMatrix;
    noabs::Bool=false,
    extract::Union{Nothing,Int}=nothing,
)
    prop_end!(out, wf; noabs=noabs, extract=extract)
    return out, wf.sampling_m
end

"""
    prop_end(wf; noabs=false, extract=nothing)

Finalize propagation and return either intensity or complex field plus
sampling.

# Notes
- The allocating wrapper preserves the wavefront backend.
"""
function prop_end(wf::WaveFront; noabs::Bool=false, extract::Union{Nothing,Int}=nothing)
    ny, nx = size(wf.field)
    oy, ox, _, _ = _prop_end_layout(ny, nx, extract)
    out = if noabs
        similar(wf.field, oy, ox)
    else
        RT = typeof(abs2(zero(eltype(wf.field))))
        similar(wf.field, RT, oy, ox)
    end
    prop_end!(out, wf; noabs=noabs, extract=extract)
    return out, wf.sampling_m
end
