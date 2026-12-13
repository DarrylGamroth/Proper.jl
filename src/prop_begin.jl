"""Initialize a wavefront at entrance pupil."""
function prop_begin(
    diam::Real,
    wavelength_m::Real,
    gridsize::Integer;
    beam_diam_fraction::Real=0.5,
    context::Union{Nothing,RunContext}=nothing,
    workspace::Union{Nothing,ProperWorkspace}=nothing,
)
    n = Int(gridsize)
    n > 0 || throw(ArgumentError("gridsize must be positive"))
    ws = resolve_run_workspace(context, workspace)
    WT = something(workspace_float_type(ws), float(typeof(wavelength_m)))
    λ = WT(wavelength_m)
    d = WT(diam)
    sampling = _entrance_sampling(WT, d, n, beam_diam_fraction)
    field = unit_field(WT, n, ws)
    return ws === nothing ? WaveFront(field, λ, sampling, zero(λ), d) : WaveFront(field, λ, sampling, zero(λ), d, ws)
end

"""
    prop_begin!(field, diam, wavelength_m; beam_diam_fraction=0.5, geometry_type=real(eltype(field)), context=nothing, workspace=nothing)

Initialize a wavefront at the entrance pupil using caller-owned complex
`field` storage. Set `geometry_type=Float64` to retain double precision for
positions, sampling and phase coefficients with a `ComplexF32` field and FFTs.

This is the mutating counterpart to `prop_begin` for prepared or low-latency
loops that need to avoid allocating a fresh wavefront field each run.
"""
function prop_begin!(
    field::AbstractMatrix{<:Complex},
    diam::Real,
    wavelength_m::Real;
    beam_diam_fraction::Real=0.5,
    geometry_type::Type{<:AbstractFloat}=real(eltype(field)),
    context::Union{Nothing,RunContext}=nothing,
    workspace::Union{Nothing,ProperWorkspace}=nothing,
)
    n = size(field, 1)
    n > 0 && size(field, 2) == n || throw(ArgumentError("field must be a non-empty square matrix"))
    _check_device_output(field)
    ws = resolve_run_workspace(context, workspace)
    λ = geometry_type(wavelength_m)
    d = geometry_type(diam)
    sampling = _entrance_sampling(geometry_type, d, n, beam_diam_fraction)
    wf = ws === nothing ? WaveFront(field, λ, sampling, zero(λ), d) : WaveFront(field, λ, sampling, zero(λ), d, ws)
    fill!(field, one(eltype(field)))
    return wf
end

"""
    prop_begin!(wf, diam, wavelength_m; beam_diam_fraction=0.5)

Reset an existing `WaveFront` in-place at the entrance pupil.

This form is intended for prepared low-latency loops that already own a
wavefront wrapper and field buffer. It avoids constructing a new `WaveFront`
object while preserving the same initialization semantics as `prop_begin!`.
"""
function prop_begin!(
    wf::WaveFront{T},
    diam::Real,
    wavelength_m::Real;
    beam_diam_fraction::Real=0.5,
) where {T<:AbstractFloat}
    field = wf.field
    n = size(field, 1)
    n > 0 && size(field, 2) == n || throw(ArgumentError("wavefront field must be a non-empty square matrix"))
    G = typeof(wf.wavelength_m)
    λ, d = G(wavelength_m), G(diam)
    sampling = _entrance_sampling(G, d, n, beam_diam_fraction)
    fill!(field, complex(one(T), zero(T)))
    return _reset_entrance_geometry!(wf, λ, sampling, d)
end

@inline function _reset_entrance_geometry!(wf::WaveFront, λ, sampling, d)
    (wf.wavelength_m, wf.sampling_m, wf.z_m, wf.beam_diameter_m,
        wf.z_w0_m, wf.w0_m, wf.z_rayleigh_m, wf.current_fratio,
        wf.reference_surface, wf.beam_type_old, wf.propagator_type, wf.rayleigh_factor) =
        _entrance_geometry(λ, sampling, zero(λ), d)
    return wf
end

"""
    prop_begin!(wf, diam, wavelength_m, amplitude, opd_m; beam_diam_fraction=0.5)

Reset `wf` and form the entrance field directly from centered real amplitude
and optical path difference (meters). Both maps must be square, the same
size, precision and backend, and disjoint from the wavefront. A smaller
pupil is centered at pixel `fld(n,2)+1` and zero padded. As in the unit-field
method, `beam_diam_fraction` sets the sampling. This does not normalize power.
"""
function prop_begin!(wf::WaveFront{T}, diam::Real, wavelength_m::Real,
                     amplitude::AbstractMatrix{T}, opd_m::AbstractMatrix{T};
                     beam_diam_fraction::Real=0.5) where {T<:AbstractFloat}
    return _begin_entrance!(wf, diam, wavelength_m, beam_diam_fraction,
        amplitude, opd_m, nothing, nothing)
end

@inline function _padded_pupil_sample(input, row, col, offset)
    i, j = row - offset, col - offset
    if 1 <= i <= size(input,1) && 1 <= j <= size(input,2)
        @inbounds return input[i,j]
    end
    return zero(eltype(input))
end

@inline _entrance_phase(value, opd, coefficient::Real) = value * cis(coefficient * opd)
@inline _entrance_phase(value, opd, phase::_PreparedPhase) = phase(value, opd)

@kernel function _entrance_kernel!(field, amplitude, opd, phase, retained, sample, grid)
    i, j = @index(Global, NTuple)
    n = size(field,1)
    row, col = i + fld(n,2), j + fld(n,2)
    row > n && (row -= n)
    col > n && (col -= n)
    a = sample(amplitude, row, col, grid)
    d = sample(opd, row, col, grid)
    # Runtime DM screens can overwrite the padded OPD border between frames.
    # When the caller owns these maps, refresh every pixel during this pass.
    if retained !== nothing
        @inbounds retained[1][row,col] = a
        @inbounds retained[2][row,col] = d
    end
    @inbounds field[i,j] = _entrance_phase(one(eltype(field)) * a, d, phase)
end

# A sampled train supplies its prepared interpolation tables and sampling
# function. The default maps the central pupil without temporary arrays.
function _begin_entrance!(wf::WaveFront{T}, diam, wavelength_m, fraction,
        amplitude::AbstractMatrix{T}, opd::AbstractMatrix{T}, phase, retained,
        sample::F=_padded_pupil_sample, grid=fld(size(wf.field,1),2)-fld(size(amplitude,1),2)) where {T,F}
    field = wf.field
    n, p = size(field,1), size(amplitude,1)
    0 < p <= n && size(field,2) == n && size(amplitude,2) == p && size(opd) == (p,p) ||
        throw(DimensionMismatch("entrance requires equal square pupil maps within the wavefront"))
    Base.require_one_based_indexing(field, amplitude, opd)
    same_backend_style(typeof(field),typeof(amplitude)) && same_backend_style(typeof(field),typeof(opd)) ||
        throw(ArgumentError("entrance maps must use the wavefront backend"))
    _check_parallel_output(field)
    (Base.mightalias(field, amplitude) || Base.mightalias(field, opd)) &&
        throw(ArgumentError("entrance maps must not overlap the wavefront"))
    if retained !== nothing
        for output in retained
            axes(output) == axes(field) && eltype(output) === T &&
                same_backend_style(typeof(field),typeof(output)) ||
                throw(ArgumentError("retained entrance maps must match the wavefront"))
            _check_device_output(output, field, amplitude, opd)
        end
        Base.mightalias(retained...) && throw(ArgumentError("retained entrance maps overlap"))
    end
    G = typeof(wf.wavelength_m)
    λ, d = G(wavelength_m), G(diam)
    phase === nothing || phase.wavelength_m == λ || throw(ArgumentError("prepared phase wavelength changed"))
    factor = phase === nothing ? 2pi / λ : phase
    sampling = _entrance_sampling(G, d, n, fraction)
    _entrance_kernel!(get_backend(field),(16,16))(
        field, amplitude, opd, factor, retained, sample, grid; ndrange=size(field))
    return _reset_entrance_geometry!(wf, λ, sampling, d)
end
