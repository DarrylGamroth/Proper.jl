using Serialization

struct WaveFrontState{T<:AbstractFloat,G<:AbstractFloat}
    field::Matrix{Complex{T}}
    wavelength_m::G
    sampling_m::G
    z_m::G
    beam_diameter_m::G
    z_w0_m::G
    w0_m::G
    z_rayleigh_m::G
    current_fratio::G
    reference_surface::ReferenceSurface
    beam_type_old::BeamType
    propagator_type::PropagatorType
    rayleigh_factor::G
end

@inline function WaveFrontState(wf::WaveFront{T}) where {T<:AbstractFloat}
    return WaveFrontState(
        Matrix{Complex{T}}(wf.field),
        wf.wavelength_m,
        wf.sampling_m,
        wf.z_m,
        wf.beam_diameter_m,
        wf.z_w0_m,
        wf.w0_m,
        wf.z_rayleigh_m,
        wf.current_fratio,
        wf.reference_surface,
        wf.beam_type_old,
        wf.propagator_type,
        wf.rayleigh_factor,
    )
end

@inline _savestate_backend_contract(::CPUBackend) = nothing
@inline _savestate_backend_contract(::BackendStyle) =
    throw(ArgumentError("prop_savestate currently supports host CPU wavefronts only"))

"""
    prop_savestate(wf, path)

Serialize a wavefront state to disk.

# Notes
- This state format is currently host-only. `wf.field` must use a CPU-backed
  array backend.
"""
function prop_savestate(wf::WaveFront, path::AbstractString)
    _savestate_backend_contract(backend_style(typeof(wf.field)))
    open(path, "w") do io
        serialize(io, WaveFrontState(wf))
    end
    return path
end
