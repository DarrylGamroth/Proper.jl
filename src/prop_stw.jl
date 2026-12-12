@inline function _prop_stw!(wf::OpticalSurfaceState, dz::Real, ctx, ws)
    n = _require_square_propagation_grid(wf, :prop_stw)
    if wf.reference_surface !== SPHERICAL
        return _execute_propagation!(prop_ptp, wf, dz, ctx)
    end

    d = iszero(dz) ? (wf.z_w0_m - wf.z_m) : float(dz)

    wf.z_m += d
    wf.sampling_m = wf.wavelength_m * abs(d) / (n * wf.sampling_m)

    _stw_field!(wf, d, ctx, ws, n)
    wf.reference_surface = PLANAR
    return wf
end

@inline _stw_field!(wf::WaveFrontGeometry, d, ::Nothing, ::Nothing, n) = _check_spatial_phase(wf, d)

@inline function _stw_field!(wf::WaveFront, d, ctx::RunContext, ws::FFTWorkspace, n)
    _signed_fft_step!(fft_style(ctx), wf, d, n, ctx, ws, d)
    return apply_carrier_phase!(wf, d, ctx)
end

@inline prop_stw(wf::WaveFront, dz::Real, ctx::RunContext, ws::FFTWorkspace) =
    _prop_stw!(wf, dz, ctx, ws)

@inline prop_stw(wf::WaveFrontGeometry, dz::Real=0.0) = _prop_stw!(wf, dz, nothing, nothing)

"""Propagate from a spherical-reference regime back to a waist/planar regime."""
@inline function prop_stw(wf::WaveFront, dz::Real, ctx::RunContext)
    return prop_stw(wf, dz, ctx, fft_workspace(ctx))
end

"""Propagate from a spherical-reference regime back to a waist/planar regime."""
@inline function prop_stw(wf::WaveFront, dz::Real=0.0)
    return prop_stw(wf, dz, resolve_run_context(wf))
end
