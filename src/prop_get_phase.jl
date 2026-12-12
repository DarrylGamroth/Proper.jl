"""Return a centered wavefront-phase array in radians."""
prop_get_phase(wf::WaveFront) = _centered_real_map(wf, angle)
