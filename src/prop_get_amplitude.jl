"""Return a centered wavefront-amplitude array."""
prop_get_amplitude(wf::WaveFront) = _centered_real_map(wf, abs)
