function _wfirst_phaseb_compact_impl(lambda_m, output_dim0, passvalue; assets=nothing, execution=nothing)
    cor_type = String(passget(passvalue, :cor_type, "hlc"))
    use_hlc_dm_patterns = Int(passget(passvalue, :use_hlc_dm_patterns, 0))
    use_dm1 = Int(passget(passvalue, :use_dm1, 0))
    use_dm2 = Int(passget(passvalue, :use_dm2, 0))
    dm1_m = passget(passvalue, :dm1_m, nothing)
    dm2_m = passget(passvalue, :dm2_m, nothing)
    dm_sampling_m = Float64(passget(passvalue, :dm_sampling_m, 0.9906e-3))
    dm1_xc_act = Float64(passget(passvalue, :dm1_xc_act, 23.5))
    dm1_yc_act = Float64(passget(passvalue, :dm1_yc_act, 23.5))
    dm1_xtilt_deg = Float64(passget(passvalue, :dm1_xtilt_deg, 0.0))
    dm1_ytilt_deg = Float64(passget(passvalue, :dm1_ytilt_deg, 5.7))
    dm1_ztilt_deg = Float64(passget(passvalue, :dm1_ztilt_deg, 0.0))
    dm2_xc_act = Float64(passget(passvalue, :dm2_xc_act, 23.5))
    dm2_yc_act = Float64(passget(passvalue, :dm2_yc_act, 23.5))
    dm2_xtilt_deg = Float64(passget(passvalue, :dm2_xtilt_deg, 0.0))
    dm2_ytilt_deg = Float64(passget(passvalue, :dm2_ytilt_deg, 5.7))
    dm2_ztilt_deg = Float64(passget(passvalue, :dm2_ztilt_deg, 0.0))
    final_sampling_lam0 = Float64(passget(passvalue, :final_sampling_lam0, 0.0))
    output_dim = Int(passget(passvalue, :output_dim, output_dim0))
    λm = Float64(lambda_m)
    diam_at_dm1 = 0.0463
    d_dm1_dm2 = 1.0
    data_root = String(passget(passvalue, :data_dir, phaseb_default_data_root()))
    cfg = _phaseb_execution_config(execution, cor_type, λm, data_root; compact=true)
    λ0 = cfg.lambda0_m
    pupil_diam_pix = cfg.pupil_diam_pix
    n_small = cfg.n_small
    n_big = cfg.n_big
    source_x_offset, source_y_offset = _source_offset_lambda_over_d(passvalue, λ0, diam_at_dm1)
    data = cfg.branch == :hlc ? _resolve_assets(passvalue, assets, λm, output_dim) : assets
    ws = data === nothing ? PhaseBModelWorkspace(output_dim) : data.workspace
    field_small = phaseb_field(ws, n_small)
    fft_small = phaseb_fft_cache(ws, n_small)

    n = n_small
    wf = _phaseb_begin!(ws, diam_at_dm1, λm, n, pupil_diam_pix)
    _phaseb_entrance!(execution, wf) do entrance
        pupil = cfg.branch == :hlc ? _phaseb_setup_samples(execution, data.shared, :pupil_1024) :
                _phaseb_setup_samples(execution, data, :pupil)
        prop_multiply(entrance, pupil)
        prop_define_entrance(entrance)
        _apply_source_offset!(entrance, pupil_diam_pix, λ0, λm, source_x_offset, source_y_offset)
    end

    if use_dm1 != 0
        dm1_m === nothing && throw(ArgumentError("wfirst_phaseb_compact requires dm1_m when use_dm1 != 0"))
        _phaseb_fixed_optic!(prop_dm, execution, wf, :dm1, dm1_m, dm1_xc_act, dm1_yc_act, dm_sampling_m; XTILT=dm1_xtilt_deg, YTILT=dm1_ytilt_deg, ZTILT=dm1_ztilt_deg)
    end

    if use_hlc_dm_patterns != 0
        cfg.branch == :hlc || throw(ArgumentError("use_hlc_dm_patterns is only valid for HLC compact configurations"))
        _phaseb_hlc_pattern!(execution, wf, data.shared, :dm1wfe_1024)
    end
    prop_propagate(wf, d_dm1_dm2, "DM2")
    if use_dm2 != 0
        dm2_m === nothing && throw(ArgumentError("wfirst_phaseb_compact requires dm2_m when use_dm2 != 0"))
        _phaseb_fixed_optic!(prop_dm, execution, wf, :dm2, dm2_m, dm2_xc_act, dm2_yc_act, dm_sampling_m; XTILT=dm2_xtilt_deg, YTILT=dm2_ytilt_deg, ZTILT=dm2_ztilt_deg)
    end
    if use_hlc_dm_patterns != 0
        cfg.branch == :hlc || throw(ArgumentError("use_hlc_dm_patterns is only valid for HLC compact configurations"))
        _phaseb_hlc_pattern!(execution, wf, data.shared, :dm2wfe_1024)
    end
    if cfg.branch == :hlc
        prop_multiply(wf, data.shared.dm2mask_1024)
    end
    prop_propagate(wf, -d_dm1_dm2, "back to DM1")

    prop_end!(field_small, wf; noabs=true)
    if cfg.branch == :spc
        field_small .*= data.pupil_mask
    end
    if cfg.branch == :hlc
        field_big = phaseb_field(ws, n_big)
        fft_big = phaseb_fft_cache(ws, n_big)
        phaseb_center_copy!(field_big, field_small)
        phaseb_ffts!(field_big, fft_big, -1)
        field_big .*= data.occulter_2048
        phaseb_ffts!(field_big, fft_big, +1)
        phaseb_center_copy!(field_small, field_big)
    elseif cfg.branch == :spc
        fpm = data.fpm
        nfpm = size(fpm, 2)
        spc_field = phaseb_field(ws, nfpm)
        phaseb_mft2!(spc_field, phaseb_center_crop(field_small, n_big), data.forward_mft)
        spc_field .*= fpm
        field_back = phaseb_field(ws, size(data.inverse_mft.left, 1))
        phaseb_mft2!(field_back, spc_field, data.inverse_mft)
        pupil_diam_pix /= 2
        phaseb_center_copy!(field_small, field_back)
    end

    if cfg.lyot_stop_file !== nothing
        lyot = cfg.branch == :hlc ? data.shared.lyot_1024 : data.lyot
        field_small .*= lyot
    end
    field_small .*= n_small
    phaseb_ffts!(field_small, fft_small, -1)
    field_small = phaseb_reverse_shift1!(ws, fft_small.shifted, field_small)

    if final_sampling_lam0 != 0
        mag = (pupil_diam_pix / n_small) / final_sampling_lam0 * (λm / λ0)
        _phaseb_magnify!(ws, field_small, mag)
        return ws.output, 0.0
    else
        phaseb_center_copy!(ws.output, field_small)
        return ws.output, 0.0
    end
end

function wfirst_phaseb_compact(lambda_m, output_dim0, passvalue; assets=nothing, kwargs...)
    native_passvalue = _phaseb_passvalue_kwargs(passvalue, (; kwargs...))
    return _wfirst_phaseb_compact_impl(lambda_m, output_dim0, native_passvalue; assets=assets)
end

function wfirst_phaseb_compact(lambda_m, output_dim0; PASSVALUE=nothing, assets=nothing, kwargs...)
    native_passvalue = _phaseb_passvalue_kwargs(PASSVALUE, (; kwargs...))
    return _wfirst_phaseb_compact_impl(lambda_m, output_dim0, native_passvalue; assets=assets)
end
