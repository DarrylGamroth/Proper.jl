using Proper.KernelAbstractions: @kernel, @index, @Const, get_backend

struct PhaseBHostOpticsWorkspace{W}
    fields::Dict{Int,Matrix{ComplexF64}}
    samples::Dict{Symbol,Matrix{Float64}}
    workspace::W
end

mutable struct PhaseBDeviceWorkspace{A,C,CFG,H}
    config::CFG
    fields::Dict{Int,A}
    contexts::Dict{Int,C}
    optics::Dict{Symbol,A}
    host::Union{Nothing,H}
    output::A
    entrance_multiplier::A
end

struct PhaseBDevicePath{F,P,D,A}
    prescription::F
    wavelength_m::Float64
    passvalue::P
    assets::D
    output::A
    entrance_multiplier::A
end

function _phaseb_host_workspace(ws::PhaseBDeviceWorkspace, key)
    host = ws.host
    host === nothing && error("WFIRST Phase B device preparation did not initialize storage for $(key)")
    return host
end

@inline _phaseb_execution_config(ws::PhaseBDeviceWorkspace, args...; kwargs...) = ws.config
@inline _phaseb_setup_samples(ws::PhaseBDeviceWorkspace, _, key) =
    _phaseb_host_workspace(ws, key).samples[key]

function phaseb_field(ws::PhaseBDeviceWorkspace, n::Integer)
    return get!(ws.fields, n) do
        _phaseb_host_workspace(ws, n)
        similar(ws.output, n, n)
    end
end

function _phaseb_grid_context(ws::PhaseBDeviceWorkspace, n::Int)
    return get!(ws.contexts, n) do
        _phaseb_host_workspace(ws, n)
        Proper.RunContext(typeof(ws.output))
    end
end

function _phaseb_begin!(ws::PhaseBDeviceWorkspace, diam, λm, n, pupil_diam_pix)
    ctx = _phaseb_grid_context(ws, n)
    # Propagation publishes this scratch as the live field. Start there too,
    # so the first FFT and same-grid serial handoffs need no staging copies.
    field = Proper.ensure_fft_scratch!(Proper.fft_workspace(ctx), n, n)
    sampling = Proper._entrance_sampling(Float64, diam, n, pupil_diam_pix / n)
    # The caller overwrites this buffer with the entrance or a grid handoff.
    return Proper.WaveFront(field, λm, sampling, 0.0, diam, ctx.workspace)
end

function _phaseb_optic!(f, ws::PhaseBDeviceWorkspace, wf, key)
    return get!(ws.optics, key) do
        host = _phaseb_host_workspace(ws, key)
        n = size(wf.field, 1)
        field = get!(host.fields, n) do
            Matrix{ComplexF64}(undef, n, n)
        end
        fill!(field, 1)
        optic = Proper.WaveFront(field, wf.wavelength_m, wf.sampling_m, wf.z_m,
            wf.beam_diameter_m, wf.z_w0_m, wf.w0_m, wf.z_rayleigh_m, wf.current_fratio,
            wf.reference_surface, wf.beam_type_old, wf.propagator_type, wf.rayleigh_factor,
            host.workspace)
        f(optic)
        typeof(ws.output)(field)
    end
end

function _phaseb_entrance!(f, ws::PhaseBDeviceWorkspace, wf)
    entrance = _phaseb_optic!(f, ws, wf, :entrance)
    wf.field .= entrance .* ws.entrance_multiplier
    return wf
end

function _phaseb_apply_optic!(f, ws::PhaseBDeviceWorkspace, wf, key)
    samples = _phaseb_optic!(f, ws, wf, key)
    wf.field .*= samples
    return wf
end

struct PhaseBDeviceFFT{A,F,B,S}
    shifted::A
    forward::F
    backward::B
    style::S
end

function phaseb_fft_cache(ws::PhaseBDeviceWorkspace, n::Integer)
    ctx = _phaseb_grid_context(ws, n)
    fft = Proper.fft_workspace(ctx)
    forward, backward = Proper.ensure_fft_plans!(fft, n, n, Proper.fft_planning_style(ctx))
    return PhaseBDeviceFFT(fft.scratch, forward, backward, Proper.fft_style(ctx))
end

function phaseb_ffts!(field, cache::PhaseBDeviceFFT, direction::Integer)
    phaseb_half_shift!(cache.shifted, field)
    if direction == -1
        Proper._device_fft!(cache.style, cache.shifted, cache.forward)
        cache.shifted .*= inv(length(cache.shifted))
    else
        Proper._device_fft!(cache.style, cache.shifted, cache.backward)
    end
    return phaseb_half_shift!(field, cache.shifted)
end

@kernel function _phaseb_fft_resize_kernel!(out, @Const(input))
    y, x = @index(Global, NTuple)
    n_out = size(out, 1)
    n_in = size(input, 1)
    cy = mod1(y - n_out ÷ 2, n_out) + n_in ÷ 2 - n_out ÷ 2
    cx = mod1(x - n_out ÷ 2, n_out) + n_in ÷ 2 - n_out ÷ 2
    @inbounds out[y, x] = if 1 <= cy <= n_in && 1 <= cx <= n_in
        input[mod1(cy + n_in ÷ 2, n_in), mod1(cx + n_in ÷ 2, n_in)]
    else
        zero(eltype(out))
    end
end

function phaseb_fft_order_resize!(::PhaseBDeviceWorkspace, out, input)
    out === input && return out
    _phaseb_fft_resize_kernel!(get_backend(out), (16, 16))(out, input; ndrange=size(out))
    return out
end

@kernel function _phaseb_reverse_shift1_kernel!(out, @Const(input))
    y, x = @index(Global, NTuple)
    @inbounds out[y, x] = input[mod1(2 - y, size(input, 1)), mod1(2 - x, size(input, 2))]
end

function phaseb_reverse_shift1!(::PhaseBDeviceWorkspace, out, input)
    _phaseb_reverse_shift1_kernel!(get_backend(out), (16, 16))(out, input; ndrange=size(out))
    return out
end

function _phaseb_magnify!(ws::PhaseBDeviceWorkspace, input, mag)
    ctx = _phaseb_grid_context(ws, size(input, 1))
    return prop_magnify!(ws.output, input, mag, ctx; AMP_CONSERVE=true)
end

function _phaseb_device_mft(template, plan::PhaseBMFTPlan, multiply!)
    left = Proper.backend_adapt(template, plan.left)
    right = Proper.backend_adapt(template, plan.right)
    scratch = similar(template, size(plan.scratch))
    return PhaseBMFTPlan(left, right, scratch, multiply!)
end

function _phaseb_device_assets(ws::PhaseBDeviceWorkspace, cor_type, data_root, λm; compact)
    cfg = ws.config
    fixed = _phaseb_host_workspace(ws, :assets).samples
    upload(array) = Proper.backend_adapt(ws.output, array)
    if cfg.branch === :hlc
        host = prepare_phaseb_shared_assets(cor_type, data_root, [λm])
        fixed[:pupil_1024] = host.pupil_1024
        fixed[:dm1wfe_1024] = host.dm1wfe_1024
        fixed[:dm2wfe_1024] = host.dm2wfe_1024
        shared = (;
            lyot_1024=upload(host.lyot_1024), dm2mask_1024=upload(host.dm2mask_1024),
        )
        return (; shared, occulter_2048=upload(_nearest_occulter(host, λm)), workspace=ws)
    elseif cfg.branch === :spc
        host = _phaseb_spc_optics(cfg, λm; compact)
        multiply! = Base.get_extension(Proper, :ProperCUDAExt)._prepare_gemm(ws.output)
        fixed[:pupil] = host.pupil
        return (;
            pupil_mask=upload(host.pupil_mask), lyot=upload(host.lyot), fpm=upload(host.fpm),
            forward_mft=_phaseb_device_mft(ws.output, host.forward_mft, multiply!),
            inverse_mft=_phaseb_device_mft(ws.output, host.inverse_mft, multiply!), workspace=ws,
        )
    else
        fixed[:pupil] = phaseb_prepare_static(Float64.(_phaseb_python_fits(cfg.pupil_file)), cfg.n_default, Float64)
        return (; workspace=ws)
    end
end

"""
    prepare_phaseb_device(ArrayType, prescription, wavelength_m, output_dim; PASSVALUE=nothing, kwargs...)
    prepare_phaseb_device(ArrayType, case, wavelength_index; data_root=phaseb_default_data_root())

Prepare one full or compact WFIRST Phase B prescription on CUDA. Use
`CUDA.CuMatrix{ComplexF64}` as `ArrayType` and a wavelength in meters for
the prescription form. The case form selects a wavelength by index from
`phaseb_case_definitions()`.

Preparation loads the fixed optics, normalizes the entrance, and executes
the prescription once to allocate the device workspaces and warm its plans.
The initial `path.entrance_multiplier` is unity. Update its contents in
place to modulate the normalized field in FFT order. The result is written
to `path.output`, a device matrix. Use a separate preparation for each
wavelength, optical configuration, or concurrent execution.
"""
function prepare_phaseb_device(
    ::Type{A}, prescription, wavelength_m::Real, output_dim::Integer; PASSVALUE=nothing, kwargs...,
) where {A<:AbstractMatrix{ComplexF64}}
    Proper.backend_style(A) isa Proper.CUDABackend ||
        throw(ArgumentError("WFIRST Phase B device preparation requires a CUDA matrix type"))
    compact = prescription === wfirst_phaseb_compact
    compact || prescription === wfirst_phaseb ||
        throw(ArgumentError("expected the full or compact WFIRST Phase B prescription"))
    passvalue = deepcopy(_phaseb_passvalue_kwargs(PASSVALUE, (; kwargs...)))
    phaseb_stage_timer(passvalue) === nothing ||
        throw(ArgumentError("device preparation requires stage_timer=nothing"))
    λm = Float64(wavelength_m)
    isfinite(λm) && λm > 0 || throw(ArgumentError("wavelength must be finite and positive"))
    cor_type = String(passget(passvalue, :cor_type, "hlc"))
    data_root = String(passget(passvalue, :data_dir, phaseb_default_data_root()))
    use_fpm = Int(passget(passvalue, :use_fpm, 1))
    cfg = _phaseb_config(cor_type, λm, data_root; compact, use_fpm)
    n_out = Int(passget(passvalue, :output_dim, output_dim))
    n_out > 0 || throw(ArgumentError("output dimension must be positive"))
    output = A(undef, n_out, n_out)
    multiplier = similar(output, cfg.n_default, cfg.n_default)
    fill!(multiplier, 1)
    ctx = Proper.RunContext(typeof(output))
    host = PhaseBHostOpticsWorkspace(Dict{Int,Matrix{ComplexF64}}(), Dict{Symbol,Matrix{Float64}}(),
        Proper.RunContext().workspace)
    ws = PhaseBDeviceWorkspace(cfg, Dict{Int,typeof(output)}(),
        Dict(cfg.n_default => ctx), Dict{Symbol,typeof(output)}(), host, output, multiplier)
    assets = _phaseb_device_assets(ws, cor_type, data_root, λm; compact)
    impl = compact ? _wfirst_phaseb_compact_impl : _wfirst_phaseb_impl
    path = PhaseBDevicePath(impl, λm, passvalue, assets, output, multiplier)
    run_phaseb_device!(path)
    ws.host = nothing
    return path
end

function prepare_phaseb_device(array_type::Type, case::NamedTuple, wavelength_index::Integer;
        data_root::AbstractString=phaseb_default_data_root())
    passvalue = merge(case.passvalue, Dict("data_dir" => String(data_root)))
    return prepare_phaseb_device(array_type, case.func, case.wavelengths_m[wavelength_index],
        case.output_dim; PASSVALUE=passvalue)
end

"""
    run_phaseb_device!(path)

Enqueue a prepared Phase B prescription and return its device output and
pixel sampling. Capture this function with
`prepare_cuda_graph(run_phaseb_device!, path)` to replay the same device
operations. Read or update the buffers on the execution stream, or
synchronize before accessing them from another stream or the host.
"""
function run_phaseb_device!(path::PhaseBDevicePath)
    return path.prescription(path.wavelength_m, size(path.output, 1), path.passvalue;
        path.assets, execution=path.assets.workspace)
end
