using LinearAlgebra

function _direct_dft2(a::AbstractMatrix{<:Complex}, direction::Int)
    direction in (-1, 1) || throw(ArgumentError("direction must be -1 or +1"))
    ny, nx = size(a)
    T = float(real(eltype(a)))
    out = Matrix{Complex{T}}(undef, ny, nx)
    two_pi = T(2pi)
    @inbounds for qx in 0:(nx - 1), qy in 0:(ny - 1)
        acc = zero(Complex{T})
        for x in 0:(nx - 1), y in 0:(ny - 1)
            turns = T(qy * y) / T(ny) + T(qx * x) / T(nx)
            acc += a[y + 1, x + 1] * cis(T(direction) * two_pi * turns)
        end
        out[qy + 1, qx + 1] = acc
    end
    return out
end

@inline _oracle_fft_index(k::Int, n::Int) = k <= fld(n - 1, 2) ? k : k - n

function _oracle_spatial_phase(n::Int, dx, coefficient)
    return [
        cis(coefficient * (
            (_oracle_fft_index(i - 1, n) * dx)^2 +
            (_oracle_fft_index(j - 1, n) * dx)^2
        )) for i in 1:n, j in 1:n
    ]
end

function _oracle_frequency_phase(n::Int, dx, coefficient)
    df = inv(n * dx)
    return [
        cis(coefficient * (
            (_oracle_fft_index(i - 1, n) * df)^2 +
            (_oracle_fft_index(j - 1, n) * df)^2
        )) for i in 1:n, j in 1:n
    ]
end

function _unit_contract_prescription(λm, n)
    return fill(λm, n, n), λm
end

@testset "Propagation numerical contract" begin
    @testset "propagation rejects unsupported rectangular grids without mutation" begin
        initial = reshape(ComplexF64.(1:24), 4, 6)
        for (routine, setup!) in (
            (prop_ptp, _ -> nothing),
            (prop_wts, _ -> nothing),
            (prop_stw, wf -> (wf.reference_surface = Proper.SPHERICAL)),
        )
            wf = Proper.WaveFront(copy(initial), 500e-9, 1e-3, 0.0, 1.0)
            setup!(wf)
            field_before = copy(wf.field)
            state_before = (
                wf.z_m,
                wf.sampling_m,
                wf.reference_surface,
                wf.beam_type_old,
                wf.propagator_type,
            )
            err = try
                routine(wf, 0.01)
                nothing
            catch exception
                exception
            end
            @test err isa ArgumentError
            @test occursin("square wavefront field", sprint(showerror, err))
            @test wf.field == field_before
            @test (
                wf.z_m,
                wf.sampling_m,
                wf.reference_surface,
                wf.beam_type_old,
                wf.propagator_type,
            ) == state_before
        end

        wf = Proper.WaveFront(copy(initial), 500e-9, 1e-3, 0.0, 1.0)
        field_before = copy(wf.field)
        state_before = (wf.z_m, wf.beam_type_old, wf.propagator_type)
        @test_throws ArgumentError prop_propagate(wf, 0.01)
        @test wf.field == field_before
        @test (wf.z_m, wf.beam_type_old, wf.propagator_type) == state_before

        wf_zero = Proper.WaveFront(copy(initial), 500e-9, 1e-3, 0.0, 1.0)
        @test_throws ArgumentError prop_ptp(wf_zero, 0.0)
    end

    @testset "FFT propagation matches an independent direct DFT" begin
        n = 5
        λ = 632.8e-9
        dx = 1.7e-3
        dz = 0.037
        initial = reshape(
            ComplexF64.(1:(n * n)) .+ im .* reverse(ComplexF64.(1:(n * n))),
            n,
            n,
        ) ./ 17
        initial_power = sum(abs2, initial)

        wf_ptp = Proper.WaveFront(copy(initial), λ, dx, 0.0, 1.0)
        ptp_spectrum = _direct_dft2(initial, -1) ./ n
        ptp_spectrum .*= _oracle_frequency_phase(n, dx, -pi * λ * dz)
        ptp_expected = _direct_dft2(ptp_spectrum, 1) ./ n
        prop_ptp(wf_ptp, dz)
        @test isapprox(wf_ptp.field, ptp_expected; atol=2e-12, rtol=2e-12)
        @test isapprox(sum(abs2, wf_ptp.field), initial_power; atol=2e-11, rtol=2e-13)

        wf_roundtrip = Proper.WaveFront(copy(initial), λ, dx, 0.0, 1.0)
        prop_ptp(wf_roundtrip, dz)
        prop_ptp(wf_roundtrip, -dz)
        @test isapprox(wf_roundtrip.field, initial; atol=3e-12, rtol=3e-12)
        @test iszero(wf_roundtrip.z_m)

        for d in (dz, -dz)
            wf_wts = Proper.WaveFront(copy(initial), λ, dx, 0.0, 1.0)
            qfield = initial .* _oracle_spatial_phase(n, dx, pi / (λ * d))
            direction = d >= 0 ? -1 : 1
            wts_expected = _direct_dft2(qfield, direction) ./ n
            prop_wts(wf_wts, d)
            @test isapprox(wf_wts.field, wts_expected; atol=2e-12, rtol=2e-12)
            @test isapprox(sum(abs2, wf_wts.field), initial_power; atol=2e-11, rtol=2e-13)
            @test wf_wts.sampling_m == λ * abs(d) / (n * dx)

            wf_stw = Proper.WaveFront(copy(initial), λ, dx, 0.0, 1.0)
            wf_stw.reference_surface = Proper.SPHERICAL
            stw_dx = λ * abs(d) / (n * dx)
            transformed = _direct_dft2(initial, direction) ./ n
            stw_expected = transformed .* _oracle_spatial_phase(n, stw_dx, pi / (λ * d))
            prop_stw(wf_stw, d)
            @test isapprox(wf_stw.field, stw_expected; atol=2e-12, rtol=2e-12)
            @test isapprox(sum(abs2, wf_stw.field), initial_power; atol=2e-11, rtol=2e-13)
            @test wf_stw.sampling_m == stw_dx
        end
    end

    @testset "STW normalizes each FFT sample before multiplying by phase" begin
        for T in (Float32, Float64), n in (7, 12), d in (0.037, -0.037, 0.0)
            field = [Complex{T}(i / 17, j / 11) for i in 1:n, j in 1:n]
            wf = Proper.WaveFront(copy(field), T(632.8e-9), T(1.7e-3), zero(T), one(T))
            ctx = Proper.resolve_run_context(wf)
            ws = Proper.fft_workspace(ctx)
            style = Proper.fft_style(ctx)
            # Uncurved FFT followed by a separate phase is the original order.
            Proper._signed_fft_step!(style, wf, d, n, ctx, ws, nothing)
            prop_qphase(wf, d, ctx)
            expected = copy(wf.field)
            copyto!(wf.field, field)
            storage = wf.field
            Proper._signed_fft_step!(style, wf, d, n, ctx, ws, d)
            @test wf.field === storage
            @test isequal(wf.field, expected)
        end
    end

    @testset "coordinate and unit conversions are explicit" begin
        @test collect(Proper.coordinate_axis(4, 0.25)) == [-0.5, -0.25, 0.0, 0.25]
        @test collect(Proper.coordinate_axis(5, 0.25)) == [-0.5, -0.25, 0.0, 0.25, 0.5]
        @test collect(Proper.spatial_frequency_axis(4, 0.5)) == [-1.0, -0.5, 0.0, 0.5]
        @test Proper.fft_order_rho2_map(4, 4, 0.5) == [
            0.0 0.25 1.0 0.25
            0.25 0.5 1.25 0.5
            1.0 1.25 2.0 1.25
            0.25 0.5 1.25 0.5
        ]

        wf = prop_begin(2.0, 500e-9, 8)
        wf.current_fratio = 5.0
        wf.sampling_m = 0.01
        @test prop_get_sampling(wf) === 0.01
        @test prop_get_sampling_radians(wf) === 0.001
        @test prop_get_sampling_arcsec(wf) == 0.001 * Proper._RAD_TO_ARCSEC

        wavelength_image, sampling = prop_run(_unit_contract_prescription, 0.55, 3)
        @test all(==(0.55e-6), wavelength_image)
        @test sampling == 0.55e-6

        mktempdir() do dir
            map_value = 0.125
            map_path = joinpath(dir, "unit_map.fits")
            prop_writemap(fill(map_value, 8, 8), map_path; SAMPLING=wf.sampling_m)

            wf_nm = prop_begin(1.0, 500e-9, 8)
            wf_um = prop_begin(1.0, 500e-9, 8)
            prop_errormap(wf_nm, map_path; SAMPLING=wf_nm.sampling_m, NM=true)
            prop_errormap(wf_um, map_path; SAMPLING=wf_um.sampling_m, MICRONS=true)
            @test all(isapprox(cis(2pi * map_value * 1e-9 / wf_nm.wavelength_m); atol=2e-14), wf_nm.field)
            @test all(isapprox(cis(2pi * map_value * 1e-6 / wf_um.wavelength_m); atol=2e-14), wf_um.field)
        end
    end
end

function _check_field_columns(T)
    # An odd, rectangular field exercises a partial final partition.
    ny, nx = 383, 385
    input = [Complex{T}(sin(i / 87), cos(j / 51)) for i in 1:ny, j in 1:nx]
    field = copy(input)
    ws = Proper.QPhaseWorkspace(T)
    scale = T(0.37)
    prescale = inv(T(nx))
    k = 1.36e6
    dx, dy = 8.1e-6, 7.2e-6
    axis(i, n, step) = Complex{T}(cis(k * (_oracle_fft_index(i - 1, n) * step) *
        (_oracle_fft_index(i - 1, n) * step)))
    x = [axis(i, nx, dx) for i in 1:nx]
    y = [axis(i, ny, dy) for i in 1:ny]
    expected = [input[i, j] * prescale * ((scale * x[j]) * y[i])
        for i in 1:ny, j in 1:nx]
    phase!() = Proper._apply_quadratic_phase_strided!(field, k, dy, dx, ws, scale,
        size(field), prescale)
    Proper.with_cpu_inner_kernel_parallelism(false) do
        @test phase!() === field
        @test ismissing(ws.team)
    end
    @test isequal(field, expected)
    copyto!(field, input)
    @test phase!() === field
    @test isequal(field, expected)
    # Warm steady submissions separately from the first job on a new team.
    for _ in 1:4
        phase!()
    end
    @test (@allocated phase!()) == 0
    team = Proper._field_workers!(ws, field)
    if Threads.nthreads(:default) > 1
        @test team.job.count == min(4, Threads.nthreads(:default))
        @test all(h -> isnothing(h.job) && isnothing(h.failure), team.helpers)
        @test isnothing(team.job.field) && isnothing(team.job.xphase) && isnothing(team.job.yphase)
        # An incomplete job must report its failure and leave the helper
        # ready for the next real submission.
        helper = first(team.helpers)
        helper.job = team.job
        reset(helper.done)
        notify(helper.start)
        @test Proper._join_field!(team.helpers) isa Base.CapturedException
        @test isnothing(helper.job) && isnothing(helper.failure)
    else
        @test isnothing(team)
    end
    copyto!(field, input)
    @test Proper._normalize_fft_field!(field, prescale, ws) === field
    @test isequal(field, input .* prescale)
    for _ in 1:4
        Proper._normalize_fft_field!(field, prescale, ws)
    end
    @test (@allocated Proper._normalize_fft_field!(field, prescale, ws)) == 0
    @test isnothing(Proper._field_workers!(ws, view(field, :, :)))
    @test isnothing(Proper._field_workers!(ws, zeros(Complex{T}, 128, 128)))
    Proper.FFTW.set_num_threads(1) do
        @test Proper._field_workers!(ws, field) === team
        Proper.reset_workspace!(ws)
        @test isnothing(Proper._field_workers!(ws, field))
    end
end

@testset "Dense CPU phase columns and FFT normalization" begin
    Proper.FFTW.set_num_threads(5) do
        for T in (Float32, Float64)
            _check_field_columns(T)
            n = 384
            input = [Complex{T}(sin(i / 41), cos(j / 13)) for i in 1:n, j in 1:n]
            for propagate! in (prop_wts, prop_stw, prop_ptp), d in (0.123, -0.123)
                wf = Proper.WaveFront(copy(input), T(632.8e-9), T(1.7e-3), zero(T), one(T))
                propagate! === prop_stw && (wf.reference_surface = Proper.SPHERICAL)
                ctx = Proper.RunContext(wf)
                Proper.with_cpu_inner_kernel_parallelism(false) do
                    propagate!(wf, d, ctx)
                end
                expected = copy(wf.field)
                trial = Proper.WaveFront(copy(input), T(632.8e-9), T(1.7e-3), zero(T), one(T))
                propagate! === prop_stw && (trial.reference_surface = Proper.SPHERICAL)
                propagate!(trial, d, ctx)
                @test isequal(trial.field, expected)
                @test trial.sampling_m == wf.sampling_m
            end
        end
    end
end

@testset "Field jobs drain on caller failure and accept new work" begin
    # Exercise the protocol even when the production thread budget is one.
    # A missing y phase fails every participant before the first field write.
    team = Proper._field_team(Float32, 3)
    field = fill(ComplexF32(1, -2), 7, 11)
    x = fill(ComplexF32(0, 1), 11)
    y = fill(ComplexF32(-1, 0), 7)
    @test_throws ArgumentError Proper._apply_field!(team, field, x, nothing, 1f0, nothing)
    @test all(h -> isnothing(h.job) && isnothing(h.failure), team.helpers)
    @test isnothing(team.job.field) && isnothing(team.job.xphase) && isnothing(team.job.yphase)
    @test all(==(ComplexF32(1, -2)), field)
    Proper._apply_field!(team, field, x, y, 2f0, nothing)
    @test all(==(ComplexF32(-4, -2)), field)
    Proper._apply_field!(team, field, nothing, nothing, 0.5f0, nothing)
    @test all(==(ComplexF32(-2, -1)), field)
end

@testset "Column FFT jobs match a direct signed DFT" begin
    # Exercise two blocks per participant even on a single-thread test host.
    n = 16
    F = Proper.FFTW
    λ, dx = 632.8e-9, 1.7e-5
    input = [ComplexF32(sin(i + j / 7), cos(i / 3 - j)) for i in 1:n, j in 1:n]
    wf = Proper.WaveFront(copy(input), λ, dx, 0.0, 1.0)
    ws = Proper.QPhaseWorkspace(Float32)
    team = Proper._field_team(Float32, 2)
    plans = F.set_num_threads(1) do
        scratch = similar(input)
        block = view(scratch, :, 1:4)
        Proper._SignedFFTs(F.plan_fft!(scratch, (2,)), F.plan_bfft!(scratch, (2,)),
            F.plan_fft!(block, (1,)), F.plan_bfft!(block, (1,)), team)
    end
    short = copy(input[:, 1:15])
    @test_throws DimensionMismatch Proper._apply_field!(team, short, nothing, nothing,
        1f0, nothing, plans.column_forward)
    @test short == input[:, 1:15]
    for direction in (-1, 1), curvature in (nothing, 0.0, -0.037, 0.041)
        expected = _direct_dft2(ComplexF64.(input), direction) ./ n
        if !isnothing(curvature) && !iszero(curvature)
            expected .*= _oracle_spatial_phase(n, dx, pi / (λ * curvature))
        end
        field = copy(input)
        Proper._signed_columns!(wf, field, plans, direction == -1, curvature, ws)
        @test wf.field === field
        @test field ≈ expected rtol=3e-6
        @test isnothing(team.job.transform) && isnothing(team.job.field)
    end
end

@testset "Signed FFT planning and execution budgets" begin
    F = Proper.FFTW
    n = 1024
    input = randn(MersenneTwister(710), ComplexF32, n, n)
    eligible = Sys.ARCH === :x86_64 && F.fftw_provider == "fftw" &&
        Threads.nthreads(:default) >= 8
    @test Proper._signed_fft_eligible(input, F.MEASURE, 8) == eligible
    @test !Proper._signed_fft_eligible(input, F.ESTIMATE, 8)
    @test !Proper._signed_fft_eligible(input, F.MEASURE, 4)
    @test !Proper._signed_fft_eligible(view(input, :, :), F.MEASURE, 8)
    @test !Proper._signed_fft_eligible(similar(input, 512, 512), F.MEASURE, 8)
    @test !Proper._signed_fft_eligible(similar(input, ComplexF64), F.MEASURE, 8)
    if eligible
        F.set_num_threads(8) do
            λ, dx = 632.8e-9, 1.7e-5
            wf = Proper.WaveFront(copy(input), λ, dx, 0.0, 1.0)
            ctx = Proper.RunContext(wf; fft_planning=Proper.FFTMeasureStyle())
            ws = Proper.fft_workspace(ctx)
            # The live input can already be the FFT scratch when planning.
            wf.field = Proper.prepare_fft_field!(ws, wf.field, n, n)
            Proper.ensure_fft_plans!(ws, n, n, Proper.fft_planning_style(ctx))
            @test F.get_num_threads() == 8
            @test wf.field == input
            @test isnothing(ws.signed.team)
            for policy in (Proper.CPUInnerKernelPolicy(false, 0, false),
                    Proper.CPUInnerKernelPolicy(true, n^2 + 1, false),
                    Proper.CPUInnerKernelPolicy(true, 0, true))
                Proper.with_cpu_inner_kernel_policy(policy) do
                    @test isnothing(Proper._signed_ffts!(ws))
                end
            end
            for d in (0.037, -0.037), curvature in (nothing, d)
                copyto!(wf.field, input)
                expected = (d > 0 ? F.fft : F.bfft)(ComplexF64.(input)) ./ n
                if !isnothing(curvature)
                    expected .*= _oracle_spatial_phase(n, dx, pi / (λ * curvature))
                end
                Proper._signed_fft_step!(Proper.fft_style(ctx), wf, d, n, ctx, ws, curvature)
                @test wf.field === ws.scratch
                @test wf.field ≈ expected rtol=3e-6
                @test ws.signed.team.job.count == 8
                @test all(h -> isnothing(h.job) && isnothing(h.failure), ws.signed.team.helpers)
            end
            Proper.ensure_fft_plans!(ws, n, n, Proper.FFTEstimateStyle())
            @test isnothing(ws.signed)
            Proper.ensure_fft_plans!(ws, n, n, Proper.FFTMeasureStyle())
            @test !isnothing(ws.signed)
            Proper.reset_workspace!(ws)
            @test isnothing(ws.signed)
        end
    end
end
