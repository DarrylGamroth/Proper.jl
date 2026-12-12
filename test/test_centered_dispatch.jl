using FFTW

function _check_centered_outputs(array)
    @testset "Padded entrance field on $array" begin
        for T in (Float32, Float64), (n,p) in ((1,1), (7,4), (8,3), (8,8))
            λ = T(1.55e-6)
            field = array(zeros(Complex{T}, n,n))
            wf = WaveFront(field, λ, T(1e-3), T(0.5), T(2))
            amplitude = T[(i - 2j)/p for i in 1:p, j in 1:p]
            opd = T[(i + 3j)*1e-8 for i in 1:p, j in 1:p]
            a, d = array(amplitude), array(opd)
            expected = zeros(Complex{T},n,n)
            pupil = (1:p) .+ (fld(n,2)-fld(p,2))
            expected[pupil,pupil] .= amplitude .* cis.((2pi / λ) .* opd)
            wf.reference_surface = Proper.SPHERICAL
            @test prop_begin!(wf, T(1), λ, a, d; beam_diam_fraction=p/n) === wf
            @test wf.field === field
            @test Array(field) ≈ ifftshift(expected) rtol=8eps(T)
            @test wf.reference_surface === Proper.PLANAR
            @test wf.sampling_m ≈ inv(T(p))
            @test wf.z_m == 0
            @test isempty(wf.workspace.fft.real_scratch)
            @test_throws DimensionMismatch prop_begin!(wf, 1, λ, a, similar(d,p,p+1))
            @test Array(field) ≈ ifftshift(expected) rtol=8eps(T)
        end
    end
    @testset "Centered output and crop on $array" begin
        for (ny, nx) in ((1, 1), (7, 7), (7, 8), (8, 7), (8, 8), (17, 17))
            raw = [ComplexF32(i + 3j, 2i - j) for i in 1:ny, j in 1:nx]
            wf = WaveFront(array(raw), 5f-7, 1f-3, 0f0, 1f0)
            centered = fftshift(raw)
            @test Array(prop_get_wavefront(wf)) == centered
            @test Array(prop_get_amplitude(wf)) ≈ abs.(centered)
            @test Array(prop_get_phase(wf)) ≈ angle.(centered)
            @test Array(first(prop_end(wf; noabs=true))) == centered
            @test Array(first(prop_end(wf))) == abs2.(centered)
            for k in (ny == 1 ? (1,) : (1, 3, 4))
                r = ny ÷ 2 - k ÷ 2
                c = nx ÷ 2 - k ÷ 2
                crop = centered[r .+ (1:k), c .+ (1:k)]
                @test Array(first(prop_end(wf; noabs=true, extract=k))) == crop
                @test Array(first(prop_end(wf; extract=k))) == abs2.(crop)
            end
            @test_throws ArgumentError prop_end!(wf.field, wf; noabs=true)
            @test_throws ArgumentError prop_shift_center!(wf.field, wf.field)
        end
    end
end

function _check_device_maps(array)
    @testset "Centered device maps on $array" begin
        for T in (Float32, Float64)
            rng = MersenneTwister(84)
            raw = rand(rng, Complex{T}, 7, 8)
            amp = one(T) .+ rand(rng, T, size(raw))
            ph = rand(rng, T, size(raw)) .* T(1e-7)
            mask = complex.(amp, reverse(amp; dims=1))
            wf = WaveFront(array(raw), T(5e-7), T(1e-3), zero(T), one(T))
            prop_multiply(wf, array(amp))
            prop_divide(wf, array(mask))
            prop_add_wavefront(wf, array(mask))
            prop_add_phase(wf, array(ph))
            ref = raw .* ifftshift(amp) ./ ifftshift(mask) .+ ifftshift(mask)
            ref .*= cis.((2pi / wf.wavelength_m) .* ifftshift(ph))
            @test Array(wf.field) ≈ ref
            @test isempty(wf.workspace.fft.real_scratch)
            @test isempty(wf.workspace.fft.scratch)

            # An overlapping map must read the complete original field.
            before = Array(wf.field)
            prop_multiply(wf, wf.field)
            @test Array(wf.field) ≈ before .* ifftshift(before)
        end

        # Mixed precision retains the conversion previously made by scratch.
        wf = WaveFront(array(ones(ComplexF32, 7, 8)), 5f-7, 1f-3, 0f0, 1f0)
        opd = reshape(collect(1:56) .* 1.23456789e-5, 7, 8)
        prop_add_phase(wf, array(opd))
        @test Array(wf.field) ≈ ComplexF32.(cis.((2pi / wf.wavelength_m) .* ifftshift(Float32.(opd))))
    end
end

function _check_device_views(array)
    @testset "Device views on $array" begin
        empty_image = array(zeros(Float32, 0, 3))
        @test size(prop_shift_center(empty_image)) == size(empty_image)
        n = 17
        raw = [ComplexF32(i + 3j, 2i - j) for i in 1:n, j in 1:n]
        source = array(repeat(raw; inner=(2, 1)))
        samples = @view source[1:2:end, :]
        ctx = RunContext(typeof(samples))
        @test ctx.fft === Proper.fft_style(typeof(source))
        @test ctx.workspace.fft.scratch isa array
        @test ctx.workspace.interp.xcoords isa array
        @test ctx.workspace.sampling.tablex isa array
        @test prop_begin(1f0, 5f-7, n; context=ctx).field isa array
        @test_throws ArgumentError prop_cubic_conv(transpose(source), 3f0, 3f0)
        @test_throws ArgumentError prop_pixellate(adjoint(source), 1f0, 1f0, n)
        @test_throws ArgumentError prop_shift_center!(similar(raw), samples)

        wf = WaveFront(samples, 5f-7, 1f-3, 0f0, 1f0)
        dest = array(zeros(ComplexF32, 2n, n))
        out = @view dest[1:2:end, :]
        crop = @view dest[1:2:5, 1:3]
        prop_end!(crop, wf; noabs=true, extract=3)
        @test Array(crop) == fftshift(raw)[8:10, 8:10]
        prop_end!(crop, wf; extract=3)
        @test Array(crop) == abs2.(fftshift(raw)[8:10, 8:10])
        prop_szoom!(out, samples, 1f0)
        @test any(!iszero, Array(out))
        @test Array(out) ≈ prop_szoom(raw, 1f0, n)
        axis = Float32.(0:n-1)
        coords = array(axis)
        prop_cubic_conv_grid!(out, ctx, samples, coords, coords)
        @test Array(out) ≈ prop_cubic_conv(raw, axis, axis)
        prop_rotate!(out, samples, 0f0, ctx)
        @test Array(out) ≈ prop_rotate(raw, 0f0)
        @test all(iszero, Array(dest)[2:2:end, :])
        repeated = view(dest, fill(1, n), :)
        @test_throws ArgumentError WaveFront(repeated, 5f-7, 1f-3, 0f0, 1f0)
        @test_throws ArgumentError prop_begin!(repeated, 1f0, 5f-7)
        @test_throws ArgumentError prop_end!(repeated, wf; noabs=true)
        overlap = @view source[1:n, :]
        @test_throws ArgumentError prop_szoom!(overlap, samples, 1f0, ctx)
        @test_throws ArgumentError prop_rotate!(overlap, samples, 1f0, ctx)
        @test_throws ArgumentError prop_cubic_conv_grid!(overlap, ctx, samples, coords, coords)
        grid = array(zeros(Float32, n, n))
        repeated_mask = view(grid, fill(1, n), :)
        @test_throws ArgumentError Proper.prop_rectangle!(repeated_mask, wf, 0.01f0, 0.01f0)
        @test_throws ArgumentError prop_cubic_conv_coordinate_grid!(grid, ctx, samples, grid, grid)
        @test_throws ArgumentError prop_shift_center!(repeated, samples)

        dense = WaveFront(array(raw), 5f-7, 1f-3, 0f0, 1f0)
        prop_ptp(dense, 0.01f0)
        prop_ptp(wf, 0.01f0, ctx)
        @test wf.field === samples
        @test Array(samples) ≈ Array(dense.field)
        @test Array(source)[2:2:end, :] == raw
    end
end
