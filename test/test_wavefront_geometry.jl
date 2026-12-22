function _check_wavefront_geometry(geometry, wf)
    for field in fieldnames(typeof(geometry))
        field === :gridsize && continue
        @test isequal(getproperty(geometry, field), getproperty(wf, field))
    end
    @test prop_get_gridsize(geometry) == prop_get_gridsize(wf)
    @test isequal(prop_get_distancetofocus(geometry), prop_get_distancetofocus(wf))
    @test isequal(prop_get_sampling(geometry), prop_get_sampling(wf))
end

@testset "Scalar wavefront geometry" begin
    for T in (Float32, Float64)
        n = 18
        diameter = T(0.002)
        wavelength = T(6.328e-7)
        fraction = T(7 / n)
        new_geometry() = WaveFrontGeometry(diameter, wavelength, n; beam_diam_fraction=fraction)
        new_wavefront() = prop_begin(diameter, wavelength, n; beam_diam_fraction=fraction)

        for direction in (-one(T), one(T))
            wf, geometry = new_wavefront(), new_geometry()
            rayleigh = direction * wf.z_rayleigh_m
            _check_wavefront_geometry(geometry, wf)
            for (distance, transition) in (
                    (rayleigh / 4, Proper.INSIDE_TO_INSIDE),
                    (2rayleigh, Proper.INSIDE_TO_OUTSIDE),
                    (rayleigh / 2, Proper.OUTSIDE_TO_OUTSIDE),
                    (-11rayleigh / 4, Proper.OUTSIDE_TO_INSIDE))
                @test prop_propagate(geometry, distance) === geometry
                prop_propagate(wf, distance)
                @test geometry.propagator_type === transition
                _check_wavefront_geometry(geometry, wf)
            end
        end

        wf, geometry = new_wavefront(), new_geometry()
        for (operation, value) in ((prop_lens, T(0.45)), (prop_propagate, T(0.18)),
                (prop_lens, T(-0.3)), (prop_propagate, T(-0.06)), (prop_lens, T(0.12)))
            @test operation(geometry, value) === geometry
            operation(wf, value)
            _check_wavefront_geometry(geometry, wf)
        end
        prop_propagate(geometry, prop_get_distancetofocus(geometry) + T(0.015); TO_PLANE=true)
        prop_propagate(wf, prop_get_distancetofocus(wf) + T(0.015); TO_PLANE=true)
        _check_wavefront_geometry(geometry, wf)
        @test_throws ArgumentError prop_lens(geometry, zero(T))

        wf, geometry = new_wavefront(), new_geometry()
        for (operation, value) in ((prop_stw, T(0.12)), (prop_wts, -zero(T)),
                (prop_ptp, T(1e-13)), (prop_stw, zero(T)),
                (prop_wts, T(0.12)), (prop_stw, T(-0.12)))
            z_before = geometry.z_m
            operation(geometry, value)
            operation(wf, value)
            _check_wavefront_geometry(geometry, wf)
            if operation === prop_ptp
                @test geometry.z_m === z_before
                @test geometry.reference_surface === Proper.SPHERICAL
                @test_throws ArgumentError prop_ptp(geometry, T(1e-11))
            end
        end
        prop_begin!(wf, diameter, wavelength; beam_diam_fraction=fraction)
        _check_wavefront_geometry(new_geometry(), wf)

        wf, geometry = new_wavefront(), new_geometry()
        for aperture in (prop_circular_aperture, prop_circular_obscuration)
            @test aperture(geometry, diameter / 2) === geometry
            aperture(wf, diameter / 2)
            _check_wavefront_geometry(geometry, wf)
            @test_throws InexactError aperture(wf, floatmax(T))
            @test_throws InexactError aperture(geometry, floatmax(T))
        end
        @test all(isbitstype, fieldtypes(typeof(geometry)))
    end
    @test_throws ArgumentError WaveFrontGeometry(1.0, 1e-6, 0)
end

@testset "Scalar geometry phase validation" begin
    for (diameter, wavelength, short_distance) in (
            (1f-24, 1f-6, 1f-36), (1e-159, 1e-6, 1e-308)),
            make_wavefront in (prop_begin, WaveFrontGeometry)
        T = typeof(wavelength)
        # An inside-to-outside transition applies a spatial phase whose
        # coefficient overflows despite finite positive input parameters.
        wf = make_wavefront(diameter, wavelength, 8)
        @test_throws DomainError prop_propagate(wf, short_distance)

        wf = make_wavefront(diameter, wavelength, 8)
        @test_throws DomainError prop_ptp(wf, one(T))

        wf = make_wavefront(diameter / T(10), wavelength, 8)
        prop_wts(wf, zero(T))
        @test_throws DomainError prop_stw(wf, one(T))

        wf = make_wavefront(T(0.002), wavelength, 8)
        wf.sampling_m = floatmax(T)
        @test_throws DomainError prop_lens(wf, one(T))

        # A one-pixel grid contains only the axis origin. An infinite phase
        # coefficient produces NaN there and the ordinary phase fill accepts it.
        wf = make_wavefront(diameter, wavelength, 1)
        @test prop_propagate(wf, short_distance) === wf
    end
end

@testset "Double precision geometry with single precision FFT storage" begin
    n = 32
    diameter, wavelength = 0.00987531, 6.328123e-7
    field = ones(ComplexF32, n, n)
    @test prop_begin!(field, diameter, wavelength).wavelength_m isa Float32
    wf = prop_begin!(field, diameter, wavelength; geometry_type=Float64)
    @test wf.field === field
    @test_throws ArgumentError WaveFront(ones(ComplexF64, 2, 2), 1f-6, 1f-4, 0f0, 1f0)
    reference = prop_begin(diameter, wavelength, n)
    geometry = WaveFrontGeometry(diameter, wavelength, n)
    for (operation, distance) in ((prop_propagate, 72.123456789), (prop_lens, 0.013123456),
            (prop_propagate, 0.013123456), (prop_propagate, -0.005123456))
        operation(geometry, distance)
        operation(wf, distance)
        operation(reference, distance)
        _check_wavefront_geometry(geometry, wf)
        @test eltype(wf.field) === ComplexF32
        @test wf.field ≈ reference.field rtol=5e-6
    end
    mktemp() do path, io
        close(io)
        prop_savestate(wf, path)
        prop_begin!(wf, diameter, wavelength)
        _check_wavefront_geometry(WaveFrontGeometry(diameter, wavelength, n), wf)
        prop_state(wf, path)
        _check_wavefront_geometry(geometry, wf)
        @test wf.field ≈ reference.field rtol=5e-6
    end
    prop_begin!(wf, diameter, wavelength, ones(Float32, n, n), zeros(Float32, n, n))
    _check_wavefront_geometry(WaveFrontGeometry(diameter, wavelength, n), wf)
end

@testset "Geometry precision at an aperture edge and in the carrier" begin
    pitch = 2.0^-10
    diameter = 4pitch
    wavelength = 6.328123e-7
    wf = prop_begin!(ones(ComplexF32, 8, 8), diameter, wavelength; geometry_type=Float64)
    reference = prop_begin(diameter, wavelength, 8)
    # The center subcell one pixel from the axis is just outside the disk.
    radius = pitch * (1 - 1e-9)
    prop_circular_aperture(wf, radius)
    prop_circular_aperture(reference, radius)
    @test wf.field == ComplexF32.(reference.field)
    # The squared-distance tolerance straddles the center subcell at x=1.
    # Use the device kernel on CPU storage to cover the same edge decision.
    for radius_px in (1 - 7.5e-11, 1 - 2.5e-11)
        prop_begin!(reference, diameter, wavelength)
        prop_circular_aperture(reference, radius_px * pitch)
        opts = Proper.CircleOptions{Float64}(false, false)
        geom = Proper.circle_geometry(Float64, wf, radius_px * pitch, 0, 0, opts)
        for T in (Float32, Float64)
            field = ones(Complex{T}, 8, 8)
            Proper.ka_apply_centered_circle!(field, geom.threshold_hi2,
                geom.threshold_lo2, geom.limit2; nsub=Proper.antialias_subsampling())
            @test field ≈ reference.field rtol=2eps(T)
        end
    end
    prop_begin!(wf, diameter, wavelength)
    Proper._apply_carrier_phase!(wf, 1f0, Proper.TrackCarrierPhase())
    @test wf.field[1] ≈ cispi(2 * rem(1.0, wavelength, RoundNearest) / wavelength) rtol=1e-6
end

@testset "CPU ellipse reflection preserves every sampled edge" begin
    saved = Proper.antialias_subsampling()
    try
        for nsub in (1, 3, 11), T in (Float32, Float64), n in (15, 16, 32)
            prop_set_antialiasing(nsub)
            wf = WaveFront(ones(Complex{T}, n, n), T(1e-6), one(T), zero(T), one(T))
            for dark in (false, true), (a, b, shift, angle) in (
                    (3.5, 5.25, 0, 0), (n/2, n/2, 0, 0), (n, 3.75, 0, 0),
                    (3.5, 3.5, 0, 0), (n/2 - 0.125, n/2 - 0.125, 0, 0), (n, n, 0, 0),
                    (0.6, 0.6, 0, 0), (4, 5, 0.25, 0), (4, 5, 0, 17))
                opts = Proper.EllipseOptions{T}(false, dark, T(angle))
                U = promote_type(T, typeof(wf.sampling_m))
                geom = Proper.ellipse_geometry(U, wf, a, b, shift, 0, opts)
                expected = fill(T(dark), n, n)
                # Evaluate both halves independently, including clipped boundaries.
                for x in geom.minx_pix:geom.maxx_pix, y in geom.miny_pix:geom.maxy_pix
                    expected[y+1, x+1] = Proper.ellipse_mask_value(U(x) - geom.xcenter_pix,
                        U(y) - geom.ycenter_pix, geom, dark, nsub)
                end
                actual = fill(T(NaN), n, n)
                prop_ellipse!(actual, wf, a, b, shift, 0; DARK=dark, ROTATION=angle)
                @test isequal(actual, expected)
            end
        end
    finally
        prop_set_antialiasing(saved)
    end
end
