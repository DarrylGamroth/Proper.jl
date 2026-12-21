# Run in a disposable process. The experiment deliberately clears FFTW wisdom.
# JULIA_DEBUG=Proper julia --startup-file=no -t1 --project=. bench/julia/core/fft_planning_history.jl
using FFTW, LinearAlgebra, Proper, Random, Statistics, Test

function prepare!(ws, n)
    plans = Proper.ensure_fft_plans!(ws, n, n)
    padded = Proper._padded_propagation_ffts!(ws, plans...)
    return plans, padded
end

function prime!(n, pads)
    for pad in pads
        storage = zeros(ComplexF32, n + pad, n)
        # Identical view type and logical shape. Only the leading dimension changes.
        FFTW.plan_fft!(view(storage, 1:n, :); flags=FFTW.MEASURE)
    end
end

function check!(ws, input, reference, binding)
    plans, padded = binding
    @test prepare!(ws, size(input, 1)) === binding
    @test !Base.mightalias(ws.scratch, input)
    if !isnothing(padded)
        @test !Base.mightalias(ws.scratch, padded.storage)
        fill!(padded.storage, ComplexF32(NaN))
    end
    field = similar(input)
    for plan in plans
        expected = plan * copy(input)
        copyto!(field, input)
        @test Proper._propagation_fft!(field, plan, padded) === field
        @test reinterpret(UInt8, vec(field)) == reinterpret(UInt8, vec(expected))
        if plan === first(plans)
            @test norm(field - reference) / norm(reference) < 100eps(Float32)
            image = abs2.(field)
            intensity = abs2.(reference)
            @test norm(image - intensity) / norm(intensity) < 5e-4
            @test isapprox(sum(Float64, image), sum(intensity); rtol=5e-5)
        end
    end
end

function sample!(input, plan, padded)
    field = similar(input)
    run!() = Proper._propagation_fft!(copyto!(field, input), plan, padded)
    run!()
    bytes = @allocated run!()
    times = [1e3 * (@elapsed run!()) for _ in 1:17]
    return (; bytes, min_ms=minimum(times), median_ms=median(times), max_ms=maximum(times))
end

function experiment(n, path)
    input = randn(Xoshiro(n), ComplexF32, n, n)
    reference = fft(ComplexF64.(input))
    retained = Proper.FFTWorkspace(Float32)
    FFTW.forget_wisdom()
    original = prepare!(retained, n)
    ws = Proper.FFTWorkspace(Float32)
    for (history, pads) in ((:fresh, ()), (:dense, (0,)), (:padded, (24,)),
            (:both, (0, 24)), (:imported, ()), (:pair, ()), (:cleared, ()))
        Proper.reset_workspace!(ws)
        @test ws.padded === ws.forward_plan === ws.backward_plan === nothing
        FFTW.forget_wisdom()
        prime_s = @elapsed begin
            prime!(n, pads)
            if history === :pair
                Proper.ensure_fft_plans!(Proper.FFTWorkspace(Float32), n, n,
                    Proper.FFTMeasureStyle())
            end
            history === :both && FFTW.export_wisdom(path)
            history === :imported && FFTW.import_wisdom(path)
        end
        println(stderr, (; n, history, prime_s, flags=FFTW.ESTIMATE, workers=FFTW.get_num_threads()))
        setup_s = @elapsed binding = prepare!(ws, n)
        check!(ws, input, reference, binding)
        check!(retained, input, reference, original)
        plans, padded = binding
        @test !Base.mightalias(ws.scratch, retained.scratch)
        if !isnothing(padded) && !isnothing(last(original))
            @test !Base.mightalias(padded.storage, last(original).storage)
        end
        @test FFTW.get_num_threads() == 1
        println(stderr, (; layout=isnothing(padded) ? :dense : :padded, setup_s,
            forward=sample!(input, first(plans), padded),
            backward=sample!(input, last(plans), padded)))
    end
end

function main()
    FFTW.fftw_provider == "fftw" || error("This wisdom experiment requires FFTW")
    BLAS.set_num_threads(1)
    FFTW.set_num_threads(1) do
        mktempdir() do dir
            for n in (480, 1024)
                experiment(n, joinpath(dir, "wisdom"))
            end
        end
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    main()
end
