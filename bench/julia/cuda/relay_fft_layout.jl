# julia --project=bench/cuda bench/julia/cuda/relay_fft_layout.jl
using CUDA, FFTW, LinearAlgebra, Proper, Random, Statistics

CUDA.allowscalar(false)
FFTW.set_num_threads(1)
BLAS.set_num_threads(1)

function capture!(enqueue!)
    enqueue!()
    CUDA.synchronize()
    stream = CUDA.CuStream(; flags=CUDA.STREAM_NON_BLOCKING)
    graph = CUDA.stream!(stream) do
        CUDA.capture(enqueue!; stream)
    end
    return (; graph, executable=CUDA.instantiate(graph), stream, enqueue!)
end

function sample!(owner, start, stop)
    CUDA.record(start, owner.stream)
    CUDA.launch(owner.executable, owner.stream)
    CUDA.record(stop, owner.stream)
    CUDA.synchronize(stop)
    return 1e6 * CUDA.elapsed(start, stop)
end

function compare(n)
    host = randn(Xoshiro(9), ComplexF32, n, n)
    input = CuArray(host)
    wf = WaveFront(input, 1.57e-6, 4.11e-5, 0.01, 1.0)
    p = Proper.prepare_propagation(wf, 0.013, RunContext(wf); kind=:ptp)
    field = p.field
    spectrum = similar(field)
    transfer = permutedims(p.transfer)
    forward = CUDA.cuFFT.plan_fft!(field, (1,))
    backward = CUDA.cuFFT.plan_bfft!(field, (1,))
    # Both captures start with the same input and return the scaled raw
    # field. Only the split pair leaves the transfer in transposed order.
    native = capture!() do
        copyto!(field, input)
        Proper._propagation_fft!(p)
        field .*= p.scale
    end
    split = capture!() do
        copyto!(field, input)
        mul!(field, forward, field)
        permutedims!(spectrum, field, (2, 1))
        mul!(spectrum, forward, spectrum)
        Proper._launch_propagation!(Proper._propagation_transfer_kernel!, spectrum, transfer)
        mul!(spectrum, backward, spectrum)
        permutedims!(field, spectrum, (2, 1))
        mul!(field, backward, field)
        field .*= p.scale
    end
    factors = Array(p.transfer)
    full = [Proper._propagation_phase(factors, i, j, n, n) for i in 1:n, j in 1:n]
    expected = FFTW.bfft(FFTW.fft(host) .* full) .* p.scale
    events = (CUDA.CuEvent(), CUDA.CuEvent())
    owners = (native, split)
    for owner in owners
        fill!(field, ComplexF32(NaN))
        CUDA.synchronize()
        sample!(owner, events...)
        relative = norm(Array(field) - expected) / norm(expected)
        @assert relative < 3e-5
        println("relative error ", relative)
    end
    times = zeros(2, 201)
    for i in -20:201, j in (isodd(i) ? (1, 2) : (2, 1))
        elapsed = sample!(owners[j], events...)
        i > 0 && (times[j, i] = elapsed)
    end
    println("side,native_us,split_us,extra_spectrum_bytes")
    println(join((n, median.(eachrow(times))..., sizeof(spectrum)), ','))
end

compare(480)
