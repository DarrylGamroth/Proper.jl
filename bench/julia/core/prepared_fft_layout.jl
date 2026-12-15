# Run with julia --startup-file=no -t1 --project=bench bench/julia/core/prepared_fft_layout.jl
# Compare identical PTP arithmetic with different column strides. Only the
# copy variant can use padded FFTs while leaving an in-place train's field dense.
using FFTW, LinearAlgebra, Proper, Random, Statistics

struct CopyingFFT{P}
    dense::P
    padded::Proper.PaddedPropagationFFTs
end

Base.:*(plan::CopyingFFT, field::Matrix{ComplexF32}) =
    Proper._propagation_fft!(field, plan.dense, plan.padded)

function layouts(p)
    # Probe the same padding and decomposition check as ordinary propagation,
    # including sizes outside its production selection policy.
    padded = Proper._plan_padded_propagation_ffts(p.field, p.forward, p.backward)
    isnothing(padded) && return nothing
    bind(field, forward, backward) = Proper.PreparedPropagation(p.before, p.transfer,
        p.after, field, forward, backward, p.direction, p.scale)
    # The unpadded view controls for changing the array type alone.
    dense_view = view(similar(p.field), axes(p.field, 1), :)
    padded_view = view(padded.storage, axes(p.field, 1), :)
    return (dense=p, dense_view=bind(dense_view, p.forward, p.backward),
        padded_view=bind(padded_view, padded.forward, padded.backward),
        padded_copy=bind(p.field, CopyingFFT(p.forward, padded), CopyingFFT(p.backward, padded)))
end

function verify!(out, p, input, reference)
    fill!(out, ComplexF32(NaN, NaN))
    bytes = @allocated Proper.propagate!(out, p, input)
    reinterpret(UInt8, vec(out)) == reinterpret(UInt8, vec(reference)) ||
        error("FFT layout changed the complex field")
    return bytes
end

function elapsed_ms!(out, p, input)
    return 1000 * (@elapsed Proper.propagate!(out, p, input))
end

function compare!(out, cases, input, label)
    reference = Proper.propagate!(similar(input), cases.dense, input)
    times = zeros(length(cases), 16)
    for p in cases
        elapsed_ms!(out, p, input)
        verify!(out, p, input, reference)
    end
    GC.gc(true)
    for k in axes(times, 2), j in axes(times, 1)
        i = mod1(j + k, length(cases))
        times[i, k] = elapsed_ms!(out, cases[i], input)
    end
    threads = (Threads.nthreads(), FFTW.get_num_threads(), BLAS.get_num_threads())
    for (i, name) in enumerate(keys(cases))
        bytes = verify!(out, cases[i], input, reference)
        println(join((size(input, 1), label, name, median(times[i, :]), bytes, threads...), ','))
    end
    flush(stdout)
end

function run_grid(n)
    x = ifftshift(((1:n) .- (fld(n, 2) + 1)) ./ n)
    input = ComplexF32[exp(-18 * (u^2 + v^2)) * cispi(3.1u - 2.7v + 0.4u * v)
        for u in x, v in x]
    wf = WaveFront(input, 1.57e-6, 4.11e-5, 0.01, 1.0)
    cases = layouts(Proper.prepare_propagation(wf, 0.013, RunContext(wf); kind=:ptp))
    if isnothing(cases)
        @warn "Skipping grid with different FFTW decompositions" n
        return
    end
    out = similar(input)
    compare!(out, cases, input, "gaussian")
    compare!(out, cases, randn(Xoshiro(42), ComplexF32, n, n), "random")
end

FFTW.get_provider() == "fftw" || error("This comparison requires the FFTW provider")
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)
println("side,input,layout,median_ms,allocated_bytes,julia_threads,fftw_threads,blas_threads")
foreach(run_grid, (512, 1024))
