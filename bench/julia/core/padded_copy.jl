# Isolate the copy policy around the same padded FFTW plan, in both directions.
using FFTW, LinearAlgebra, Proper, Random, Statistics

function reference!(p, field)
    scratch = view(p.storage, axes(field, 1), :)
    copyto!(scratch, field)
    mul!(scratch, p.plan, scratch)
    return copyto!(field, scratch)
end

function measure!(f, p, field, source, expected)
    copyto!(field, source)
    elapsed = @elapsed f(p, field)
    reinterpret(UInt8, vec(field)) == reinterpret(UInt8, vec(expected)) ||
        error("FFT result changed")
    return elapsed * 1e3
end

function compare!(p, source, direction)
    field = similar(source)
    expected = reference!(p, copy(source))
    operations = (reference!, *)
    times = zeros(18, 2)
    for op in operations
        measure!(op, p, field, source, expected)
    end
    GC.gc()
    for i in axes(times, 1), offset in 0:1
        j = mod1(i + offset, 2)
        times[i, j] = measure!(operations[j], p, field, source, expected)
    end
    println(join((size(source, 1), direction, median(times; dims=1)...), ','))
end

function benchmark(n)
    ws = Proper.FFTWorkspace(Float32)
    forward, backward = Proper.ensure_fft_plans!(ws, n, n)
    padded = Proper._padded_propagation_ffts!(ws, forward, backward)
    if isnothing(padded)
        @warn "No eligible padded plan" n
        return
    end
    source = randn(Xoshiro(42), ComplexF32, n, n)
    compare!(Proper._propagation_plan(forward, padded), source, "forward")
    compare!(Proper._propagation_plan(backward, padded), source, "backward")
end

FFTW.set_num_threads(1)
println("side,direction,view_ms,column_ms")
foreach(benchmark, (512, 1024, 3072, 4096))
