# Run with julia --startup-file=no -t1 --project=bench bench/julia/core/prepared_fft_layout.jl
# All cases include ingress from input and egress to out. The view cases
# isolate the effect of column stride with the same array type and workgroups.
using FFTW, LinearAlgebra, Proper, Random, Statistics

# Benchmark the raw PTP arithmetic with the same compact phase and FFT plans
# as prepared execution, replacing only the pointwise kernels with Julia loops.
function prepared_loop_ptp!(out, p, input)
    n = size(input, 1)
    field = copyto!(p.field, input)
    p.forward * field
    for x in 1:n, y in 1:n
        field[y, x] *= Proper._propagation_phase(p.transfer, y, x, n, n)
    end
    p.backward * field
    out .= (field .* p.scale) .* one(eltype(out))
    return out
end

function layouts(wf, ctx, distance)
    p = Proper.prepare_propagation(wf, distance, ctx; kind=:ptp)
    ws = Proper.fft_workspace(ctx)
    padded = ws.padded
    padded isa Proper.PaddedPropagationFFTs || return nothing

    function bind(field, forward, backward)
        plan = Proper.PreparedPropagation(p.before, p.transfer, p.after, field,
            forward, backward, p.direction, p.scale)
        return (out, input) -> Proper.propagate!(out, plan, input)
    end
    # prop_ptp computes two one-dimensional phase vectors on each call.
    # The prepared cases instead reuse a two-dimensional quadrant.
    wf.field = p.field
    z = wf.z_m
    function recompute_phase!(out, input)
        wf.z_m = z
        copyto!(wf.field, input)
        Proper.prop_ptp(wf, distance, ctx)
        return copyto!(out, wf.field)
    end
    dense_view = view(similar(p.field), axes(p.field, 1), :)
    padded_view = view(padded.storage, axes(p.field, 1), :)
    return (dense=bind(p.field, ws.forward_plan, ws.backward_plan),
        dense_view=bind(dense_view, ws.forward_plan, ws.backward_plan),
        padded_view=bind(padded_view, padded.forward, padded.backward),
        prepared_ka=(out, input) -> Proper.propagate!(out, p, input),
        prepared_julia_loops=(out, input) -> prepared_loop_ptp!(out, p, input),
        prop_ptp=recompute_phase!)
end

function verify!(out, run!, input, reference)
    fill!(out, ComplexF32(NaN, NaN))
    bytes = @allocated run!(out, input)
    reinterpret(UInt8, vec(out)) == reinterpret(UInt8, vec(reference)) ||
        error("CPU propagation changed the complex field")
    return bytes
end

function elapsed_ms!(out, run!, input)
    return 1000 * (@elapsed run!(out, input))
end

function compare!(out, cases, input, label)
    reference = cases.dense(similar(input), input)
    times = zeros(length(cases), 18)
    for run! in cases
        elapsed_ms!(out, run!, input)
        verify!(out, run!, input, reference)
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
    cases = layouts(wf, RunContext(wf), 0.013)
    if isnothing(cases)
        @warn "Skipping grid without eligible padded FFTW plans" n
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
