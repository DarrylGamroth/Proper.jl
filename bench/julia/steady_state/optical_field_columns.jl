# Run from the adaptive-optics-simulations checkout with the candidate
# Proper and registered AOS. Both runs use the same native FFTW wisdom.
# julia -t 8,0 --project=... optical_field_columns.jl results.csv spiders.wisdom simulation.conf
# Use the CPU export described in benchmarks/cpu-pipelines in the simulations
# repository. The timings exclude warmup, compilation and output comparison.
include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))

function trial!(a, i, old)
    return Proper.with_cpu_inner_kernel_parallelism(!old) do
        sample!(a, i)
    end
end

function run_pair(io, label, a, b, pairs)
    for i in 1:20
        trial!(a, i, true)
        trial!(b, i, false)
    end
    GC.gc()
    for j in 1:pairs
        i = j + 20
        if isodd(j)
            at, aa = trial!(a, i, true)
            bt, ba = trial!(b, i, false)
        else
            bt, ba = trial!(b, i, false)
            at, aa = trial!(a, i, true)
        end
        @assert aa == ba == 0
        if i % a.interval == 0
            @assert a.counts == b.counts && all(==(i ÷ a.interval), values(a.counts))
            @assert all(isequal(x, y) for (x, y) in zip(a.products, b.products))
        end
        println(io, join((label, j, at, bt, aa, ba), ','))
    end
    flush(io)
end

function main_pair(args)
    output, wisdom, config = args
    @assert Threads.nthreads(:default) == 8
    B.configure_fftw_threading!(:native)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(8)
    B.FFTW.forget_wisdom()
    B.FFTW.import_wisdom(wisdom)
    open(output, "w") do io
        println(io, "plant,pair,base_ms,variant_ms,base_bytes,variant_bytes")
        a, b = B.with_measured_ffts() do
            reference = Proper.with_cpu_inner_kernel_parallelism(false) do
                spiders(config)
            end
            reference, spiders(config)
        end
        @assert !any(id.name in ("CUDA", "AMDGPU") for id in keys(Base.loaded_modules))
        run_pair(io, "spiders", a, b, 160)
    end
end
main_pair(ARGS)
