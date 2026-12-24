# Run in a fresh Julia process from adaptive-optics-simulations 6a2560a.
# Use the CPU export and wisdom described in benchmarks/cpu-pipelines.
# julia -t 8,0 --project=... signed_fft_columns.jl timings.csv spiders.wisdom simulation.conf
include(joinpath(pwd(), "benchmarks/cpu-pipelines/measure.jl"))

# Only intercept preparation. The two contexts then use their own plans
# throughout execution, including the ordinary four-way phase team.
const enable_columns = Ref(false)
const eligible_plans = Ref(0)

function Proper._signed_fft_eligible(field::Matrix{ComplexF32}, flags::UInt32, workers)
    eligible = invoke(Proper._signed_fft_eligible, Tuple{Matrix{ComplexF32},Any,Any},
        field, flags, workers)
    eligible && (eligible_plans[] += 1)
    return enable_columns[] && eligible
end

function prepare_case(config, enabled)
    enable_columns[] = enabled
    eligible_plans[] = 0
    case = B.with_measured_ffts() do
        spiders(config)
    end
    @assert eligible_plans[] > 0
    return case
end

function run_pair(io, a, b, pairs)
    for i in 1:20
        sample!(a, i)
        sample!(b, i)
    end
    GC.gc()
    for j in 1:pairs
        i = j + 20
        if isodd(j)
            at, aa = sample!(a, i)
            bt, ba = sample!(b, i)
        else
            bt, ba = sample!(b, i)
            at, aa = sample!(a, i)
        end
        @assert aa == ba == 0
        errors = if iszero(i % a.interval)
            @assert a.counts == b.counts && all(==(i ÷ a.interval), values(a.counts))
            map(a.products, b.products) do x, y
                relative = norm(x - y) / norm(x)
                flux = abs(sum(Float64, y) / sum(Float64, x) - 1)
                @assert relative < 3e-6 && flux < 3e-6
                (relative, flux)
            end
        else
            (("", ""), ("", ""))
        end
        println(io, join(("spiders", j, at, bt, aa, ba, errors[1]..., errors[2]...), ','))
    end
end

function main_pair(args)
    output, wisdom, config = args
    @assert Threads.nthreads(:default) == 8
    B.configure_fftw_threading!(:native)
    BLAS.set_num_threads(1)
    B.set_fft_provider_threads!(8)
    B.FFTW.forget_wisdom()
    B.FFTW.import_wisdom(wisdom)
    a = prepare_case(config, false)
    b = prepare_case(config, true)
    prepared = eligible_plans[]
    @assert !any(id.name in ("CUDA", "AMDGPU") for id in keys(Base.loaded_modules))
    open(output, "w") do io
        println(io, "plant,pair,base_ms,variant_ms,base_bytes,variant_bytes," *
            "relative_1,flux_1,relative_2,flux_2")
        run_pair(io, a, b, 200)
        @assert eligible_plans[] == prepared
    end
end
main_pair(ARGS)
