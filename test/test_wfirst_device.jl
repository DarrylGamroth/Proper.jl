module WFIRSTPhaseBDeviceTests

using CUDA
using LinearAlgebra
using Proper
using Test

include(joinpath(@__DIR__, "..", "reference_models", "wfirst_phaseb_proper", "__init__.jl"))
using .WFIRSTPhaseBProper

function memcpy_count(graph)
    driver = CUDA.CUDACore
    n = Ref{Csize_t}(0)
    driver.cuGraphGetNodes(graph.graph, C_NULL, n)
    nodes = Vector{driver.CUgraphNode}(undef, n[])
    driver.cuGraphGetNodes(graph.graph, nodes, n)
    kind = Ref{driver.CUgraphNodeType}()
    return count(nodes) do node
        driver.cuGraphNodeGetType(node, kind)
        kind[] == driver.CU_GRAPH_NODE_TYPE_MEMCPY
    end
end

function check_phaseb_cuda(case, wavelength_index, data_root)
    single = merge(case, (;
        wavelengths_m=[case.wavelengths_m[wavelength_index]],
        wavelengths_um=[case.wavelengths_um[wavelength_index]],
    ))
    models, _ = prepare_phaseb_models(single; data_root)
    expected, samplings = run_phaseb_case(models; threaded=false)
    reference = expected[1, :, :]
    @test norm(reference) > 0

    path = prepare_phaseb_device(CUDA.CuMatrix{ComplexF64}, case, wavelength_index; data_root)
    output, sampling = run_phaseb_device!(path)
    @test output === path.output
    @test output isa CUDA.CuMatrix{ComplexF64}
    @test abs(sampling - only(samplings)) <= 1e-15
    CUDA.synchronize()
    @test norm(Array(output) - reference) / norm(reference) <= 1e-10

    @test CUDA.@allocated(run_phaseb_device!(path)) == 0
    graph = prepare_cuda_graph(run_phaseb_device!, path; warmup=1)
    @test CUDA.@allocated(launch_cuda_graph!(graph)) == 0
    @test memcpy_count(graph) == 0
    for multiplier in (1.0 + 0im, 0.8 + 0.3im, 1.0 + 0im)
        fill!(path.entrance_multiplier, multiplier)
        launch_cuda_graph!(graph)
        CUDA.synchronize()
        difference = Array(output) - multiplier .* reference
        @test norm(difference) / (abs(multiplier) * norm(reference)) <= 1e-10
        @test maximum(abs, difference) <= 1e-12
    end
    return nothing
end

@testset "WFIRST Phase B CUDA graphs" begin
    CUDA.allowscalar(false)
    @testset "Shaped-pupil MFT on a centered view" begin
        source = [complex(sin(i + 2j), cos(3i - j)) for i in 1:13, j in 1:13]
        field = CuArray(source)
        crop = WFIRSTPhaseBProper.phaseb_center_crop(field, 9)
        plan = WFIRSTPhaseBProper.prepare_phaseb_mft_plan(9, 0.3, 8, 7, -1)
        product! = Base.get_extension(Proper, :ProperCUDAExt)._prepare_gemm(field)
        device = WFIRSTPhaseBProper._phaseb_device_mft(field, plan, product!)
        out = similar(field, 7, 7)
        transform! = WFIRSTPhaseBProper.phaseb_mft2!
        graph = prepare_cuda_graph(transform!, out, crop, device; warmup=1)
        @test CUDA.@allocated(transform!(out, crop, device)) == 0
        copyto!(field, 2 .* source)
        launch_cuda_graph!(graph)
        CUDA.synchronize()
        @test Array(out) ≈ mft2(2 .* source[3:11, 3:11], 0.3, 8, 7, -1) rtol=1e-12
    end

    mktempdir() do root
        pupil_root = joinpath(root, "hlc_20190210")
        mkpath(pupil_root)
        pupil = [hypot(i - 13, j - 17) <= 10 ? 1 + i / 51 : 0.0 for i in 1:36, j in 1:36]
        prop_fits_write(joinpath(pupil_root, "run461_pupil_rotated.fits"), pupil)
        case = (;
            func=wfirst_phaseb_compact, output_dim=31,
            wavelengths_m=[0.575e-6], wavelengths_um=[0.575],
            passvalue=Dict("cor_type" => "none", "use_errors" => 0,
                "source_x_offset" => 1.5, "source_y_offset" => -2.0),
        )
        check_phaseb_cuda(case, 1, root)
        check_phaseb_cuda(merge(case, (; func=wfirst_phaseb)), 1, root)
    end

    names = split(get(ENV, "PROPER_WFIRST_CUDA_CASES", ""), ','; keepempty=false)
    if !isempty(names)
        cases = phaseb_case_definitions()
        data_root = phaseb_default_data_root()
        selected = names == ["all"] ? sort!(collect(keys(cases))) : names
        for name in selected
            @testset "$name" begin
                case = cases[name]
                for index in eachindex(case.wavelengths_m)
                    check_phaseb_cuda(case, index, data_root)
                    GC.gc(true)
                    CUDA.reclaim()
                end
            end
        end
    end
end

end
