module CUDAGraphExampleTests

using Test
using LinearAlgebra
include(joinpath(@__DIR__, "..", "examples", "cuda_graph_prepared.jl"))

function check_fft_capture(n)
    ws = Proper.FFTWorkspace(CuArray, Float64)
    forward, backward = Proper.ensure_fft_plans!(ws, n, n)
    field = ws.scratch
    if Base.pkgversion(CUDA.CUFFT) >= v"6.6.0"
        @test forward.workarea === backward.workarea
        if forward.workarea !== nothing
            other = Proper.FFTWorkspace(CuArray, Float64)
            second, _ = Proper.ensure_fft_plans!(other, n, n)
            @test !Base.mightalias(forward.workarea, second.workarea)
            @test length(forward.workarea) == max(forward.plan.workspace_size, backward.plan.workspace_size)
        end
    end
    @test_throws ArgumentError mul!(similar(field), forward, field)
    roundtrip() = begin
        mul!(field, forward, field)
        backward * field
    end
    fill!(field, 0)
    roundtrip()
    CUDA.synchronize()
    local graph
    bytes = CUDA.@allocated graph = CUDA.capture(roundtrip)
    @test bytes == 0
    executable = CUDA.instantiate(graph)
    # Replanning the owner cannot invalidate the old graph's field or work area.
    Proper.ensure_fft_plans!(ws, n+1, n+1)
    for frame in 1:2
        input = [complex(sin(i + frame*j), cos(frame*i - j)) for i in 1:n, j in 1:n]
        copyto!(field, input)
        CUDA.launch(executable)
        CUDA.synchronize()
        @test Array(field) ≈ n^2 .* input rtol=1e-12
    end
end

@testset "Capture uses the existing FFT workspace" begin
    CUDA.allowscalar(false)
    check_fft_capture(32)
    check_fft_capture(513)
end

@testset "Three consecutive joins use one field pass" begin
    field = CUDA.ones(ComplexF32, 17, 17)
    wf = WaveFront(field, 1.6f-6, 4f-5, 0f0, 1f0)
    id = Proper.prepare_propagation(wf, 0f0, RunContext(wf); kind=:ptp)
    plans = (id, id, id)
    gain = CUDA.fill(0.5f0, size(field))
    masks = ((), (gain,), (gain,))
    empty = similar(field, 0, 0)
    graph = prepare_cuda_graph(Proper._propagate_inplace!, plans, masks, (gain,), empty; warmup=1)
    nodes = Ref{Csize_t}(0)
    CUDA.CUDACore.cuGraphGetNodes(graph.graph, C_NULL, nodes)
    @test nodes[] == 1
    fill!(id.field, 1)
    launch_cuda_graph!(graph)
    CUDA.synchronize()
    @test all(==(0.125f0), Array(id.field))
end

@testset "Device-resident CUDA entrance and replay" begin
    n = 17
    output, graph = cuda_graph_prepared_demo(; gridsize=n, warmup=2)
    path = only(graph.arguments)
    @test output === path.output
    @test output isa CUDA.CuMatrix{ComplexF32}
    @test isempty(path.wavefront.workspace.fft.real_scratch)
    nodes = Ref{Csize_t}(0)
    CUDA.CUDACore.cuGraphGetNodes(graph.graph, C_NULL, nodes)
    @test nodes[] == 2

    for frame in (1, 2)
        amplitude = [Float32(frame * i + j) / n for i in 1:n, j in 1:n]
        opd = [Float32(frame * j - i) * 1f-8 for i in 1:n, j in 1:n]
        copyto!(path.amplitude, amplitude)
        copyto!(path.opd_m, opd)
        launch_cuda_graph!(graph)
        CUDA.synchronize()
        expected = amplitude .* cis.((2pi / path.wavefront.wavelength_m) .* opd)
        @test Array(output) ≈ expected rtol=2f-6
    end
end

end
