function check_inplace_propagation(array,synchronize;capture=nothing,replay=nothing)
    @testset "Raw in-place prepared propagation $array" begin
        for T in (Float32,Float64),n in (2,7,8),sign in (-1,1)
            input=array(Complex{T}[complex(sin(T(.2i+.1j)),cos(T(.1i-.3j))) for i in 1:n,j in 1:n])
            wf=WaveFront(copy(input),T(1.6e-6),T(4e-5),zero(T),one(T));ctx=RunContext(wf)
            plans=(Proper.prepare_propagation(wf,T(sign*.004),ctx;kind=:ptp),
                Proper.prepare_propagation(wf,T(sign*.013),ctx;kind=:wts),
                Proper.prepare_propagation(wf,T(-sign*.009),ctx;kind=:stw))
            mask=array(Complex{T}[complex(T(.8+.01i),T(.02j)) for i in 1:n,j in 1:n])
            edge=array(fill(T(.83),n,n))
            multipliers=((mask,edge),(),(edge,mask));tail=(mask,edge)
            expected=similar(input);empty=similar(input,0,0)
            Proper.propagate!(expected,plans,input;input_multipliers=multipliers)
            for factor in tail;expected .*=factor;end
            operation()=begin
                first(plans).field .=input
                Proper._propagate_inplace!(plans,multipliers,tail,empty)
            end
            operation();synchronize()
            recorded=capture===nothing ? nothing : capture(operation)
            recorded===nothing || replay(recorded)
            synchronize()
            @test Array(first(plans).field)≈Array(expected) rtol=128eps(T) atol=128eps(T)
            retained=copy(first(plans).field)
            @test_throws ArgumentError Proper._propagate_inplace!(plans,(),tail,empty)
            @test_throws ArgumentError Proper._propagate_inplace!(plans,multipliers,(first(plans).field,),empty)
            @test_throws ArgumentError Proper._propagate_inplace!(plans,multipliers,tail,input)
            synchronize()
            @test Array(first(plans).field)==Array(retained)
        end
    end
    check_consecutive_propagation_joins(array,synchronize;capture,replay)
end

function check_consecutive_propagation_joins(array, synchronize; capture=nothing, replay=nothing)
    @testset "Consecutive prepared propagation joins $array" begin
        for T in (Float32, Float64), n in (7,8)
            host = Complex{T}[complex(sin(T(.2y+.1x)),cos(T(.1y-.3x))) for y in 1:n, x in 1:n]
            input = array(host)
            mask = array(Complex{T}[complex(T(.8+.01y),T(.02x)) for y in 1:n, x in 1:n])
            edge = array(T[.55+.01y+.02x for y in 1:n, x in 1:n])
            wf = WaveFront(copy(input), T(1.6e-6), T(4e-5), zero(T), one(T))
            ctx = RunContext(wf)
            stw = Proper.prepare_propagation(wf,T(.009),ctx;kind=:stw)
            wts = Proper.prepare_propagation(wf,T(-.013),ctx;kind=:wts)
            ptp = Proper.prepare_propagation(wf,T(-.004),ctx;kind=:ptp)
            identity = Proper.prepare_propagation(wf,zero(T),ctx;kind=:ptp)
            # Cover full groups, a run longer than the group cap, required FFTs,
            # and identity transforms adjacent to the terminal raw join.
            plans = (stw,identity,identity,wts,ptp,identity,identity,identity,identity,stw,identity,identity)
            inputs = ((edge,mask),(mask,edge),(),(edge,mask),(),(mask,edge),(),(edge,mask),(),(),(mask,edge),(edge,mask))
            gains = ntuple(i -> Complex{T}(T(.6+.03i),T((-1)^i*.11)),length(plans))
            tail = (mask,edge)
            field = stw.field
            empty = similar(field,0,0)
            out = similar(field)
            reference = similar(field)
            backend = KernelAbstractions.get_backend(field)
            pack = Proper._propagation_pack_kernel!(backend,(16,16))
            join = Proper._propagation_join_kernel!(backend,(16,16))
            unpack = Proper._propagation_unpack_kernel!(backend,(16,16))

            # Explicit single-join execution retains every original store.
            function unfused!(raw, shift)
                pack(field,input,first(inputs),stw.before,shift;ndrange=size(field))
                Proper._propagation_fft!(stw)
                for i in 1:length(plans)-1
                    previous, next = plans[i], plans[i+1]
                    gain = raw ? one(Complex{T}) : gains[i]
                    join(field,previous.after,previous.scale,gain,inputs[i+1],next.before,shift;ndrange=size(field))
                    Proper._propagation_fft!(next)
                end
                previous = last(plans)
                if raw
                    join(field,previous.after,previous.scale,one(Complex{T}),tail,empty,0;ndrange=size(field))
                    copyto!(reference,field)
                else
                    output_shift = iszero(shift) ? 0 : cld(n,2)
                    unpack(reference,field,previous.after,previous.scale,last(gains),output_shift;ndrange=size(field))
                end
            end

            for raw in (false,true), centered in (raw ? (false,) : (false,true))
                operation() = if raw
                    field .= input
                    Proper._propagate_inplace!(plans,inputs,tail,empty)
                else
                    Proper.propagate!(out,plans,input;centered,input_multipliers=inputs,output_multipliers=gains)
                end
                actual = raw ? field : out
                shift = centered ? fld(n,2) : 0
                unfused!(raw,shift)
                operation()
                synchronize()
                @test isequal(Array(actual),Array(reference))
                capture === nothing && continue
                graph = capture(operation)
                for update in (reverse(host;dims=1),host)
                    copyto!(input,array(update))
                    unfused!(raw,shift)
                    replay(graph)
                    synchronize()
                    @test isequal(Array(actual),Array(reference))
                end
            end
        end
    end
end

function check_propagation_observer()
    @testset "Ordinary propagation observer" begin
        for T in (Float32,Float64),to_plane in (false,true)
            a=prop_begin(T(.008),T(1.55e-6),8;beam_diam_fraction=T(.5))
            b=prop_begin(T(.008),T(1.55e-6),8;beam_diam_fraction=T(.5))
            ca,cb=RunContext(a),RunContext(b)
            names=Symbol[];distances=T[]
            observer=function(operation,wf,dz,ctx)
                push!(names,nameof(operation));push!(distances,T(dz))
                operation(wf,dz,ctx)
            end
            for (focal,distance) in ((.08,.08),(-.06,-.02),(.04,0.0))
                prop_lens(a,T(focal),ca);prop_lens(b,T(focal),cb)
                prop_propagate(a,T(distance),ca;TO_PLANE=to_plane)
                Proper._prop_propagate!(b,T(distance),Proper.PropagateOptions(to_plane),cb,observer)
                @test a.field==b.field
                for field in fieldnames(typeof(a))[2:end-1]
                    @test getfield(a,field)==getfield(b,field)
                end
            end
            @test !isempty(names) && all(name->name in (:prop_ptp,:prop_wts,:prop_stw),names)
            @test all(isfinite,distances)
        end
    end
end
