using LinearAlgebra
const SMALL_PHOTON=(num_elems_x=24,num_elems_y=32,num_elems_pml=3,space=4,wg_width=2,wg_shift=2,space_slice=2)
@testset "Native catalog and input contracts" begin
    @test keys(native_problems())==(:beams2d,:beams3d,:thermoelastic2d,:thermoelastic3d,:photonics2d,:power_electronics)
    for p in (Beams2D(nelx=6,nely=4),Beams3D(nelx=3,nely=2,nelz=2),
              ThermoElastic2D(nelx=6,nely=4),ThermoElastic3D(nelx=3,nely=2,nelz=2),
              Photonics2D(;SMALL_PHOTON...),PowerElectronics())
        reset!(p;seed=4); x,_=random_design(p)
        reset!(p;seed=4); @test first(random_design(p))==x
        @test contains_design(design_space(p),x)
        @test contains_design(design_space(p),vec(x))
        @test !isempty(check_constraints(p,fill(NaN,length(x))))
        @test_throws ArgumentError simulate(p,fill(NaN,length(x)))
        @test_throws ArgumentError simulate(p,zeros(length(x)+1))
    end
    @test_throws ArgumentError Beams2D(nelx=0)
    @test_throws ArgumentError Beams3D(penal=NaN)
    @test_throws ArgumentError ThermoElastic2D(weight=2)
    @test_throws ArgumentError ThermoElastic3D(fixed_elements=zeros(2,2))
    @test_throws ArgumentError Photonics2D(num_elems_x=10)
    @test_throws ArgumentError Photonics2D(unknown=3)
    @test_throws ArgumentError Beams2D(unknown=3)
    @test_throws ArgumentError Beams2D(fixed_elements=zeros(2,2))
    @test_throws ArgumentError ThermoElastic2D(forcedist=0.5)
    p=Beams2D(nelx=6,nely=4)
    @test_throws ArgumentError simulate(p,ones(6,4))
    @test !contains_design(p.space,ones(6,4))
    @test p.space.shape==(4,6)
    @test simulate(p,fill(0.35,4,6))!=simulate(Beams2D(nelx=6,nely=4,forcedist=0.5),fill(0.35,4,6))
    @test_throws ArgumentError BoxSpace([0.],[1.];shape=(2,))
end
@testset "Native forward parity with pinned Python source" begin
    expected=Dict{String,Vector{Float64}}()
    for line in eachline(joinpath(@__DIR__,"fixtures","native_forward.tsv"))
        startswith(line,"#") && continue
        cells=split(line,'\t'); expected[cells[1]]=parse.(Float64,cells[2:end])
    end
    for p in (Beams2D(nelx=6,nely=4),Beams3D(nelx=3,nely=2,nelz=2),
              ThermoElastic2D(nelx=6,nely=4),ThermoElastic3D(nelx=3,nely=2,nelz=2))
        x=collect(range(0.35,0.65;length=length(p.space.low)))
        @test simulate(p,x)≈expected[string(nameof(typeof(p)))] rtol=2e-8
    end
    for version in (0,1)
        p=Photonics2D(;SMALL_PHOTON...,version=version)
        x=collect(range(0.35,0.65;length=length(p.space.low)))
        @test simulate(p,x)≈expected["Photonics2D_v$version"] rtol=2e-7
    end
end
@testset "FEM physical scaling and adjoint sensitivities" begin
    for p in (Beams2D(nelx=6,nely=4),Beams3D(nelx=3,nely=2,nelz=2),
              ThermoElastic2D(nelx=6,nely=4),ThermoElastic3D(nelx=3,nely=2,nelz=2))
        x=collect(range(0.35,0.65;length=length(p.space.low)))
        r=simulate_verbose(p,x;sensitivities=true)
        @test all(isfinite,r.objective_values)
        @test all(>=(0),r.objective_values)
        @test size(r.sensitivities)==(length(x),length(objectives(p)))
        for i in (1,div(length(x),2),length(x))
            a=copy(x); b=copy(x); a[i]+=1e-4; b[i]-=1e-4
            fd=(simulate(p,a)-simulate(p,b))/2e-4
            @test r.sensitivities[i,:]≈fd rtol=2e-5 atol=1e-7
        end
        if p isa Beams3D
            @test simulate(p,fill(0.5,length(x)))≈8 .*simulate(p,ones(length(x))) rtol=1e-10
        end
    end
    for w in (0.0,1.0)
        p=ThermoElastic3D(nelx=2,nely=2,nelz=2,weight=w)
        x=fill(0.4,8); r=simulate_verbose(p,x;sensitivities=true)
        a=copy(x); b=copy(x); a[3]+=1e-5; b[3]-=1e-5
        @test r.sensitivities[3,:]≈(simulate(p,a)-simulate(p,b))/2e-5 rtol=1e-5
    end
    @test_throws ArgumentError simulate(Beams3D(nelx=2,nely=2,nelz=2),zeros(8))
    @test_throws ArgumentError simulate(ThermoElastic2D(nelx=3,nely=3,heatsink_elements=zeros(4,4)),fill(0.3,9))
    # The overhang pullback includes every indirect support contribution.
    x=reshape(collect(range(0.2,0.8;length=15)),3,5)
    y,back=EngiSpec.overhang_map(x); g=collect(range(1,2;length=15)); dx=back(g)
    golden=only(filter(line->startswith(line,"overhang_filter\t"),readlines(joinpath(@__DIR__,"fixtures","native_forward.tsv"))))
    @test y≈parse.(Float64,split(golden,'\t')[2:end]) rtol=1e-12
    for i in (1,8,15)
        a=copy(x); b=copy(x); a[i]+=1e-6; b[i]-=1e-6
        fd=dot(g,first(EngiSpec.overhang_map(a))-first(EngiSpec.overhang_map(b)))/2e-6
        @test dx[i]≈fd rtol=1e-6
    end
end
@testset "Native density optimization" begin
    for p in (Beams2D(nelx=8,nely=4),Beams2D(nelx=8,nely=4,overhang_constraint=true),
              Beams3D(nelx=3,nely=2,nelz=2),ThermoElastic2D(nelx=6,nely=4),
              ThermoElastic3D(nelx=3,nely=2,nelz=2))
        r=optimize(p;max_iter=3)
        @test all(isfinite,r.objective_values)
        @test simulate(p,r.design)≈r.objective_values
        @test last(r.history).obj_values≈r.objective_values
        @test contains_design(p.space,vec(r.design))
        @test r.feasible
        @test r.evaluations>=length(r.history)
        @test_throws ArgumentError optimize(p;max_iter=-1)
    end
    p=Beams2D(nelx=6,nely=3)
    @test all(isfinite,optimize(p,zeros(3,6);max_iter=2).objective_values)
    @test size(optimize(p;max_iter=0).design)==(3,6)
end
@testset "Photonics modes, PML, gradients and physical design contract" begin
    for version in (0,1)
        p=Photonics2D(;SMALL_PHOTON...,version=version,max_beta=3.0)
        x=fill(0.5,24,32)
        r=simulate_verbose(p,x;sensitivities=true)
        @test size(r.fields[1])==size(x)
        @test all(1 .<=r.permittivity.<=12)
        for i in (1,200,300,400)
            a=copy(x);b=copy(x);a[i]+=1e-5;b[i]-=1e-5
            fd=only(simulate(p,a)-simulate(p,b))/2e-5
            @test r.sensitivities[i]≈fd rtol=2e-4 atol=1e-7
        end
        if version==1
            result=optimize(p,x;max_iter=2)
            @test first(result.history).obj_values≈simulate(p,x)
            @test last(result.history).obj_values≈simulate(p,result.design)
            @test result.objective_values≈simulate(p,result.design)
            @test optimize(p,x;max_iter=0).design==x
            @test_throws ArgumentError optimize(p,x;max_iter=-1)
        end
    end
    p=Photonics2D(;SMALL_PHOTON...,lambda1=1.6)
    @test simulate(p,fill(0.5,24,32))!=simulate(Photonics2D(;SMALL_PHOTON...),fill(0.5,24,32))
end
@testset "Power electronics netlist and isolated process contract" begin
    p=PowerElectronics(ngspice_path="/nonexistent/engispec-ngspice")
    x=first(random_design(p))
    @test isempty(check_constraints(p,x))
    @test_throws ArgumentError simulate(p,x)
    y=copy(x);y[11]=0.5
    @test !isempty(check_constraints(p,y))
    @test_throws ArgumentError EngiSpec.circuit_netlist(p,y)
    net=EngiSpec.circuit_netlist(p,x)
    @test occursin(".param C0_value=$(x[1])",net)
    @test occursin(".param L2_value=$(x[9])",net)
    @test occursin("V_GS4 GS4 0 pwl",net)
    @test occursin("V(5) - V(2)",net)
    @test EngiSpec.circuit_measurements("gain = -1.2e-2\nvpp_ratio = 0.3\n")==[-0.012,0.3]
    @test_throws ErrorException EngiSpec.circuit_measurements("gain = nan\nvpp_ratio = 1")
    @test_throws ErrorException EngiSpec.circuit_measurements("gain = 1")
    @test_throws ArgumentError optimize(p,x)
    # A fake executable verifies argv, generated input, log parsing and cleanup.
    # It does not validate circuit physics. Opt-in real-ngspice check is below.
    mktempdir() do dir
        exe=joinpath(dir,"fake ngspice")
        write(exe,"#!/bin/sh\n[ \"\$1\" = '-b' ] || exit 2\n[ \"\$2\" = '-o' ] || exit 3\n[ -f \"\$4\" ] || exit 4\nprintf 'gain = 0.25\\nvpp_ratio = 0.02\\n' > \"\$3\"\n")
        chmod(exe,0o755)
        @test simulate(PowerElectronics(ngspice_path=exe),x)==[0.25,0.02]
        write(exe,"#!/bin/sh\nexit 7\n")
        @test_throws ErrorException simulate(PowerElectronics(ngspice_path=exe),x)
        write(exe,"#!/bin/sh\nprintf 'gain = nan\\nvpp_ratio = 1\\n' > \"\$3\"\n")
        @test_throws ErrorException simulate(PowerElectronics(ngspice_path=exe),x)
    end
    if haskey(ENV,"ENGISPEC_TEST_NGSPICE")
        realp=PowerElectronics(ngspice_path=ENV["ENGISPEC_TEST_NGSPICE"])
        design=[0.000015600,0.00001948,0.000015185,0.000002442,0.000009287,0.000015377,
                0.000354659,0.000706596,0.000195361,0.867615857,1,0,0,1,1,1,0,1,1,0]
        values=simulate(realp,design)
        @test all(isfinite,values)
        golden=last(readlines(joinpath(@__DIR__,"fixtures","circuit_forward.tsv")))
        # ngspice versions change transient numerics slightly. With the fixture
        # generator’s ngspice 47 binary the printed measurements match exactly.
        @test values≈parse.(Float64,split(golden,'\t')) rtol=0.01
    end
end
