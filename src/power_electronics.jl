"""Upstream DC/DC converter benchmark using the native ngspice executable.
No Python, container, or reference checkout is needed. Each evaluation uses an
isolated temporary directory. Set ngspice_path or NGSPICE_PATH to select a binary.
"""
struct PowerElectronics <: AbstractProblem
    space::BoxSpace
    objectives::Vector{Objective}
    rng::MersenneTwister
    ngspice_path::String
end
function PowerElectronics(;seed=0,ngspice_path=get(ENV,"NGSPICE_PATH","ngspice"))
    PowerElectronics(BoxSpace([fill(1e-6,9);0.1;zeros(10)],
        [fill(2e-5,6);fill(1e-3,3);0.9;ones(10)]),
        [Objective(:DcGain,MINIMIZE),Objective(:Voltage_Ripple,MAXIMIZE)],MersenneTwister(seed),String(ngspice_path))
end
function check_constraints(p::PowerElectronics,x;result=nothing)
    x isa AbstractVector && contains_design(p.space,x) || return [Violation(:design,"Expected 20 finite circuit parameters within bounds",Inf)]
    v=Violation[]
    all(t->t==0 || t==1,x[11:20]) || push!(v,Violation(:switch_levels,"Switch levels must be binary",1.0))
    0.002<=x[10]<0.998 || push!(v,Violation(:duty_cycle,"PWL timing points must increase",1.0))
    v
end
function random_design(p::PowerElectronics)
    x=p.space.low.+rand(p.rng,20).*(p.space.high.-p.space.low)
    x[11:20]=rand(p.rng,0:1,10)
    x,-1
end
# Component order and endpoints from the GPL upstream converter netlist.
const CONVERTER_COMPONENTS=[
    ("V0",1,0,"{V0_value}"),
    ("S0",2,0,"GS0 0 Ideal_switch"),("S1",3,4,"GS1 0 Ideal_switch"),
    ("S2",5,6,"GS2 0 Ideal_switch"),("S3",6,3,"GS3 0 Ideal_switch"),("S4",7,4,"GS4 0 Ideal_switch"),
    ("D0",3,8,"Ideal_D"),("D1",9,6,"Ideal_D"),("D2",10,9,"Ideal_D"),("D3",1,7,"Ideal_D"),
    ("C0",6,10,"{C0_value}"),("C1",5,2,"{C1_value}"),("C2",7,5,"{C2_value}"),
    ("C3",8,3,"{C3_value}"),("C4",4,10,"{C4_value}"),("C5",9,4,"{C5_value}"),
    ("L0",8,2,"{L0_value}"),("L1",1,7,"{L1_value}"),("L2",9,1,"{L2_value}"),("R0",5,2,"{R0_value}")]
"""Build the ngspice control netlist for a validated 20-parameter design."""
function circuit_netlist(p::PowerElectronics,x)
    isempty(check_constraints(p,x)) || throw(ArgumentError("Invalid circuit design"))
    io=IOBuffer(); println(io,"* EngiSpec fixed DC/DC converter")
    for (name,a,b,value) in CONVERTER_COMPONENTS; println(io,"$name $a $b $value"); end
    for (name,a,b,_) in CONVERTER_COMPONENTS
        startswith(name,"C") && println(io,"R$name $a $b 100meg")
    end
    println(io,".param V0_value=1000 R0_value=10")
    for i in 0:5; println(io,".param C$(i)_value=$(x[i+1])"); end
    for i in 0:2; println(io,".param L$(i)_value=$(x[i+7])"); end
    println(io,".model Ideal_switch SW (Ron=1m Roff=10Meg Vt=0.5 Vh=0)")
    println(io,".model Ideal_D D")
    # PWL sources repeat every five microseconds; duty controls the first phase.
    for i in 0:4
        t=x[10]*5e-6; l1=x[i+11]; l2=x[i+16]
        println(io,"V_GS$i GS$i 0 pwl(0 $l1 $(t-10e-9) $l1 $t $l2 $(5e-6-10e-9) $l2 5e-6 $l1) r=0")
    end
    println(io,"""
.control
tran 5n 1.06m 1m 5n uic
let Vdiff = V(5) - V(2)
meas TRAN Vo_mean avg Vdiff from=1m to=1.06m
meas TRAN Vpp pp Vdiff from=1m to=1.06m
let Gain = Vo_mean / 1000
let Vpp_ratio = Vpp / Vo_mean
print Gain Vpp_ratio
quit
.endc
.end
""")
    String(take!(io))
end
function circuit_measurements(log)
    vals=Float64[]
    for key in ("gain","vpp_ratio")
        matches=collect(eachmatch(Regex("(?im)^\\s*"*key*"\\s*=\\s*([^\\s,]+)"),log))
        isempty(matches) && throw(ErrorException("ngspice did not report $key; simulation failed"))
        value=tryparse(Float64,last(matches).captures[1])
        isnothing(value) || !isfinite(value) ? throw(ErrorException("Nonfinite ngspice measurement: $key")) : push!(vals,value)
    end
    vals
end
function simulate_verbose(p::PowerElectronics,x)
    netlist=circuit_netlist(p,x)
    exe=Sys.which(p.ngspice_path)
    isnothing(exe) && throw(ArgumentError("ngspice executable not found: $(p.ngspice_path). Install ngspice or set ngspice_path."))
    mktempdir() do dir
        file=joinpath(dir,"converter.cir"); write(file,netlist)
        log=joinpath(dir,"ngspice.log"); stderrfile=joinpath(dir,"stderr.log")
        proc=run(pipeline(ignorestatus(`$exe -b -o $log $file`),stdout=devnull,stderr=stderrfile))
        success(proc) || throw(ErrorException("ngspice failed: "*read(stderrfile,String)*(isfile(log) ? read(log,String) : "")))
        isfile(log) || throw(ErrorException("ngspice did not create an output log"))
        SimulationResult(circuit_measurements(read(log,String)))
    end
end
function optimize(p::PowerElectronics,start;kwargs...)
    throw(ArgumentError("PowerElectronics has no built-in optimizer, matching upstream. Use simulate with a mixed-variable multiobjective search."))
end
"""Constructors for every non-container benchmark in the pinned upstream catalog."""
native_problems()=(beams2d=Beams2D,beams3d=Beams3D,thermoelastic2d=ThermoElastic2D,
                   thermoelastic3d=ThermoElastic3D,photonics2d=Photonics2D,power_electronics=PowerElectronics)
