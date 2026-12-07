# Polynomial coefficients use descending powers.
function trim_polynomial(v)
    w = Float64.(collect(v))
    !isempty(w) && all(isfinite, w) || throw(ArgumentError("Invalid polynomial"))
    k = findfirst(!iszero, w)
    isnothing(k) ? [0.0] : w[k:end]
end
struct Plant
    num::Vector{Float64}
    den::Vector{Float64}
    function Plant(num, den)
        n, d = trim_polynomial(num), trim_polynomial(den)
        any(!iszero, n) && any(!iszero, d) && length(n) < length(d) ||
            throw(ArgumentError("Plant must be nonzero and strictly proper"))
        new(n, d)
    end
end
struct Controller
    kind::Symbol
    function Controller(kind)
        k = Symbol(uppercase(string(kind)))
        k in (:P, :PI, :PD, :PID) || throw(ArgumentError("Use P, PI, PD, or PID"))
        new(k)
    end
end
parameter_names(c::Controller) = c.kind == :P ? (:K_p,) : c.kind == :PI ?
    (:K_p, :K_i) : c.kind == :PD ? (:K_p, :K_d) : (:K_p, :K_d, :K_i, :T_f)
"""Physical requirements. Defaults intentionally match notebook executable code."""
struct Requirements
    pole_margin::Float64
    max_overshoot::Float64
    max_error::Float64
    horizon::Float64
    dt::Float64
    rise_scale::Float64
    settling_scale::Float64
    function Requirements(; pole_margin=0.05, max_overshoot=10.0, max_error=0.02,
                          horizon=20.0, dt=0.01, rise_scale=1.0, settling_scale=0.5)
        vals = Float64.((pole_margin, max_overshoot, max_error, horizon, dt, rise_scale, settling_scale))
        all(isfinite, vals) && min(pole_margin, horizon, dt, rise_scale, settling_scale)>0 &&
            min(max_error, max_overshoot)>=0 && dt<horizon || throw(ArgumentError("Invalid requirements"))
        new(vals...)
    end
end
function controller_polynomials(c::Controller, x)
    length(x)==length(parameter_names(c)) && all(isfinite, x) || throw(ArgumentError("Invalid design"))
    c.kind == :P && return ([x[1]], [1.0])
    c.kind == :PI && return ([x[1], x[2]], [1.0, 0.0])
    c.kind == :PD && return ([x[2], x[1]], [1.0])
    kp, kd, ki, tf = x
    tf>0 || throw(ArgumentError("Filter time must be positive"))
    [kp*tf+kd, kp+ki*tf, ki], [tf, 1.0, 0.0]
end
function polymul(a,b)
    out = zeros(length(a)+length(b)-1)
    for i in eachindex(a), j in eachindex(b)
        out[i+j-1] += a[i]*b[j]
    end
    out
end
function polyadd(a,b)
    n = max(length(a), length(b))
    out = zeros(n)
    out[end-length(a)+1:end] .+= a
    out[end-length(b)+1:end] .+= b
    trim_polynomial(out)
end
# Controllable companion realization: eigenvalues retain unreduced internal modes.
function realization(num, den)
    d = trim_polynomial(den); n = length(d)-1
    n>=1 || throw(ArgumentError("Closed loop must have dynamic states"))
    length(num)<=length(d) || throw(ArgumentError("Improper closed loop"))
    b = vcat(zeros(length(d)-length(num)), num) ./ d[1]
    a = d ./ d[1]
    A = zeros(n,n); A[1,:] = -a[2:end]
    for i in 2:n
        A[i,i-1]=1.0
    end
    B=zeros(n); B[1]=1
    D=b[1]; C=b[2:end] .- D .* a[2:end]
    A,B,C,D
end
"""Return closed-loop polynomials and unreduced characteristic roots."""
function closed_loop(c::Controller, g::Plant, x)
    nc, dc = controller_polynomials(c,x)
    n = polymul(nc,g.num)
    d = polyadd(polymul(dc,g.den),n)
    A,_,_,_ = realization(n,d)
    (num=n, den=d, poles=ComplexF64.(eigvals(A)))
end
struct ControllerResult <: AbstractSimulationResult
    objective_values::Vector{Float64}
    metrics::NamedTuple{(:rise_time,:settling_time,:overshoot,:steady_state_error,:max_pole_real),NTuple{5,Float64}}
    poles::Vector{ComplexF64}
    time::Vector{Float64}
    response::Vector{Float64}
    reason::String
end
function failed_result(reason; alpha=Inf, poles=ComplexF64[], time=Float64[], response=Float64[])
    ControllerResult([Inf], (rise_time=Inf, settling_time=Inf, overshoot=Inf,
        steady_state_error=Inf, max_pole_real=Float64(alpha)), poles, time, response, reason)
end
"""Simulate a unit step by exact matrix-exponential propagation on a uniform grid."""
function evaluate_response(c::Controller, g::Plant, x, r::Requirements)
    sys = closed_loop(c,g,x)
    alpha = maximum(real,sys.poles)
    if !all(isfinite,sys.poles) || alpha > -r.pole_margin
        return failed_result("Pole constraint violated"; alpha, poles=sys.poles)
    end
    final = sys.num[end]/sys.den[end]
    isfinite(final) && final>0 || return failed_result("Invalid final value"; alpha, poles=sys.poles)
    t = collect(range(0.0,r.horizon; length=ceil(Int,r.horizon/r.dt)+1))
    A,B,C,D = realization(sys.num,sys.den)
    # Augment with constant unit input; avoids inverting A and works with feedthrough.
    n=length(B); M=zeros(n+1,n+1); M[1:n,1:n]=A; M[1:n,end]=B
    E=exp(M*(t[2]-t[1])); z=zeros(n+1); z[end]=1
    y=Vector{Float64}(undef,length(t))
    for i in eachindex(t)
        y[i]=dot(C,view(z,1:n))+D
        z=E*z
    end
    all(isfinite,y) || return failed_result("Nonfinite response"; alpha, poles=sys.poles)
    i10=findfirst(>=(0.1*final),y); i90=findfirst(>=(0.9*final),y)
    if isnothing(i10) || isnothing(i90)
        return failed_result("Rise threshold unresolved"; alpha, poles=sys.poles,time=t,response=y)
    end
    outside=findlast(v->abs(v-final)>=0.02*abs(final),y)
    ts=isnothing(outside) ? 0.0 : outside==length(t) ? Inf : t[outside+1]
    m=(rise_time=t[i90]-t[i10],settling_time=ts,
       overshoot=max(0.0,100*(maximum(y)-final)/abs(final)),
       steady_state_error=abs(1-final),max_pole_real=Float64(alpha))
    j=0.5*m.rise_time/r.rise_scale+0.5*m.settling_time/r.settling_scale
    ControllerResult([j],m,sys.poles,t,y,isfinite(j) ? "" : "Settling unresolved; extend horizon")
end
mutable struct ControllerProblem <: AbstractProblem
    controller::Controller
    plant::Plant
    requirements::Requirements
    space::BoxSpace
    objectives::Tuple{Objective}
    rng::MersenneTwister
end
function ControllerProblem(c::Controller,g::Plant,b::BoxSpace; requirements=Requirements(),seed=0)
    length(b.low)==length(parameter_names(c)) || throw(ArgumentError("Bounds dimension mismatch"))
    ControllerProblem(c,g,requirements,b,(Objective(:weighted_response_time,MINIMIZE),),MersenneTwister(seed))
end
function simulate_verbose(p::ControllerProblem,x; requirements=p.requirements)
    contains_design(p.space,x) || throw(ArgumentError("Design outside bounds"))
    evaluate_response(p.controller,p.plant,x,requirements)
end
function check_constraints(p::ControllerProblem,x; requirements=p.requirements,result=nothing)
    contains_design(p.space,x) || return [Violation(:bounds,"Design outside bounds",Inf)]
    r=isnothing(result) ? simulate_verbose(p,x;requirements) : result
    v=Violation[]; m=r.metrics
    m.max_pole_real<=-requirements.pole_margin || push!(v,Violation(:stability,"Pole margin violated",max(0,m.max_pole_real+requirements.pole_margin)))
    if !isempty(r.reason) || !all(isfinite,r.objective_values)
        push!(v,Violation(:response,isempty(r.reason) ? "Invalid objectives" : r.reason,1.0))
    else
        for (name,value,limit) in ((:overshoot,m.overshoot,requirements.max_overshoot),(:tracking,m.steady_state_error,requirements.max_error))
            value<=limit || push!(v,Violation(name,"Performance limit exceeded",(value-limit)/max(limit,0.01)))
        end
    end
    v
end
"""Return (problem, baseline) for either plant in the supplied notebook."""
function example_problem(; example=2,kind=:PID,seed=7)
    example in (1,2) || throw(ArgumentError("Example must be 1 or 2"))
    c=Controller(kind)
    if example==1
        g=Plant([4.0],[1.0,0.8,4.0]); high=Dict(:K_p=>20.,:K_i=>20.,:K_d=>10.,:T_f=>0.3)
        initial=Dict(:K_p=>2.,:K_i=>1.,:K_d=>1.,:T_f=>0.05)
    else
        g=Plant([1.0],[1.,6.,11.,6.]); high=Dict(:K_p=>80.,:K_i=>60.,:K_d=>40.,:T_f=>0.3)
        initial=Dict(:K_p=>8.,:K_i=>4.,:K_d=>3.,:T_f=>0.08)
    end
    names=parameter_names(c)
    low=[n==:K_p ? 0.1 : 0.01 for n in names]
    b=BoxSpace(low,[high[n] for n in names])
    req=Requirements(max_error=c.kind in (:PI,:PID) ? 0.02 : 0.1)
    ControllerProblem(c,g,b;requirements=req,seed),[initial[n] for n in names]
end
