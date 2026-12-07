abstract type AbstractSearch end
"""GP expected-improvement search on a random log-space candidate pool.
Hyperparameters are fixed; this is not a numerical clone of scikit-optimize.
"""
Base.@kwdef struct BO <: AbstractSearch
    evaluations::Int = 97
    initial_points::Int = 16
    candidates::Int = 1000
    length_scale::Float64 = 0.35
end
"""Differential evolution using best/1/bin and immediate updates."""
Base.@kwdef struct DE <: AbstractSearch
    generations::Int = 5
    population_multiplier::Int = 4
    crossover::Float64 = 0.7
end
# Normal CDF approximation (absolute error approximately 8e-8).
function normalcdf(x)
    t=1/(1+0.2316419*abs(x)); d=exp(-x*x/2)/sqrt(2*pi)
    q=d*t*(0.319381530+t*(-0.356563782+t*(1.781477937+t*(-1.821255978+t*1.330274429))))
    x>=0 ? 1-q : q
end
kernel(a,b,l)=exp(-sum(abs2,a.-b)/(2*l*l))
function propose_bo(p, alg, X, ys)
    n=length(ys); center=sum(ys)/n
    scale=max(sqrt(sum(abs2,ys.-center)/n),0.1)
    K=[kernel(X[i],X[j],alg.length_scale) for i in 1:n,j in 1:n]
    K[diagind(K)] .+= 1e-8
    L=cholesky(Symmetric(K)); weights=L\((ys.-center)./scale)
    best_ei=-Inf; best=zeros(length(p.space.low))
    for _ in 1:alg.candidates
        u=rand(p.rng,length(best)); k=[kernel(u,z,alg.length_scale) for z in X]
        mu=center+scale*dot(k,weights)
        sigma=scale*sqrt(max(1-dot(k,L\k),1e-12))
        improvement=minimum(ys)-mu; z=improvement/sigma
        ei=improvement*normalcdf(z)+sigma*exp(-z*z/2)/sqrt(2*pi)
        if ei>best_ei
            best_ei=ei; best=u
        end
    end
    best
end
"""Minimize a scalar objective; track every scoring call and return feasibility explicitly.
No feasible design returns design=nothing, never an infeasible substitute.
"""
function optimize(p::AbstractProblem,start; algorithm::AbstractSearch=BO())
    length(objectives(p))==1 && first(objectives(p)).direction==MINIMIZE ||
        throw(ArgumentError("These solvers support one minimization objective"))
    contains_design(p.space,start) || throw(ArgumentError("Starting point outside bounds"))
    history=OptiStep[]; best=nothing; bestj=Inf
    function score(x)
        r=simulate_verbose(p,x); violations=check_constraints(p,x;result=r)
        if isempty(violations)
            j=only(r.objective_values)
            isfinite(j) && j>=0 || throw(ArgumentError("Solvers require finite nonnegative feasible objectives"))
            if j<bestj
                bestj=j; best=copy(x)
            end
            value=j/(1+j)
        else
            v=sum(isfinite(v.magnitude) ? max(0,v.magnitude) : 10.0 for v in violations)
            value=2+v/(1+v)
        end
        push!(history,OptiStep(length(history)+1,[bestj],isnothing(best) ? nothing : copy(best),copy(x),value))
        value
    end
    b=p.space
    if algorithm isa BO
        a=algorithm
        1<=a.initial_points<a.evaluations && a.candidates>0 && isfinite(a.length_scale) && a.length_scale>0 ||
            throw(ArgumentError("Invalid BO settings"))
        all(>(0),b.low) || throw(ArgumentError("Log-space BO requires positive bounds"))
        lo=log.(b.low); span=log.(b.high).-lo
        X=Vector{Float64}[]; ys=Float64[]
        for i in 1:a.evaluations
            u=i==1 ? (log.(start).-lo)./span : i<=a.initial_points ? rand(p.rng,length(lo)) : propose_bo(p,a,X,ys)
            x=i==1 ? Float64.(start) : clamp.(exp.(lo.+span.*u),b.low,b.high)
            push!(ys,score(x)); push!(X,u)
        end
    else # algorithm isa DE
        a=algorithm
        a.generations>=0 && a.population_multiplier>=1 && 0<=a.crossover<=1 || throw(ArgumentError("Invalid DE settings"))
        d=length(b.low); n=max(5,a.population_multiplier*d)
        pop=[first(random_design(p)) for _ in 1:n]; pop[1]=Float64.(start)
        # Match notebook accounting: explicit baseline, then initial population.
        score(Float64.(start)); vals=score.(pop)
        for _ in 1:a.generations
            f=0.5+0.5*rand(p.rng)
            for i in 1:n
                ib=argmin(vals); pool=filter(!=(i),collect(1:n)); shuffle!(p.rng,pool)
                r1,r2=pool[1:2]
                mutant=pop[ib].+f.*(pop[r1].-pop[r2])
                for j in 1:d
                    if !(b.low[j]<=mutant[j]<=b.high[j])
                        mutant[j]=b.low[j]+rand(p.rng)*(b.high[j]-b.low[j])
                    end
                end
                forced=rand(p.rng,1:d)
                trial=[j==forced || rand(p.rng)<a.crossover ? mutant[j] : pop[i][j] for j in 1:d]
                value=score(trial)
                if value<=vals[i]
                    pop[i]=trial; vals[i]=value
                end
            end
        end
    end
    OptimizationResult(best,[bestj],history,length(history),!isnothing(best),
        isnothing(best) ? "Budget completed; no feasible design found." : "Budget completed; feasible design found. Global convergence is not certified.")
end
