# Run from the package directory: julia --project=. examples/controller.jl DE 2 PID
using EngiSpec
algorithm=isempty(ARGS) ? "DE" : uppercase(ARGS[1])
algorithm in ("BO","DE") || error("Use BO or DE")
example=length(ARGS)>=2 ? parse(Int,ARGS[2]) : 2
kind=length(ARGS)>=3 ? Symbol(uppercase(ARGS[3])) : :PID
problem,baseline=example_problem(;example,kind)
println("Parameters: ",parameter_names(problem.controller))
base=simulate_verbose(problem,baseline)
println("Baseline metrics: ",base.metrics)
println("Baseline violations: ",check_constraints(problem,baseline;result=base))
# First run includes Julia compilation; warm up before making timing comparisons.
elapsed=@elapsed result=optimize(problem,baseline;algorithm=algorithm=="BO" ? BO() : DE())
println(result.message," Scoring calls: ",result.evaluations," elapsed seconds: ",elapsed)
result.feasible || error("Increase the budget, try other seeds, or reconsider requirements")
println("Design: ",result.design)
search=simulate_verbose(problem,result.design)
r=problem.requirements
fine=Requirements(pole_margin=r.pole_margin,max_overshoot=r.max_overshoot,
    max_error=r.max_error,horizon=2*r.horizon,dt=r.dt/5,
    rise_scale=r.rise_scale,settling_scale=r.settling_scale)
validated=simulate_verbose(problem,result.design;requirements=fine)
@assert isempty(check_constraints(problem,result.design;requirements=fine,result=validated))
if isempty(check_constraints(problem,baseline;result=base))
    @assert only(search.objective_values)<=only(base.objective_values)+1e-12
end
println("Validated metrics: ",validated.metrics)
println("Unreduced poles: ",closed_loop(problem.controller,problem.plant,result.design).poles)
# CSV needs no external dependency and opens in spreadsheet/plotting software.
out=joinpath(@__DIR__,"..","results","$(algorithm)_example$(example)_$(kind)")
mkpath(out)
open(joinpath(out,"response.csv"),"w") do io
    println(io,"time,output")
    for (t,y) in zip(validated.time,validated.response)
        println(io,t,",",y)
    end
end
open(joinpath(out,"history.csv"),"w") do io
    println(io,"evaluation,best_feasible_J,internal_score")
    for h in result.history
        println(io,h.step,",",only(h.obj_values),",",h.score)
    end
end
open(joinpath(out,"summary.txt"),"w") do io
    println(io,"Julia ",VERSION,"; algorithm=",algorithm,"; example=",example,"; kind=",kind,"; seed=7")
    println(io,"Baseline: ",baseline," metrics=",base.metrics)
    println(io,"Design: ",result.design," metrics=",validated.metrics)
    println(io,"Scoring calls: ",result.evaluations,"; elapsed_s=",elapsed)
    println(io,result.message)
end
println("Saved CSV and summary to ",out)
