# Minimal extension demonstrating a simulator independent of controller physics.
# Run: julia --project=. examples/new_problem.jl
using EngiSpec, Random
mutable struct QuadraticProblem <: AbstractProblem
    space::BoxSpace
    objectives::Tuple{Objective}
    rng::MersenneTwister
end
function EngiSpec.simulate_verbose(p::QuadraticProblem,x)
    contains_design(p.space,x) || throw(ArgumentError("Outside bounds"))
    SimulationResult([sum(abs2,x .- 2)])
end
function EngiSpec.check_constraints(p::QuadraticProblem,x;result=nothing)
    contains_design(p.space,x) ? Violation[] : [Violation(:bounds,"Outside bounds",Inf)]
end
p=QuadraticProblem(BoxSpace([0.1],[4.0]),(Objective(:squared_distance,MINIMIZE),),MersenneTwister(7))
answer=optimize(p,[1.0];algorithm=DE(generations=20))
@assert answer.feasible
@assert only(answer.objective_values)<only(simulate(p,[1.0]))
println("Design: ",answer.design," objective: ",answer.objective_values)
