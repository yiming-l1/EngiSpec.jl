# Multiple dispatch replaces Python inheritance of method implementations.
abstract type AbstractProblem end
abstract type AbstractSimulationResult end
@enum ObjectiveDirection MINIMIZE MAXIMIZE
struct Objective
    name::Symbol
    direction::ObjectiveDirection
end
struct SimulationResult{V<:AbstractVector} <: AbstractSimulationResult
    objective_values::V
end
"""A finite, closed box of continuous design variables (not necessarily feasible)."""
struct BoxSpace
    low::Vector{Float64}
    high::Vector{Float64}
    shape::Tuple{Vararg{Int}}
    function BoxSpace(low, high; shape=(length(low),))
        l, h = Float64.(low), Float64.(high)
        !isempty(l) && length(l) == length(h) && all(isfinite, l) &&
            all(isfinite, h) && all(l .< h) || throw(ArgumentError("Invalid bounds"))
        all(n -> n isa Integer && n > 0, shape) && prod(shape) == length(l) ||
            throw(ArgumentError("Shape must match the number of bounds"))
        new(l, h, Tuple(Int.(shape)))
    end
end
contains_design(b::BoxSpace, x) = x isa AbstractArray && length(x) == length(b.low) &&
    (x isa AbstractVector || size(x) == b.shape) &&
    all(isfinite, x) && all(b.low .<= vec(x)) && all(vec(x) .<= b.high)
struct Violation
    name::Symbol
    message::String
    magnitude::Float64
end
"""A scored optimization step. Controller searches store feasible incumbents;
native topology searches store evaluated physical candidates.
"""
struct OptiStep
    step::Int
    obj_values::Vector{Float64}
    x::Union{Nothing,Vector{Float64}}
    candidate::Vector{Float64}
    score::Float64
end
struct OptimizationResult
    design::Union{Nothing,Vector{Float64}}
    objective_values::Vector{Float64}
    history::Vector{OptiStep}
    evaluations::Int
    feasible::Bool
    message::String
end
design_space(p::AbstractProblem) = p.space
objectives(p::AbstractProblem) = p.objectives
simulate(p::AbstractProblem, x; kwargs...) = copy(simulate_verbose(p, x; kwargs...).objective_values)
function random_design(p::AbstractProblem)
    b = design_space(p)
    b.low .+ rand(p.rng, length(b.low)) .* (b.high .- b.low), -1
end
"""Reset the problem's private RNG. No global random state is changed."""
function reset!(p::AbstractProblem; seed=0)
    Random.seed!(p.rng, seed)
    p
end
