"""Julia engineering-design interfaces, native benchmark catalog, and controller benchmark."""
module EngiSpec
using LinearAlgebra, Random, SparseArrays
export AbstractProblem, AbstractSimulationResult, SimulationResult, ObjectiveDirection,
       MINIMIZE, MAXIMIZE, Objective, BoxSpace, contains_design, objectives, design_space,
       simulate, simulate_verbose, check_constraints, random_design, reset!, optimize,
       Violation, OptiStep, OptimizationResult, Plant, Controller, Requirements,
       ControllerProblem, ControllerResult, parameter_names, closed_loop, evaluate_response,
       example_problem, BO, DE, Beams2D, Beams3D, ThermoElastic2D, ThermoElastic3D,
       Photonics2D, PowerElectronics, FEMResult, PhotonicsResult, NativeOptimizationResult, native_problems
include("core.jl")
include("controller.jl")
include("optimization.jl")
include("native_fem.jl")
include("photonics.jl")
include("power_electronics.jl")
end
