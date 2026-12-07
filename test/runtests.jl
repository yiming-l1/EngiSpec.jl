using Test, EngiSpec
@testset "Core and validation" begin
    b=BoxSpace([0.],[1.])
    @test contains_design(b,[0.]) && contains_design(b,[1.])
    @test !contains_design(b,[NaN])
    @test !contains_design(b,[0.,1.])
    @test_throws ArgumentError BoxSpace([1.],[0.])
    @test_throws ArgumentError Plant([0.],[1.,1.])
    @test_throws ArgumentError Plant([1.,0.],[1.,1.])
    @test_throws ArgumentError Requirements(dt=20.)
    @test_throws ArgumentError Controller(:other)
    p,x=example_problem()
    reset!(p;seed=13); a=first(random_design(p))
    reset!(p;seed=13); @test first(random_design(p))==a
    @test objectives(p)[1].direction==MINIMIZE
    @test !isempty(check_constraints(p,zeros(4)))
    @test_throws ArgumentError simulate(p,zeros(4))
end
@testset "Analytic first-order unit step" begin
    # P=1, G=1/(s+1): T=1/(s+2), y=(1-exp(-2t))/2.
    r=evaluate_response(Controller(:P),Plant([1.],[1.,1.]),[1.],Requirements())
    @test isempty(r.reason)
    @test maximum(abs.(r.response .- (1 .- exp.(-2 .* r.time))./2))<1e-12
    @test r.metrics.rise_time≈log(9)/2 atol=0.011
    @test r.metrics.settling_time≈-log(0.02)/2 atol=0.011
    @test r.metrics.steady_state_error≈0.5
    @test r.metrics.overshoot==0
    @test r.poles≈[-2.0 + 0im]
    @test only(r.objective_values)≈0.5*r.metrics.rise_time+r.metrics.settling_time
end
@testset "Unreduced stability and controller equations" begin
    # PI zero at +1 cancels the unstable plant pole in the external TF.
    # It MUST still fail the internal-mode check.
    r=evaluate_response(Controller(:PI),Plant([1.],[1.,-1.]),[2.,-2.],Requirements())
    @test r.reason=="Pole constraint violated"
    @test r.metrics.max_pole_real≈1
    for k in (:P,:PI,:PD,:PID)
        p,x=example_problem(;kind=k)
        @test length(parameter_names(p.controller))==length(x)
        @test length(simulate(p,x))==1
        @test closed_loop(p.controller,p.plant,x).num isa Vector{Float64}
    end
    p,x=example_problem()
    sys=closed_loop(p.controller,p.plant,x)
    @test sys.num≈[3.64,8.32,4.]
    @test sys.den≈[0.08,1.48,6.88,15.12,14.32,4.]
    short=evaluate_response(Controller(:P),Plant([1.],[1.,1.]),[1.],Requirements(horizon=0.1,dt=0.01))
    @test !isempty(short.reason)
end
@testset "BO and DE contracts" begin
    for alg in (BO(evaluations=20,initial_points=5,candidates=60),DE(generations=2,population_multiplier=3))
        # A feasible simple P problem makes incumbent/budget checks unambiguous.
        p=ControllerProblem(Controller(:P),Plant([1.],[1.,1.]),BoxSpace([0.1],[20.]);requirements=Requirements(max_error=0.6))
        reset!(p;seed=7); a=optimize(p,[2.];algorithm=alg)
        reset!(p;seed=7); b=optimize(p,[2.];algorithm=alg)
        @test a.feasible
        @test a.design==b.design
        @test isempty(check_constraints(p,a.design))
        @test a.evaluations==(alg isa BO ? 20 : 16)
        @test length(a.history)==a.evaluations
        @test all(diff([only(h.obj_values) for h in a.history]).<=0)
        @test only(a.objective_values)<=only(simulate(p,[2.]))
    end
    p=ControllerProblem(Controller(:P),Plant([1.],[1.,1.]),BoxSpace([0.1],[0.2]);requirements=Requirements(max_error=0.0))
    a=optimize(p,[0.15];algorithm=BO(evaluations=4,initial_points=2,candidates=10))
    @test !a.feasible && isnothing(a.design)
    @test all(h->2<=h.score<3,a.history)
end
@testset "Saved Python notebook baseline regression" begin
    # Fixture transcribed from cell 18's saved output, not a fresh Python run.
    p,x=example_problem()
    r=simulate_verbose(p,x)
    @test r.metrics.rise_time≈3.07 atol=1e-12
    @test r.metrics.settling_time≈6.90 atol=1e-12
    @test r.metrics.overshoot≈0.0 atol=1e-9
    @test r.metrics.steady_state_error≈0.0 atol=1e-12
    @test r.metrics.max_pole_real≈-0.461697 atol=5e-7
    @test isempty(check_constraints(p,x;result=r))
end

include("native_problems.jl")
