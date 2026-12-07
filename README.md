# EngiSpec.jl

Julia tools for engineering design simulation and optimization: structural,
thermoelastic, photonic, power electronics, and feedback controller problems.
EngiSpec.jl is an experimental project derived from
[EngiBench](https://github.com/IDEALLab/EngiBench); it is an independent project,
not an official IDEALLab release. See [NOTICE.md](NOTICE.md) for attribution.

## Getting started

Requires Julia 1.10 or later within Julia 1.x. From the repository root:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. test/runtests.jl
julia --project=. examples/native_problems.jl
julia --project=. examples/controller.jl DE 2 PID
```

The package currently uses only Julia standard libraries. It is not assumed to
be registered: use `--project=.` from this checkout, or `Pkg.develop(path="/path/to/EngiSpec.jl")`
from another Julia environment. Power electronics simulation additionally requires
[ngspice](https://ngspice.sourceforge.io/) on `PATH` or an explicit executable path.
First runs include compilation and should not be used as runtime comparisons.

```julia
using EngiSpec

p = Beams2D(nelx=20, nely=10, volfrac=0.35, seed=7)
x = fill(p.config.volfrac, design_space(p).shape)
r = simulate_verbose(p, x; sensitivities=true)
r.objective_values
search = optimize(p, x; max_iter=10)
search.feasible
simulate(p, search.design)
check_constraints(p, search.design)
```

Use `?simulate_verbose` or `?optimize` in the Julia REPL for API help.

## Benchmark catalog

| Constructor | Forward model | Built-in optimization |
|---|---|---|
| `Beams2D()` | Plane-stress Q4 elasticity, SIMP | Filtered optimality criteria; optional overhang filter |
| `Beams3D()` | Hex8 elasticity | Projected gradient search with backtracking |
| `ThermoElastic2D()` | Q4 heat conduction and thermal expansion coupled to elasticity | Weighted compliance gradient search |
| `ThermoElastic3D()` | Hex8 heat conduction and thermal expansion coupled to elasticity | Weighted compliance gradient search |
| `Photonics2D()` | Two Ez Maxwell FDFD solves with PML and guided sources/probes | Adam with blur/projection continuation (v1) |
| `PowerElectronics()` | Fixed DC/DC topology, ngspice transient simulation | None |
| `ControllerProblem(...)` | Nominal linear feedback, sampled unit-step response | Bayesian optimization (`BO`) or differential evolution (`DE`) |

`native_problems()` lists the six constructors corresponding to EngiBench's
non-container catalog at commit `a0c235f275314077a81421ad6c106f471b02411e`.
Here non-container does not imply a Julia-only simulator: circuits launch ngspice.
No Python, upstream checkout, or datasets are required for normal package use.

## API and numerical conventions

Problems expose `design_space`, `objectives`, `simulate`, `simulate_verbose`,
`check_constraints`, `random_design`, and `optimize`. Objective directions are
explicit (`MINIMIZE` / `MAXIMIZE`); constraint checks return `Violation` objects.
See [examples/new_problem.jl](examples/new_problem.jl) for a small extension.
Configuration belongs to a problem instance; change constructor keywords to
create another configuration. `random_design` uses a private RNG and returns
`(design, -1)`, where `-1` indicates no dataset origin. `reset!(p; seed=7)` resets it.
Random box samples need not satisfy volume constraints.

FEM densities use `[y,x]` or `[y,x,z]`; photonics densities use `[x,y]`.
Flattened inputs follow Julia's column-major `vec` ordering. Boundary masks use
node coordinates `[x,y]` or `[x,y,z]`, one node larger per dimension than the mesh.
Native results retain array-shaped designs, objectives, evaluation histories,
evaluation counts, feasibility, and a termination message.

The native 3D and thermoelastic optimizers use projected gradients rather than
upstream MMA, so search trajectories differ. Their density floor is `1e-3`;
exact zero densities can yield singular forward systems. Beams2D uses a `1e-9`
stiffness floor. ThermoElastic2D uses `(rho+0.02)^penal` for conductivity and
`rho^penal` for reported thermal compliance; 3D uses `rho^penal` for both.
Photonics v1 scores masked supplied densities; v0 supports frozen blur/projection
scoring only. These implementations do not establish full framework parity.

Circuit designs contain six capacitances, three inductances, a shared duty cycle,
and ten binary switch levels. Use `PowerElectronics(ngspice_path="/path/to/ngspice")`
or `NGSPICE_PATH`. Objective directions preserve upstream's unusual
`DcGain => MINIMIZE` and `Voltage_Ripple => MAXIMIZE` declarations. Invalid inputs
and simulator failures produce errors. Each solve uses a temporary directory.

## Controller example

```julia
using EngiSpec
problem, baseline = example_problem()  # second plant, PID, seed 7
parameter_names(problem.controller)    # (:K_p, :K_d, :K_i, :T_f)
result = simulate_verbose(problem, baseline)
result.metrics
search = optimize(problem, baseline; algorithm=DE())
search.feasible                        # inspect before using search.design
```

The example script accepts `BO`/`DE`, plant `1`/`2`, and `P`/`PI`/`PD`/`PID`.
It writes CSV responses, histories, and a summary to `results/`; repeating a case
overwrites its files. The script rechecks nominal constraints on a finer time grid.

The model uses fixed plants with negative unity feedback. PID has a filtered
derivative; PD is ideal. The objective equally weights scaled rise and settling
times. Feasibility checks include closed-loop poles, overshoot, tracking error,
and resolved settling. BO uses a fixed-kernel Gaussian process; DE uses a fixed
budget. Both retain the best feasible candidate. A feasible finite-budget result
is not proof of convergence or global optimality. Sampled responses do not certify
continuous-time extrema or robustness; actuator limits, disturbances, noise,
and plant uncertainty are not modeled.

## Notebooks

[Native problems](notebooks/native_problems.ipynb) and
[controller design](notebooks/controller.ipynb) provide interactive examples.
Outputs are cleared for smaller, reviewable commits. Install IJulia separately in
a tooling environment, register its Julia kernel, and start Jupyter from this
repository root or `notebooks/`. Select your installed Julia kernel and run cells
in order. IJulia and Jupyter are optional and are not runtime package dependencies.

## Validation and limitations

The tests cover controller contracts and analytic responses, RNG reproducibility,
optimizer feasibility and budgets, native reference forward values, adjoint
sensitivities against finite differences, density filters, malformed inputs,
singular systems, returned-design rescoring, and circuit adapter failures.
Fixtures use nonuniform fields to expose layout mistakes. The optional circuit
integration test allows 1% relative variation across ngspice versions:

```sh
ENGISPEC_TEST_NGSPICE=/path/to/ngspice julia --project=. test/runtests.jl
```

The source project was locally exercised with Julia 1.13.4. GitHub CI is configured
for Julia 1.10 and the latest stable Julia; a successful hosted run is required to
establish those results. Fixture generation uses the pinned Python source with
SciPy direct sparse solves; photonics uses Ceviche 0.1.3. See
[CONTRIBUTING.md](CONTRIBUTING.md) for regeneration instructions.

Out of scope today: Airfoil, HeatConduction2D/3D, MTO2D, upstream datasets, SLURM,
full rendering, full constraint severity/category metadata, and general-purpose
multiobjective optimization. The controller model comes from a separate notebook;
it is not an upstream EngiBench benchmark. Broad fresh Python/Julia controller
parity checks remain future work.

## Repository layout

- `src/`: Julia package and engineering models.
- `test/`: regression tests, reference fixtures, and optional Python fixture generators.
- `examples/`: runnable scripts and an API extension example.
- `notebooks/`: optional interactive walkthroughs.
- `third_party/`: retained dependency notices.
- `.github/workflows/`: continuous integration.

Generated results, caches, local tooling, and upstream source checkouts are excluded.
See [CONTRIBUTING.md](CONTRIBUTING.md) for development and [LICENSE](LICENSE)
for the retained GNU GPL version 3 license. Upstream attribution and the Ceviche
MIT notice are recorded in [NOTICE.md](NOTICE.md).
