# Contributing to EngiSpec.jl

Use Julia 1.10 or later and work from the repository root. Keep changes focused,
include a runnable example or regression test for behavior changes, and document
numerical conventions and any differences from upstream formulations.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. examples/new_problem.jl
```

Keep notebook outputs cleared before committing. Do not commit generated results,
local caches, datasets, or upstream checkouts. Preserve licenses and attribution
for derived implementations. Report the Julia version, mesh, seed, simulator
version (if relevant), expected behavior, and a minimal example in issue reports.
For pull requests, describe the behavior change and checks performed.

## Reference fixture provenance

The fixture generators are development tools, not runtime dependencies. Clone
IDEALLab/EngiBench separately and check out the reference commit:

```sh
git clone https://github.com/IDEALLab/EngiBench.git /path/to/EngiBench
git -C /path/to/EngiBench checkout a0c235f275314077a81421ad6c106f471b02411e
export ENGISPEC_UPSTREAM_DIR=/path/to/EngiBench
```

Use an isolated Python environment with numpy, scipy, autograd, and ceviche 0.1.3
for `python test/generate_native_fixtures.py`. The generator substitutes SciPy's
sparse direct solve for CHOLMOD/AMG while retaining upstream assembly and physics.
For `python test/generate_circuit_fixture.py`, install numpy and networkx and set
`ENGISPEC_TEST_NGSPICE` to your ngspice executable. The saved circuit fixture was
originally generated with ngspice 47. Review fixture diffs and run Julia tests;
do not refresh expected values simply to make a failing test pass.

Upstream Python import names intentionally remain `engibench` in these scripts.
They identify the original implementation, not this Julia package.
