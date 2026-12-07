"""Regenerate forward-solve fixtures directly from the pinned Python source.

Development only: numpy, scipy, autograd and ceviche are required. No runtime
Python dependency is introduced. Run from the repository root with this file.
Minimal import shims avoid loading the dataset/container framework or CHOLMOD:
the same assembled matrices are solved with scipy.sparse.linalg.spsolve.
"""
from pathlib import Path
import os
import importlib.util
import sys
import types
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parents[1]
PROBLEMS = Path(os.environ["ENGISPEC_UPSTREAM_DIR"]) / "engibench/problems"


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, PROBLEMS / path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


# Replace only the sparse linear-algebra backend, not assembly or physics.
cvx = types.ModuleType("cvxopt")
cvx.__path__ = []
cvx.matrix = lambda x: np.array(x, dtype=float).reshape(-1, 1)
cvx.spmatrix = lambda data, row, col: coo_matrix((data, (row, col))).tocsc()
cholmod = types.ModuleType("cvxopt.cholmod")

def linsolve(k, rhs):
    rhs[:] = spsolve(k, rhs).reshape(-1, 1)

cholmod.linsolve = linsolve
cvx.cholmod = cholmod
sys.modules["cvxopt"] = cvx
sys.modules["cvxopt.cholmod"] = cholmod
utils = types.ModuleType("engibench.problems.thermoelastic2d.utils")
utils.binary_matrix_to_indices = lambda mask: np.flatnonzero(mask.ravel())
sys.modules[utils.__name__] = utils
for problem in ("beams3d", "thermoelastic3d"):
    name = f"engibench.problems.{problem}.model.linear_solver"
    solver = types.ModuleType(name)
    solver.solve_spd_with_amg = lambda k, rhs: spsolve(k, rhs)
    sys.modules[name] = solver

b2 = load("beam_backend", "beams2d/backend.py")
m2 = load("matrices2d", "thermoelastic2d/model/fem_matrix_builder.py")
f2 = load("fem2d", "thermoelastic2d/model/fem_setup.py")
m3 = load("matrices3d", "thermoelastic3d/model/fem_matrix_builder.py")
f3 = load("fem3d", "thermoelastic3d/model/fem_setup.py")
b3 = load("beam3d", "beams3d/model/fem_structural_setup.py")
ph = load("photon_backend", "photonics2d/backend.py")
from ceviche import fdfd_ez

rows = []

def record(name, vals):
    rows.append(name + "\t" + "\t".join(format(float(v), ".17g") for v in vals))

# Use nonuniform fields to expose axis-order errors. Julia uses vec in [y,x,z]
# order, so write the same values through NumPy's Fortran-order reshape.
for name, dim in (("Beams2D", 2), ("ThermoElastic2D", 2), ("Beams3D", 3), ("ThermoElastic3D", 3)):
    nx, ny, nz = (6, 4, 1) if dim == 2 else (3, 2, 2)
    shape = (ny, nx) if dim == 2 else (ny, nx, nz)
    rho = np.linspace(0.35, 0.65, np.prod(shape)).reshape(shape, order="F")
    if name == "Beams2D":
        st = b2.State.new(nx, ny, 2.0, 0.0)
        design = b2.image_to_design(rho)
        ce = b2.calc_sensitivity(design, st, {"penal": 3.0, "nelx": nx, "nely": ny})
        record(name, [np.sum((1e-9 + design**3 * (1 - 1e-9)) * ce)])
        continue
    nodeshape = (nx + 1, ny + 1) if dim == 2 else (nx + 1, ny + 1, nz + 1)
    fixed = np.zeros(nodeshape, dtype=bool)
    sink = np.zeros(nodeshape, dtype=bool)
    forces = [np.zeros(nodeshape, dtype=bool) for _ in range(dim)]
    if dim == 2:
        for frac in (21/64, 32/64, 43/64): fixed[0, round(frac*ny)] = True
        for frac in (31/64, 32/64, 33/64): sink[0, round(frac*ny)] = True
        for force in forces: force[round(31/64*nx), -1] = True
    elif name == "Beams3D":
        fixed[0, 0, 0] = fixed[-1, 0, 0] = fixed[0, -1, 0] = fixed[-1, -1, 0] = True
        forces[2][round(nx*0.5), round(ny*0.5), -1] = True
    else:
        fixed[0, 0, 0] = fixed[0, -1, 0] = fixed[0, -1, -1] = True
        sink[-1, -1, 0] = True
        for force in forces: force[-1, -1, -1] = True
    bcs = dict(fixed_elements=fixed, heatsink_elements=sink, weight=0.5)
    bcs.update({"force_elements_" + axis: force for axis, force in zip("xyz", forces)})
    ke, kt, ct = (m2.fe_melthm if dim == 2 else m3.fe_melthm_3d)(0.3, 1., 1., 5e-4)
    if name == "Beams3D":
        res = b3.fe_structural_bc_3d(ny, nx, nz, penal=3., x=rho, ke=ke, bcs=bcs)
        record(name, [res.um @ (res.km @ res.um)])
        continue
    args = (ny, nx) if dim == 2 else (ny, nx, nz)
    solve = f2.fe_mthm_bc if dim == 2 else f3.fe_mthm_bc_3d
    res = solve(*args, penal=3., x=rho, ke=ke, k_eth=kt, c_ethm=ct, tref=9.267e-4, bcs=bcs)
    # Reported objectives use rho^3, including in 2D's offset thermal solve.
    cm = ctval = 0.
    for ix in range(nx):
        for iy in range(ny):
            for iz in range(nz):
                if dim == 2:
                    n1 = (ny+1)*ix + iy; n2 = n1 + ny + 1
                    nodes = np.array([n1+1, n2+1, n2, n1])
                    density = rho[iy, ix]
                else:
                    def node(x, y, z): return (ny+1)*(nz+1)*x+(nz+1)*y+z
                    nodes = np.array([node(ix,iy,iz),node(ix+1,iy,iz),node(ix+1,iy+1,iz),node(ix,iy+1,iz),
                                      node(ix,iy,iz+1),node(ix+1,iy,iz+1),node(ix+1,iy+1,iz+1),node(ix,iy+1,iz+1)])
                    density = rho[iy, ix, iz]
                dofs = np.array([dim*n+d for n in nodes for d in range(dim)])
                cm += density**3 * (res.um[dofs] @ ke @ res.um[dofs])
                ctval += density**3 * (res.uth[nodes] @ kt @ res.uth[nodes])
    record(name, [cm, ctval])

overhang_input = np.linspace(0.2, 0.8, 15).reshape((3, 5), order="F")
record("overhang_filter", b2.overhang_filter_x(overhang_input.T))

for version in (0, 1):
    nx, ny, npml, space, width, shift, ss = 24, 32, 3, 4, 2, 2, 2
    rho = np.linspace(0.35, 0.65, nx*ny).reshape((nx, ny), order="F")
    bg, mask, ins, out1, out2 = ph.init_domain(num_elems_x=nx, num_elems_y=ny, num_elems_pml=npml,
                                            space=space, wg_width=width, wg_shift=shift, space_slice=ss)
    if version == 0:
        epsr = ph.epsr_parameterization(rho=rho,bg_rho=bg,design_region=mask,radius=2,num_blurs=1,
                beta=300.,eta=0.5,num_projections=1,epsr_min=1.,epsr_max=12.)
    else:
        epsr = ph.design_to_epsr(rho,bg,mask,1.,12.)
    overlaps = []
    for wavelength, out in ((1.5, out1), (1.3, out2)):
        omega = ph.wavelength_to_frequency(wavelength)
        source = ph.insert_mode(omega,40e-9,ins.x,ins.y,epsr,m=1)
        probe = ph.insert_mode(omega,40e-9,out.x,out.y,epsr,m=1)
        _, _, field = fdfd_ez(omega,40e-9,epsr,[npml,npml]).solve(source)
        overlaps.append(ph.mode_overlap(field,probe))
    record(f"Photonics2D_v{version}", [np.prod(overlaps) - 1e-3*np.linalg.norm(rho)])

path = ROOT / "test/fixtures/native_forward.tsv"
path.write_text("# Generated from pinned upstream Python assembly; see generate_native_fixtures.py\n" + "\n".join(rows) + "\n")
print(path.read_text())
