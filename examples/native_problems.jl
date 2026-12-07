using EngiSpec

# Small grids keep this example quick. Omit sizes to use upstream defaults.
for p in (Beams2D(nelx=20,nely=10), Beams3D(nelx=4,nely=4,nelz=4),
          ThermoElastic2D(nelx=12,nely=12), ThermoElastic3D(nelx=4,nely=4,nelz=4))
    start=fill(p.config.volfrac,design_space(p).shape)
    println(nameof(typeof(p)), " baseline: ",simulate(p,start))
    result=optimize(p,start;max_iter=5)
    println("  optimized: ",result.objective_values,"; feasible: ",result.feasible)
    @assert simulate(p,result.design)≈result.objective_values
end

# Photonics uses density axes [x,y], whereas FEM density axes are [y,x,z].
# The production geometry defaults to 120x120; this example uses a compact one.
p=Photonics2D(num_elems_x=24,num_elems_y=32,num_elems_pml=3,
             space=4,wg_width=2,wg_shift=2,space_slice=2)
result=optimize(p,fill(0.5,design_space(p).shape);max_iter=3)
println("Photonics2D: ",result.objective_values)

# Circuit evaluations require ngspice. Select its path explicitly if necessary.
if !isnothing(Sys.which(get(ENV,"NGSPICE_PATH","ngspice")))
    circuit=PowerElectronics()
    design=[0.000015600,0.00001948,0.000015185,0.000002442,0.000009287,0.000015377,
            0.000354659,0.000706596,0.000195361,0.867615857,1,0,0,1,1,1,0,1,1,0]
    println("PowerElectronics: ",simulate(circuit,design))
else
    println("PowerElectronics: install ngspice or set NGSPICE_PATH to run the circuit")
end
