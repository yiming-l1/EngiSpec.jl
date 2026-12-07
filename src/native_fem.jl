# Native ports of the upstream Q4 and Hex8 forward models. All mesh dimensions
# count elements; boundary masks count nodes and are indexed [x,y,z].
abstract type AbstractFEMProblem <: AbstractProblem end
for name in (:Beams2D, :Beams3D, :ThermoElastic2D, :ThermoElastic3D)
    @eval struct $name <: AbstractFEMProblem
        space::BoxSpace
        objectives::Vector{Objective}
        rng::MersenneTwister
        config::NamedTuple
    end
end
isthermal(p::AbstractFEMProblem) = p isa Union{ThermoElastic2D,ThermoElastic3D}
meshshape(p::AbstractFEMProblem) = p isa Union{Beams2D,ThermoElastic2D} ?
    (p.config.nely,p.config.nelx) : (p.config.nely,p.config.nelx,p.config.nelz)
function fem_config(kind; kwargs...)
    dim = kind in (Beams2D,ThermoElastic2D) ? 2 : 3
    thermal = kind in (ThermoElastic2D,ThermoElastic3D)
    n = dim==3 ? 16 : thermal ? 64 : 100
    base = (nelx=n,nely=kind==Beams2D ? 50 : n,volfrac=kind==Beams2D ? 0.35 : 0.3,
            rmin=kind==Beams2D ? 2.0 : dim==3 ? 1.5 : 1.1,
            penal=3.0,max_iter=kind==Beams2D ? 100 : 200,weight=0.5,forcedist=0.0,forcedist_x=0.5,
            forcedist_y=0.5,overhang_constraint=false,version=kind==Beams2D ? 1 : 0)
    dim==3 && (base=merge(base,(nelz=n,)))
    common=(:nelx,:nely,:volfrac,:rmin,:penal,:max_iter,:version)
    dim==3 && (common=(common...,:nelz))
    specific=kind==Beams2D ? (:forcedist,:overhang_constraint) :
             kind==Beams3D ? (:forcedist_x,:forcedist_y) : (:weight,)
    bc_keys=kind==Beams2D ? () : (:fixed_elements,:force_elements_x,:force_elements_y)
    dim==3 && (bc_keys=(bc_keys...,:force_elements_z))
    thermal && (bc_keys=(bc_keys...,:heatsink_elements))
    allowed = (common...,specific...,bc_keys...)
    all(k in allowed for k in keys(kwargs)) || throw(ArgumentError("Unknown FEM configuration field"))
    c=merge(base,(;kwargs...))
    sizes=dim==2 ? (c.nelx,c.nely) : (c.nelx,c.nely,c.nelz)
    all(s->s isa Integer && s>0,sizes) || throw(ArgumentError("Mesh sizes must be positive integers"))
    all(isfinite,(c.volfrac,c.rmin,c.penal,c.weight,c.forcedist,c.forcedist_x,c.forcedist_y)) &&
    0<=c.volfrac<=1 && 0<c.rmin<=maximum(sizes) && c.penal>=1 && 0<=c.weight<=1 &&
    all(v->0<=v<=1,(c.forcedist,c.forcedist_x,c.forcedist_y)) &&
    c.max_iter isa Integer && c.max_iter>=0 || throw(ArgumentError("Invalid FEM configuration"))
    c.version in (0,1) && (kind==Beams2D || c.version==0) || throw(ArgumentError("Unsupported problem version"))
    kind==Beams2D || !c.overhang_constraint || throw(ArgumentError("Overhang filter is available for Beams2D only"))
    nodeshape=sizes .+ 1
    fixed=falses(nodeshape); sink=falses(nodeshape)
    forces=[falses(nodeshape) for _ in 1:dim]
    if dim==2
        # Upstream thermoelastic default: three supports and three adjacent sinks
        # on the left edge, with both load components at the bottom edge.
        for f in (21/64,32/64,43/64); fixed[1,round(Int,f*c.nely)+1]=true; end
        for f in (31/64,32/64,33/64); sink[1,round(Int,f*c.nely)+1]=true; end
        for f in forces; f[round(Int,31/64*c.nelx)+1,end]=true; end
    elseif thermal
        fixed[1,1,1]=fixed[1,end,1]=fixed[1,end,end]=true
        sink[end,end,1]=true
        for f in forces; f[end,end,end]=true; end
    else
        fixed[1,1,1]=fixed[end,1,1]=fixed[1,end,1]=fixed[end,end,1]=true
        forces[3][round(Int,c.forcedist_x*c.nelx)+1,round(Int,c.forcedist_y*c.nely)+1,end]=true
    end
    masks=(fixed_elements=fixed,heatsink_elements=sink,force_elements_x=forces[1],force_elements_y=forces[2])
    dim==3 && (masks=merge(masks,(force_elements_z=forces[3],)))
    c=merge(c,(; (k=>get(c,k,v) for (k,v) in pairs(masks))...))
    for k in keys(masks)
        a=c[k]
        size(a)==nodeshape && all(v->v in (0,1),a) || throw(ArgumentError("$k must be a binary node mask of size $nodeshape"))
    end
    c
end
for kind in (:Beams2D,:Beams3D,:ThermoElastic2D,:ThermoElastic3D)
    @eval function $kind(;seed=0,kwargs...)
        c=fem_config($kind;kwargs...)
        n=c.nelx*c.nely*get(c,:nelz,1)
        objs=$kind in (ThermoElastic2D,ThermoElastic3D) ?
            [Objective(:structural_compliance,MINIMIZE),Objective(:thermal_compliance,MINIMIZE)] : [Objective(:c,MINIMIZE)]
        $kind(BoxSpace(zeros(n),ones(n);shape=$kind in (Beams2D,ThermoElastic2D) ? (c.nely,c.nelx) : (c.nely,c.nelx,c.nelz)),objs,MersenneTwister(seed),c)
    end
end
function physical_design(p::AbstractFEMProblem,x)
    (x isa AbstractVector || size(x)==meshshape(p)) && contains_design(p.space,vec(x)) ||
        throw(ArgumentError("Expected densities in [0,1] with shape $(meshshape(p)) or a flat Julia vector"))
    reshape(Float64.(x),meshshape(p))
end
function random_design(p::AbstractFEMProblem)
    reshape(rand(p.rng,length(p.space.low)),meshshape(p)), -1
end
function check_constraints(p::AbstractFEMProblem,x;result=nothing)
    try physical_design(p,x) catch; return [Violation(:design,"Invalid density field",Inf)]; end
    delta=abs(sum(x)/length(x)-p.config.volfrac)
    delta<=0.01 ? Violation[] : [Violation(:volume_fraction,"Mean density differs from target by more than 0.01",delta-0.01)]
end
function q4_matrices()
    nu=0.3
    k=[1/2-nu/6,1/8+nu/8,-1/4-nu/12,-1/8+3nu/8,-1/4+nu/12,-1/8-nu/8,nu/6,1/8-3nu/8]
    ix=[1 2 3 4 5 6 7 8;2 1 8 7 6 5 4 3;3 8 1 6 7 4 5 2;4 7 6 1 8 3 2 5;
        5 6 7 8 1 2 3 4;6 5 4 3 2 1 8 7;7 4 5 2 3 8 1 6;8 3 2 5 4 7 6 1]
    ke=k[ix]/(1-nu^2)
    kt=[4. -1 -2 -1;-1 4 -1 -2;-2 -1 4 -1;-1 -2 -1 4]/6
    ct=5e-4/(6*(1-nu))*[-2. -2 -1 -1;-2 -1 -1 -2;2 2 1 1;-1 -2 -2 -1;1 1 2 2;1 2 2 1;-1 -1 -2 -2;2 1 1 2]
    ke,kt,ct
end
function hex8_matrices()
    signs=[-1 -1 -1;1 -1 -1;1 1 -1;-1 1 -1;-1 -1 1;1 -1 1;1 1 1;-1 1 1]
    nu=0.3; lam=nu/((1+nu)*(1-2nu)); mu=1/(2*(1+nu))
    D=zeros(6,6); D[1:3,1:3].=lam
    for a in 1:3; D[a,a]+=2mu; D[a+3,a+3]=mu; end
    ke=zeros(24,24); kt=zeros(8,8); ct=zeros(24,8)
    for xi in (-1,1)./sqrt(3), eta in (-1,1)./sqrt(3), zeta in (-1,1)./sqrt(3)
        q=(xi,eta,zeta)
        N=[prod(1+signs[a,d]*q[d] for d in 1:3)/8 for a in 1:8]
        G=[signs[a,d]*prod(1+signs[a,j]*q[j] for j in 1:3 if j!=d)/4 for a in 1:8,d in 1:3]
        B=zeros(6,24)
        for a in 1:8
            i=3a-2; dx,dy,dz=G[a,:]
            B[1,i]=dx; B[2,i+1]=dy; B[3,i+2]=dz
            B[4,i]=dy; B[4,i+1]=dx; B[5,i+1]=dz; B[5,i+2]=dy; B[6,i]=dz; B[6,i+2]=dx
        end
        ke .+= B'*D*B/8; kt .+= G*G'/8
        ct .+= (B'*D*[5e-4,5e-4,5e-4,0,0,0])*N'/8
    end
    ke,kt,ct
end
# Julia column-major node numbering is internal only; masks are indexed by coordinates.
function fem_connectivity(shape)
    dim=length(shape); ny,nx=shape[1:2]
    ns=dim==2 ? (nx+1,ny+1) : (nx+1,ny+1,shape[3]+1)
    ids=LinearIndices(ns); nodes=Vector{Int}[]; dofs=Vector{Int}[]
    for I in CartesianIndices(shape)
        y,x=Tuple(I)[1:2]
        if dim==2
            ne=[ids[x,y+1],ids[x+1,y+1],ids[x+1,y],ids[x,y]]
        else
            z=I[3]
            ne=[ids[x,y,z],ids[x+1,y,z],ids[x+1,y+1,z],ids[x,y+1,z],
                ids[x,y,z+1],ids[x+1,y,z+1],ids[x+1,y+1,z+1],ids[x,y+1,z+1]]
        end
        push!(nodes,ne); push!(dofs,[dim*(a-1)+d for a in ne for d in 1:dim])
    end
    nodes,dofs,prod(ns)
end
function assemble_local(rows,cols,localmat,scales,m,n)
    ii=Int[]; jj=Int[]; vv=Float64[]
    sizehint!(ii,length(scales)*length(localmat)); sizehint!(jj,length(scales)*length(localmat)); sizehint!(vv,length(scales)*length(localmat))
    for e in eachindex(scales), b in axes(localmat,2), a in axes(localmat,1)
        push!(ii,rows[e][a]); push!(jj,cols[e][b]); push!(vv,scales[e]*localmat[a,b])
    end
    sparse(ii,jj,vv,m,n)
end
function constrained_solve(K,f,fixed)
    free=setdiff(1:length(f),fixed); u=zeros(length(f))
    if !isempty(free)
        try u[free]=cholesky(Symmetric(K[free,free]))\f[free]
        catch err
            err isa PosDefException || err isa SingularException || rethrow()
            throw(ArgumentError("Singular FEM system: check supports and avoid disconnected zero-density regions"))
        end
    end
    all(isfinite,u) || throw(ArgumentError("Nonfinite FEM solution"))
    u
end
struct FEMResult <: AbstractSimulationResult
    objective_values::Vector{Float64}
    displacement::Vector{Float64}
    temperature::Vector{Float64}
    sensitivities::Matrix{Float64} # rows: Julia vec(design), columns: objectives
end
function simulate_verbose(p::AbstractFEMProblem,x; sensitivities=false)
    rho=vec(physical_design(p,x)); c=p.config; shape=meshshape(p); dim=length(shape)
    nodes,dofs,nn=fem_connectivity(shape); ndof=dim*nn
    ke,kt,ct=dim==2 ? q4_matrices() : hex8_matrices()
    s=rho.^c.penal; ds=c.penal.*rho.^(c.penal-1)
    if p isa Beams2D
        s=1e-9 .+ (1-1e-9).*s; ds .*= (1-1e-9)
    end
    K=assemble_local(dofs,dofs,ke,s,ndof,ndof)
    fixed=Int[]; fp=zeros(ndof)
    if p isa Beams2D
        ids=LinearIndices((c.nelx+1,c.nely+1))
        fixed=[2*(ids[1,y]-1)+1 for y in 1:c.nely+1]
        push!(fixed,2ids[end,end])
        # Preserve upstream's integer truncation of the load DOF.
        upstream_dof=floor(Int,1+2*c.forcedist*c.nelx*(c.nely+1))
        node=div(upstream_dof,2); component=mod(upstream_dof,2)+1
        nx=div(node,c.nely+1)+1; ny=mod(node,c.nely+1)+1
        fp[2*(ids[nx,ny]-1)+component]=-1
    else
        fixed=[dim*(a-1)+d for a in findall(vec(c.fixed_elements).==1) for d in 1:dim]
        for (d,key) in enumerate((:force_elements_x,:force_elements_y,:force_elements_z)[1:dim])
            for a in findall(vec(c[key]).==1); fp[dim*(a-1)+d]+=0.5; end
        end
    end
    temp=Float64[]; C=spzeros(ndof,nn); T=spzeros(nn,nn); sinks=Int[]
    if isthermal(p)
        st=dim==2 ? (rho .+ 0.02).^c.penal : s
        T=assemble_local(nodes,nodes,kt,st,nn,nn)
        sinks=findall(vec(c.heatsink_elements).==1)
        isempty(sinks) && throw(ArgumentError("At least one heat sink is required"))
        temp=constrained_solve(T,fill(9.267e-4,nn),sinks)
        C=assemble_local(dofs,nodes,ct,s,ndof,nn)
        thermal_force=C*(temp .- 9.267e-4)
        fm=c.weight==1 ? fp : c.weight==0 ? thermal_force : fp+thermal_force
    else
        fm=fp
    end
    u=constrained_solve(K,fm,fixed)
    energies=[dot(u[d],ke*u[d]) for d in dofs]
    vals=[dot(s,energies)]
    if isthermal(p); push!(vals,sum(s[e]*dot(temp[n],kt*temp[n]) for (e,n) in enumerate(nodes))); end
    grad=sensitivities ? zeros(length(rho),length(vals)) : zeros(0,length(vals))
    if sensitivities
        grad[:,1]=-ds.*energies
        if isthermal(p)
            # Differentiate both the temperature solve and the temperature-dependent loads.
            active=c.weight!=1
            rhs1=active ? 2 .* (C'*u) : zeros(nn)
            lam1=constrained_solve(T,rhs1,sinks)
            Q=assemble_local(nodes,nodes,kt,s,nn,nn)
            lam2=constrained_solve(T,2 .* (Q*temp),sinks)
            dt=dim==2 ? c.penal.*(rho .+ 0.02).^(c.penal-1) : ds
            for e in eachindex(rho)
                n=nodes[e]; d=dofs[e]; te=temp[n]
                grad[e,1]+=(active ? 2ds[e]*dot(u[d],ct*(te .- 9.267e-4)) : 0)-dt[e]*dot(lam1[n],kt*te)
                grad[e,2]=ds[e]*dot(te,kt*te)-dt[e]*dot(lam2[n],kt*te)
            end
        end
    end
    FEMResult(vals,u,temp,grad)
end

"""A topology search result. History stores the evaluated physical designs.
The returned design is always evaluated again, so its objective values are reproducible.
"""
struct NativeOptimizationResult{A}
    design::A
    objective_values::Vector{Float64}
    history::Vector{OptiStep}
    evaluations::Int
    feasible::Bool
    message::String
end
function cone_filter(shape,rmin)
    ids=LinearIndices(shape); ii=Int[]; jj=Int[]; vv=Float64[]
    radius=ceil(Int,rmin)-1
    offsets=CartesianIndices(ntuple(_->(-radius:radius),length(shape)))
    for I in CartesianIndices(shape), off in offsets
        J=I+off
        if checkbounds(Bool,ids,J)
            w=max(0,rmin-sqrt(sum(abs2,Tuple(off))))
            if w>0; push!(ii,ids[I]); push!(jj,ids[J]); push!(vv,w); end
        end
    end
    H=sparse(ii,jj,vv,length(ids),length(ids))
    H,vec(sum(H;dims=2))
end
# Smooth additive-manufacturing filter and its reverse derivative, following the
# upstream P=40, Q-adjusted three-neighbor support model (bottom-to-top build).
function overhang_map(x)
    ny,nx=size(x); P=40; Q=P+log(3)/log(0.5)
    shift=100*floatmin(Float64)^(1/P); back=0.95*3^(1/Q)*shift^(P/Q)
    xi=copy(x); a=zeros(ny,nx); weights=zeros(ny,nx,3)
    for y in ny-1:-1:1, j in 1:nx
        v=[(1<=k<=nx ? xi[y+1,k] : 0)+shift for k in j-1:j+1]
        keep=sum(v.^P); support=keep^(1/Q)-back
        sq=sqrt((x[y,j]-support)^2+1e-4)
        xi[y,j]=(x[y,j]+support-sq+0.01)/2
        a[y,j]=(1-(x[y,j]-support)/sq)/2
        weights[y,j,:]=(P/Q)*keep^(1/Q-1).*v.^(P-1)
    end
    function pullback(g)
        adj=reshape(copy(g),ny,nx); out=zeros(ny,nx)
        for y in 1:ny-1, j in 1:nx
            out[y,j]=adj[y,j]*a[y,j]
            for k in 1:3
                col=j+k-2
                if 1<=col<=nx
                    adj[y+1,col]+=adj[y,j]*(1-a[y,j])*weights[y,j,k]
                end
            end
        end
        out[end,:]=adj[end,:]
        vec(out)
    end
    vec(xi),pullback
end
function project_volume(z,target;lower=1e-3)
    target>=lower || throw(ArgumentError("Optimization needs volfrac >= $lower"))
    lo=minimum(z)-1; hi=maximum(z)
    for _ in 1:70
        mid=(lo+hi)/2
        if sum(clamp.(z.-mid,lower,1))>target*length(z); lo=mid; else; hi=mid; end
    end
    clamp.(z.-(lo+hi)/2,lower,1)
end
"""Native density optimization. Beams2D uses filtered optimality criteria;
other FEM problems use a volume-projected, filtered gradient search with backtracking.
This deliberately does not claim iteration parity with upstream's MMA optimizer.
"""
function optimize(p::AbstractFEMProblem,start=nothing;max_iter=p.config.max_iter,tolerance=0.025)
    max_iter isa Integer && max_iter>=0 && isfinite(tolerance) && tolerance>=0 || throw(ArgumentError("Invalid optimization settings"))
    c=p.config; shape=meshshape(p); n=prod(shape)
    raw=isnothing(start) ? fill(c.volfrac,n) : vec(physical_design(p,start))
    if p isa Beams2D && !isnothing(start) && c.version==1
        raw=(1-1e-4).*raw .+ 1e-4*c.volfrac
    end
    H,hs=cone_filter(shape,c.rmin)
    history=OptiStep[]; evaluations=0
    if p isa Beams2D
        # Like upstream, warm starts are initially scored before filtering.
        xp=copy(raw); phys=c.overhang_constraint ? first(overhang_map(reshape(xp,shape))) : xp
        for iteration in 1:max_iter
            r=simulate_verbose(p,phys;sensitivities=true); evaluations+=1
            push!(history,OptiStep(iteration,copy(r.objective_values),copy(phys),copy(phys),only(r.objective_values)))
            dc=r.sensitivities[:,1]; dv=ones(n)
            if c.overhang_constraint
                _,back=overhang_map(reshape(xp,shape)); dc=back(dc); dv=back(dv)
            end
            dc=H*(dc./hs); dv=H*(dv./hs)
            lo=0.0; hi=1e9; next=copy(raw)
            for _ in 1:100
                mid=(lo+hi)/2
                next=clamp.(raw.*sqrt.(max.(0,-dc)./max.(dv,eps())./mid),max.(0,raw.-0.2),min.(1,raw.+0.2))
                xp=H*next./hs
                phys=c.overhang_constraint ? first(overhang_map(reshape(xp,shape))) : xp
                if sum(phys)>c.volfrac*n; lo=mid; else; hi=mid; end
                (hi-lo)/(hi+lo+eps())<1e-3 && break
            end
            change=maximum(abs.(next.-raw)); raw=next
            change<=tolerance && break
        end
    else
        raw=project_volume(raw,c.volfrac)
        phys=copy(raw)
        r=simulate_verbose(p,phys;sensitivities=true); evaluations+=1
        weights=isthermal(p) ? [c.weight,1-c.weight] : [1.0]
        for iteration in 1:max_iter
            score=dot(weights,r.objective_values)
            push!(history,OptiStep(iteration,copy(r.objective_values),copy(phys),copy(phys),score))
            g=r.sensitivities*weights
            g=(H*(phys.*g)./hs)./max.(phys,1e-3)
            g./=max(maximum(abs,g),eps())
            accepted=false; next=phys
            for attempt in 0:15
                trial=project_volume(phys.-(0.2/2^attempt).*g,c.volfrac)
                tr=simulate_verbose(p,trial;sensitivities=true); evaluations+=1
                if dot(weights,tr.objective_values)<=score
                    next=trial; r=tr; accepted=true; break
                end
            end
            change=maximum(abs.(next.-phys)); phys=next
            (!accepted || change<=tolerance) && break
        end
    end
    final=simulate(p,phys); evaluations+=1
    push!(history,OptiStep(length(history)+1,copy(final),copy(phys),copy(phys),p isa Beams2D ? only(final) : dot(weights,final)))
    design=reshape(copy(phys),shape)
    NativeOptimizationResult(design,final,history,evaluations,isempty(check_constraints(p,design)),"Native density search completed")
end

@doc """Beams2D(; nelx=100, nely=50, volfrac=0.35, rmin=2.0, forcedist=0.0,
            overhang_constraint=false, penal=3.0, max_iter=100, version=1, seed=0)

Q4 plane-stress MBB beam with SIMP compliance. Densities have shape [y,x].
Simulation accepts physical densities; optimize applies cone/overhang filtering.
Version 1 regularizes zero-density warm starts. All solves run in Julia.
""" Beams2D
@doc """Beams3D(; nelx=16, nely=16, nelz=16, volfrac=0.3, rmin=1.5,
            forcedist_x=0.5, forcedist_y=0.5, penal=3.0, seed=0, kwargs...)

Hex8 structural compliance with four corner clamps and a top-face z load.
Densities use [y,x,z]; binary nodal boundary masks use [x,y,z].
""" Beams3D
@doc """ThermoElastic2D(; nelx=64, nely=64, volfrac=0.3, weight=0.5, seed=0, kwargs...)

Q4 thermoelastic model returning structural and thermal compliance. Supports
fixed_elements, heatsink_elements and force_elements_x/y node masks in [x,y]
coordinates. Densities use [y,x]. Weight controls loads and optimizer scalarization.
""" ThermoElastic2D
@doc """ThermoElastic3D(; nelx=16, nely=16, nelz=16, volfrac=0.3, weight=0.5,
                     penal=3.0, seed=0, kwargs...)

Hex8 thermoelastic model returning structural and thermal compliance. Densities
use [y,x,z]; boundary masks use [x,y,z]. simulate_verbose(...;sensitivities=true)
returns adjoint derivatives for both objective components.
""" ThermoElastic3D
