"""Two-wavelength demultiplexer with a native Ez FDFD solver.
Defaults reproduce upstream geometry, units, mode normalization and PML profile.
Version 1 scores physical densities as supplied; version 0 applies blur/projection.
"""
struct Photonics2D <: AbstractProblem
    space::BoxSpace
    objectives::Vector{Objective}
    rng::MersenneTwister
    config::NamedTuple
end
function Photonics2D(;seed=0,kwargs...)
    defaults=(num_elems_x=120,num_elems_y=120,lambda1=1.5,lambda2=1.3,blur_radius=2,
        num_optimization_steps=200,penalty_weight=1e-3,step_size=0.1,eta=0.5,
        initial_beta=1.0,max_beta=300.0,version=1,dl=40e-9,num_elems_pml=20,
        space=10,wg_width=12,wg_shift=9,space_slice=8)
    all(k in keys(defaults) for k in keys(kwargs)) || throw(ArgumentError("Unknown photonics configuration field"))
    c=merge(defaults,(;kwargs...))
    ints=(:num_elems_x,:num_elems_y,:blur_radius,:num_optimization_steps,:num_elems_pml,:space,:wg_width,:wg_shift,:space_slice)
    all(k->c[k] isa Integer && c[k]>=0,ints) && c.wg_width>=2 && iseven(c.wg_width) || throw(ArgumentError("Invalid geometry or iteration count"))
    all(isfinite,(c.lambda1,c.lambda2,c.penalty_weight,c.step_size,c.eta,c.initial_beta,c.max_beta,c.dl)) &&
    c.lambda1>0 && c.lambda2>0 && c.dl>0 && c.penalty_weight>=0 && c.step_size>=0 &&
    0<=c.eta<=1 && 0<=c.initial_beta<=c.max_beta && c.max_beta>=1 && c.version in (0,1) || throw(ArgumentError("Invalid photonics configuration"))
    b=c.num_elems_pml+c.space
    c.num_elems_x>2b && c.space>=2 && c.space>c.space_slice && c.num_elems_y>=2*(b+c.wg_shift+c.wg_width) ||
        throw(ArgumentError("Grid is too small for the waveguides and probe slices"))
    n=c.num_elems_x*c.num_elems_y
    Photonics2D(BoxSpace(zeros(n),ones(n);shape=(c.num_elems_x,c.num_elems_y)),[Objective(:total_overlap,MAXIMIZE)],MersenneTwister(seed),c)
end
photon_shape(p)= (p.config.num_elems_x,p.config.num_elems_y)
function photon_design(p,x)
    (x isa AbstractVector || size(x)==photon_shape(p)) && contains_design(p.space,vec(x)) || throw(ArgumentError("Invalid photonics density field"))
    reshape(Float64.(x),photon_shape(p))
end
check_constraints(p::Photonics2D,x;result=nothing) = try photon_design(p,x); Violation[] catch; [Violation(:design,"Invalid photonics density field",Inf)]; end
random_design(p::Photonics2D)=(reshape(rand(p.rng,length(p.space.low)),photon_shape(p)),-1)
function photon_geometry(p)
    c=p.config; nx,ny=photon_shape(p); b=c.num_elems_pml+c.space
    bg=zeros(nx,ny); mask=zeros(nx,ny)
    yin=div(ny,2)-div(c.wg_width,2)+1:div(ny,2)+div(c.wg_width,2)
    y1=b+c.wg_shift+1:b+c.wg_shift+c.wg_width
    y2=ny-b-c.wg_width-c.wg_shift+1:ny-b-c.wg_shift
    bg[1:b,yin].=1; bg[nx-b+1:end,y1].=1; bg[nx-b+1:end,y2].=1
    mask[b+1:nx-b,b+1:ny-b].=1
    expand(r)=first(r)-c.space_slice:last(r)+c.space_slice
    bg,mask,(c.num_elems_pml+2,expand(yin)),(nx-c.num_elems_pml,expand(y1)),(nx-c.num_elems_pml,expand(y2))
end
function disk_blur_matrix(shape,radius)
    n=prod(shape)
    radius<1 && return spdiagm(0=>ones(n))
    offsets=[(i,j) for i in -radius:radius for j in -radius:radius if i^2+j^2<(radius+0.1)^2]
    ids=LinearIndices(shape); ii=Int[]; jj=Int[]
    for I in CartesianIndices(shape), (dx,dy) in offsets
        J=I+CartesianIndex(dx,dy)
        if checkbounds(Bool,ids,J); push!(ii,ids[I]); push!(jj,ids[J]); end
    end
    sparse(ii,jj,fill(1/length(offsets),length(ii)),n,n)
end
function photon_filter(p,x,beta;blur=nothing)
    bg,mask=photon_geometry(p)[1:2]; c=p.config
    B=isnothing(blur) ? disk_blur_matrix(size(x),c.blur_radius) : blur
    v=reshape(B*vec(x.*mask.+bg.*(1 .-mask)),size(x))
    # The beta=0 limit of the normalized tanh projection is the identity.
    if beta==0
        z=v; dz=ones(size(v))
    else
        den=tanh(beta*c.eta)+tanh(beta*(1-c.eta))
        z=(tanh(beta*c.eta).+tanh.(beta.*(v.-c.eta)))./den
        dz=beta.*(1 .-tanh.(beta.*(v.-c.eta)).^2)./den
    end
    phys=z.*mask.+bg.*(1 .-mask)
    back(g)=vec(mask).*(B'*(vec(g).*vec(mask).*vec(dz)))
    phys,back
end
const PHOTON_EPS0=8.85418782e-12
const PHOTON_MU0=1.25663706e-6
function periodic_difference(n,dl)
    ii=collect(1:n); jj=[2:n;1]
    sparse([ii;ii],[ii;jj],[-ones(n);ones(n)],n,n)/dl
end
function pml_stretch(n,npml,dl,omega,forward)
    s=ones(ComplexF64,n); npml==0 && return s
    eta0=sqrt(PHOTON_MU0/PHOTON_EPS0); width=npml*dl
    for k in 0:n-1
        dist=k<=npml ? npml-k+(forward ? 0.5 : 1.0) :
             k>n-npml ? k-(n-npml)-(forward ? 0.5 : 1.0) : 0.0
        sigma=60/(eta0*width)*(dist/npml)^3
        s[k+1]=1-im*sigma/(omega*PHOTON_EPS0)
    end
    s
end
function photon_operator(p,epsr,omega)
    c=p.config; nx,ny=size(epsr)
    Dx=kron(spdiagm(0=>ones(ny)),periodic_difference(nx,c.dl))
    Dy=kron(periodic_difference(ny,c.dl),spdiagm(0=>ones(nx)))
    sx(f)=repeat(1 ./pml_stretch(nx,c.num_elems_pml,c.dl,omega,f),ny)
    sy(f)=repeat(1 ./pml_stretch(ny,c.num_elems_pml,c.dl,omega,f);inner=nx)
    Dxf=spdiagm(0=>sx(true))*Dx; Dxb=spdiagm(0=>sx(false))*(-transpose(Dx))
    Dyf=spdiagm(0=>sy(true))*Dy; Dyb=spdiagm(0=>sy(false))*(-transpose(Dy))
    # Scale the Maxwell equation by mu0*dl^2 for numerical conditioning.
    -(Dxf*Dxb+Dyf*Dyb)*c.dl^2-spdiagm(0=>(PHOTON_MU0*PHOTON_EPS0*omega^2*c.dl^2).*vec(epsr))
end
function waveguide_mode(p,epsr,omega,slice)
    x,ys=slice; c=p.config; n=length(ys)
    D=periodic_difference(n,c.dl)
    k0=omega*sqrt(PHOTON_MU0*PHOTON_EPS0)
    A=Diagonal(epsr[x,ys])-Matrix(D*transpose(D))/k0^2
    eig=eigen(Symmetric(A)); mode=eig.vectors[:,end]
    # The largest guided eigenvalue is the one closest to max(epsilon).
    mode .*= sign(mode[argmax(abs.(mode))])
    target=zeros(ComplexF64,size(epsr)); target[x,ys]=mode
    vec(target)
end
struct PhotonicsResult <: AbstractSimulationResult
    objective_values::Vector{Float64}
    permittivity::Matrix{Float64}
    fields::Tuple{Matrix{ComplexF64},Matrix{ComplexF64}}
    sensitivities::Vector{Float64}
end
function photon_forward(p,physical,penalty_density;sensitivities=false)
    c=p.config; bg,mask,input,out1,out2=photon_geometry(p)
    epsr=1 .+ 11 .* (physical.*mask.+bg.*(1 .-mask))
    overlaps=Float64[]; gradients=Vector{Float64}[]; fields=Matrix{ComplexF64}[]
    for (lambda,probe_slice) in ((c.lambda1,out1),(c.lambda2,out2))
        omega=2pi*299792458e6/lambda
        source=waveguide_mode(p,epsr,omega,input); probe=waveguide_mode(p,epsr,omega,probe_slice)
        A=photon_operator(p,epsr,omega); F=lu(A)
        field=F\(im*omega*PHOTON_MU0*c.dl^2 .*source)
        amp=dot(probe,field); overlap=abs(amp)*1e6
        push!(overlaps,overlap); push!(fields,reshape(field,size(epsr)))
        if sensitivities
            adj=F'\probe
            pref=PHOTON_MU0*PHOTON_EPS0*omega^2*c.dl^2
            # d |probe'*E| / d epsilon, with A*E=b.
            g=abs(amp)==0 ? zeros(length(field)) : 1e6 .*real.((conj(amp)/abs(amp)).*conj.(adj).*field).*pref
            push!(gradients,11 .*vec(mask).*g)
        end
    end
    value=prod(overlaps)-c.penalty_weight*norm(penalty_density)
    grad=sensitivities ? overlaps[2].*gradients[1].+overlaps[1].*gradients[2] : Float64[]
    PhotonicsResult([value],epsr,(fields[1],fields[2]),grad)
end
function simulate_verbose(p::Photonics2D,x;sensitivities=false)
    rho=photon_design(p,x)
    physical,back=p.config.version==0 ? photon_filter(p,rho,p.config.max_beta) : (rho,identity)
    r=photon_forward(p,physical,rho;sensitivities=sensitivities)
    if sensitivities
        g=back(r.sensitivities)
        norm(rho)>0 && (g .-= p.config.penalty_weight.*vec(rho)./norm(rho))
        return PhotonicsResult(r.objective_values,r.permittivity,r.fields,g)
    end
    r
end
"""Adam ascent with blur/projection continuation. Returns an evaluated physical
v1 density, so simulate(result.design) reproduces the final history value.
"""
function optimize(p::Photonics2D,start=first(random_design(p));max_iter=p.config.num_optimization_steps)
    max_iter isa Integer && max_iter>=0 || throw(ArgumentError("Invalid iteration count"))
    p.config.version==1 || throw(ArgumentError("Photonics optimization supports v1; v0 is available for frozen simulation only"))
    rho=photon_design(p,start); c=p.config; B=disk_blur_matrix(size(rho),c.blur_radius)
    history=OptiStep[]; m=zeros(length(rho)); v=copy(m); phys=copy(rho)
    initial=simulate(p,rho); evaluations=1
    push!(history,OptiStep(0,initial,vec(copy(rho)),vec(copy(rho)),only(initial)))
    for t in 1:max_iter
        beta=c.initial_beta+(c.max_beta-c.initial_beta)*(t/max_iter)^2
        phys,back=photon_filter(p,rho,beta;blur=B)
        r=photon_forward(p,phys,phys;sensitivities=true); evaluations+=1
        g=r.sensitivities
        norm(phys)>0 && (g .-= c.penalty_weight.*vec(phys)./norm(phys))
        g=back(g)
        push!(history,OptiStep(t,copy(r.objective_values),vec(copy(phys)),vec(copy(phys)),only(r.objective_values)))
        # Upstream records the physical field before each Adam update. The final
        # returned field is that last recorded design, not an unscored extra step.
        m=0.9.*m.+0.1.*g; v=0.999.*v.+0.001.*g.^2
        rho=reshape(clamp.(vec(rho).+c.step_size.*(m./(1-0.9^t))./(sqrt.(v./(1-0.999^t)).+1e-8),0,1),size(rho))
    end
    final=simulate(p,phys); evaluations+=1
    NativeOptimizationResult(phys,final,history,evaluations,true,"Native Adam photonics search completed")
end
