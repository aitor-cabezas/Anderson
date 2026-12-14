include("../../../../ADSEMCOL_0/test/test_ConvectionDiffusion/test_ConvectionDiffusion.jl")
include("TISolver.jl")

#Burgers(PlotFig=true, epsilon=1e2, MaxIter=400, AndersonMemory=20, AndersonUpdateType=2, PrecondType="R");

function Burgers(; 
    a_0::Float64=0.0, a_u::Float64=0.5, epsilon::Float64=2e-2, B::Float64=1.0, 
    hpmin::Float64=1e-4, Nx::Int=50, FesOrder::Int=10, 
    #
    AndersonUpdateType::Int=2, AndersonMemory::Int=400, 
    PrecondType::String="L", LSType::String="PILU0", 
    MaxIter::Int=100, UseExact::Int=-1, 
    #
    PlotFig::Bool=false, wFig::Float64=9.50, hFig::Float64=6.50, 
    #
    SaveRes::Bool=true, 
    #
    SC::Int=0)
    
    #---------------------------------------------------------------------
    #PROBLEM DATA:
    
    #Velocity:
    function afun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
        
        a1  = @avxt @. a_u*u[1]+a_0
        a2  = @avxt @. a_u*u[1]+a_0

        return [a1, a2]
    end
    function dafun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
        
        da1  = @avxt @. 0.0*u[1]+a_u
        da2  = @avxt @. 0.0*u[1]+a_u

        return [da1, da2]
    end
    
    #Viscosity:
    function epsilonfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
        epsilon0    = @avxt @. epsilon + B*epsilon*u[1]
        return [ epsilon0 ]
        
    end
    function depsilonfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
        depsilon0   = @avxt @. 0.0*u[1] + B*epsilon
        return [ depsilon0 ]
        
    end
    
    #Reaction terms:
    function Qfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
        return [ 0.0*x[1] ]
        
    end
    function dQfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
       return [ 0.0*u[1] ]
        
    end
    
    #Boundary conditions:
    function uDirB(t::Float64, x::Vector{<:AAF64})
#         return [ 2.0 .- x[1].^2 ]
        return [ 1.0 .+ 0.8*sin.(2*pi*x[1]) ] 
    end
    function uDirL(t::Float64, x::Vector{<:AAF64})
#         return [ 2.0 .- x[2].^2 ]
        return [ 1.0 .+ 0.8*sin.(2*pi*x[2]) ]
    end
    function uDir0(t::Float64, x::Vector{<:AAF64})
        return [ 0.0*x[1] .+ 1.0 ]
    end
    BC_Dir0         = Dirichlet(FWt11((t,x)->uDir0(t,x)))
    BC_DirB         = Dirichlet(FWt11((t,x)->uDirB(t,x)))
    BC_DirL         = Dirichlet(FWt11((t,x)->uDirL(t,x)))
    
    #Structure with convection--diffusion problem data:
    ProblemData     = SCD(  FWt21((t,x,u)->afun(t,x,u)), 
                            FWt21((t,x,u)->epsilonfun(t,x,u)),
                            FWt21((t,x,u)->Qfun(t,x,u)), 
                            FWt21((t,x,u)->dafun(t,x,u)), 
                            FWt21((t,x,u)->depsilonfun(t,x,u)),
                            FWt21((t,x,u)->dQfun(t,x,u)) )
    
    #Mesh:
    MeshFile            = "$(@__DIR__)/../../temp/ExponentialBoundaryLayer_AMA_SC$(SC).db"
#     MeshFile            = "$(@__DIR__)/../../temp/ExponentialBoundaryLayer_SC$(SC).geo"
#     NX                  = Int(ceil(1.0/(hp0*FesOrder)))
#     TrMesh_Rectangle_Create!(MeshFile, 0.0, 1.0, NX, 0.0, 1.0, NX)

    #=
    #Taylored mesh:
    hmin                = hpmin * FesOrder
    #Compute elems_ratio:
    elems_ratio         = (1.0/hmin)^(1/Nx)
    nIter               = 0
    while true
        f                   = (elems_ratio^Nx-1)/(elems_ratio-1) - 1.0/hmin
        J                   = Nx*elems_ratio^(Nx-1)/(elems_ratio-1) - (elems_ratio^Nx-1)/(elems_ratio-1)^2
        elems_ratio_new     = elems_ratio - J\f
        if abs(elems_ratio_new-elems_ratio)<1e-10
            break
        elseif nIter==100
            @warn "Not converged"
        end
        elems_ratio         = elems_ratio_new
        nIter               += 1
    end
    println("elems_ratio=", elems_ratio, ", h_max/h_min=", elems_ratio^(Nx-1))
    #Compute vectors:
    xv                  = zeros(Nx+1)
    xv[Nx+1]            = 1.0
    for ii=1:Nx-1
        helem           = hmin*elems_ratio^(ii-1)
        xv[Nx+1-ii]     = xv[Nx+2-ii] - helem
    end
    xv[1]               = 0.0
    #Create mesh:
    mesh                = TrMesh_CreateFromGrid(xv, xv)
    =#
    
    #----------------------------------------------------------
    #INITIAL CONDITION:
    
    t_ini                   = time()
    
    #Create solver structure:
    solver                  = LIRKHyp_Start(ProblemData)
    solver.ProblemName      = "Burgers"
    solver.SC               = SC
    solver.MeshFile         = MeshFile
    solver.nBounds          = 4
    solver.FesOrder         = FesOrder
    solver.tf               = 0.0
    solver.TolA_min         = 1e-12
    solver.LSType           = LSType
    solver.LS_iters_max     = MaxIter
    solver.SpaceAdapt       = false
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> [0.0*x[1]]) 
#     solver.BC           = [ BCW(BC_Dir), BCW(BC_Neum2), BCW(BC_Neum3), BCW(BC_Dir) ]
#     solver.BC           = [ BCW(BC_Dir), BCW(BC_Dir), BCW(BC_Dir), BCW(BC_Dir) ]
    solver.BC           = [ BCW(BC_DirB), BCW(BC_Dir0), BCW(BC_Dir0), BCW(BC_DirL) ]
    
    #Initial condition:
    ConvFlag            = LIRKHyp_InitialCondition!(solver)
#     ConvFlag            = Steady_State_SetUpMesh!(solver, mesh)

    #----------------------------------------------------------
    #TEST SOLVER:
    
    #Impose exact solution:
    uv_exact            = NaN*1.0*solver.uv
    if UseExact>=0
        FileName        = "$(ResUbi)LIRKHyp_SC$(UseExact).jld2"
        if a_0!=load(FileName, "a_0")
            error("check arguments")
        elseif a_u!=load(FileName, "a_u")
            error("check arguments")
        elseif epsilon!=load(FileName, "epsilon")
            error("check arguments")
        elseif B!=load(FileName, "B")
            error("check arguments")
        elseif deltax!=load(FileName, "deltax")
            error("check arguments")
        elseif hpmin!=load(FileName, "hpmin")
            error("check arguments")
        elseif Nx!=load(FileName, "Nx")
            error("check arguments")
        end
        uv_exact        .= load(FileName, "solver").uv
    end
    
    #Starting guess:
    nDofP               = solver.fes.PSpace.nDof
    solver.uv           .= 0.0
    solver.uv[1:nDofP]  .= 1.5    
    
    # Solution of  the steady state
    ConvFlag, fnorms, pnorms, 
        gnorms, errs,   = Steady_State_Solve!(solver,
                            AndersonUpdateType=AndersonUpdateType, 
                            AndersonMemory=AndersonMemory, 
                            PrecondType=PrecondType, 
                            uv_exact=uv_exact)
                            
#     display(ConvFlag)
#     display(pnorms)
#     display(gnorms)
#     display(errs)
    
    #Plot gnorm vs iter
    viter               = Vector(0:length(gnorms)-1)
    if PlotFig
        
        figv                = Vector{Figure}(undef,1)
        for ii=1:length(figv)
            figv[ii]        = figure()
        end
    
        figure(figv[1].number)
        PyPlot.cla()
        PlotContour(solver.u[1], solver.fes)
        PlotMesh!(solver.mesh, color="k")
        axis("equal")
        if false
            savefig("$(VideosUbi)SC$(SC)_Contour_$(nb_SaveFig).png", dpi=800, pad_inches=0)
        end
        
    end

    #Plot norms:
    figure()
#     semilogy(viter,fnorms./fnorms[1], "r")
#     semilogy(viter,gnorms./gnorms[1], "b")
#     semilogy(viter,pnorms./pnorms[1], "g")
    semilogy(viter,gnorms, "b")
    semilogy(viter,pnorms, "g")
    semilogy(viter,fnorms, "r")
    semilogy(viter,errs, "c")
    xlabel(latexstring("Iter"))
    ylabel(latexstring("g"))
    grid("on")
    
    #Save results?
    if SaveRes 
        save("$(ResUbi)LIRKHyp_SC$(SC).jld2", "StudyCase", "Burgers",
            "a_0", a_0, "a_u", a_u, "epsilon", epsilon, "B", B, 
            "hpmin", hpmin, "Nx", Nx, "solver", save(solver), 
            "fnorms", fnorms, "gnorms", gnorms, "pnorms", pnorms, "errs", errs)
    end
    
    #Compute Lq error:
    hmean               = 2.0*sqrt(solver.Omega/solver.mesh.nElems/TrElem_Area)
    uP                  = GetPolynomials(solver.u, solver.fes)
    umin                = minimum(uP[1])
    umax                = maximum(uP[1])
    println("h=", sprintf1("%.2e",hmean), 
            ", eta_S=", sprintf1("%.2e",solver.etaS),
            ", umin=", sprintf1("%.2e",umin),
            ", umax=", sprintf1("%.2e",umax),
            ", umax-umin=", sprintf1("%.2e",umax-umin),
            ", time=", time()-t_ini)

    return solver
    
end

