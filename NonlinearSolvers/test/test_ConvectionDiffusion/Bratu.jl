include("../../../../ADSEMCOL/test/test_ConvectionDiffusion/test_ConvectionDiffusion.jl")
include("TISolver.jl")

function Bratu(; hpmin::Float64=1e-5, Nx::Int=50, FesOrder::Int=5, 
    alpha::Float64=1.0, epsilon::Float64=1.0, lambda::Float64=1.0,
    #
    AndersonUpdateType::Int=2, AndersonMemory::Int=400, 
    PrecondType::String="L", LSType::String="BlockJacobi", 
    MaxIter::Int=100, UseExact::Int=-1, 
    #
    PlotFig::Bool=false, wFig::Float64=9.50, hFig::Float64=6.50, 
    SaveFig::Bool=false,
    #
    SaveRes::Bool=true,
    #
    SC::Int=0)
    
    #---------------------------------------------------------------------
    #PROBLEM DATA:
    
    #NOTE: The argument of the functions can be AbstractArray, and hence the output 
    #is a type-unstable AbstractArray. However, when FunctionWrapper is used, the 
    #argument is going to be <:AMF64 and the output a Matrix{Float64}.
    
    #Velocity:
    function afun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
        
        a1  = @avxt @. 0.0*x[1]+alpha
        a2  = @avxt @. 0.0*x[1]+0.0

        return [a1, a2]
    end
    function dafun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
        
        da1  = @avxt @. 0.0*u[1]+0.0
        da2  = @avxt @. 0.0*u[1]+0.0

        return [da1, da2]
    end
    
    #Viscosity:
    function epsilonfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
        epsilon0    = @avxt @. 0.0*x[1]+epsilon
        return [ epsilon0 ]
        
    end
    function depsilonfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
        depsilon0   = @avxt @. 0.0*x[1]+0.0
        return [ depsilon0 ]
        
    end
    
    #Reaction terms:
    function Qfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
        Q0          =  @. lambda*exp(u[1])
        return [ Q0 ]
        
    end
    function dQfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
        
       dQ0du        =  @. lambda*exp(u[1])
       return [ dQ0du ]
        
    end
    
    #Initial condition
    function u0(t::Float64, x::Vector{<:AAF64})
        
        return [@avxt @. 0.0*x[1] + 0.0] 
        
    end
    
    #Boundary conditions:
    function uDir(t::Float64, x::Vector{<:AAF64})
        return [@avxt @. 0.0*x[1] + 0.0]
    end
    BC_Dir          = Dirichlet(FWt11((t,x)->uDir(t,x)))
    
    #Structure with convection--diffusion problem data:
    ProblemData     = SCD(  FWt21((t,x,u)->afun(t,x,u)), 
                            FWt21((t,x,u)->epsilonfun(t,x,u)),
                            FWt21((t,x,u)->Qfun(t,x,u)), 
                            FWt21((t,x,u)->dafun(t,x,u)), 
                            FWt21((t,x,u)->depsilonfun(t,x,u)),
                            FWt21((t,x,u)->dQfun(t,x,u)) )
    
    #Mesh:
#     xv                  = linspace(0.0, 1.0, Nx+1)
#     yv                  = linspace(0.0, 1.0, Nx+1)
#     mesh                = TrMesh_CreateFromGrid(xv, xv)
    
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
    xv2                 = vcat(0.5*xv[1:Nx+1], 1.0.-0.5*xv[Nx:-1:1])
    xv2                 = xv2[1:2:2*Nx+1]
    #Create mesh:
    mesh                = TrMesh_CreateFromGrid(xv2, xv2)
    
    #----------------------------------------------------------
    #INITIAL CONDITION:
    
    #Create solver structure:
    solver                  = LIRKHyp_Start(ProblemData)
    solver.ProblemName      = "Bratu"
    solver.SC               = SC
    solver.MeshFile         = ""
    solver.nBounds          = 4
    solver.FesOrder         = FesOrder
    solver.tf               = 0.0   #Steady-state problem
    solver.TolA_min         = 1e-12
    solver.LSType           = LSType
    solver.LS_iters_max     = MaxIter
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> u0(0.0,x)) 
    solver.BC           = [ BCW(BC_Dir), BCW(BC_Dir), BCW(BC_Dir), BCW(BC_Dir) ]
    
    #Initial condition:
#     ConvFlag            = LIRKHyp_InitialCondition!(solver)
    ConvFlag            = Steady_State_SetUpMesh!(solver, mesh)
    
    #Starting guess:
    nDofP               = solver.fes.PSpace.nDof
    solver.uv           .= 0.0
    solver.uv[1:nDofP]  .= 1.0
    
    #Impose exact solution:
    uv_exact            = NaN*1.0*solver.uv
    if UseExact>=0
        FileName        = "$(ResUbi)LIRKHyp_SC$(UseExact).jld2"
        if alpha!=load(FileName, "alpha")
            error("check arguments")
        elseif epsilon!=load(FileName, "epsilon")
            error("check arguments")
        elseif lambda!=load(FileName, "lambda")
            error("check arguments")
        elseif Nx!=load(FileName, "Nx")
            error("check arguments")
        end
        uv_exact        .= load(FileName, "solver").uv
    end
    
    # Solution of  the steady state
    ConvFlag, fnorms, pnorms, 
        gnorms, errs,   = Steady_State_Solve!(solver,
                            AndersonUpdateType=AndersonUpdateType, 
                            AndersonMemory=AndersonMemory, 
                            PrecondType=PrecondType, 
                            uv_exact=uv_exact)
                            
    #Save results?
    if SaveRes 
        save("$(ResUbi)LIRKHyp_SC$(SC).jld2", "StudyCase", "Bratu",
            "alpha", alpha, "epsilon", epsilon, "lambda", lambda, "Nx", Nx, "solver", save(solver), 
            "fnorms", fnorms, "gnorms", gnorms, "pnorms", pnorms, "errs", errs)
    end
    
    #Plot gnorm vs iter
    viter               = Vector(0:length(gnorms)-1)
    
    #Plot norms:
    figure()
    semilogy(viter,gnorms, "b")
    semilogy(viter,pnorms, "g")
    semilogy(viter,fnorms, "r")
    semilogy(viter,errs, "c")
    xlabel(latexstring("Iter"))
    ylabel(latexstring("g"))
    grid("on")
    
    #Plot solution:
    if PlotFig
        figure()
        PlotNodes3D(solver, solver.model, "u", marker=".", markersize=1.0)
        xlabel(L"x")
        ylabel(L"y")
        zlabel(L"u")
        title("Bratu solution")
    end
    
end
