include("../../../../ADSEMCOL/test/test_CompressibleFlow/test_CompressibleFlow.jl")
include("TISolver.jl")

#Exponential boundary layer in space, tanh in time.

function SWBLI(;
    M0::Float64=2.0, Ly::Float64=0.5, ximp::Float64=0.5, Re::Float64=1e4, 
    Pr::Float64=0.72, delta_shock::Float64=1.0/Re, 
    beta_deg::Float64=32.6, gamma::Float64=1.4, 
    #
    hpmin::Float64=0.3*delta_shock, Nx::Int=50, FesOrder::Int=5, 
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
    
    #Pre-shock conditions:
    rho0        = 1.0
    p0          = 1.0
    RT0         = p0/rho0
    u0          = M0*sqrt(gamma*RT0)
    
    #Post-shock conditions:
    p1, rho1, u1, v1    = rankine_hugoniot_oblique(p0, rho0, u0, gamma, pi/180*beta_deg)
    display(p1)
    display(rho1)
    display(u1)
    display(v1)
    
    #Find xtop:
    xtop        = ximp - Ly*cotd(beta_deg)
    if xtop<0.0
        error("x_top must be positive")
    end
    
    function uLeft(t::Float64, x::Vector{<:AAF64})
        rho         = @. 0.0*x[1] + rho0
        rhovx       = @. 0.0*x[1] + rho0*u0
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
#     function uBottom(t::Float64, x::Vector{<:AAF64})
#         return 
#     end
    function uRight(t::Float64, x::Vector{<:AAF64})
        return [ 0.0*x[1] .+ p1 ]
    end
    function uTop(t::Float64, x::Vector{<:AAF64})
        rho     = @. SmoothHeaviside(x[1]-xtop, delta_shock, rho0, rho1)
        rhovx   = @. SmoothHeaviside(x[1]-xtop, delta_shock, rho0*u0, rho1*u1)
        rhovy   = @. SmoothHeaviside(x[1]-xtop, delta_shock, 0.0, rho1*v1)
        rhoE0   = p0/(gamma-1.0) + 0.5*rho0*u0^2
        rhoE1   = p1/(gamma-1.0) + 0.5*rho1*(u1^2+v1^2)
        rhoE    = @. SmoothHeaviside(x[1]-xtop, delta_shock, rhoE0, rhoE1)
#         figure()
#         plot(x[1], rho, ".b")
#         display(xtop)
#         error("")
        return [ rho, rhovx, rhovy, rhoE ]
    end
    BC_left         = SupersonicInlet1(FWt11((t,x)->uLeft(t,x)))
#     BC_bottom       = SlipAdiabatic()
#     BC_right        = DoNothing1()
    BC_right        = SubsonicOutlet1(FWt11((t,x)->uRight(t,x)))
    BC_top          = SupersonicInlet1(FWt11((t,x)->uTop(t,x)))
    #DEBUG:
#     BC_left         = SupersonicInlet1(FWt11((t,x)->uLeft(t,x)))
#     BC_bottom       = BC_left
    BC_bottom       = BC_top
#     BC_right        = BC_left
#     BC_top          = BC_left

    #Initial guess:
    function u0fun(x::Vector{<:AAF64})
        return uTop(0.0, x)
    end
        
    #Structure with gas data:
    GasModel                = GasIdeal()
    GasModel.gamma          = gamma
    GasModel.epsilon        = 1e-3
    GasModel.nu             = u0*1.0/Re
    GasModel.beta           = 0.0
    GasModel.kappa_rho_cv   = GasModel.nu/Pr * gamma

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
    tv                  = zeros(Nx+1)
    tv[1]               = 0.0
    for ii=1:Nx-1
        helem           = hmin*elems_ratio^(ii-1)
        tv[ii+1]        = tv[ii] + helem
    end
    tv[Nx+1]            = 1.0
    #Create mesh:
    xv                  = @. $vcat(0.5-0.5*tv[Nx+1:-1:2], 0.5+0.5*tv)
    yv                  = @. Ly*tv
    mesh                = TrMesh_CreateFromGrid(xv, yv)
#     mesh                = TrMesh_CreateFromGrid(linspace(0.0, 1.0, 2*Nx), linspace(0.0, Ly, Nx))
    
    #----------------------------------------------------------
    #INITIAL CONDITION:
    
    t_ini                   = time()
    
    #Create solver structure:
    solver                  = LIRKHyp_Start(GasModel)
    solver.ProblemName      = "SWBLI"
    solver.SC               = SC
    solver.MeshFile         = ""
    solver.nBounds          = 4
    solver.FesOrder         = FesOrder
    solver.tf               = 0.0
    solver.TolA_min         = 1e-12
    solver.LSType           = LSType
    solver.LS_iters_max     = MaxIter
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> u0fun(x)) 
    solver.BC           = [ BCW(BC_bottom), BCW(BC_right), BCW(BC_top), BCW(BC_left) ]
    
    #Initial condition:
#     ConvFlag            = LIRKHyp_InitialCondition!(solver)
    ConvFlag            = Steady_State_SetUpMesh!(solver, mesh)
    
#     figure()
#     plot(solver.mesh)

    #----------------------------------------------------------
    #TEST SOLVER:
    
    #Impose exact solution:
    uv_exact            = NaN*1.0*solver.uv
#     if UseExact>=0
#         FileName        = "$(ResUbi)LIRKHyp_SC$(UseExact).jld2"
#         if a_0!=load(FileName, "a_0")
#             error("check arguments")
#         elseif a_u!=load(FileName, "a_u")
#             error("check arguments")
#         elseif epsilon!=load(FileName, "epsilon")
#             error("check arguments")
#         elseif B!=load(FileName, "B")
#             error("check arguments")
#         elseif deltax!=load(FileName, "deltax")
#             error("check arguments")
#         elseif hpmin!=load(FileName, "hpmin")
#             error("check arguments")
#         elseif Nx!=load(FileName, "Nx")
#             error("check arguments")
#         end
#         uv_exact        .= load(FileName, "solver").uv
#     end
    
    #Starting guess:
    nDofP               = solver.fes.PSpace.nDof
    NodesCoords         = solver.fes.PSpace.NodesCoords
    xm                  = [ Matrix{Float64}(NodesCoords[:,1]), 
                            Matrix{Float64}(NodesCoords[:,2]) ]
    solver.uv           .= 0.0
    u0_Nodes            = u0fun(xm)
    for II=1:solver.nVars
        solver.u[II][1:nDofP]  .= u0_Nodes[II][:]
    end
    
    #Make up exact solution to the semi-discrete problem:
#     uv_exact            = 0.0*solver.uv
#     nDofP               = solver.fes.PSpace.nDof
#     NodesCoords         = solver.fes.PSpace.NodesCoords
#     xm                  = [ Matrix{Float64}(NodesCoords[:,1]), 
#                             Matrix{Float64}(NodesCoords[:,2]) ]
#     uv_exact[1:nDofP]   .= utheor(0.0, xm)[1][:]
    
    
    # Solution of  the steady state
    ConvFlag, fnorms, pnorms, 
        gnorms, errs,   = Steady_State_Solve!(solver,
                            AndersonUpdateType=AndersonUpdateType, 
                            AndersonMemory=AndersonMemory, 
                            PrecondType=PrecondType, 
                            uv_exact=uv_exact, 
                            tau=Inf)
                            
#     display(ConvFlag)
#     display(pnorms)
#     display(gnorms)
#     display(errs)
    
    #Plot gnorm vs iter
    viter               = Vector(0:length(gnorms)-1)
    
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
        save("$(ResUbi)LIRKHyp_SC$(SC).jld2", "StudyCase", "SWBLI",
            "M0", M0, "Ly", Ly, "ximp", ximp, "Re", Re, "Pr", Pr, 
            "delta_shock", delta_shock, "beta_deg", beta_deg, "gamma", gamma, 
            "hpmin", hpmin, "Nx", Nx, "solver", save(solver), 
            "fnorms", fnorms, "gnorms", gnorms, "pnorms", pnorms, "errs", errs)
    end
    
    #Plot results?
    #Function to plot solution:
    figv                = Vector{Figure}(undef,2)
    if PlotFig
        for ii=1:length(figv)
            figv[ii]    = figure()
        end

        figure(figv[1].number)
        PyPlot.cla()
        PlotContour(solver.u[1], solver.fes)
#             PlotContour(solver.u[1].-utheor(solver.t,[zeros(1), zeros(1)])[1], solver.fes)
#             PlotMesh!(solver.mesh, color="k")
        axis("equal")
        if SaveFig
            savefig("$(VideosUbi)SC$(SC)_Contour_$(nb_SaveFig).png", dpi=800, pad_inches=0)
        end
        
        figure(figv[2].number)
        PyPlot.cla()
        PlotContour(solver.u[1], solver.fes, cmap="jet")
        PlotMesh!(solver.mesh, color="w")
        axis("equal")
        if SaveFig
            savefig("$(VideosUbi)SC$(SC)_Mesh_$(nb_SaveFig).png", dpi=800, pad_inches=0)
        end
        
    end
    
    return solver
    
end

function rankine_hugoniot_oblique(p0, rho0, u0, gamma, beta_inc; descending::Bool=true)
    
    M0  = u0/sqrt(gamma*p0/rho0)
    
    sβ, cβ = sincos(beta_inc)
    M0n = M0 * sβ
    M0n2 = M0n^2

    p1 = p0 * (1.0 + (2.0 * gamma / (gamma + 1.0)) * (M0n2 - 1.0))
    rho1 = rho0 * ((gamma + 1.0) * M0n2) / ((gamma - 1.0) * M0n2 + 2.0)

    # Fracción de cambio en la componente normal
    du_factor = 2.0 * (M0n2 - 1.0) / ((gamma + 1.0) * M0^2)
    u1 = u0 * (1.0 - du_factor)

    sign_v = descending ? -1.0 : 1.0
    v1 = sign_v * u0 * du_factor * (cβ / sβ)   # o bien -u0 * (1.0 - rho0 / rho1) * sβ * cβ

    return (; p1, rho1, u1, v1)
end
