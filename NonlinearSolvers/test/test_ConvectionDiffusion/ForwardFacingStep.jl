include("../../../../ADSEMCOL/test/test_CompressibleFlow/test_CompressibleFlow.jl")
include("TISolver.jl")

#Exponential boundary layer in space, tanh in time.

function ForwardFacingStep(;
    M0::Float64=3.0, epsilon::Float64=0.0, nu::Float64=2e-2, kappa_rho_cv::Float64=4e-2, 
    tau::Float64=Inf, 
    #
    FesOrder::Int=5, hpmesh::Float64=0.01, 
    #
    AndersonUpdateType::Int=2, AndersonMemory::Int=400, 
    PrecondType::String="L", LSType::String="ILU0", 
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
    gamma       = 1.4
    rho0        = 1.0
    p0          = 1.0
    RT0         = p0/rho0
    u0          = M0*sqrt(gamma*RT0)
    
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
#     function uRight(t::Float64, x::Vector{<:AAF64})
#         return [ 0.0*x[1] .+ p1 ]
#     end
#     function uTop(t::Float64, x::Vector{<:AAF64})
#         rho     = @. SmoothHeaviside(x[1]-xtop, delta_shock, rho0, rho1)
#         rhovx   = @. SmoothHeaviside(x[1]-xtop, delta_shock, rho0*u0, rho1*u1)
#         rhovy   = @. SmoothHeaviside(x[1]-xtop, delta_shock, 0.0, rho1*v1)
#         rhoE0   = p0/(gamma-1.0) + 0.5*rho0*u0^2
#         rhoE1   = p1/(gamma-1.0) + 0.5*rho1*(u1^2+v1^2)
#         rhoE    = @. SmoothHeaviside(x[1]-xtop, delta_shock, rhoE0, rhoE1)
#         return [ rho, rhovx, rhovy, rhoE ]
#     end
    BC_left         = SupersonicInlet1(FWt11((t,x)->uLeft(t,x)))
    BC_walls        = SlipAdiabatic()
    BC_right        = DoNothing1()
    
    #Initial guess:
    function u0fun(x::Vector{<:AAF64})
#         return uLeft(0.0, x)
        rho         = @. 0.0*x[1] + rho0
        rhovx       = @. 0.0*x[1] 
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
        
    #Create mesh:
    MeshFile                = "$(@__DIR__)/../../temp/SC$(SC).geo"
    xmeshv                  = [ 0.0, 0.6, 0.6, 3.0, 3.0, 0.0 ]
    ymeshv                  = [ 0.0, 0.0, 0.2, 0.2, 1.0, 1.0 ]
    hmesh                   = FesOrder*hpmesh
    TrMesh_Polygonal_Create!(MeshFile, xmeshv, ymeshv, hmesh)
    
    #Structure with gas data:
    GasModel                = GasIdeal()
    GasModel.gamma          = gamma
    GasModel.epsilon        = epsilon
    GasModel.nu             = nu
    GasModel.beta           = 0.0
    GasModel.kappa_rho_cv   = kappa_rho_cv
    
    #----------------------------------------------------------
    #INITIAL CONDITION:
    
    t_ini                   = time()
    
    #Create solver structure:
    solver                  = LIRKHyp_Start(GasModel)
    solver.ProblemName      = "ForwardFacingStep"
    solver.SC               = SC
    solver.MeshFile         = MeshFile
    solver.nBounds          = 6
    solver.FesOrder         = FesOrder
    solver.tf               = 0.0
    solver.TolA_min         = 1e-12
    solver.LSType           = LSType
    solver.LS_iters_max     = MaxIter
    solver.SpaceAdapt       = false
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> u0fun(x)) 
    solver.BC           = [ BCW(BC_walls), BCW(BC_walls), BCW(BC_walls), 
                            BCW(BC_right), BCW(BC_walls), BCW(BC_left) ]
    
    #Initial condition:
    ConvFlag            = LIRKHyp_InitialCondition!(solver)
#     ConvFlag            = Steady_State_SetUpMesh!(solver, mesh)
    
#     figure()
#     plot(solver.mesh)
#     error("")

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
                            tau=tau)
                            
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
#         save("$(ResUbi)LIRKHyp_SC$(SC).jld2", "StudyCase", "SWBLI",
#             "M0", M0, "Ly", Ly, "ximp", ximp, "Re", Re, "Pr", Pr, 
#             "delta_shock", delta_shock, "beta_deg", beta_deg, "gamma", gamma, 
#             "hpmin", hpmin, "Nx", Nx, "solver", save(solver), 
#             "fnorms", fnorms, "gnorms", gnorms, "pnorms", pnorms, "errs", errs)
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

function ForwardFacingStep2(;
    M0::Float64=3.0, epsilon::Float64=0.0, nu::Float64=2e-2, kappa_rho_cv::Float64=4e-2, 
    tau::Float64=Inf, 
    #
    t_f::Float64=0.01, TolT::Float64=1e-2, 
    #
    FesOrder::Int=5, hpmesh::Float64=0.01, 
    #
    AndersonUpdateType::Int=2, AndersonMemory::Int=400, 
    PrecondType::String="L", LSType::String="ILU0", 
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
    gamma       = 1.4
    rho0        = 1.0
    p0          = 1.0
    RT0         = p0/rho0
    u0          = M0*sqrt(gamma*RT0)
    
    function uLeft(t::Float64, x::Vector{<:AAF64})
        rho         = @. 0.0*x[1] + rho0
        rhovx       = @. 0.0*x[1] + rho0*u0*tanh(t/0.01)
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
    BC_left         = SupersonicInlet1(FWt11((t,x)->uLeft(t,x)))
    BC_walls        = SlipAdiabatic()
    BC_right        = DoNothing1()
    
    #Initial guess:
    function u0fun(x::Vector{<:AAF64})
#         return uLeft(0.0, x)
        rho         = @. 0.0*x[1] + rho0
        rhovx       = @. 0.0*x[1] 
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
        
    #Create mesh:
    MeshFile                = "$(@__DIR__)/../../temp/SC$(SC).geo"
    xmeshv                  = [ 0.0, 0.6, 0.6, 3.0, 3.0, 0.0 ]
    ymeshv                  = [ 0.0, 0.0, 0.2, 0.2, 1.0, 1.0 ]
    hmesh                   = FesOrder*hpmesh
    TrMesh_Polygonal_Create!(MeshFile, xmeshv, ymeshv, hmesh)
    
    #Structure with gas data:
    GasModel                = GasIdeal()
    GasModel.gamma          = gamma
    GasModel.epsilon        = epsilon
    GasModel.nu             = nu
    GasModel.beta           = 0.0
    GasModel.kappa_rho_cv   = kappa_rho_cv
    
    #----------------------------------------------------------
    #INITIAL CONDITION:
    
    t_ini                   = time()
    
    #Create solver structure:
    solver                  = LIRKHyp_Start(GasModel)
    solver.ProblemName      = "ForwardFacingStep"
    solver.SC               = SC
    solver.MeshFile         = MeshFile
    solver.nBounds          = 6
    solver.FesOrder         = FesOrder
    solver.tf               = t_f
    solver.TolA_min         = 1e-12
    solver.LSType           = LSType
    solver.LS_iters_max     = MaxIter
    solver.SpaceAdapt       = false
    solver.TolT             = TolT
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> u0fun(x)) 
    solver.BC           = [ BCW(BC_walls), BCW(BC_walls), BCW(BC_walls), 
                            BCW(BC_right), BCW(BC_walls), BCW(BC_left) ]
    
    #Initial condition:
    ConvFlag            = LIRKHyp_InitialCondition!(solver)

    #----------------------------------------------------------
    #MARCH IN TIME:
    
    #Open figures?
    figv                = Vector{Figure}(undef,1)
    if PlotFig
        for ii=1:length(figv)
            figv[ii]    = figure()
        end
    end
    
    #Loop:
    Nt      = 0
    while solver.t<t_f
    
        ConvFlag        = IRK_Step!(solver)
        if ConvFlag<=0
            break
        end
        Nt              += 1
        
        if PlotFig && mod(Nt, 5)==0
        
            figure(figv[1].number)
            PyPlot.cla()
            PlotContour(solver.u[1], solver.fes, cmap="jet")
            PlotMesh!(solver.mesh, color="w")
            if SaveFig
                savefig("$(VideosUbi)SC$(SC)_Contour_$(nb_SaveFig).png", dpi=800, pad_inches=0)
            end
            
        end
    
    end
    
    #Save results?
    if SaveRes 
#         save("$(ResUbi)LIRKHyp_SC$(SC).jld2", "StudyCase", "SWBLI",
#             "M0", M0, "Ly", Ly, "ximp", ximp, "Re", Re, "Pr", Pr, 
#             "delta_shock", delta_shock, "beta_deg", beta_deg, "gamma", gamma, 
#             "hpmin", hpmin, "Nx", Nx, "solver", save(solver), 
#             "fnorms", fnorms, "gnorms", gnorms, "pnorms", pnorms, "errs", errs)
    end
    
    #Plot results?
    
    
    return solver
    
end
