include("../../../../ADSEMCOL/test/test_ConvectionDiffusion/test_ConvectionDiffusion.jl")
include("TISolver.jl")

#Exponential boundary layer in space, tanh in time.

function ExponentialBoundaryLayer(; 
    a_0::Float64=0.0, a_u::Float64=0.5, epsilon::Float64=2e-2, B::Float64=0.1, 
    deltax::Float64=epsilon, hpmin::Float64=0.5*deltax, Nx::Int=50, FesOrder::Int=5, 
    #
    AndersonUpdateType::Int=2, AndersonMemory::Int=400, 
    PrecondType::String="L", LSType::String="BlockJacobi", 
    MaxIter::Int=100, UseExact::Int=-1, 
    #
    PlotFig::Bool=false, wFig::Float64=9.50, hFig::Float64=6.50, 
    #
    SaveRes::Bool=true, 
    #
    SC::Int=0)
    
    #---------------------------------------------------------------------
    #PROBLEM DATA:
    
    #NOTE: The argument of the functions can be AbstractArray, and hence the output 
    #is a type-unstable AbstractArray. However, when FunctionWrapper is used, the 
    #argument is going to be <:AMF64 and the output a Matrix{Float64}.
    
    #Theoretical solution:
    function tfun(t::Float64)
        return 1.0
#         return 0.5+0.5*tanh((t-0.5)/deltat)
    end
    function dtfun(t::Float64)
        return 0.0
#         return 0.5/cosh((t-0.5)/deltat)^2 * 1.0/deltat
    end

    #In the steady state
    #   u   = x - (exp((x-1)/delta)-exp(-1/delta))/(1.0-exp(-1/delta))
    #       = x + c1*exp((x-1)/delta) + c2 
    c1      = -1.0/(1.0-exp(-1.0/deltax))
    c2      = exp(-1.0/deltax)/(1.0-exp(-1.0/deltax))
    function utheor(t::Float64, x::Vector{<:AAF64})
    
        #=
        #Try this with hp0=0.1, FesOrder=3, AnisoOrder=2 to plot G_K and mathcal{G}_K:
        u   = @. 0.5*x[2]^6 + 2.0*x[2]^1*x[1]^5 - 1.5*x[2]^3*x[1]^3
        return [u]
        =#
        
        u   = @avxt @. tfun(t) * 
                    (x[1]+c1*exp((x[1]-1.0)/deltax)+c2) *
                    (x[2]+c1*exp((x[2]-1.0)/deltax)+c2) + 1.0
        return [u]
        
    end
    function dk_utheor(t::Float64, x::Vector{<:AAF64})
    
        u       = utheor(t,x)[1]
        du_dt   = @avxt @. dtfun(t) * 
                    (x[1]+c1*exp((x[1]-1.0)/deltax)+c2) *
                    (x[2]+c1*exp((x[2]-1.0)/deltax)+c2)
        du_dx   = @avxt @. tfun(t) * 
                    (1.0+c1*exp((x[1]-1.0)/deltax)/deltax) *
                    (x[2]+c1*exp((x[2]-1.0)/deltax)+c2)
        du_dy   = @avxt @. tfun(t) * 
                    (x[1]+c1*exp((x[1]-1.0)/deltax)+c2) *
                    (1.0+c1*exp((x[2]-1.0)/deltax)/deltax)
        d2u_dx2 = @avxt @. tfun(t) * 
                    (c1*exp((x[1]-1.0)/deltax)/deltax^2) *
                    (x[2]+c1*exp((x[2]-1.0)/deltax)+c2)
        d2u_dy2 = @avxt @. tfun(t) * 
                    (x[1]+c1*exp((x[1]-1.0)/deltax)+c2) *
                    (c1*exp((x[2]-1.0)/deltax)/deltax^2)
        
        return (du_dt, du_dx, du_dy, d2u_dx2, d2u_dy2)
        
    end
#     uplot_min   = 1.0
#     uplot_max   = 2.0
    uplot_min   = 0.0
    uplot_max   = 1.0
    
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
    
        epsilon0    = @avxt @. B*epsilon*u[1]+epsilon
        return [ epsilon0 ]
        
    end
    function depsilonfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
        depsilon0   = @avxt @. 0.0*u[1]+B*epsilon
        return [ depsilon0 ]
        
    end
    
    #Reaction terms:
    function Qfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
        uth                                     = utheor(t,x)[1]
        du_dt, du_dx, du_dy, d2u_dx2, d2u_dy2   = dk_utheor(t,x)
        
        #Q = u_t + a*u_x - epsilon*u_xx
        Q0          = @avxt @. du_dt + (2*a_u*uth+a_0)*(du_dx + du_dy) - 
                        (epsilon+B*epsilon*uth)*(d2u_dx2+d2u_dy2) - 
                        B*epsilon * (du_dx*du_dx + du_dy*du_dy)
        return [ 0.0*x[1] ]
#         return [ Q0 ]
        
    end
    function dQfun(t::Float64, x::Vector{<:AAF64}, u::Vector{<:AAF64})
    
       return [ 0.0*u[1] ]
        
    end
    
    #Boundary conditions:
#     function uDir(t::Float64, x::Vector{<:AAF64})
#         return utheor(t,x)
#     end
    function uDir1(t::Float64, x::Vector{<:AAF64})
        return [ 0.0*x[1] .+ 1.0 ]
    end
    function uDir0(t::Float64, x::Vector{<:AAF64})
        return [ 0.0*x[1] .+ 0.0 ]
    end
    function qNeum2(t::Float64, x::Vector{<:AAF64})
        #Condition at boundary 2:
        # q= -epsilon*du/dx
        dku         = dk_utheor(t,x)
        return [-epsilon*dku[2]]
    end
    function qNeum3(t::Float64, x::Vector{<:AAF64})
        #Condition at boundary 3:
        # q= -epsilon*du/dy
        dku         = dk_utheor(t,x)
        return [-epsilon*dku[3]]
    end
    BC_Dir          = Dirichlet(FWt11((t,x)->uDir(t,x)))
    BC_Dir0         = Dirichlet(FWt11((t,x)->uDir0(t,x)))
    BC_Dir1         = Dirichlet(FWt11((t,x)->uDir1(t,x)))
    BC_Neum2        = Neumann(FWt11((t,x)->qNeum2(t,x)))
    BC_Neum3        = Neumann(FWt11((t,x)->qNeum3(t,x)))
    
    #Structure with convection--diffusion problem data:
    ProblemData     = SCD(  FWt21((t,x,u)->afun(t,x,u)), 
                            FWt21((t,x,u)->epsilonfun(t,x,u)),
                            FWt21((t,x,u)->Qfun(t,x,u)), 
                            FWt21((t,x,u)->dafun(t,x,u)), 
                            FWt21((t,x,u)->depsilonfun(t,x,u)),
                            FWt21((t,x,u)->dQfun(t,x,u)) )
    
    #Mesh:
#     MeshFile            = "$(@__DIR__)/../../temp/ExponentialBoundaryLayer_AMA_SC$(SC).db"
#     MeshFile            = "$(@__DIR__)/../../temp/ExponentialBoundaryLayer_SC$(SC).geo"
#     NX                  = Int(ceil(1.0/(hp0*FesOrder)))
#     TrMesh_Rectangle_Create!(MeshFile, 0.0, 1.0, NX, 0.0, 1.0, NX)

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
    
    #----------------------------------------------------------
    #INITIAL CONDITION:
    
    t_ini                   = time()
    
    #Create solver structure:
    solver                  = LIRKHyp_Start(ProblemData)
    solver.ProblemName      = "ExponentialBoundaryLayer"
    solver.SC               = SC
    solver.MeshFile         = ""
    solver.nBounds          = 4
    solver.FesOrder         = FesOrder
    solver.tf               = 0.0
    solver.TolA_min         = 1e-12
    solver.LSType           = LSType
    solver.LS_iters_max     = MaxIter
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> utheor(0.0,x)) 
#     solver.BC           = [ BCW(BC_Dir), BCW(BC_Neum2), BCW(BC_Neum3), BCW(BC_Dir) ]
#     solver.BC           = [ BCW(BC_Dir), BCW(BC_Dir), BCW(BC_Dir), BCW(BC_Dir) ]
    solver.BC           = [ BCW(BC_Dir1), BCW(BC_Dir0), BCW(BC_Dir0), BCW(BC_Dir1) ]
    
    #Initial condition:
#     ConvFlag            = LIRKHyp_InitialCondition!(solver)
    ConvFlag            = Steady_State_SetUpMesh!(solver, mesh)
    
    #Compute Lq error:
    errLq,              = LqError(solver, FW11((x) -> utheor(solver.t, x)), q=2)
    hmean               = 2.0*sqrt(solver.Omega/solver.mesh.nElems/TrElem_Area)
    errL2L2             = errLq
    etaL2L2             = solver.etaS
    uP                  = GetPolynomials(solver.u, solver.fes)
    umin                = minimum(uP[1])
    umax                = maximum(uP[1])
    println("h=", sprintf1("%.2e",hmean), 
            ", eta_S=", sprintf1("%.2e",solver.etaS),
            ", e_S=", sprintf1("%.2e",errLq),
            ", eta_L2L2=", sprintf1("%.2e",etaL2L2),
            ", e_L2L2=", sprintf1("%.2e",errL2L2),
            ", umin=", sprintf1("%.2e",umin),
            ", umax=", sprintf1("%.2e",umax),
            ", umax-umin=", sprintf1("%.2e",umax-umin),
            ", time=", time()-t_ini)
                
    #Function to plot solution:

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
    solver.uv[1:nDofP]  .= 1.0
    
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
                            uv_exact=uv_exact)
                            
#     display(ConvFlag)
#     display(pnorms)
#     display(gnorms)
#     display(errs)
    
    #Plot gnorm vs iter
    viter               = Vector(0:length(gnorms)-1)
    if PlotFig
        
        figv                = Vector{Figure}(undef,2)
        for ii=1:length(figv)
            figv[ii]        = figure()
        end
        
        figure(figv[1].number)
        PyPlot.cla()
        PlotContour(solver.u[1], solver.fes, zv=linspace(uplot_min, uplot_max, 100))
#             PlotContour(solver.u[1].-utheor(solver.t,[zeros(1), zeros(1)])[1], solver.fes)
#             PlotMesh!(solver.mesh, color="k")
        axis("equal")
        if false
            savefig("$(VideosUbi)SC$(SC)_Contour_$(nb_SaveFig).png", dpi=800, pad_inches=0)
        end
        
        figure(figv[2].number)
        PyPlot.cla()
        PlotContour(solver.u[1], solver.fes, zv=linspace(uplot_min, uplot_max, 100), cmap="jet")
        PlotMesh!(solver.mesh, color="w")
        axis("equal")
        if false
            savefig("$(VideosUbi)SC$(SC)_Mesh_$(nb_SaveFig).png", dpi=800, pad_inches=0)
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
        save("$(ResUbi)LIRKHyp_SC$(SC).jld2", "StudyCase", "ExponentialBoundaryLayer",
            "a_0", a_0, "a_u", a_u, "epsilon", epsilon, "B", B, "deltax", deltax, 
            "hpmin", hpmin, "Nx", Nx, "solver", save(solver), 
            "fnorms", fnorms, "gnorms", gnorms, "pnorms", pnorms, "errs", errs)
    end
    
    #Compute Lq error:
    errLq,              = LqError(solver, FW11((x) -> utheor(solver.t, x)), q=2)
    hmean               = 2.0*sqrt(solver.Omega/solver.mesh.nElems/TrElem_Area)
    errL2L2             = errLq
    etaL2L2             = solver.etaS
    uP                  = GetPolynomials(solver.u, solver.fes)
    umin                = minimum(uP[1])
    umax                = maximum(uP[1])
    println("h=", sprintf1("%.2e",hmean), 
            ", eta_S=", sprintf1("%.2e",solver.etaS),
            ", e_S=", sprintf1("%.2e",errLq),
            ", eta_L2L2=", sprintf1("%.2e",etaL2L2),
            ", e_L2L2=", sprintf1("%.2e",errL2L2),
            ", umin=", sprintf1("%.2e",umin),
            ", umax=", sprintf1("%.2e",umax),
            ", umax-umin=", sprintf1("%.2e",umax-umin),
            ", time=", time()-t_ini)

    return solver
    
end

