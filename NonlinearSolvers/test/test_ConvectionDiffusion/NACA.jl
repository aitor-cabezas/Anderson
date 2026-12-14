include("../../../../ADSEMCOL/test/test_CompressibleFlow/test_CompressibleFlow.jl")
include("TISolver.jl")

function NACA(;
    M0::Float64=0.5, epsilon::Float64=0.0, nu::Float64=2e-2, kappa_rho_cv::Float64=4e-2, 
    tau::Float64=Inf, lambda::Float64=1.0, 
    #
    FesOrder::Int=5, hpNACA::Float64=0.005, hpBound::Float64=0.05, 
    SpaceAdapt::Bool=false, TolS::Float64=1e-4, 
    #
    AndersonUpdateType::Int=2, AndersonMemory::Int=400, 
    PrecondType::String="L", LSType::String="PILU0", 
    MaxIter::Int=100, UseExact::Int=-1, StartFrom::Int=-1, 
    #
    PlotFig::Bool=false, 
    PlotVars::Vector{String}=["M", "v", "p"], wFig::Float64=9.50, hFig::Float64=6.50, 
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
    
    #Upwind conditions:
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
    function uRight(t::Float64, x::Vector{<:AAF64})
        p           = @. 0.0*x[1] + p0
        return [ p ]
    end
    BC_left         = SubsonicInlet1(FWt11((t,x)->uLeft(t,x)))
    BC_right        = SubsonicOutlet1(FWt11((t,x)->uRight(t,x)))
#     BC_left         = SupersonicInlet1(FWt11((t,x)->uLeft(t,x)))
#     BC_right        = SupersonicOutlet1()
    BC_walls        = SlipAdiabatic()
    BC_airf         = NoSlipAdiabatic()
    
    #Initial guess and function to adapt the mesh:
    function u0fun(x::Vector{<:AAF64})
        rho         = @. 0.0*x[1] + rho0
        rhovx       = @. 0.0*x[1] + 1.0*rho0*u0
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
    function uAMAfun(x::Vector{<:AAF64})
        r           = @. sqrt((x[1]-0.5)^2 + x[2]^2)
        rho         = @. rho0 + exp(-(r-0.5)/0.01)
        rhovx       = @. 0.0*x[1] + 1.0*rho0*u0
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
    
    #Create mesh:
    MeshFile                = "$(@__DIR__)/../../temp/SC$(SC).geo"
    TrMesh_NACA_Create!(MeshFile, hBound=FesOrder*hpBound, hNACA=FesOrder*hpNACA, 
        B1=1.0, B2=2.0)
#     MeshFile                = "$(@__DIR__)/../../temp/cylinder.geo"
    
    #Structure with gas data:
    GasModel                = GasIdeal()
    GasModel.gamma          = gamma
    GasModel.epsilon        = 0*epsilon
    GasModel.nu             = nu
    GasModel.beta           = 0.0
    GasModel.kappa_rho_cv   = kappa_rho_cv
    
    #----------------------------------------------------------
    #INITIAL CONDITION:
    
    t_ini                   = time()
    
    #Create solver structure:
    solver                  = LIRKHyp_Start(GasModel)
    solver.ProblemName      = "NACA"
    solver.SC               = SC
    solver.MeshFile         = MeshFile
    solver.nBounds          = 5
    solver.FesOrder         = FesOrder
    solver.tf               = 0.0
    solver.TolA_min         = 1e-12
    solver.LSType           = LSType
    solver.LS_iters_max     = MaxIter
    solver.SpaceAdapt       = SpaceAdapt
    solver.TolS_max         = TolS
    solver.TolS_min         = 0.0
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> uAMAfun(x)) 
    solver.BC           = [ BCW(BC_walls), BCW(BC_right), BCW(BC_walls), 
                            BCW(BC_left), BCW(BC_airf) ]
    
    #Set up solver:
    ConvFlag            = LIRKHyp_InitialCondition!(solver)
    
    figure()
    plot(solver.mesh)
    error("")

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
    if StartFrom>=0
        FileName0           = "$(ResUbi)LIRKHyp_SC$(StartFrom).jld2"
        solver0             = load(FileName0, "solver")
        solver.uv           .= solver0.uv
    else 
        nDofP               = solver.fes.PSpace.nDof
        NodesCoords         = solver.fes.PSpace.NodesCoords
        xm                  = [ Matrix{Float64}(NodesCoords[:,1]), 
                                Matrix{Float64}(NodesCoords[:,2]) ]
        solver.uv           .= 0.0
        u0_Nodes            = u0fun(xm)
        for II=1:solver.nVars
            solver.u[II][1:nDofP]  .= u0_Nodes[II][:]
        end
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
                            tau=tau, lambda=lambda, epsilon=1*epsilon)
                            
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
        save("$(ResUbi)LIRKHyp_SC$(SC).jld2", "StudyCase", "NACA",
            "M0", M0, "epsilon", epsilon, "nu", nu, "kappa_rho_cv", kappa_rho_cv, 
            "tau", tau, "hpNACA", hpNACA, "hpBound", hpBound, 
            "solver", save(solver), 
            "fnorms", fnorms, "gnorms", gnorms, "pnorms", pnorms, "errs", errs)
    end
    
    #Plot results?
    #Function to plot solution:
    if PlotFig
        
        mFig        = length(PlotVars)
        nFig        = 1
        fig         = PyPlotSubPlots(mFig, nFig, left=0.9, right=0.4, bottom=1.1, top=1.0, 
                        w=wFig, h=hFig)
        
        #Loop plot variables:
        for ii=1:length(PlotVars)
            PyPlot.subplot(mFig, nFig, ii)
            PyPlot.cla()
            v_plot  = PlotContour(solver, solver.model, PlotVars[ii])
            PlotMesh!(solver.mesh, color="w")
            title(latexstring(LatexString(GasModel, PlotVars[ii])),
                fontsize=10)
            println(PlotVars[ii], ": min=", minimum(v_plot), ", max=", maximum(v_plot))
        end
            
        if SaveFig
            savefig("$(VideosUbi)SC$(SC)_Contour_$(nb_SaveFig).png", dpi=800, pad_inches=0)
        end
        
    end
    
    return solver
    
end

function NACA_TD(;
    M0::Float64=0.5, epsilon::Float64=0.0, nu::Float64=2e-2, kappa_rho_cv::Float64=4e-2, 
    tau::Float64=Inf, 
    #
    StartFrom::Int=-1, 
    t_f::Float64=0.01, TolT::Float64=1e-2, SpaceAdapt::Bool=false, TolS::Float64=1e-4, 
    #
    FesOrder::Int=5, hpNACA::Float64=0.005, hpBound::Float64=0.05, 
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
    
    #Upwind conditions:
    gamma       = 1.4
    rho0        = 1.0
    p0          = 1.0
    RT0         = p0/rho0
    u0          = M0*sqrt(gamma*RT0)
    
    function uLeft(t::Float64, x::Vector{<:AAF64})
        rho         = @. 0.0*x[1] + rho0
        rhovx       = @. 0.0*x[1] + rho0*u0*tanh(t/0.1)
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
    function uRight(t::Float64, x::Vector{<:AAF64})
        p           = @. 0.0*x[1] + p0
        return [ p ]
    end
    BC_left         = SubsonicInlet1(FWt11((t,x)->uLeft(t,x)))
#     BC_right        = SubsonicOutlet1(FWt11((t,x)->uRight(t,x)))
    BC_right        = SupersonicOutlet1()
    BC_walls        = SlipAdiabatic()
    BC_airf         = NoSlipAdiabatic()
    
    #Initial condition:
    function u0fun(x::Vector{<:AAF64})
        rho         = @. 0.0*x[1] + rho0
        rhovx       = @. 0.0*x[1] + 0.0*rho0*u0
        rhovy       = @. 0.0*x[1]
        rhoE        = @. 0.0*x[1] + p0/(gamma-1) + 0.5*rhovx^2/rho
        return [ rho, rhovx, rhovy, rhoE ]
    end
        
    #Create mesh:
    MeshFile                = "$(@__DIR__)/../../temp/SC$(SC).geo"
    TrMesh_NACA_Create!(MeshFile, hBound=FesOrder*hpBound, hNACA=FesOrder*hpNACA, 
        B1=1.0, B2=1.0)
    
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
    solver.nBounds          = 5
    solver.FesOrder         = FesOrder
    solver.tf               = t_f
    solver.TolA_min         = 1e-12
    solver.LSType           = LSType
    solver.LS_iters_max     = MaxIter
    solver.SpaceAdapt       = SpaceAdapt
    solver.TolS_max         = TolS
    solver.TolS_min         = 0.0*TolS
    solver.TolT             = TolT
    
    #Set initial and boundary conditions:
    solver.u0fun        = FW11((x) -> u0fun(x)) 
    solver.BC           = [ BCW(BC_walls), BCW(BC_right), BCW(BC_walls), 
                            BCW(BC_left), BCW(BC_airf) ]
    
    #Initial condition:
    ConvFlag            = LIRKHyp_InitialCondition!(solver)
    if StartFrom>=0
        FileName0       = "$(ResUbi)LIRKHyp_SC$(StartFrom).jld2"
        solver0         = load(FileName0, "solver")
        solver.t        = solver0.t
        solver.uv       .= solver0.uv
    end

    #----------------------------------------------------------
    #MARCH IN TIME:
    
    #Open figures?
    figv                = Vector{Figure}(undef,length(PlotVars))
#     if PlotFig
#         for ii=1:length(figv)
#             figv[ii]    = figure()
#             PlotContour(solver.u[2]./solver.u[1], solver.fes, cmap="jet")
#             PlotMesh!(solver.mesh, color="w")
#         end
#     end
    
    #Loop:
    Nt      = 0
    while solver.t<t_f
    
        ConvFlag        = IRK_Step!(solver)
        if ConvFlag<=0
            break
        end
        Nt              += 1
        
#         if solver.t>0.1
#             BC_CheckJacobian(solver, 5, Plot_df_du=true, Plot_df_dgradu=true)
#             error("")
#         end
        
        if PlotFig && mod(Nt, 5)==0
        
            figure(figv[1].number)
            PyPlot.cla()
            PlotContour(solver.u[2]./solver.u[1], solver.fes, cmap="jet")
            PlotMesh!(solver.mesh, color="w")
            if SaveFig
                savefig("$(VideosUbi)SC$(SC)_Contour_$(nb_SaveFig).png", dpi=800, pad_inches=0)
            end
            
        end
    
    end
    
    #Save results?
    if SaveRes 
        save("$(ResUbi)LIRKHyp_SC$(SC).jld2", "StudyCase", "NACA",
            "M0", M0, "epsilon", epsilon, "nu", nu, "kappa_rho_cv", kappa_rho_cv, 
            "hpNACA", hpNACA, "hpBound", hpBound, "solver", save(solver))
    end
    
    return solver
    
end

#Create polygonal mesh with BAMG:
function TrMesh_NACA_Create!(MeshFile::String;
    alpha_deg::Float64=0.0, 
    B1::Float64=1.0, B2::Float64=1.0, H1::Float64=1.0, H2::Float64=1.0, 
    N::Int=40, hBound::Float64=0.1, hNACA::Float64=0.01)
    
    #Check file extension:
    MeshFile_length     = length(MeshFile)
    if MeshFile[MeshFile_length-3:MeshFile_length]!=".geo"
        error("MeshFile extension must be .geo")
    end 

    #Number of vertices:
    nVerts      = 4 + 2*N-2
    
    #Create auxiliary file with Bamg input:
    file_ptr 	= open(MeshFile, "w")
    write(file_ptr,"MeshVersionFormatted 0\n")
    write(file_ptr,"Dimension 2\n")
    write(file_ptr,"Vertices $(nVerts)\n")
    
    #Write vertices:
    write(file_ptr, "$(-B1) $(-H1) 1\n")
    write(file_ptr, "$(1.0+B2) $(-H1) 2\n")
    write(file_ptr, "$(1.0+B2) $(H2) 3\n")
    write(file_ptr, "$(-B1) $(H2) 4\n")
#     xv          = @. 1.0 - cos(pi/2*(0:N-1)/(N-1))
#     yv          = @. 5*0.12*(0.2969*sqrt(xv) - 0.1260*xv - 0.3516*xv^2 + 
#                         0.2843*xv^3 - 0.1036*xv^4);
    xv          = linspace(0.0, 1.0, N)
    yv          = @. sqrt(0.5^2-(xv-0.5)^2)
    alpha       = pi/180*alpha_deg
    for ii=1:N
        write(file_ptr, "$(xv[ii]) $(-alpha*xv[ii]+yv[ii]) $(4+ii)\n")
    end
    for ii=1:N-2
        write(file_ptr, "$(xv[N-ii]) $(-alpha*xv[N-ii]-yv[N-ii]) $(4+N+ii)\n")
    end
    
    #Write edges:
    write(file_ptr, "Edges $(nVerts)\n")
    write(file_ptr, "1 2 1\n")
    write(file_ptr, "2 3 2\n")
    write(file_ptr, "3 4 3\n")
    write(file_ptr, "4 1 4\n")
    for ii=1:2*N-3
        write(file_ptr, "$(4+ii) $(4+ii+1) 5\n")
    end
    write(file_ptr, "$(2*N+2) 5 5\n")
    
    #Force required vertices so the boundary does not disappear:
    write(file_ptr, "RequiredVertices $(nVerts)\n")
    for ii=1:nVerts
        write(file_ptr, "$ii\n")
    end
    
    #Set target h for vertices
    write(file_ptr, "hVertices\n")
    for ii=1:4
        write(file_ptr, "$hBound ")
    end
    for ii=1:2*N-2
        write(file_ptr, "0.05 ")
    end
    write(file_ptr,"\n")
    
    #Remove domain inside airfoil:
    write(file_ptr, "SubDomain 1\n")
    write(file_ptr, "2 1 1 10\n")
    
    close(file_ptr)
    
    return
    
end

#---------------------------
#=

In BAMG (Bidimensional Anisotropic Mesh Generator), subdomains are defined inside the geometry file (DB Mesh format) using the SubDomain (or SubDomainFromGeom) keyword, which identifies a closed region by referencing one of its boundary edges, an orientation, and a subdomain ID. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf), [2] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)

Syntax

Add the SubDomain block after your Vertices and Edges sections: [1] (https://www.researchgate.net/publication/228965458_bamg_Bidimensional_anisotropic_mesh_generator), [2] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)
text
SubDomain nd
2  ie_1  orient_1  id_1
2  ie_2  orient_2  id_2
...
2  ie_nd orient_nd id_nd
Usa el código con precaución.
• nd. Total number of subdomains you are defining. [1] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)
• 2. Entity type identifier (always 2 for a 2D geometric edge). [1] (https://www.researchgate.net/publication/228965458_bamg_Bidimensional_anisotropic_mesh_generator)
• ie_k. The 1-based index of an edge (from your Edges list) that borders the subdomain. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf), [2] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)
• orient_k. Orientation (1 or -1) indicating which side of edge ie_k the subdomain lies on:
	• 1 (Left side): As you walk from the edge's start vertex to its end vertex, the subdomain is to your left (standard counter-clockwise interior).
	• -1 (Right side): As you walk from the start vertex to the end vertex, the subdomain is to your right. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf), [2] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0)
• id_k. An integer reference number (material/region ID) assigned to all mesh elements generated inside that subdomain. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf)

Example: Square with an Inner Hole or Inclusion

Suppose you have an outer square \([0,2]^2\) (vertices 1–4, edges 1–4) and an inner square \([0.5,1.5]^2\) (vertices 5–8, edges 5–8), both defined counter-clockwise:
text
MeshVersionFormatted 0
Dimension 2

Vertices 8
0.0 0.0 1
2.0 0.0 1
2.0 2.0 1
0.0 2.0 1
0.5 0.5 2
1.5 0.5 2
1.5 1.5 2
0.5 1.5 2

Edges 8
1 2 1
2 3 1
3 4 1
4 1 1
5 6 2
6 7 2
7 8 2
8 5 2

SubDomain 2
2 1  1 10
2 5  1 20
Usa el código con precaución.
• 2 1 1 10. Picks edge 1 (bottom outer edge 1 -> 2), looks to its left (1), and meshes the outer region with region ID 10.
• 2 5 1 20. Picks edge 5 (bottom inner edge 5 -> 6), looks to its left (1), and meshes the inner square with region ID 20.

Key Rules to Keep in Mind

• Creating holes. If you omit the second line (2 5 1 20) and only define SubDomain 1 for the outer region, BAMG will not mesh the interior of the inner square, effectively creating a hole.
• Default behavior. If you omit the SubDomain section completely, BAMG automatically meshes every bounded connected region formed by your edges.
• Mutually exclusive keywords. SubDomain and SubDomainFromGeom are equivalent in geometry files, but you cannot include both in the same file. [1] (https://www.ljll.fr/hecht/ftp/bamg/bamg.pdf), [2] (https://manpages.debian.org/testing/rheolef/bamg.1rheolef.en.html), [3] (https://man.freebsd.org/cgi/man.cgi?query=bamg&sektion=1&manpath=Debian+13.6.0), [4] (https://www.researchgate.net/publication/228965458_bamg_Bidimensional_anisotropic_mesh_generator)
If you share your current .geo / .msh geometry snippet or let me know whether you are trying to create a hole or assign multiple material regions, I can write out the exact SubDomain lines for your file.

=#
