function Steady_State_SetUpMesh!(solver::SolverData, mesh::TrMesh)

    t_start     = time()
    
    #Check inputs:
    if solver.tf<0.0
        error("Final time tf not set")
    end
    if solver.AMA_SizeOrder>solver.FesOrder
        @warn "Changing AMA_SizeOrder to $(solver.FesOrder)"
        solver.AMA_SizeOrder    = solver.FesOrder
    end
    if solver.AMA_AnisoOrder>solver.FesOrder
        @warn "Changing AMA_AnisoOrder to $(solver.FesOrder)"
        solver.AMA_AnisoOrder   = solver.FesOrder
    end
    if solver.AMA_rDeltat>1.0
        @warn "AMA_rDeltat must be smaller than 1.0. Setting AMA_rDeltat=1.0"
    end
    if solver.Deltat0<=0.0
        error("Initial Deltat must be positive")
    end
    
    #Set some default parameters:
    if solver.AMA_SizeOrder==0
        solver.AMA_SizeOrder    = solver.FesOrder
    end
    if solver.AMA_ProjOrder==0
#         solver.AMA_ProjOrder    = 2*(solver.FesOrder+3+1)
        solver.AMA_ProjOrder    = 2*(solver.FesOrder+2+1)
    end
    
    #Minimal algebraic tolerance:
    if isnan(solver.TolA_min)
#         solver.TolA_min         = 1e-3*min(solver.TolS_max, solver.TolT)
        solver.TolA_min         = 1e-12
    end
    
    #For safety, change pointer to mesh file to avoid overwritting:
    solver.MeshFile     = ""
    
    #Assign pointer to linear mesh:
    solver.mesh         = mesh
    
    #Create finite element space, matrices, integrals, auxiliary vectors:
    solver.fes          = TrPBSpace(solver.mesh, solver.FesOrder)
    solver.Integ2D      = TrInt(solver.mesh, 2*(solver.FesOrder+3)+1)
    solver.Binteg2D     = Vector{TrBint}(undef, solver.nBounds*3)
    for ib=1:solver.nBounds*3
        solver.Binteg2D[ib]     = TrBint(solver.mesh, ib, 2*(solver.FesOrder+3))
    end
    solver.uv           = zeros(solver.nVars*solver.fes.nDof)
    solver.u            = GetViews(solver.uv, solver.nVars, solver.fes.nDof)
    solver.MII          = MassMatrix(solver.Integ2D, solver.fes)
    solver.bv           = zeros(solver.nVars*solver.fes.nDof)
    solver.b            = GetViews(solver.bv, solver.nVars, solver.fes.nDof)
    solver.Av           = sum(solver.Integ2D.wdetJ, dims=2)[:]
    solver.Omega        = sum(solver.Av)
    
    #Variables for space reconstruction:
    solver.rec_fes      = TrQSpace(solver.mesh, solver.FesOrder+2)
    
    #Condense and precondition mass matrix:
    solver.MII_LS       = LinearSystem(solver.MII, solver, [1.0])
    LinearSystem!(solver.MII_LS)
    
    #Allocate variables:
    solver.tv           = zeros(0)
    solver.etaSv        = zeros(0)
    solver.etaTv        = zeros(0)
    solver.etaAv        = zeros(0)
    solver.nElemsv      = zeros(Int,0)
    solver.nDofv        = zeros(Int,0)
    solver.CFLv         = zeros(0)
    solver.validv       = zeros(Int,0)
    
    #Set variables for ElemsDofCompute and UpsilonCompute:
    if uppercase(solver.LSType)=="SCILU0_GMRES"
        solver.JPatt            = "Complete"
        solver.KrylovApprox     = false
        #compute all products in Jacobian matrix:
        solver.Jm_ilocal        = zeros(Int, 0)     #same as choosing all dof
        solver.Jm_jlocal        = zeros(Int, 0)   
        solver.Jm_localterms    = solver.fes.DofPerElem*solver.fes.DofPerElem
    elseif uppercase(solver.LSType)=="BLOCKJACOBI"
        solver.JPatt            = "BlockJacobi"
        solver.KrylovApprox     = false
        #compute only products concerning the same dof:
        solver.Jm_ilocal        = 1:solver.fes.DofPerElem
        solver.Jm_jlocal        = 1:solver.fes.DofPerElem
        solver.Jm_localterms    = solver.fes.DofPerElem
    elseif uppercase(solver.LSType)=="ILU0"
        solver.JPatt            = "Complete"
        solver.KrylovApprox     = false
        imat, jmat              = ndgrid(1:solver.fes.DofPerElem, 1:solver.fes.DofPerElem)
        solver.Jm_ilocal        = imat[:]
        solver.Jm_jlocal        = jmat[:]
        solver.Jm_localterms    = solver.fes.DofPerElem^2
    elseif uppercase(solver.LSType)=="ILU0_GMRES"
        solver.JPatt            = "Complete"
        solver.KrylovApprox     = false
        imat, jmat              = ndgrid(1:solver.fes.DofPerElem, 1:solver.fes.DofPerElem)
        solver.Jm_ilocal        = imat[:]
        solver.Jm_jlocal        = jmat[:]
        solver.Jm_localterms    = solver.fes.DofPerElem^2
    else
        error(string("Unknown option $(solver.LSType). Available options are: ", 
                "SCILU0_GMRES, BlockJacobi, ILU0, ILU0_GMRES"))
    end
    
    #--------------------------------------------------------
    #Initial condition:
    
    ConvFlag            = 1
    
    #Set time:
    solver.t            = 0.0
    solver.Nt           = 0
    
    #Interpolate initial condition (necessary for iterative solvers):
    Interpolate!(solver.u0fun, solver.u, solver.fes)
    for II=1:solver.nVars
        if !all(isfinite.(solver.u[II]))
            error("Initial condition for variable $(II) is not finite")
        end
    end
    
    #Normalization factors (this remains unchanged all the simulation):
    solver.nFacts       = zeros(solver.nVars)
    nFactsCompute!(solver)
    if !all(isfinite.(solver.nFacts))
        error("Normalization factors are not finite")
    end
    if any(solver.nFacts.<=0.0)
        error("Normalization factors must be positive")
    end
    
    #Project initial condition. Note: If eta_i is the Lq-error in variable "i"
    #(normalized with the domain size), we need that 
    #   eta^2 := 1/nVars * sum_i (eta_i/n_i)^2 <= TolA^2
    #A sufficient condition for this is 
    #   eta_i/n_i <= TolA
    #So, the real tolerance for variable "i" is 
    #   n_i*TolA
    L2Projection!(solver.Integ2D, solver.u0fun, solver.fes, solver.b)
    etaA                    = 0.0
    for ii=1:solver.nVars
        if !all(isfinite.(solver.bv[ii]))
            error("Initial condition for variable $(ii) is not finite")
        end
#         solver.u[ii]    = cholesky(Symmetric(solver.MII))\solver.b[ii]
        flag, nIter, etaA_I = LS_solve!(solver.MII_LS, solver.u[ii], solver.b[ii], 
                                AbsTol=solver.TolA_min*solver.nFacts[ii], Display="notify")
        etaA                += (etaA_I/solver.nFacts[ii])^2
        if flag<=0
            printstyled("Unable to compute initial condition. Aborting\n", 
                color=:magenta)
            return -2
        end
    end
    etaA                    = sqrt(etaA/solver.nVars)
    
    #Estimate errors:
    solver.etaS, 
        solver.etaS_elems, 
        solver.urec         = etaS_reconstruction(solver, solver.u, 
                                q=solver.SpaceNorm)
#     solver.etaT             = Inf   #we set Inf so that etaT_est=Inf and TolA=CA*TolS
    solver.etaT             = max(1e-9, 0.1*solver.TolT)
    solver.Deltat           = solver.Deltat0
    solver.etaA             = etaA
    solver.dlogetaS_dt      = 0.0
    printstyled("Initial mesh: nElems=", solver.mesh.nElems, 
        ", nNodes=", solver.mesh.nNodes, ", TotalDof=", solver.fes.nDof*solver.nVars, 
        ", etaS=", sprintf1("%.2e", solver.etaS), 
        "\n")
        
    #Save errors:
    push!(solver.tv, solver.t)
    push!(solver.etaSv, solver.etaS)
    push!(solver.etaTv, solver.etaT)
    push!(solver.etaAv, solver.etaA)
    push!(solver.nElemsv, solver.mesh.nElems)
    push!(solver.nDofv, solver.nVars*solver.fes.nDof)
    push!(solver.CFLv, NaN)
    if solver.TolS_min <= solver.etaS <= solver.SfS*solver.TolS_max
        push!(solver.validv, 1)
    else
        push!(solver.validv, 0)
    end
    
    #Initialize RK variables:
    solver.RK           = RK_Coefficients(solver.RKMethod)
    RKAlloc!(solver)
    
    println("t=", sprintf1("%.2e", 0.0),
            ", etaS=", sprintf1("%.2e", solver.etaS))
    
    #Save total error:
    solver.etaST        = solver.etaS
    
    #Do not count initial condition for total time
#     solver.tCPU         += time()-t_start
    
    GC.gc()
    
    return ConvFlag
    
end

function Steady_State_Solve!(solver::SolverData;
    AndersonUpdateType::Int=2, AndersonMemory::Int=400, PrecondType::String="L", 
    uv_exact::Vector{Float64}=fill(NaN, length(solver.uv)), 
    tau::Float64=Inf, lambda::Float64=1.0, epsilon=0.0)

    println()
    t_start     = time()

    #flag=1: solver succeeded.
    ConvFlag    = 0

    #Compute residual f(u0)=0 and Jacobian J(u0) evaluated at the initial condition u0:
    fres                    = zeros(solver.nVars*solver.fes.nDof)
    t_ini                   = time()
    println("Computing Jacobian")
    flag, Deltat_CFL        = RhsFun!(solver, 0.0, solver.uv , true, fres, solver.Jm)
    solver.tJm              += time()-t_ini
    printstyled("Jacobian computed in ", time()-t_ini, " seconds, nnz=",
                solver.Jm.colptr[solver.Jm.n+1], " \n", color=:cyan)
    
    #Instead of solving F_i(u) = 0, which does not have an exact solution to the 
    #space discretization errors, we solve F_i(u) - F_i(u_ex) = 0, with u_ex the 
    #exact semi-discrete solution.
    fRef                    = zeros(solver.nVars*solver.fes.nDof)
    if ~any(isnan.(uv_exact))
        flag,               = RhsFun!(solver, 0.0, uv_exact , false, fRef, solver.Jm)
    end
    
    #Stabilizing stiffness matrix:
    Km                      = StiffnessMatrix(solver)
    
#     figure()
#     plot(diag(Km)[1:4:end], "-xg")
#     plot(diag(solver.MII), "-xm")
#     println("nDofP=", solver.fes.PSpace.nDof)

#     nDof        = solver.fes.nDof
#     nDofP       = solver.fes.PSpace.nDof
#     
#     figure()
#     plot(abs.(diag(solver.Jm)), "-xb")
#     display(nDof)
#     display(nDofP)
#     display(solver.Jm[nDof,nDof])
#     
#     aux     = findall( diag(solver.Jm)[1:solver.fes.PSpace.nDof] .== 0.0 )
#     display(aux)
#     figure()
#     plot(solver.mesh, color="k")
#     plot(solver.fes.PSpace.NodesCoords[aux,1], solver.fes.PSpace.NodesCoords[aux,2], "xr")
#     error("")
#     
#     aux     = solver.Am_LS.LS.p[27]
#     display(aux)
#     display(solver.fes.PSpace.nDof)
#     figure()
#     solver.Am.nzval     .= log10.(abs.(solver.Jm.nzval).+1e-32)
#     plot3D(solver.Am)
#     error("")
#     plot(solver.mesh, color="k")
#     plot(solver.fes.PSpace.NodesCoords[aux,1], solver.fes.PSpace.NodesCoords[aux,2], "xr")
#     error("")
    
    #Setting up linear system matrix A=J(u0)
    println("Setting up linear system")
    t_ini                   = time()
    BLAS.axpby!(1.0/lambda, solver.Jm.nzval, 0.0, solver.Am.nzval)
    BLAS.axpby!(-1.0/tau, solver.Mm.nzval, 1.0, solver.Am.nzval)
    BLAS.axpby!(-epsilon, Km.nzval, 1.0, solver.Am.nzval)
    if PrecondType!="UpdatedL"
        LinearSystem!(solver.Am_LS.LS)
#         @warn "LinearSystem! commented"
    end
    solver.tSCILU           += time()-t_ini
    printstyled("Linear system set up in ", time()-t_ini, " seconds \n", color=:cyan)
    #DEBUG:
#     @warn "debug"
#     Am_F                    = factorize(solver.Am)
    
    #LS tolerances:
    RelTol                  = 1e-3
    AbsTol                  = 1e-12
    
    #Define left preconditioned residual gres(u_g)=gres(u)=0, u=u_g:
    function LQNResidual!(u_hat::Vector{Float64}, gres::Vector{Float64})

        #f(u_g)=0, u=u_g:
        flag, Deltat_CFL        = RhsFun!(solver, 0.0, u_hat , false, fres, solver.Jm)
        if flag<=0
            return -1
        end
        @. fres                 -= fRef
        
        #Compute preconditioned residual gres(u_g)=A\fres(u_g), u=u_g:
        LSOutput                = LS_solve!(solver.Am_LS.LS, gres, fres, 
                                            RelTol=RelTol, AbsTol=AbsTol,
                                            Display="notify", MaxIter=solver.LS_iters_max)
        flag                    = LSOutput[1]
        
        #DEBUG: Direct solver:
#         gres                    .= Am_F\fres
#         flag                    = 1
        
        #Returns flag, nIters

        #Save errors:
        Deltau                  = u_hat - uv_exact
        push!(errs, norm(Deltau)/sqrt(length(u_hat)))
        MDeltau                 = MuProduct(solver.MII, Deltau, solver.nVars)
        errX                    = sqrt( dot(Deltau, MDeltau) / solver.Omega )
        push!(errsX, errX)
        push!(fnorms, norm(fres)/sqrt(length(fres)))
        
#         PyPlot.cla()
#         u_views                 = GetViews(u_hat, solver.nVars, solver.fes.nDof)
#         PlotContour(u_views[2]./u_views[1], solver.fes)
#         PlotContour(u_views[1], solver.fes)            
        
        return flag

    end
    
    #Define updated left preconditioned residual gres(u_g)=gres(u)=0, u=u_g:
    ItersToUpdate           = 0
    DeltaIterUpdate         = 1
#     DeltaIterUpdate         = typemax(Int)
#     figure()
#     @warn "LinearSystem! commented"
    function UpdatedLQNResidual!(u_hat::Vector{Float64}, gres::Vector{Float64})

        #f(u_g)=0, u=u_g:
        flag, Deltat_CFL        = RhsFun!(solver, 0.0, u_hat, ItersToUpdate==0, fres, solver.Jm)
        if flag<=0
            return -1
        end
        @. fres                 -= fRef
        
        #Set up linear system:
        if ItersToUpdate==0
            BLAS.axpby!(1.0/lambda, solver.Jm.nzval, 0.0, solver.Am.nzval)
            BLAS.axpby!(-1.0/tau, solver.Mm.nzval, 1.0, solver.Am.nzval)
            LinearSystem!(solver.Am_LS.LS)
#             Am_F                = factorize(solver.Am)
            ItersToUpdate       = DeltaIterUpdate
        end
        
        #Compute preconditioned residual gres(u_g)=A\fres(u_g), u=u_g:
        LSOutput                = LS_solve!(solver.Am_LS.LS, gres, fres, 
                                            RelTol=RelTol, AbsTol=AbsTol,
                                            Display="notify", MaxIter=solver.LS_iters_max)
        flag                    = LSOutput[1]
        
        #Direct solver:
#         gres                    .= Am_F\fres
#         flag                    = 1
        
        #Save errors:
        Deltau                  = u_hat - uv_exact
        push!(errs, norm(Deltau)/sqrt(length(u_hat)))
        MDeltau                 = MuProduct(solver.MII, Deltau, solver.nVars)
        errX                    = sqrt( dot(Deltau, MDeltau) / solver.Omega )
        push!(errsX, errX)
        push!(fnorms, norm(fres)/sqrt(length(fres)))
        
        #Update iters:
        ItersToUpdate           -= 1
        
#         u_views                 = GetViews(u_hat, solver.nVars, solver.fes.nDof)
#         cla()
#         plot3D(solver.fes.PSpace.NodesCoords[:,1], 
#             solver.fes.PSpace.NodesCoords[:,2], 
#             u_views[1][1:solver.fes.PSpace.nDof], ".b")
#         xlabel("x")
#         ylabel("y")
#         pause(0.01)

#         PyPlot.cla()
#         u_views                 = GetViews(u_hat, solver.nVars, solver.fes.nDof)
#         PlotContour(u_views[1], solver.fes)
#         PlotContour(u_views[2]./u_views[1], solver.fes)
#         PlotMesh!(solver.mesh, color="w")
        
        return flag

    end

    #Define right preconditioned residual gres(A\u_g)=0, u=A\u_g:
    u       = zeros(solver.nVars*solver.fes.nDof)
    function RQNResidual!(u_hat::Vector{Float64},gres::Vector{Float64})
        
        #Compute preconditioned residual gres(A\u_g)=g(u)=f(A\u)=f(u), u=A\u_g
        LSOutput                = LS_solve!(solver.Am_LS.LS, u, u_hat, 
                                            RelTol=RelTol, AbsTol=AbsTol,
                                            Display="notify", MaxIter=solver.LS_iters_max)
        flag, Deltat_CFL        = RhsFun!(solver, 0.0, u , false, gres, solver.Jm)
        if flag<=0
            return -1
        end
        @. gres                 -= fRef
        
        #Returns flag, nIters
        flag                    = LSOutput[1]
        
        #Save errors:
        Deltau                  = u - uv_exact
        push!(errs, norm(Deltau)/sqrt(length(u_hat)))
        MDeltau                 = MuProduct(solver.MII, Deltau, solver.nVars)
        errX                    = sqrt( dot(Deltau, MDeltau) / solver.Omega )
        push!(errsX, errX)
        push!(fnorms, norm(gres)/sqrt(length(gres)))
        
        return flag

    end

    #Define left preconditioned residual + mass-matrix right preconditioning:
    MII_F       = cholesky(Symmetric(solver.MII))
    MII_F_U     = permutedims(sparse(MII_F.L))
    function LMQNResidual!(u_hat::Vector{Float64}, gres::Vector{Float64})
        
        #We make a change of variables xhat so that ||uhat|| = u^T M u. Using Cholesky 
        #factorization, P M P^T = U^T U, we have uhat = U*P*u.
        
        #Compute u=P\U\uhat:
        u[MII_F.p]              = MII_F.U\u_hat
        
        #f(u_g)=0, u=u_g:
        flag, Deltat_CFL        = RhsFun!(solver, 0.0, u , false, fres, solver.Jm)
        if flag<=0
            return -1
        end
        @. fres                 -= fRef
        
        #Compute preconditioned residual
        #   fhat(uhat)  = U P J^{-1} f(P^T U^{-1} uhat)
        LSOutput                = LS_solve!(solver.Am_LS.LS, gres, fres, 
                                            RelTol=RelTol, AbsTol=AbsTol,
                                            Display="notify", MaxIter=solver.LS_iters_max)
        gres                    .= MII_F_U * (gres[MII_F.p])
        
        #Returns flag, nIters
        flag                    = LSOutput[1]
        
        #Save errors:
        Deltau                  = u - uv_exact
        push!(errs, norm(Deltau)/sqrt(length(u)))
        MDeltau                 = MuProduct(solver.MII, Deltau, solver.nVars)
        errX                    = sqrt( dot(Deltau, MDeltau) / solver.Omega )
        push!(errsX, errX)
        push!(fnorms, norm(fres)/sqrt(length(fres)))
        
        return flag

    end
    
    #Solve:
    t_ini       = time()
    errs        = zeros(0)
    errsX       = zeros(0)
    gnorms      = zeros(0)
    pnorms      = zeros(0)
    fnorms      = zeros(0)
    if PrecondType == "L"
        LSOutput    = Anderson(FW_NLS((u,gres)->LQNResidual!(u,gres)),
                                solver.uv, UpdateType=AndersonUpdateType,
                                AbsTolX=1e-12, RelTolX=0.0,
                                AbsTolG=0.0, RelTolG=0.0,
                                history=true, memory=AndersonMemory, 
                                MaxIter=solver.LS_iters_max, Display="iter")
        solver.tLS          += time()-t_ini
        solver.uv           .= LSOutput[1]
        LSFlag              = LSOutput[2].flag
        gnorms              = LSOutput[2].gnorms
        pnorms              = LSOutput[2].pnorms
        
    elseif PrecondType == "UpdatedL"
        LSOutput    = Anderson(FW_NLS((u,gres)->UpdatedLQNResidual!(u,gres)),
                                solver.uv, UpdateType=AndersonUpdateType,
                                AbsTolX=1e-12, RelTolX=0.0,
                                AbsTolG=0.0, RelTolG=0.0,
                                history=true, memory=AndersonMemory, 
                                MaxIter=solver.LS_iters_max, Display="iter")
        solver.tLS          += time()-t_ini
        solver.uv           .= LSOutput[1]
        LSFlag              = LSOutput[2].flag
        gnorms              = LSOutput[2].gnorms
        pnorms              = LSOutput[2].pnorms

    elseif PrecondType == "R" 
        #TODO: uhat = Ahat * u, with A the preconditioner, not A*u.
        LSOutput    = Anderson(FW_NLS((u_g,gres)->RQNResidual!(u_g,gres)),
                                LS_precxvector(solver.Am_LS.LS, solver.uv), 
                                UpdateType=AndersonUpdateType,
                                AbsTolX=1e-12, RelTolX=0.0,
                                AbsTolG=0.0, RelTolG=0.0,
                                history=true, memory=AndersonMemory, 
                                MaxIter=solver.LS_iters_max, Display="iter")
        uhat                = LSOutput[1]
        LSFlag              = LSOutput[2].flag
        gnorms              = LSOutput[2].gnorms
        pnorms              = LSOutput[2].pnorms
        LSOutput            = LS_solve!(solver.Am_LS.LS, u, uhat, 
                                        RelTol=RelTol, AbsTol=AbsTol,
                                        Display="notify", MaxIter=solver.LS_iters_max)
        solver.tLS          += time()-t_ini
        solver.uv           .= u
        
    elseif PrecondType == "LM"
        LSOutput    = Anderson(FW_NLS((u,gres)->LMQNResidual!(u,gres)),
                                MII_F_U*solver.uv[MII_F.p], 
                                UpdateType=AndersonUpdateType,
                                AbsTolX=1e-12, RelTolX=0.0,
                                AbsTolG=0.0, RelTolG=0.0,
                                history=true, memory=AndersonMemory, 
                                MaxIter=solver.LS_iters_max, Display="iter")
        solver.tLS          += time()-t_ini
        u_hat               = LSOutput[1]
        solver.uv[MII_F.p]  .= MII_F.U\u_hat
        LSFlag              = LSOutput[2].flag
        gnorms              = LSOutput[2].gnorms
        pnorms              = LSOutput[2].pnorms
        
    else 
        
        error("PrecondType only accepts R or L")
    end


    solver.tCPU         += time()-t_start

    return LSFlag, fnorms, pnorms, gnorms, errs, errsX

end

function RhsFun!(solver::SolverData, tn::Float64, uv::AbstractVector{Float64}, 
    ComputeJ::Bool, fv::Vector{Float64}, Jm::SparseMatrixCSC{Float64,Int};
    UseBubbles::Bool=true)
    
    flag, Deltat_CFL    = Rhs!(solver, tn, uv, ComputeJ, fv, Jm)
    
    if !UseBubbles
        nDofP           = solver.fes.PSpace.nDof
        nDof            = solver.fes.nDof
        nVars           = solver.nVars
        u               = GetViews(uv, nVars, nDof)
        f               = GetViews(fv, nVars, nDof)
        for II=1:nVars
            II_dofP                 = (II-1)*nDof+1 : (II-1)*nDof+nDofP
            II_dofB                 = (II-1)*nDof+nDofP+1 : II*nDof
            #Correct residual:
            fv[II_dofB]             = uv[II_dofB]
            #Correct Jacobian:
            if ComputeJ
                Jm[II_dofB, II_dofP]    .= 0.0
                II_dofB_dofB            = (II_dofB.-1)*nVars*nDof + II_dofB
                Jm[II_dofB_dofB]        .= 1.0
                for JJ in vcat(1:II-1,II+1:nVars)
                    JJ_dofP                 = (JJ-1)*nDof+1 : (JJ-1)*nDof+nDofP
                    JJ_dofB                 = (JJ-1)*nDof+nDofP+1 : JJ*nDof
                    Jm[II_dofB, JJ_dofP]    .= 0.0
                    Jm[II_dofB, JJ_dofB]    .= 0.0
                end
#                 display(diag(Jm[II_dofB, II_dofB]))
#                 display(norm(Jm[II_dofB, :][:],Inf))
            end
        end

    end
    
    return flag, Deltat_CFL
    
end

function StiffnessMatrix(solver::SolverData)

    KII                     = StiffnessMatrix(solver.Integ2D, solver.fes)
    iv_KII, jv_KII, sv_KII  = findnz(KII)
#     nnz                     = length(sv_KII)
#     iv_K                    = zeros(solver.nVars*nnz)
#     jv_K                    = zeros(solver.nVars*nnz)
#     sv_K                    = zeros(solver.nVars*nnz)
#     for II=1:solver.nVars
#         ss                  = (II-1)*nnz+1:II*nnz
#         @. iv_K[ss]         = iv_KII + (II-1)*solver.fes.nDof
#         @. jv_K[ss]         = jv_KII + (II-1)*solver.fes.nDof
#         sv_K[ss]            .= sv_KII
#     end
#     Km                      = sparse(iv_K, jv_K, sv_K, solver.nVars*solver.fes.nDof, 
#                                 solver.nVars*solver.fes.nDof)
                                
    fes             = solver.fes
    fes_dof         = fes.nDof
    nVars           = solver.nVars
    
    #(i,j) values for nnz numbers for one variable:
    imat, jmat      = ElemsDofCompute(fes, fes)
    
    #Construct sparse matrix and get fast-assembly index vector:
    JII, JII_pinv   = SpAlloc(Float64, imat, jmat)
    JII_nnz         = JII.colptr[JII.n+1]-1
    KII_nzval       = KII.nzval
    
    #Allocate pinv vectors:
    Jm_pinv         = Matrix{Vector{Int}}(undef, nVars, nVars)
    
    #We have the info for one block. Now loop blocks and compute info for the full matrix.
    #Note that Jm is a matrix, whereas pinv is a matrix nVars*nVars of index vectors.
    Jm_colptr       = zeros(Int, nVars*JII.n+1)
    Jm_nnz          = nVars*nVars*JII_nnz
    Jm_rowval       = zeros(Int, Jm_nnz)
    Jm_nzval        = zeros(Float64, Jm_nnz)
    Km_nzval        = zeros(Float64, Jm_nnz)
    Jm_colptr[1]    = 1
    Jm_ss           = 0
    ssJm_ssJII      = Vector{Vector{Int}}(undef, nVars)
    alloc!(ssJm_ssJII, (JII_nnz,))
    @inbounds for JJ=1:nVars
        for jj=1:JII.n
    
            #Loop rows:
            for II=1:nVars, ss=JII.colptr[jj]:JII.colptr[jj+1]-1
                
                #Update pointer to Jacobian matrix:
                Jm_ss                   += 1
                
                #Save row:
                Jm_rowval[Jm_ss]        = (II-1)*JII.m + JII.rowval[ss]
                
                #Save values of mass matrix:
                if II==JJ
                    Km_nzval[Jm_ss]     = KII_nzval[ss]
                end
                
                #Save vector that maps from nnz position in JII to position in Jm:
                ssJm_ssJII[II][ss]      = Jm_ss
                
            end
            
            #Save number of nnzs in current column:
            Jm_colptr[(JJ-1)*JII.n+jj+1]    = Jm_colptr[(JJ-1)*JII.n+jj] + 
                                                nVars*(JII.colptr[jj+1]-JII.colptr[jj])
        
        end
        
        #Update pinv for JJ-th block:
        for II=1:nVars
            Jm_pinv[II,JJ]      = ssJm_ssJII[II][JII_pinv]
        end

    end

    
    #Construct matrices:
    Km              = SparseMatrixCSC{Float64,Int}(nVars*JII.m, nVars*JII.n, Jm_colptr, 
                        Jm_rowval, Km_nzval)
    
    return Km
    
end
