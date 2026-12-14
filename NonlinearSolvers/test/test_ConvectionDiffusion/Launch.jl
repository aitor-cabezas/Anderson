#Load problem:
ProblemName     = ARGS[1]
include("$(ProblemName).jl")

try
    if ProblemName=="Burgers"
        
        epsilon              = parse(Float64,ARGS[2])
        AndersonMemory       = parse(Int,ARGS[3])
        MaxIter              = parse(Int,ARGS[4])
        AndersonUpdateType   = parse(Int,ARGS[5])
        PrecondType          = ARGS[6]
        UseExact             = parse(Int,ARGS[7])
        SC                   = parse(Int,ARGS[8])
        Burgers(epsilon=epsilon,AndersonMemory=AndersonMemory,MaxIter=MaxIter,AndersonUpdateType=AndersonUpdateType,PrecondType=PrecondType,UseExact=UseExact,SC=SC,SaveRes=true)

    elseif ProblemName=="cylinder"
        u0                   = parse(Float64,ARGS[2])
        nu                   = parse(Float64,ARGS[3])
        kappa_rho_cv         = parse(Float64,ARGS[4])
        AndersonMemory       = parse(Int,ARGS[5])
        MaxIter              = parse(Int,ARGS[6])
        AndersonUpdateType   = parse(Int,ARGS[7])
        PrecondType          = ARGS[8]
        UseExact             = parse(Int,ARGS[9])
        StartFrom            = parse(Int,ARGS[10])
        SC                   = parse(Int,ARGS[11])
        cylinder(u0=u0,nu=nu,kappa_rho_cv=kappa_rho_cv,AndersonMemory=AndersonMemory,MaxIter=MaxIter,AndersonUpdateType=AndersonUpdateType,PrecondType=PrecondType,UseExact=UseExact,StartFrom=StartFrom,SC=SC,SaveRes=true)
        
    else
        error("Undefined problem $(ProblemName)")
    end
    
catch err
    
    println(Error2String(err))
            
end
