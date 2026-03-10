#################
# VAR settings #
#################
IC = matrix(NA,4,3); colnames=c("Lag","AIC","BIC")

for(P in 1:4){
    Nvar    <- dim(Y)[2]        # number of endogenous variables
    Nint    <- dim(idata)[2]    # number of interaction variables
    Cnames  <- c(unique(cntr_id))  # country names
    opt=list()
    opt$P      = P;        # lags
    opt$Nvar   = Nvar;     # n. of endogenous variables
    opt$Nint   = Nint;     # n. of interaction variables
    opt$Cnames = Cnames;   # country names
    opt$Ncntr  = Ncntr;    # n. of cross sections (panel)
    opt$Nobs   = Nobs;     # n. of time obs. per item (panel)
    
    #################################
    # Creating observation matrices #
    #################################
    
    # regressors
    X      <- IPVAR.X(Y,idata,opt,dummies)
    Nx     <- dim(X)[2]
    opt$Nx <- Nx
    
    # Restictions (for now: they need to be intorduced manually)
    rest <- matrix(TRUE,Nx,Nvar)
    rownames(rest) <- colnames(X)
    colnames(rest) <- colnames(Y)
    
    # Instatntenous restictons (Cholesky)
    # A0 = upper.tri(matrix(FALSE, Nvar, Nvar)); 
    for(ni in 0:Nint){
      rest[1:Nvar + ni*(Nvar*(P+1)),]=A0
    }
    # Block diagonality restriction
    # Lags with no interactions
    blockRes = FALSE
    if(blockRes){
      xblockID = c(1,2)
      Nblock   = length(xblockID)
      A0 = matrix(TRUE, Nvar, Nblock)
      A0[-xblockID,] = FALSE
      for(p in 1:P){
        rest[1:Nvar + Nvar*p,xblockID ]=A0
      }
      # Lags for interactions
      A0 = matrix(FALSE, Nvar, Nblock)
      for(ni in 1:Nint){
        for(p in 0:P){
          rest[1:Nvar + Nvar*(p + ni*(P+1)),xblockID]=A0
        }
      }
    }
    
    # IPVAR Estimation 
    out    <- IPVAR.EST(Y,X,rest,opt,A0_non0rest=A0_non0rest)
IC[P,] = c(P,out$AIC,out$BIC)
}
colnames(IC)=colnames
print(IC)
