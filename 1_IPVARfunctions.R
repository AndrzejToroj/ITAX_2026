#################################
# Create X matrix of regressors #
#################################

IPVAR.X <- function(Y,idata,opt,dummies=NULL){

  # Y     - vector of endogenous variables 
  # idata - vector of interaction variables
  # opt   - model settings
  
  Ncntr  <- opt$Ncntr
  Nobs   <- opt$Nobs
  P      <- opt$P
  Cnames <- opt$Cnames
  
  # regressors (lags of Y)
  X <- NULL

  # Lags
  for(nc in 1:Ncntr){
    ind = 1:Nobs + Nobs*(nc-1)  # number of observations
    Y0    <- Y[ind,]
    X0    <- NULL
    names <- NULL
    for(p in 0:P){
      temp <- matrix(NA,Nobs,Nvar)
      temp[(p+1):Nobs,] <- Y0[1:(Nobs-p),] 
      X0    <- cbind(X0, temp)
      names <- c(names,paste0(colnames(Y0),p))
    }
    X <- rbind(X,X0)
  }
  colnames(X) <- names

  # Adding interaction terms
  X0 = X
  for(ni in 1:Nint){
      X <- cbind(X, X0 * idata[,ni])
      names <- c(names,paste0(colnames(X0),colnames(idata)[ni]))
  }
  colnames(X) <- names

  # Fixed effects
  FE = kronecker(diag(1,Ncntr),matrix(1,Nobs,1),"*")  # fixed effects
  X     <- cbind(X,FE)
  names <- c(names,Cnames) 
  colnames(X)<-names
  
  # Dummies
  if (!is.null(dummies)) {
    X <- cbind(X,dummies)
    names <- c(names, colnames(dummies))
    colnames(X)<-names
  }
  X <- as.matrix(X)

  return(X)
}

#################################
# Create X matrix of regressors #
#################################

IPVAR.EST <- function(Y0,X0,rest,opt,MLmode=FALSE,A0=NULL,decision0=NULL,A0_non0rest){
  
  # Y and X - IPVAR observation matrices
  # rest    - Kx - Nvar matrix odf restrictions (TRUE/FALSE)
  
  Nvar = opt$Nvar
  
  # Removing observations with missing data
  IndNotNA <- which(!is.na(rowSums(X0)))  
  Y <- Y0[IndNotNA,]
  X <- X0[IndNotNA,]
  
  # Nonzero restrictions, if any (transform Y)
  if (sum(is.na(A0_non0rest)) < opt$Nvar^2) {
    Y_orig <- Y
    Y0_orig <- Y0
    rs <- rowSums(is.na(A0_non0rest))
    for (rr in 1:opt$Nvar) {
      if (rs[rr] < opt$Nvar) {
        for (cc in 1:opt$Nvar) {
          if(!is.na(A0_non0rest[rr,cc])) {
            Y[,rr] <- Y_orig[,rr] + A0_non0rest[rr,cc]*Y_orig[,cc]
            Y0[,rr] <- Y0_orig[,rr] + A0_non0rest[rr,cc]*Y0_orig[,cc]
          }
        }
      }
    }
  }
  
  # Estimation
  Bhat   = matrix(0,Nx,Nvar)
  Shat   = matrix(0,Nx,Nvar)
  SIGhat = matrix(0,Nvar,Nvar)
  
  # regression (separately for each variable)
  for(nv in 1:Nvar){
    # setting dependent and independent vars
    yi   = Y[,nv,drop=FALSE]
    Xi   = X[,rest[,nv],drop=FALSE]      
    # linear regression
    # reg = lm(yi~Xi-1)
    # Bhat[rest[,nv],nv] = reg$coefficients
    # Shat[rest[,nv],nv] = summary(reg)$coefficients[,2]
    # Step-by-step codes
    XX1  = solve(t(Xi)%*%Xi);#chol2inv(chol(t(Xi)%*%Xi));
    Xy   = t(Xi)%*%yi
    bi   = XX1%*%Xy
    res  = yi - Xi%*%bi       # residuals
    sig2 = sum(res^2)/(length(res)-length(bi))
    Bhat[rest[,nv],nv] = bi                    # ls estimates
    Shat[rest[,nv],nv] = sqrt(diag(sig2*XX1))  # standard errors
    SIGhat[nv,nv]      = sum(res^2)/(nrow(Xi)-ncol(Xi))
  }
  rownames(Bhat) <- rownames(Shat) <- colnames(X)
  colnames(Bhat) <- colnames(Shat) <- colnames(Y)
  
  resid  <- Y0 - X0%*%Bhat
  
  if (MLmode == TRUE) {
    #Sigma_panel
    resid_nna <- Y - X %*% Bhat
    cntr_id_nna <- cntr_id[IndNotNA]
    Sigma_panel <- list()
    TT <- rep(NA, opt$Ncntr)
    ii <- 0
    for (cc in Cnames) {
      ii <- ii+1
      resid_cc <- resid_nna[cntr_id_nna == cc,,drop=FALSE]
      Sigma_panel[[cc]] <- t(resid_cc)%*%resid_cc / (dim(resid_cc)[1])
      TT[ii] <- dim(resid_cc)[1]
    }
    #B
    b.mat <- diag(Nvar)
    diag(b.mat) <- NA
    b.miss <- sum(is.na(b.mat))
    #A
    a.mat <- A0
    a.miss <- (opt$Nint+1)*sum(a.mat==TRUE)
    #search for A and B
    decision <- decision0
    loglik_c_AB(decision,a.mat,b.mat,Sigma_panel,opt$Ncntr,TT,opt$Nvar,A0_non0rest) 
    AB_hat <- optim(decision, loglik_c_AB,
                    a.mat = a.mat, b.mat = b.mat, Sigma_panel = Sigma_panel, NN=opt$Ncntr, TT = TT, M=opt$Nvar, A0_non0rest=A0_non0rest,
                    control = list(fnscale = -1,
                                   reltol = 10^(-9),
                                   maxit = 10000,
                                   trace = 3))
    AB_hat <- AB_hat$par
    SIGhat <- diag(AB_hat[(a.miss+1):(a.miss+b.miss)])^2
    for(ni in 0:opt$Nint){
      A0_temp <- matrix(0,nrow=opt$Nvar,ncol=opt$Nvar)
      if(ni == 0 & (sum(is.na(A0_non0rest)) < opt$Nvar^2)) {
        A0_temp[!is.na(A0_non0rest)] <- -A0_non0rest[!is.na(A0_non0rest)]
      }
      miss <- sum(a.mat==TRUE)
      A0_temp[a.mat==TRUE] <- -AB_hat[(ni*miss+1):((ni+1)*miss)]
      Bhat[1:opt$Nvar + ni*(opt$Nvar*(P+1)),] <- t(A0_temp)
    }
  }
  
  if (MLmode == FALSE) {
    if (sum(is.na(A0_non0rest)) < opt$Nvar^2) {
      Bhat_rep <- Bhat[1:Nvar,1:Nvar]
      Bhat_rep[!is.na(t(A0_non0rest))] <- -t(A0_non0rest)[!is.na(t(A0_non0rest))]
      Bhat[1:Nvar,1:Nvar] <- Bhat_rep
    }
  }
  
  out = list()
  out$Bhat   = Bhat
  out$Shat   = Shat
  out$SIGhat = SIGhat
  out$resid  = resid
  
  # module for info criteria    
  Tobs       = nrow(Y)
  ParNum     = sum(rest)
  out$BIC    = log(det(SIGhat))+2*sum(ParNum)/(Tobs)*log(Tobs)
  out$AIC    = log(det(SIGhat))+2*sum(ParNum)/(Tobs)
  
  return(out)
}

loglik_c_AB <- function(decision,a.mat,b.mat,Sigma_panel,NN,TT,M,A0_non0rest) {
  a.miss <- (opt$Nint+1)*sum(a.mat==TRUE)
  b.miss <- sum(is.na(b.mat))
  decision.a <- decision[1:a.miss]
  decision.b <- decision[(a.miss+1):(a.miss+b.miss)]
  B <- b.mat
  B[is.na(b.mat)] <- decision.b
  A <- list()
  obj <- 0
  interact <- data.frame(cntr = cntr_id, idata = idata)
  interact <- aggregate(interact[,-1], by = list(interact$cntr), FUN = function(x) mean(x, na.rm = TRUE))[,-1,drop=FALSE]
  for (ii in 1:NN) {
    A[[ii]] <- diag(opt$Nvar)
    if(sum(is.na(A0_non0rest)) < opt$Nvar^2) {
      A[[ii]][!is.na(A0_non0rest)] <- A0_non0rest[!is.na(A0_non0rest)]
    }
    A[[ii]][a.mat==TRUE] <- decision.a[1:(a.miss/(opt$Nint+1))]
    for (jj in 1:opt$Nint) {
      A[[ii]][a.mat==TRUE] <- A[[ii]][a.mat==TRUE] + interact[ii,jj] * decision.a[(jj*sum(a.mat==TRUE)+1):((jj+1)*sum(a.mat==TRUE))]
    }
    obj <- obj + -TT[ii]*M/2*log(2*pi) + TT[ii]/2*log(det(solve(B) %*% A[[ii]])^2) - TT[ii]/2*sum(diag(t(A[[ii]])%*%t(solve(B))%*%solve(B)%*%A[[ii]]%*%Sigma_panel[[ii]]))
  }
  return(obj)
}


############################################################
# Transforming IPVAR estimates into individual country VAR #
# Returns a list with each filled for individual country   #
############################################################

IPVARtoVAR <- function(Bhat,SIGhat,opt,Y,X,idata,reduced=FALSE){

  Ncntr  = opt$Ncntr
  Nobs   = opt$Nobs
  Nvar   = opt$Nvar
  Nint   = opt$Nint
  P      = opt$P    
  Cnames = opt$Cnames 
  Ndum   = opt$Ndum
  
  out=list()
  for(nc in 1:Ncntr){
    
    # index of observations
    ind   = 1:Nobs + Nobs*(nc-1)             
    # interaction variables (mean value)
    iM    = colMeans(idata[ind,,drop=FALSE],na.rm = TRUE) # mean value for interaction variables
    # VAR coefficients (taking into account interaction terms)
    Bc    = Bhat[1:(Nvar*(P+1)),]
    # Adding interaction terms
    for(ni in 1:Nint){
      Bc = Bc + Bhat[Nvar*(P+1)*ni + 1:(Nvar*(P+1)),]*iM[ni]
    }
    # Adding a constant (full set of parameters after adding interaction terms)
    Bc = rbind(Bc,Bhat[Nvar*(P+1)*(Nint+1) + nc,,drop=FALSE], Bhat[-(1:(nrow(Bhat)-Ndum)),,drop=FALSE])
    
    # Residuals
    if (reduced == FALSE) {
      yhat = cbind(X[ind,1:(Nvar*(P+1)),drop=FALSE],1,X[ind,-(1:(nrow(Bhat)-Ndum)),drop=FALSE])%*%Bc
      yc   = Y[ind,,drop=FALSE]
      Bres = yc-yhat
    } else {
      yhat = cbind(X[ind,(Nvar+1):(Nvar*(P+1)),drop=FALSE],1,X[ind,-(1:(nrow(Bhat)-Ndum)),drop=FALSE])%*%Bc[(Nvar+1):nrow(Bc),]
      yc   = Y[ind,,drop=FALSE]
      Ares = yc-yhat
    }
    

    
    # Reduced form VAR
    A0   = solve(diag(1,Nvar) - t(Bc[1:Nvar,]))
    if (reduced == FALSE) {
      Ac   = t(A0 %*% t(Bc[-(1:Nvar),])); colnames(Ac)=colnames(Bc-(1:Nvar)) # VAR coefficients
      Ares = t(A0 %*% t(Bres)); colnames(Ares)=colnames(Bres)     # VAR residuals
      Asig = A0 %*% SIGhat %*%t(A0)
      Bsig = SIGhat
    } else {
      Ac   = Bc[-(1:Nvar),]; colnames(Ac)=colnames(Bc) # VAR coefficients
      Bc   = t(solve(A0) %*% t(Bc[-(1:Nvar),])); colnames(Ac)=colnames(Bc-(1:Nvar))
      Bres = t(solve(A0) %*% t(Ares)); colnames(Bres)=colnames(Ares)     # VAR residuals
      Asig = SIGhat
      Bsig = solve(A0) %*% SIGhat %*% t(solve(A0))
    }
    
    
    # Writing down results to a list
    resC = list();
    resC$Cname  = Cnames[nc];
    resC$obsInd = ind;
    resC$ydata  = Y[ind,,drop=FALSE];
    resC$xdata  = X[ind,,drop=FALSE];
    resC$idata  = idata[ind,,drop=FALSE];
    resC$Bcoef  = Bc;          # SVAR coef
    resC$Bresid = Bres;        # SVAR residuals
    resC$Acoef  = Ac;          # VAR coef
    resC$Asig   = Asig;        # Theoretical covariance matrix of residuals
    resC$Aresid = Ares;        # VAR residuals
    resC$A0_inv = A0;
    resC$Bsig = Bsig;
    
    out[[nc]]=resC
  }
  names(out) = opt$Cnames
  return(out)
}

##############################################################
# Transforming IPVAR estimates into hypothetical country VAR #
##############################################################

IPVARtoVARsim <- function(Bhat,SIGhat, opt,ival,reduced=FALSE){
  
  # ival - value of institutional factors for the hypothetical economy
  
  Nvar   = opt$Nvar
  P      = opt$P    
  Cnames = opt$Cnames 
  
  # VAR coefficients (taking into account interaction terms)
  Bc    = Bhat[1:(Nvar*(P+1)),]
  # Adding interaction terms
  for(ni in 1:length(ival)){
      Bc = Bc + Bhat[Nvar*(P+1)*ni + 1:(Nvar*(P+1)),]*ival[ni]
  }
  # Adding a constant (full set of parameters after adding interaction terms)
  Bc = rbind(Bc, rep(0,Nvar))
  
  # Reduced form VAR
  A0   = solve(diag(1,Nvar) - t(Bc[1:Nvar,]))
  if (reduced == FALSE) {
    Ac   = t(A0 %*% t(Bc[-(1:Nvar),])); colnames(Ac)=colnames(Bc) # VAR coefficients
    Asig = A0 %*% SIGhat %*%t(A0)
    Bsig = SIGhat
  } else {
    Ac   = Bc[-(1:Nvar),]; colnames(Ac)=colnames(Bc) # VAR coefficients
    Bc   = t(solve(A0) %*% t(Bc[-(1:Nvar),])); colnames(Ac)=colnames(Bc-(1:Nvar))
    Asig = SIGhat
    Bsig = solve(A0) %*% SIGhat %*% t(solve(A0))
  }
  
  # Output
  
  out = list();
  out$Bcoef  = Bc;          # SVAR coef
  out$Acoef  = Ac;          # VAR coef
  out$Asig   = Asig;        # Theoretical covariance matrix of residuals
  out$A0_inv = A0;
  out$Bsig   = Bsig;
  
  return(out)
}

#########################################################################
# Single bootstraped realization of VAR model for individual country    #
#########################################################################

VAR.bootY <- function(A,y,res,Xdum){
  
  # A   = VAR (not SVAR) coefficients
  # y   = matrix of endo variables
  # res = VAR (not SVAR) residuals
  
  Nvar = ncol(A)
  L    = nrow(A)-opt$Ndum
  P    = (L-1)/Nvar
  
  T0 <- min(which(!is.na(rowSums(res))))
  T1 <- max(which(!is.na(rowSums(res))))  
  
  yboot             <- matrix(NA,nrow(y),Nvar)
  yboot[T0-(1:P),]  <- y[T0-(1:P),]
  yt                <- c(vec(t(y[T0-(1:P),])),1)        
  
  tboot = sample(T0:T1,T1, replace=TRUE)
  
  for(t in T0:T1){
    yt <- c(yt,Xdum[t,])
    yy        = as.numeric(t(A)%*%yt) + res[tboot[t],]
    yboot[t,] = t(yy) 
    if(P==1){
      yt = c(yy,1)
    } else{
      yt = c(yy,yt[1:(L-Nvar-1)],1)
    }
  }
  
  colnames(yboot) <- colnames(y)
  rownames(yboot) <- rownames(y)
  
  return(yboot)
}

#########################################################################
# Single bootstraped realization of PVAR model for all countries        #
#########################################################################


IPVAR.bootY <- function(resCnt){

  # resCnt - resuts of IPVAR estimation  
  
  Ncntr = length(resCnt) # number of countries
  
  yboot = NULL
  for(n in 1:Ncntr){
    A       = resCnt[[n]]$Acoef
    y       = resCnt[[n]]$ydata
    Ares    = resCnt[[n]]$Aresid
    Xdum    = resCnt[[n]]$xdata[, -(1:(ncol(resCnt[[n]]$xdata)-opt$Ndum)), drop=FALSE]
    yn      = VAR.bootY(A,y,Ares,Xdum)
    yboot   = rbind(yboot,yn)
  }
  colnames(yboot) = colnames(y)
  return(yboot)
}

############################
# IRF for VAR at horizon H #
############################

VAR.IRF <- function(B,Sig,H){
  
  K = dim(B)[2]
  L = dim(B)[1]
  P = (L-1)/K
  
  IRF   <- array(0,dim=c(K,K,H))
  Pstar <- t(chol(Sig))
  A     <- t(B[1:(L-1),1:K])
  Atemp <- cbind(diag(1,K*(P-1)),matrix(0,K*(P-1),K))
  Acan  <- rbind(A,Atemp)
  temp  <- rbind(Pstar,matrix(0,K*(P-1),K))
   for(k in 1:H){
    IRF[,,k] <- temp[1:K,1:K]
    temp     <- Acan%*%temp
  }
  return(IRF)
}

VAR.IRF.AB <- function(B,A0_inv,BSig,H){
  
  K = dim(B)[2] # N variables
  L = dim(B)[1] # N regressors in VAR
  P = (L-1)/K # N lags
  
  IRF   <- array(0,dim=c(K,K,H))
  Pstar <- A0_inv %*% sqrt(diag(diag(BSig))) #t(chol(Sig))
  A     <- t(B[1:(L-1),1:K])
  Atemp <- cbind(diag(1,K*(P-1)),matrix(0,K*(P-1),K))
  Acan  <- rbind(A,Atemp)
  temp  <- rbind(Pstar,matrix(0,K*(P-1),K))
  for(k in 1:H){
    IRF[,,k] <- temp[1:K,1:K]
    temp     <- Acan%*%temp
  }
  return(IRF)
}

VAR.cum <- function(IRF){
  K = dim(IRF)[1] # N variables
  H = dim(IRF)[3] # N lags
  IRF1 <- array(0,dim=c(K,K,H))
  if(cum==1){
    IRF1[,,1]=IRF[,,1]
    for(k in 2:H){
      IRF1[,,k]=IRF1[,,k-1]+IRF[,,k]
    }
  }
  if(cum==0){
    IRF1=IRF
  }
  return(IRF1)
}

fiscal.mult <- function(MEANirf, mult.nom.var, mult.den.var, scaling, m.type, m.type2H = NULL) {
  IRF.nom <- MEANirf[mult.nom.var,mult.den.var,]
  IRF.den <- MEANirf[mult.den.var,mult.den.var,]
  if (m.type == 1 & cum == 0) {# UWAGA TU ZMIANA NA SKUMULOWANE IRFy
    IRF.den <- IRF.den[1]
  }
  if (m.type == 2 & cum == 0) {
    IRF.nom <- sum(IRF.nom[1:(m.type2H+1)])
    IRF.den <- sum(IRF.den[1:(m.type2H+1)])
  }
  f.mult <- IRF.nom/IRF.den/scaling
  return(f.mult)
}


# A function for a common legend in a plot
###############################################

g_legend<-function(a.gplot){
  tmp <- ggplot_gtable(ggplot_build(a.gplot))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  return(legend)}


# A function to run a chunk of code from external file (for sensitivity analysis)
###############################################
source2 <- function(file, start, end) {
  file.lines <- scan(file, what=character(), skip=start-1, nlines=end-start+1, sep='\n')
  file.lines.collapsed <- paste(file.lines, collapse='\n')
  source(textConnection(file.lines.collapsed))
}
