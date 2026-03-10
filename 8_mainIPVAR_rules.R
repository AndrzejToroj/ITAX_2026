#################
# VAR settings #
#################

Ndraws  <- 1000             # number of draws to calculate CI
CI      <- 0.90            # confidence interval ZMIENIONE
H       <- 24               # Horizon for graphs
est.method <- "OLS" # "OLS" "ML"
cum <- 1 # cummulative IRFs

Nvar    <- dim(Y)[2]        # number of endogenous variables
Nint    <- dim(idata)[2]    # number of interaction variables
Cnames  <- c(unique(cntr_id))  # country names
# Comparing Ni best/worst performers
Ni = 2 # four countries ZMIENIONE

opt=list()
opt$P      = P;        # lags
opt$Nvar   = Nvar;     # n. of endogenous variables
opt$Nint   = Nint;     # n. of interaction variables
opt$Cnames = Cnames;   # country names
opt$Ndraws = Ndraws;   # n. of bootstrap draws
opt$Ncntr  = Ncntr;    # n. of cross sections (panel)
opt$Nobs   = Nobs;     # n. of time obs. per item (panel)

#################################
# Creating observation matrices #
#################################

# regressors
X      <- IPVAR.X(Y,idata,opt,dummies)
opt$Ndum   = ncol(X) - (P+1)*Nvar*(1+Nint) - Ncntr
Nx     <- dim(X)[2]
opt$Nx <- Nx

# Restiction matrix 
rest <- matrix(TRUE,Nx,Nvar)
rownames(rest) <- colnames(X)
colnames(rest) <- colnames(Y)


############ Baseline estimates for OLS / Starting values for ML ##############
for(ni in 0:Nint){
  rest[1:Nvar + ni*(Nvar*(P+1)),]=A0
}

# Block diagonality restriction
# Lags with no interactions
blockRes = TRUE
if (Nglobal == 0) blockRes = FALSE
if(blockRes){
  xblockID = 1:Nglobal
  Nblock   = length(xblockID)
  A0a = matrix(TRUE, Nvar, Nblock)
  A0a[-xblockID,] = FALSE
  for(p in 1:P){
    rest[1:Nvar + Nvar*p,xblockID ]=A0a
  }
  # Lags for interactions
  A0a = matrix(FALSE, Nvar, Nblock)
  for(ni in 1:Nint){
    for(p in 0:P){
      rest[1:Nvar + Nvar*(p + ni*(P+1)),xblockID]=A0a
    }
  }
}

out    <- IPVAR.EST(Y,X,rest,opt,A0_non0rest=A0_non0rest)
Bhat   <- out$Bhat # [A0^T B^T mu^T]
SIGhat <- out$SIGhat # wariancje reszt postaci strukturalnej (=B*B)
reduced <- FALSE

if (est.method == "ML") {
  Ndraws  <- 100
  
  #Initial values of A and B
  A0_est <- list()
  A_initial <- c()
  for(ni in 0:Nint){
    A0_est[[ni+1]] = -t(Bhat[Nvar*(P+1)*ni + 1:Nvar,])
    A_initial <- c(A_initial, A0_est[[ni+1]][t(A0) == TRUE])
  }
  B_initial <- sqrt(diag(SIGhat))
  decision0 <- c(A_initial, B_initial)

  #Estimate reduced form
  for(ni in 0:Nint){
    rest[1:Nvar + ni*(Nvar*(P+1)),]=FALSE # ML zmienione
  }
  
  # IPVAR Estimation 
  out    <- IPVAR.EST(Y, X, rest, opt, MLmode = TRUE, A0 = t(A0), decision0 = decision0, A0_non0rest = A0_non0rest)
  Bhat   <- out$Bhat # [A0^T B^T mu^T]
  SIGhat <- out$SIGhat # wariancje reszt postaci strukturalnej (=B*B)
  
  reduced <- TRUE

}


####################


# VAR coefficients for individual countries              
outCntr <- IPVARtoVAR(Bhat,SIGhat,opt,Y,X,idata,reduced=reduced)
# This function returns VAR coefficients for hypothetical country
# i_hyp = 1
# outSim <- IPVARtoVARsim(Bhat, SIGhat,opt,i_hyp)


# Boostrapped IPVAR coefficients
Bboot   <- array(NA, dim = c(dim(Bhat),Ndraws))
SIGboot <- array(NA, dim = c(dim(SIGhat),Ndraws))
dimnames(Bboot)[[1]]   <- rownames(Bhat)
dimnames(Bboot)[[2]]   <- colnames(Bhat)
dimnames(SIGboot)[[1]] <- rownames(SIGhat)
dimnames(SIGboot)[[2]] <- colnames(SIGhat)

if (est.method == "ML") {
  for(nd in 1:Ndraws){
    yi   <- IPVAR.bootY(outCntr)         # create boot Y data
    xi   <- IPVAR.X(yi,idata,opt,dummies)        # create boot X data
    temp <- IPVAR.EST(yi,xi,rest,opt,MLmode = TRUE, A0 = t(A0), decision0 = decision0, A0_non0rest = A0_non0rest)    # estimate IPVAR for boot
    Bboot[,,nd]   = temp$Bhat
    SIGboot[,,nd] = temp$SIGhat                        
  }
}
if (est.method == "OLS") {
  for(nd in 1:Ndraws){
    yi   <- IPVAR.bootY(outCntr)         # create boot Y data
    xi   <- IPVAR.X(yi,idata,opt,dummies)        # create boot X data
    temp <- IPVAR.EST(yi,xi,rest,opt, A0_non0rest = A0_non0rest)    # estimate IPVAR for boot
    Bboot[,,nd]   = temp$Bhat
    SIGboot[,,nd] = temp$SIGhat                        
  }
}

    

#######################################################
# Boostrapped VAR coefficients for individual country #
# Figure 1                                            #
#######################################################


# for(cn in 1:Ncntr){           # it is possible to loop over countries
cn      = 22         # !!!!!!!!!!! select a country !!!!!!!!!!!!!!! - 22 NIEMCY 6 POLSKA 5 Czechy
ival    = colMeans(outCntr[[cn]]$idata,na.rm = TRUE) # for country values
#ival[2]    = 1                                        # for your own value  
  
temp    <- IPVARtoVARsim(Bhat,SIGhat,opt,ival,reduced=reduced)
Amean   <- temp$Acoef # VAR coefficient
SIGmean <- temp$Asig  # residuals covariance matrix
A0_invmean <- temp$A0_inv  # residuals covariance matrix
Bsigmean <- temp$Bsig  # residuals covariance matrix
    
# Bootstraped coefficients for IRF interval
Adraws                  = array(NA,dim=c(dim(Amean),Ndraws))
SIGdraws                = array(NA,dim=c(dim(SIGmean),Ndraws))
A0_invdraws              = array(NA,dim=c(dim(A0_invmean),Ndraws))
Bsigdraws               = array(NA,dim=c(dim(Bsigmean),Ndraws))
dimnames(Adraws)[[1]]   = rownames(Amean);   dimnames(Adraws)[[2]] <- colnames(Amean)
dimnames(SIGdraws)[[1]] = rownames(SIGmean); dimnames(SIGdraws)[[2]] <- colnames(SIGmean)
dimnames(A0_invdraws)[[1]]   = rownames(A0_invmean);   dimnames(A0_invdraws)[[2]] <- colnames(A0_invmean)
dimnames(Bsigdraws)[[1]] = rownames(Bsigmean); dimnames(Bsigdraws)[[2]] <- colnames(Bsigmean)
for(nd in 1:Ndraws){
      temp           <- IPVARtoVARsim(Bboot[,,nd],SIGboot[,,nd],opt,ival,reduced=reduced)
      Adraws[,,nd]   <- temp$Acoef
      SIGdraws[,,nd] <- temp$Asig
      A0_invdraws[,,nd]   <- temp$A0_inv
      Bsigdraws[,,nd] <- temp$Bsig
}
  
# IRF values
MEANirf <- VAR.cum(VAR.IRF.AB(Amean,A0_invmean,Bsigmean,H))
BOOTirf <- array(0, c(dim(MEANirf),Ndraws))
for(nd in 1:Ndraws){
    BOOTirf[,,,nd] <- VAR.cum(VAR.IRF.AB(Adraws[,,nd],A0_invdraws[,,nd],Bsigdraws[,,nd],H))
}

#Fiscal multipliers
if (mult.den.var == 1) {scal.var <- G_Y_ratio$G_Y[cn]}
if (mult.den.var == 3) {scal.var <- G_Y_ratio$T_Y[cn]}
MEANfmult1 <- fiscal.mult(MEANirf, Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
#MEANfmult2 <- fiscal.mult(MEANirf, Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 2, m.type2H = 12)# tu m.type=1 dla cum=1

BOOTfmult1 <- array(0, c(length(MEANfmult1),Ndraws))
#BOOTfmult2 <- array(0, c(length(MEANfmult2),Ndraws))
for(nd in 1:Ndraws){
  BOOTfmult1[,nd] <- fiscal.mult(BOOTirf[,,,nd], Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
 # BOOTfmult2[,nd] <- fiscal.mult(VAR.cum(BOOTirf[,,,nd]), Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 2, m.type2H = 12)
}
fmult1Dist <- data.frame(t(apply(BOOTfmult1,1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
colnames(fmult1Dist) <- c("m1_q05", "m1_q50", "m1_q95")
#fmult2Dist <- kronecker(matrix(1,H), matrix(quantile(BOOTfmult2, probs=c((1-CI)/2,0.5,1-(1-CI)/2)), nrow=1))
#colnames(fmult2Dist) <- c("m2_q05", "m2_q50", "m2_q95")

# fmult.table <- data.frame(horizon=0:(H-1),MEANfmult1,MEANfmult2,fmult1Dist,fmult2Dist) # for graph
fmult.table <- data.frame(horizon=0:(H-1),MEANfmult1,fmult1Dist)#,fmult2Dist) # for graph

# IRF plot
Kmax    <- ncol(Y)
var_nam <- substr(colnames(Y),1,1)
sh_nam  <- substr(colnames(Y),1,1)
  
    
# plot please note that you can choose between mean and median IRF
figs <- list(); plN = 1
    for(res in 1:Kmax){
      for(imp in 1:Kmax){
        irfDist <- data.frame(t(apply(BOOTirf[res,imp,,],1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
        irfDist <- cbind(0:(H-1),irfDist, MEANirf[res,imp,])    
        names(irfDist) <- c("horizon","lower","median","upper", "mean")
        figs[[plN]] <- ggplot(irfDist, aes(x=horizon)) + 
          geom_line(aes(y=median), colour="black", size=1.2) + 
          geom_ribbon(aes(ymin=lower, ymax=upper), alpha=0.1) +
          theme_bw()+
          theme(text = element_text(size=10))+
          #      axis.text.x=element_blank(),axis.text.y=element_blank()
          # labs(title=paste(sh_nam[imp],"shock"), y=var_nam[res], x="horizon", caption="")+
          geom_hline(yintercept=0)+
          theme(plot.margin=unit(c(0.1,0.1,0.1,0.1), "cm"))
        #############################
        if(res == 1){
          figs[[plN]] <- figs[[plN]] +
            labs(title=paste(sh_nam[imp],"shock"))
        }
        ##############################
        if(imp == 1){
          figs[[plN]] <- figs[[plN]] +
            labs(y=var_nam[res])
        } else {
          figs[[plN]] <- figs[[plN]] +
            labs(y="")
        }
        #############################
        if(res == Kmax){
          figs[[plN]] <- figs[[plN]] +
            labs(x="horizon")
        } else {
          figs[[plN]] <- figs[[plN]] +
            labs(x="") +
            theme(axis.text.x=element_blank())
        }
        ############################
        plN = plN+1  
      }
    }
    
tempFig = "grid.arrange("
    for(i in 1:(plN-1)){                         # 1:length(figs)
      tempFig <- paste0(tempFig,"figs[[",i,"]],")
    }
    tempFig <- paste0(tempFig,"ncol=",Kmax,")")
    
# windows()
eval(parse(text = tempFig))

file_name <- switch(FRI_GDY,
                    "1" = "Fig1_FRI_DE.pdf",
                    "2" = "Fig1_GDY_DE.pdf",
                    "3" = "Fig1_OPY_DE.pdf",
                    stop("Nieprawidłowa wartość FRI_GDY")
)
pdf(file = file.path(dest_folder, file_name), width = 8, height = 6)

eval(parse(text = tempFig))
dev.off() 
###########################################################################
#Figure 1a fiscal multipliers

figFMult <- ggplot(fmult.table, aes(x = horizon)) + 
  geom_line(aes(y = MEANfmult1, colour = "MEANfmult1"), size = 1.2) + 
  # geom_line(aes(y = MEANfmult2, colour = "MEANfmult2"), size = 1.2) +
  geom_ribbon(aes(ymin = m1_q05, ymax = m1_q95), colour = "gray", alpha = 0.1) +
  # geom_ribbon(aes(ymin = m2_q05, ymax = m2_q95), colour = "red", alpha = 0.1) +
  theme_bw() +
  theme(text = element_text(size = 16),
        plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"),
        legend.position = "none") +  # usuwa legendę
  geom_hline(yintercept = 0) +
  geom_hline(yintercept = 1) +
  labs(x = "horizon", y = "") +
  ylim(-1.5, 3)

print(figFMult)

file_name <- switch(FRI_GDY,
                    "1" = "Fig1a_FRI_DE.pdf",
                    "2" = "Fig1a_GDY_DE.pdf",
                    "3" = "Fig1a_OPY_DE.pdf",
                    stop("Nieprawidłowa wartość FRI_GDY")
)

pdf(file = file.path(dest_folder, file_name), width = 8, height = 6)
print(figFMult)
dev.off()
###########################################################################
#######################################################
# Boostrapped VAR coefficients for individual country #
# Figure 1                                            #
#######################################################


# for(cn in 1:Ncntr){           # it is possible to loop over countries
cn      = 9        # !!!!!!!!!!! select a country !!!!!!!!!!!!!!! - 22 NIEMCY 6 POLSKA 5 Czechy
ival    = colMeans(outCntr[[cn]]$idata,na.rm = TRUE) # for country values
#ival[2]    = 1                                        # for your own value  

temp    <- IPVARtoVARsim(Bhat,SIGhat,opt,ival,reduced=reduced)
Amean   <- temp$Acoef # VAR coefficient
SIGmean <- temp$Asig  # residuals covariance matrix
A0_invmean <- temp$A0_inv  # residuals covariance matrix
Bsigmean <- temp$Bsig  # residuals covariance matrix

# Bootstraped coefficients for IRF interval
Adraws                  = array(NA,dim=c(dim(Amean),Ndraws))
SIGdraws                = array(NA,dim=c(dim(SIGmean),Ndraws))
A0_invdraws              = array(NA,dim=c(dim(A0_invmean),Ndraws))
Bsigdraws               = array(NA,dim=c(dim(Bsigmean),Ndraws))
dimnames(Adraws)[[1]]   = rownames(Amean);   dimnames(Adraws)[[2]] <- colnames(Amean)
dimnames(SIGdraws)[[1]] = rownames(SIGmean); dimnames(SIGdraws)[[2]] <- colnames(SIGmean)
dimnames(A0_invdraws)[[1]]   = rownames(A0_invmean);   dimnames(A0_invdraws)[[2]] <- colnames(A0_invmean)
dimnames(Bsigdraws)[[1]] = rownames(Bsigmean); dimnames(Bsigdraws)[[2]] <- colnames(Bsigmean)
for(nd in 1:Ndraws){
  temp           <- IPVARtoVARsim(Bboot[,,nd],SIGboot[,,nd],opt,ival,reduced=reduced)
  Adraws[,,nd]   <- temp$Acoef
  SIGdraws[,,nd] <- temp$Asig
  A0_invdraws[,,nd]   <- temp$A0_inv
  Bsigdraws[,,nd] <- temp$Bsig
}

# IRF values
MEANirf <- VAR.cum(VAR.IRF.AB(Amean,A0_invmean,Bsigmean,H))
BOOTirf <- array(0, c(dim(MEANirf),Ndraws))
for(nd in 1:Ndraws){
  BOOTirf[,,,nd] <- VAR.cum(VAR.IRF.AB(Adraws[,,nd],A0_invdraws[,,nd],Bsigdraws[,,nd],H))
}

#Fiscal multipliers
if (mult.den.var == 1) {scal.var <- G_Y_ratio$G_Y[cn]}
if (mult.den.var == 3) {scal.var <- G_Y_ratio$T_Y[cn]}
MEANfmult1 <- fiscal.mult(MEANirf, Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
#MEANfmult2 <- fiscal.mult(MEANirf, Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 2, m.type2H = 12)# tu m.type=1 dla cum=1

BOOTfmult1 <- array(0, c(length(MEANfmult1),Ndraws))
#BOOTfmult2 <- array(0, c(length(MEANfmult2),Ndraws))
for(nd in 1:Ndraws){
  BOOTfmult1[,nd] <- fiscal.mult(BOOTirf[,,,nd], Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
  # BOOTfmult2[,nd] <- fiscal.mult(VAR.cum(BOOTirf[,,,nd]), Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 2, m.type2H = 12)
}
fmult1Dist <- data.frame(t(apply(BOOTfmult1,1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
colnames(fmult1Dist) <- c("m1_q05", "m1_q50", "m1_q95")
#fmult2Dist <- kronecker(matrix(1,H), matrix(quantile(BOOTfmult2, probs=c((1-CI)/2,0.5,1-(1-CI)/2)), nrow=1))
#colnames(fmult2Dist) <- c("m2_q05", "m2_q50", "m2_q95")

# fmult.table <- data.frame(horizon=0:(H-1),MEANfmult1,MEANfmult2,fmult1Dist,fmult2Dist) # for graph
fmult.table <- data.frame(horizon=0:(H-1),MEANfmult1,fmult1Dist)#,fmult2Dist) # for graph

# IRF plot
Kmax    <- ncol(Y)
var_nam <- substr(colnames(Y),1,1)
sh_nam  <- substr(colnames(Y),1,1)


# plot please note that you can choose between mean and median IRF
figs <- list(); plN = 1
for(res in 1:Kmax){
  for(imp in 1:Kmax){
    irfDist <- data.frame(t(apply(BOOTirf[res,imp,,],1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
    irfDist <- cbind(0:(H-1),irfDist, MEANirf[res,imp,])    
    names(irfDist) <- c("horizon","lower","median","upper", "mean")
    figs[[plN]] <- ggplot(irfDist, aes(x=horizon)) + 
      geom_line(aes(y=median), colour="black", size=1.2) + 
      geom_ribbon(aes(ymin=lower, ymax=upper), alpha=0.1) +
      theme_bw()+
      theme(text = element_text(size=10))+
      #      axis.text.x=element_blank(),axis.text.y=element_blank()
      # labs(title=paste(sh_nam[imp],"shock"), y=var_nam[res], x="horizon", caption="")+
      geom_hline(yintercept=0)+
      theme(plot.margin=unit(c(0.1,0.1,0.1,0.1), "cm"))
    #############################
    if(res == 1){
      figs[[plN]] <- figs[[plN]] +
        labs(title=paste(sh_nam[imp],"shock"))
    }
    ##############################
    if(imp == 1){
      figs[[plN]] <- figs[[plN]] +
        labs(y=var_nam[res])
    } else {
      figs[[plN]] <- figs[[plN]] +
        labs(y="")
    }
    #############################
    if(res == Kmax){
      figs[[plN]] <- figs[[plN]] +
        labs(x="horizon")
    } else {
      figs[[plN]] <- figs[[plN]] +
        labs(x="") +
        theme(axis.text.x=element_blank())
    }
    ############################
    plN = plN+1  
  }
}

tempFig = "grid.arrange("
for(i in 1:(plN-1)){                         # 1:length(figs)
  tempFig <- paste0(tempFig,"figs[[",i,"]],")
}
tempFig <- paste0(tempFig,"ncol=",Kmax,")")

# windows()
eval(parse(text = tempFig))

file_name <- switch(FRI_GDY,
                    "1" = "Fig1_FRI_PL.pdf",
                    "2" = "Fig1_GDY_PL.pdf",
                    "3" = "Fig1_OPY_PL.pdf",
                    stop("Nieprawidłowa wartość FRI_GDY")
)
pdf(file = file.path(dest_folder, file_name), width = 8, height = 6)

eval(parse(text = tempFig))
dev.off() 
###########################################################################
#Figure 1a fiscal multipliers

figFMult <- ggplot(fmult.table, aes(x = horizon)) + 
  geom_line(aes(y = MEANfmult1, colour = "MEANfmult1"), size = 1.2) + 
  # geom_line(aes(y = MEANfmult2, colour = "MEANfmult2"), size = 1.2) +
  geom_ribbon(aes(ymin = m1_q05, ymax = m1_q95), colour = "gray", alpha = 0.1) +
  # geom_ribbon(aes(ymin = m2_q05, ymax = m2_q95), colour = "red", alpha = 0.1) +
  theme_bw() +
  theme(text = element_text(size = 16),
        plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"),
        legend.position = "none") +  # usuwa legendę
  geom_hline(yintercept = 0) +
  geom_hline(yintercept = 1) +
  labs(x = "horizon", y = "") +
  ylim(-1.5, 3)

print(figFMult)

file_name <- switch(FRI_GDY,
                    "1" = "Fig1a_FRI_PL.pdf",
                    "2" = "Fig1a_GDY_PL.pdf",
                    "3" = "Fig1a_OPY_PL.pdf",
                    stop("Nieprawidłowa wartość FRI_GDY")
)

pdf(file = file.path(dest_folder, file_name), width = 8, height = 6)
print(figFMult)
dev.off()


#########################################################
# Mean IRF for all countries or hypothetical scenarios  #
# Figure 2                                              #  
#########################################################

Nsc     = Ncntr       # number of scenarios

# Matrices for scenarios
ival      = matrix(0,Nsc,Nint)   # scenarios for institutional variable
ScNames   = NULL   # scenario names
Avals     = array(NA,dim=c(Nvar*P+1,Nvar,Nsc))
SIGvals   = array(NA,dim=c(Nvar,Nvar,Nsc))
A0_invvals= array(NA,dim=c(Nvar,Nvar,Nsc))
Bsigvals  = array(NA,dim=c(Nvar,Nvar,Nsc))
IRFvals   = array(NA,dim=c(Nvar,Nvar,H,Nsc))
Fmult1vals <- array(NA, c(H,Nsc))
Fmult2vals <- array(NA, Nsc)

# Scenarios can be for countries, but also for hypothetical values - co to znaczy?
for(ns in 1:Nsc){           
  ival[ns,]      = colMeans(outCntr[[ns]]$idata,na.rm = TRUE)
  ScNames        = c(ScNames,outCntr[[ns]]$Cname)
  temp           = IPVARtoVARsim(Bhat,SIGhat,opt,ival[ns,],reduced=reduced)
  Avals[,,ns]    = temp$Acoef
  SIGvals[,,ns]  = temp$Asig
  A0_invvals[,,ns]    = temp$A0_inv
  Bsigvals[,,ns] = temp$Bsig
  IRFvals[,,,ns] = VAR.cum(VAR.IRF.AB(Avals[,,ns],A0_invvals[,,ns],Bsigvals[,,ns],H))
  Fmult1vals[,ns] <- fiscal.mult(IRFvals[,,,ns], Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1, m.type2H = 12)
  Fmult2vals[ns] <- fiscal.mult(IRFvals[,,,ns], Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 2, m.type2H = 12)
}  

# IRF plot
# You can customize names of plots here
#ScNames <- c("IDN","THA","PHL","MYS","KOR","CHN","IND","JPN")
#var_nam <- c("VIX","IPI_US","CPI_US","I_10YUS","IPI","CPI","I_10Y")
#sh_nam  <-  c("VIX","IPI_US","CPI_US","I_10YUS","IPI","CPI","I_10Y")

var_nam <- substr(colnames(Y),1,1)
sh_nam  <- substr(colnames(Y),1,1)

custom.col <- c("#FFDB6D", "#C4961A", "#F4EDCA", "#4E84C4", "#4F94CD",
                "#D16103", "#C3D7A4", "#7FFFD4", "#9B30FF", "#8B5A2B",
                "#00F5FF", "#8B1A1A", "#FFD700", 
                "#FF7F24", "#551A8B", "#52854C", "#B0E2FF", "#CD6889",
                "#8B8B00", "#8B5F65", "#F4EDCA", 
                "#FF4040", "#698B22", "#B4EEB4", "#FF1493", "#293352",
                "#FFFF00")

figs <- list(); plN = 1
  for(res in (Nglobal+mult.nom.var)){ 
    for(imp in (Nglobal+mult.den.var)){ #uwaga tu zmieniam 1 dla G i 3 dla T
      irfDist <- data.frame(100*IRFvals[res,imp,,])
      irfDist <- cbind(0:(H-1),irfDist)    
      names(irfDist) <- c("horizon",ScNames)
      irfDist0 <- melt(irfDist, id.vars = c("horizon"), variable.name = "Sc", value.name  = "value")
      
      figs[[plN]] <- ggplot(irfDist0, aes(x=horizon, y=value, col=Sc)) + 
        scale_color_grey() +
        #geom_line(aes(linetype=Sc), size=1.2) + # Here was the problem -- only 12 linetypes in R -- http://sape.inf.usi.ch/quick-reference/ggplot2/linetype
        geom_line(size=1.2) +
        scale_colour_manual(values= custom.col) +
        theme_bw()+
        theme(text = element_text(size=10))+
        geom_hline(yintercept=0)+
        theme(plot.margin=unit(c(0.1,0.1,0.1,0.1), "cm"))+
        # theme(legend.position = "bottom", legend.box = "horizontal")+
        theme(legend.position = "bottom", legend.direction = "horizontal")+
        guides(linetype = guide_legend(nrow = 2))+    ############ poprawić?
        theme(legend.title=element_blank())
      #############################
      if(res == 2){
        figs[[plN]] <- figs[[plN]] +
          labs(title=paste(sh_nam[imp],"shock"))
      }
      ##############################
      if(imp == 1){
        figs[[plN]] <- figs[[plN]] +
          labs(y=var_nam[res], "shock G")
      } else {
        figs[[plN]] <- figs[[plN]] +
          labs(y=var_nam[res], "shock T")
      }
      #############################
      if(res == 3){
        figs[[plN]] <- figs[[plN]] +
          labs(title=paste(sh_nam[imp],"shock"))
      } else {
        figs[[plN]] <- figs[[plN]] +
          labs(x="") +
          theme(axis.text.x=element_blank())
      }
      ############################
      plN = plN+1  
    }
  }
  
  
  mylegend<-g_legend(figs[[1]])
  
  tempFig = "grid.arrange(arrangeGrob("
  for(i in 1:(plN-1)){                         # 1:length(figs)
    tempFig <- paste0(tempFig,"figs[[",i,"]]+ theme(legend.position='none'),")
  }
  tempFig <- paste0(tempFig,"ncol=2), mylegend, nrow=2,heights=c(10, 2))" )
  
eval(parse(text = tempFig))
  
# filename = paste0("IRF_all_",paste0(iName, collapse="_"),".pdf") 
file_name <- switch(FRI_GDY,
                    "1" = "Fig2_FRI.pdf",
                    "2" = "Fig2_GDY.pdf",
                    "3" = "Fig2_OPY.pdf",
                    stop("Nieprawidłowa wartość FRI_GDY")
)
pdf(file = file.path(dest_folder, file_name), width = 8, height = 6)

eval(parse(text = tempFig))
dev.off() 


### Figure 2a - fiscal multipliers cross-country view (mean) ##########
Fmult1DistC <- data.frame(Fmult1vals)
Fmult1DistC <- cbind(0:(H-1),Fmult1DistC)    
names(Fmult1DistC) <- c("horizon",ScNames)
Fmult1DistC0 <- melt(Fmult1DistC, id.vars = c("horizon"), variable.name = "Sc", value.name  = "value")


Fmult2DistC <- data.frame(kronecker(matrix(1,H), matrix(Fmult2vals, nrow=1)))
Fmult2DistC <- cbind(0:(H-1),Fmult2DistC)    
names(Fmult2DistC) <- c("horizon",ScNames)
Fmult2DistC0 <- melt(Fmult2DistC, id.vars = c("horizon"), variable.name = "Sc", value.name  = "value")

FMult1C <- ggplot(Fmult1DistC0, aes(x=horizon, y=value, col=Sc)) + 
  scale_color_grey() +
  #geom_line(aes(linetype=Sc), size=1.2) + # Here was the problem -- only 12 linetypes in R -- http://sape.inf.usi.ch/quick-reference/ggplot2/linetype
  geom_line(size=1.2) +
  scale_colour_manual(values=custom.col) +
  theme_bw()+
  theme(text = element_text(size=10))+
  geom_hline(yintercept=0)+
  theme(plot.margin=unit(c(0.1,0.1,0.1,0.1), "cm"))+
  # theme(legend.position = "bottom", legend.box = "horizontal")+
  theme(legend.position = "bottom", legend.direction = "horizontal")+
  guides(linetype = guide_legend(nrow = 2))+    ############ poprawić?
  theme(legend.title=element_blank())+
  labs(title="fiscal multiplier type 1", x="horizon", y="")

FMult2C <- ggplot(Fmult2DistC0, aes(x=horizon, y=value, col=Sc)) + 
  scale_color_grey() +
  #geom_line(aes(linetype=Sc), size=1.2) + # Here was the problem -- only 12 linetypes in R -- http://sape.inf.usi.ch/quick-reference/ggplot2/linetype
  geom_line(size=1.2) +
  scale_colour_manual(values=custom.col) +
  theme_bw()+
  theme(text = element_text(size=10))+
  geom_hline(yintercept=0)+
  theme(plot.margin=unit(c(0.1,0.1,0.1,0.1), "cm"))+
  # theme(legend.position = "bottom", legend.box = "horizontal")+
  theme(legend.position = "bottom", legend.direction = "horizontal")+
  guides(linetype = guide_legend(nrow = 2))+    ############ poprawić?
  theme(legend.title=element_blank())+
  labs(title="fiscal multiplier type 2", x="horizon", y="")

mylegend <- g_legend(FMult1C)

tempFig = "grid.arrange(arrangeGrob(FMult1C + theme(legend.position='none'),
                                    FMult2C + theme(legend.position='none'),
                                    ncol=2), 
                        mylegend, 
                        nrow=2, heights=c(10, 2))"
eval(parse(text = tempFig))

file_name <- switch(FRI_GDY,
                    "1" = "Fig2a_FRI.pdf",
                    "2" = "Fig2a_GDY.pdf",
                    "3" = "Fig2a_OPY.pdf",
                    stop("Nieprawidłowa wartość FRI_GDY")
)
pdf(file = file.path(dest_folder, file_name), width = 8, height = 6)


eval(parse(text = tempFig))
dev.off() 
############################################


#######################################################
# Comparison of various countries                     #
# Figure 3                                            #
#######################################################

# To compare two countries     
# cn1      = 2           # select two countries or two values
# cn2      = 5             
# ival1    = colMeans(outCntr[[cn1]]$idata,na.rm = TRUE) # for country values
# ival2    = colMeans(outCntr[[cn2]]$idata,na.rm = TRUE) # for country values


  
ivals = matrix(NA,Ncntr,Nint); rownames(ivals)<- Cnames; colnames(ivals)<-iName
for(i in 1:Ncntr){ivals[i,] <- colMeans(outCntr[[i]]$idata,na.rm = TRUE)}
ival1 <- mean(sort(ivals[,1])[1:Ni])
#ival2 <- mean(sort(ivals[,1])[(Ncntr-Ni):Ncntr])
ival2 <- 1

# Two interaction variables scenario, You need to fix the value for the second variable 
if(Nint==2){    ###### Scenario with two interaction variables
  ival1 = c(ival1,mean(idata[,2],na.rm = TRUE))
  ival2 = c(ival2,mean(idata[,2],na.rm = TRUE))
}
# Three interaction variables scenario, You need to fix the value for the second and third variable 
if(Nint==3){    ###### Scenario with three interaction variables
  ival1 = c(ival1,colMeans(idata[,2:3],na.rm = TRUE))
  ival2 = c(ival2,colMeans(idata[,2:3],na.rm = TRUE))
}

# quantile(idata,probs=c(0.05,0.95))
# ival1 = -1.1
# ival2 = 1.87

for(i in 1:2){
  if(i==1){ival=ival1}
  if(i==2){ival=ival2}
  temp    <- IPVARtoVARsim(Bhat,SIGhat,opt,ival,reduced=reduced)
  Amean   <- temp$Acoef # VAR coefficient
  SIGmean <- temp$Asig  # residuals covariance matrix
  A0_invmean <- temp$A0_inv
  Bsigmean <- temp$Bsig
    
  # Bootstraped coefficients for IRF interval
  Adraws                  = array(NA,dim=c(dim(Amean),Ndraws))
  SIGdraws                = array(NA,dim=c(dim(SIGmean),Ndraws))
  A0_invdraws                = array(NA,dim=c(dim(A0_invmean),Ndraws))
  Bsigdraws                = array(NA,dim=c(dim(Bsigmean),Ndraws))
  for(nd in 1:Ndraws){
      temp           <- IPVARtoVARsim(Bboot[,,nd],SIGboot[,,nd],opt,ival,reduced=reduced)
      Adraws[,,nd]   <- temp$Acoef
      SIGdraws[,,nd] <- temp$Asig
      A0_invdraws[,,nd]   <- temp$A0_inv
      Bsigdraws[,,nd] <- temp$Bsig
  }
  Amean   = apply(Adraws,c(1,2), mean)
  SIGmean = apply(SIGdraws,c(1,2), mean)
  A0_invmean = apply(A0_invdraws,c(1,2), mean)
  Bsigmean = apply(Bsigdraws,c(1,2), mean)
    
  # IRF values
  MEANirf <- VAR.cum(VAR.IRF.AB(Amean,A0_invmean,Bsigmean,H))
  BOOTirf <- array(0, c(dim(MEANirf),Ndraws))
  for(nd in 1:Ndraws){
      BOOTirf[,,,nd] <- VAR.cum(VAR.IRF.AB(Adraws[,,nd],A0_invdraws[,,nd],Bsigdraws[,,nd],H))
  }
  #MEANirf <- apply(BOOTirf,c(1,2,3),mean)
    
  eval(parse(text = paste0("MEANirf",i,"= MEANirf;")))
  eval(parse(text = paste0("BOOTirf",i,"= BOOTirf;")))
}
# difference between IRFS
BOOTirfDiff = BOOTirf1 - BOOTirf2 
MEANirfDiff = MEANirf1 - MEANirf2 

    
# IRF plot
var_nam <- substr(colnames(Y),1,1)
sh_nam  <- substr(colnames(Y),1,1)
    
    
# plot please note that you can choose between mean and median IRF
figs <- list(); figsDiff <- list(); plN = 1
    for(res in (Nglobal+mult.nom.var)){ 
      for(imp in (Nglobal+mult.den.var)){ # chyba tu trzeba zmienic na T, czyli 3 dla T i 1 dla G
        
        irfDist1    <- data.frame(t(apply(BOOTirf1[res,imp,,],1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
        irfDist2    <- data.frame(t(apply(BOOTirf2[res,imp,,],1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
        irfDistDiff <- data.frame(t(apply(BOOTirfDiff[res,imp,,],1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
        irfDist <- cbind(0:(H-1),irfDist1, MEANirf1[res,imp,],irfDist2, MEANirf2[res,imp,],irfDistDiff, MEANirfDiff[res,imp,])    
        names(irfDist) <- c("horizon","lower1","median1","upper1", "mean1","lower2","median2","upper2", "mean2","lowerD","medianD","upperD", "meanD")
        
        # figs for both
        figs[[plN]] <- ggplot(irfDist, aes(x=horizon)) + 
          geom_line(aes(y=median1), colour="black", size=1.2) + 
          geom_ribbon(aes(ymin=lower1, ymax=upper1), alpha=0.1, colour = "black") +
          geom_line(aes(y=median2), colour="red", size=1.2) + 
          geom_ribbon(aes(ymin=lower2, ymax=upper2), alpha=0.1, colour = "red", fill = "red") +
          theme_bw()+
          theme(text = element_text(size=10))+
          geom_hline(yintercept=0)+
          theme(plot.margin=unit(c(0.1,0.1,0.1,0.1), "cm"))
        # fig for the difference
        figsDiff[[plN]] <- ggplot(irfDist, aes(x=horizon)) + 
          geom_line(aes(y=medianD), colour="black", size=1.2) + 
          geom_ribbon(aes(ymin=lowerD, ymax=upperD), alpha=0.1, colour = "black") +
          theme_bw()+
          theme(text = element_text(size=10))+
          geom_hline(yintercept=0)+
          theme(plot.margin=unit(c(0.1,0.1,0.1,0.1), "cm"))
        
        #############################
        if(res == 2){
          figs[[plN]] <- figs[[plN]] + labs(title=paste(sh_nam[imp],"shock")) #tytul wykresu
        }
        ##############################
        if(imp == 1){
          figs[[plN]] <- figs[[plN]] + labs(y=var_nam[res])
          figsDiff[[plN]] <- figsDiff[[plN]] + labs(y="Difference for Y shock")
        } else {
          figs[[plN]] <- figs[[plN]] + labs(y="")
          figsDiff[[plN]] <- figsDiff[[plN]] + labs(y="Difference for T shock")
        }
        #############################
        # if(res == 3){
        #   figsDiff[[plN]] <- figsDiff[[plN]] + labs(x="horizon")
        #   figs[[plN]] <- figs[[plN]]          + labs(x="") + theme(axis.text.x=element_blank())
        # } else {
        #   figs[[plN]] <- figs[[plN]]          + labs(x="") + theme(axis.text.x=element_blank())
        #   figsDiff[[plN]] <- figsDiff[[plN]]  + labs(x="") + theme(axis.text.x=element_blank())
        # }
        ############################
        plN = plN+1  
      }
    }
    tempFig = "grid.arrange("
    for(i in c(1)){tempFig <- paste0(tempFig,"figs[[",i,"]],")}
    for(i in c(1)){tempFig <- paste0(tempFig,"figsDiff[[",i,"]],")}
    windows()
    tempFig <- paste0(tempFig,"ncol=2)")
    eval(parse(text = tempFig))

    file_name <- switch(FRI_GDY,
                        "1" = "Fig3_FRI.pdf",
                        "2" = "Fig3_GDY.pdf",
                        "3" = "Fig3_OPY.pdf",
                        stop("Nieprawidłowa wartość FRI_GDY")
    )
    pdf(file = file.path(dest_folder, file_name), width = 8, height = 6)
    eval(parse(text = tempFig))
    dev.off()
    
    #Figure with 2 panes for each multiplier separately
    figs1 <- list(); figs2 <- list(); plN = 1
    min12 <- min(c(irfDist$lower1,irfDist$lower2))
    max12 <- max(c(irfDist$upper1,irfDist$upper2))
    for(res in (Nglobal+mult.nom.var)){ 
      for(imp in (Nglobal+mult.den.var)){ 
        
        # figs for both
        figs1[[plN]] <- ggplot(irfDist, aes(x=horizon)) +
          scale_y_continuous(limits = c(min12, max12)) + 
          geom_line(aes(y=median1, colour="darkred"), size=1.2) + 
          geom_ribbon(aes(ymin=lower1, ymax=upper1), fill = "darkred", alpha=0.1) +
          theme_bw() +
          theme(text = element_text(size=12)) +  # Default font size and type
          geom_hline(yintercept=0) +
          theme(
            plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"),
            legend.position = "none",  # Suppress legend
            axis.title = element_text(size=10),  # Font for axis titles
            plot.title = element_text(size=10, hjust=0.5)  # Font for plot title
          ) +
          labs(
            if (FRI_GDY==1){
              title = "low FRI"
            } else {title = "low GDY"},
            y = "fiscal multiplier Y/G",
            x = "horizon"
          )
        figs2[[plN]] <- ggplot(irfDist, aes(x=horizon)) +
          scale_y_continuous(limits = c(min12, max12)) + 
          geom_line(aes(y=median2, colour="darkred"), size=1.2) + 
          geom_ribbon(aes(ymin=lower2, ymax=upper2), fill = "darkred", alpha=0.1) +
          theme_bw() +
          theme(text = element_text(size=12)) +  # Default font size and type
          geom_hline(yintercept=0) +
          theme(
            plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"),
            legend.position = "none",  # Suppress legend
            axis.title = element_text(size=10),  # Font for axis titles
            plot.title = element_text(size=10, hjust=0.5)  # Font for plot title
          ) +
          labs(
            if (FRI_GDY==1){
              title = "high FRI"
            } else {title = "high GDY"},
            y = "fiscal multiplier Y/G",
            x = "horizon"
          )
      }
    }
    tempFig = "grid.arrange("
    for(i in c(1)){tempFig <- paste0(tempFig,"figs1[[",i,"]],")}
    for(i in c(1)){tempFig <- paste0(tempFig,"figs2[[",i,"]],")}
    tempFig <- paste0(tempFig,"ncol=2)")
    windows()
    eval(parse(text = tempFig))
    
    file_name <- switch(FRI_GDY,
                        "1" = "Fig3a_FRI.pdf",
                        "2" = "Fig3a_GDY.pdf",
                        "3" = "Fig3a_OPY.pdf",
                        stop("Nieprawidłowa wartość FRI_GDY")
    )
    pdf(file = file.path(dest_folder, file_name), width = 8, height = 6)

    eval(parse(text = tempFig))
    dev.off()
    
    
    
    ######### Fig 3b
    #Fiscal multipliers for 2 extreme cases
    MEANfmult1b <- fiscal.mult(MEANirf1, Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
    MEANfmult2b <- fiscal.mult(MEANirf2, Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
    
    BOOTfmult1b <- array(0, c(length(MEANfmult1b),Ndraws))
    BOOTfmult2b <- array(0, c(length(MEANfmult2b),Ndraws))
    for(nd in 1:Ndraws){
      BOOTfmult1b[,nd] <- fiscal.mult(BOOTirf1[,,,nd], Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
      BOOTfmult2b[,nd] <- fiscal.mult(BOOTirf2[,,,nd], Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
    }
    fmult1Distb <- data.frame(t(apply(BOOTfmult1b,1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
    colnames(fmult1Distb) <- c("m1_q05", "m1_q50", "m1_q95")
    fmult2Distb <- data.frame(t(apply(BOOTfmult2b,1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
    colnames(fmult2Distb) <- c("m2_q05", "m2_q50", "m2_q95")
    
    fmult.tableb <- data.frame(horizon=0:(H-1),MEANfmult1b,MEANfmult2b,fmult1Distb,fmult2Distb) # for graph
    
    
    figs1 <- list(); figs2 <- list(); plN = 1
    min12 <- min(c(fmult.tableb$m1_q05,fmult.tableb$m2_q05))
    max12 <- max(c(fmult.tableb$m1_q95,fmult.tableb$m2_q95))
    IRF_Mult <- cbind(irfDist, fmult.tableb[,2:9])
    for(res in (Nglobal+mult.nom.var)){ 
      for(imp in (Nglobal+mult.den.var)){ 
        
        # figs for both
        figs1[[plN]] <- ggplot(IRF_Mult, aes(x=horizon)) +
          scale_y_continuous(limits = c(-1, 2)) + 
          geom_line(aes(y=MEANfmult1b, colour="darkred"), size=1.2) + 
          geom_ribbon(aes(ymin=m1_q05, ymax=m1_q95), fill = "darkred", alpha=0.1) +
          theme_bw() +
          theme(text = element_text(size=12)) +  # Default font size and type
          geom_hline(yintercept=0) +
          theme(
            plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"),
            legend.position = "none",  # Suppress legend
            axis.title = element_text(size=10),  # Font for axis titles
            plot.title = element_text(size=10, hjust=0.5)  # Font for plot title
          ) +
          labs(
            title = ifelse(FRI_GDY == 1, "low FRI",
                           ifelse(FRI_GDY == 2, "low GDY",
                                  ifelse(FRI_GDY == 3, "low OPY", "unknown FRI"))),
            y = "fiscal multiplier Y/G",
            x = "horizon"
          )
        
        figs2[[plN]] <- ggplot(IRF_Mult, aes(x=horizon)) +
          scale_y_continuous(limits = c(-1, 2)) + 
          geom_line(aes(y=MEANfmult2b, colour="darkred"), size=1.2) + 
          geom_ribbon(aes(ymin=m2_q05, ymax=m2_q95), fill = "darkred", alpha=0.1) +
          theme_bw() +
          theme(text = element_text(size=12)) +  # Default font size and type
          geom_hline(yintercept=0) +
          theme(
            plot.margin = unit(c(0.1, 0.1, 0.1, 0.1), "cm"),
            legend.position = "none",  # Suppress legend
            axis.title = element_text(size=10),  # Font for axis titles
            plot.title = element_text(size=10, hjust=0.5)  # Font for plot title
          ) +
          
          
          labs(
            title = ifelse(FRI_GDY == 1, "high FRI",
                           ifelse(FRI_GDY == 2, "high GDY",
                                  ifelse(FRI_GDY == 3, "high OPY", "unknown FRI"))),
            y = "fiscal multiplier Y/G",
            x = "horizon"
          )
        
        
        
        # #############################
        # if(res == 2){
        #   figs1[[plN]] <- figs1[[plN]] + labs(title=paste("low FRI")) #tytul wykresu
        #   figs2[[plN]] <- figs2[[plN]] + labs(title=paste("high FRI")) #tytul wykresu
        # }
        # ##############################
        # figs1[[plN]] <- figs1[[plN]] + labs(y=paste0("fiscal multiplier ", var_nam[res], "/", var_nam[imp]))
        # figs2[[plN]] <- figs2[[plN]] + labs(y=paste0("fiscal multiplier ", var_nam[res], "/", var_nam[imp]))
        # plN = plN+1  
      }
    }
    tempFig = "grid.arrange("
    for(i in c(1)){tempFig <- paste0(tempFig,"figs1[[",i,"]],")}
    for(i in c(1)){tempFig <- paste0(tempFig,"figs2[[",i,"]],")}
    tempFig <- paste0(tempFig,"ncol=2)")
    windows(width = 8, height = 4) 
    eval(parse(text = tempFig))
    
    file_name <- switch(FRI_GDY,
                        "1" = "Fig3b_FRI.pdf",
                        "2" = "Fig3b_GDY.pdf",
                        "3" = "Fig3b_OPY.pdf",
                        stop("Nieprawidłowa wartość FRI_GDY")
    )
    pdf(file = file.path(dest_folder, file_name),width = 8, height = 4)
    
    eval(parse(text = tempFig))
    dev.off()
    