FM_CI <- list()
horizons <- c(0,4,8,12)

for(cn in 1:Ncntr){           # it is possible to loop over countries
  
  ival    = colMeans(outCntr[[cn]]$idata,na.rm = TRUE) # for country values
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
  MEANirf <- VAR.IRF.AB(Amean,A0_invmean,Bsigmean,H)
  BOOTirf <- array(0, c(dim(MEANirf),Ndraws))
  for(nd in 1:Ndraws){
    BOOTirf[,,,nd] <- VAR.cum(VAR.IRF.AB(Adraws[,,nd],A0_invdraws[,,nd],Bsigdraws[,,nd],H))
  }
  
  #Fiscal multipliers
  if (mult.den.var == 1) {scal.var <- G_Y_ratio$G_Y[cn]}
  if (mult.den.var == 3) {scal.var <- G_Y_ratio$T_Y[cn]}
  MEANfmult1 <- fiscal.mult(VAR.cum(MEANirf), Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
  #MEANfmult2 <- fiscal.mult(VAR.cum(MEANirf), Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 2, m.type2H = 12)
  
  BOOTfmult1 <- array(0, c(length(MEANfmult1),Ndraws))
  #BOOTfmult2 <- array(0, Ndraws)
  for(nd in 1:Ndraws){
    BOOTfmult1[,nd] <- fiscal.mult(BOOTirf[,,,nd], Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 1)
    #BOOTfmult2[nd] <- fiscal.mult(BOOTirf[,,,nd], Nglobal+mult.nom.var, Nglobal+mult.den.var, scaling = scal.var, m.type = 2, m.type2H = 12)
  }
  fmult1Dist <- data.frame(t(apply(BOOTfmult1,1,quantile, probs=c((1-CI)/2,0.5,1-(1-CI)/2))))
  colnames(fmult1Dist) <- c("m1_q05", "m1_q50", "m1_q95")
  #fmult2Dist <- kronecker(matrix(1,H), matrix(quantile(BOOTfmult2, probs=c((1-CI)/2,0.5,1-(1-CI)/2)), nrow=1))
  #colnames(fmult2Dist) <- c("m2_q05", "m2_q50", "m2_q95")
  
  FM_CI[[cn]] <- data.frame(horizon=0:(H-1),
                            MEANfmult1,
                            #MEANfmult2,
                            fmult1Dist
                            #,fmult2Dist
                            ) # for graph
  FM_CI[[cn]] <- FM_CI[[cn]][FM_CI[[cn]]$horizon %in% horizons, c("horizon", "MEANfmult1", "m1_q05", "m1_q95")] #
}


FM_overview <- array(dim=c(Ncntr,4,3))
dimnames(FM_overview) <- list(Cnames, horizons, c("Point", "Lower", "Upper"))
for(cn in 1:Ncntr) {
  for(hh in 1:4) {
    FM_overview[cn,hh,"Point"] <- FM_CI[[cn]][hh,2]
    FM_overview[cn,hh,"Lower"] <- FM_CI[[cn]][hh,3]
    FM_overview[cn,hh,"Upper"] <- FM_CI[[cn]][hh,4]
  }
}

#Example output table
results.FM <- matrix(NA, nrow=Ncntr, ncol = 12)
colnames(results.FM) <- c("h=0, point", "h=0, lower", "h=0, upper", 
                          "h=4, point", "h=4, lower", "h=4, upper", 
                          "h=8, point", "h=8, lower", "h=8, upper", 
                          "h=12, point", "h=12, lower", "h=12, upper")
rownames(results.FM) <- Cnames
for(cn in 1:Ncntr) {
  for(hh in 1:4) {
    results.FM[cn,3*(hh-1)+1] <- FM_overview[cn,hh,"Point"]
    results.FM[cn,3*(hh-1)+2] <- FM_overview[cn,hh,"Lower"]
    results.FM[cn,3*(hh-1)+3] <- FM_overview[cn,hh,"Upper"]
  }
}

#Write table
write.csv(results.FM,paste0(dest_folder,"/Table_FM.csv"))
library(knitr)
kable(results.FM, format = "latex", booktabs = TRUE, digits=3)
