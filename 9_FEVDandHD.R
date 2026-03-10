# You need object outCntr from 2mainIPVAR.R, line 68
# Run after 2mainIPVAR.R

IRFval = list()

for(nc in 1:opt$Ncntr){
  IRFval[[nc]] = VAR.IRF.AB(outCntr[[nc]]$Acoef,outCntr[[nc]]$A0_inv, outCntr[[nc]]$Bsig, H)  
}
names(IRFval) = names(outCntr)

which.var <- 1     # Y = 5 w scenariuszu 0
TabFEVD <- do.call(rbind, lapply(1:opt$Ncntr, function(nc){
      Psi   <- IRFval[[nc]]
      IRF2  <- Psi[which.var,,]^2
      FEVD  <- prop.table(apply(IRF2,1,cumsum), 1)*100
      FEVD  <- FEVD[c(1,2,4,8),]
      res = c(t(FEVD))
      names(res) <- c(paste("shock",1:Nvar,"H1"),
                      paste("shock",1:Nvar,"H2"),
                      paste("shock",1:Nvar,"H4"),
                      paste("shock",1:Nvar,"H8"))
      sd24 = sqrt(sum(last(apply(IRF2,1,cumsum))))
      c(res,sd24) 
  }))
rownames(TabFEVD) <- opt$Cnames
  
write.csv(TabFEVD,paste0(dest_folder,"/Table_FEVD.csv"))
