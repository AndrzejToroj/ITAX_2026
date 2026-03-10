# Scenario setting


if(Sc == 8.1){ #Baseline scenario model 1 Cholesky decomposition
  #Sample
  load("database.Rdata")
  
  #Interaction variables
  iName = c("ER","GDY") #ER/BBR/DR 
  idata = idata[,iName,drop=FALSE]
  
  #VAR variables
  Y = ydata[, c(2,1,3)]              # G, Y, T
  Nglobal <- 0
  
  #Multiplier variables
  mult.nom.var <- 2 #effect on Y...
  mult.den.var <- 1 #...of G shock
  
  # Identification Cholesky (v1)
  A0_non0rest <- matrix(NA, nrow=ncol(Y), ncol = ncol(Y))
  A0 <- upper.tri(matrix(FALSE, ncol(Y), ncol(Y))); 
  
  # Dummies
  dummy1 <- rep(0, nrow(Y))
  dummy1[cntr_id == "IE" & time_id >= as.Date("2015-01-01")] <- 1
  dummy2 <- rep(0, nrow(Y))
  dummy2[cntr_id == "CY" & time_id == as.Date("2018-07-01")] <- 1
  dummy3 <- rep(0, nrow(Y))
  dummy3[cntr_id == "CZ" & time_id == as.Date("2003-01-01")] <- 1
  dummy4 <- rep(0, nrow(Y))
  dummy4[cntr_id == "IT" & time_id == as.Date("2002-10-01")] <- 1
  dummy5 <- rep(0, nrow(Y))
  dummy5[time_id >= as.Date("2020-04-01")] <- 1
  dummies <- cbind(dummy1,dummy2,dummy3,dummy4,dummy5) 
  
} 

if(Sc == 8.2){ #Baseline scenario model 1 Cholesky decomposition
  #Sample
  load("database.Rdata")
  
  #Interaction variables
  iName = c("BBR","GDY") #ER/BBR/DR 
  idata = idata[,iName,drop=FALSE]
  
  #VAR variables
  Y = ydata[, c(2,1,3)]              # G, Y, T
  Nglobal <- 0
  
  #Multiplier variables
  mult.nom.var <- 2 #effect on Y...
  mult.den.var <- 1 #...of G shock
  
  # Identification Cholesky (v1)
  A0_non0rest <- matrix(NA, nrow=ncol(Y), ncol = ncol(Y))
  A0 <- upper.tri(matrix(FALSE, ncol(Y), ncol(Y))); 
  
  # Dummies
  dummy1 <- rep(0, nrow(Y))
  dummy1[cntr_id == "IE" & time_id >= as.Date("2015-01-01")] <- 1
  dummy2 <- rep(0, nrow(Y))
  dummy2[cntr_id == "CY" & time_id == as.Date("2018-07-01")] <- 1
  dummy3 <- rep(0, nrow(Y))
  dummy3[cntr_id == "CZ" & time_id == as.Date("2003-01-01")] <- 1
  dummy4 <- rep(0, nrow(Y))
  dummy4[cntr_id == "IT" & time_id == as.Date("2002-10-01")] <- 1
  dummy5 <- rep(0, nrow(Y))
  dummy5[time_id >= as.Date("2020-04-01")] <- 1
  dummies <- cbind(dummy1,dummy2,dummy3,dummy4,dummy5) 
  
} 

if(Sc == 8.3){ #Baseline scenario model 1 Cholesky decomposition
  #Sample
  load("database.Rdata")
  
  #Interaction variables
  iName = c("DR", "GDY") #ER/BBR/DR 
  idata = idata[,iName,drop=FALSE]
  
  #VAR variables
  Y = ydata[, c(2,1,3)]              # G, Y, T
  Nglobal <- 0
  
  #Multiplier variables
  mult.nom.var <- 2 #effect on Y...
  mult.den.var <- 1 #...of G shock
  
  # Identification Cholesky (v1)
  A0_non0rest <- matrix(NA, nrow=ncol(Y), ncol = ncol(Y))
  A0 <- upper.tri(matrix(FALSE, ncol(Y), ncol(Y))); 
  
  # Dummies
  dummy1 <- rep(0, nrow(Y))
  dummy1[cntr_id == "IE" & time_id >= as.Date("2015-01-01")] <- 1
  dummy2 <- rep(0, nrow(Y))
  dummy2[cntr_id == "CY" & time_id == as.Date("2018-07-01")] <- 1
  dummy3 <- rep(0, nrow(Y))
  dummy3[cntr_id == "CZ" & time_id == as.Date("2003-01-01")] <- 1
  dummy4 <- rep(0, nrow(Y))
  dummy4[cntr_id == "IT" & time_id == as.Date("2002-10-01")] <- 1
  dummy5 <- rep(0, nrow(Y))
  dummy5[time_id >= as.Date("2020-04-01")] <- 1
  dummies <- cbind(dummy1,dummy2,dummy3,dummy4,dummy5) 
  
} 



