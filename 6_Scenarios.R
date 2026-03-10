# Scenario setting


if (FRI_GDY == 1) {
  iName <- c("FRI","GDY")
} else if (FRI_GDY == 2) {
  iName <- c("GDY", "FRI")
} else if (FRI_GDY == 3) {
  iName <- c("OPY", "GDY")
} else {
  stop("Nieprawidłowa wartość FRI_GDY")
}


if(Sc == 1){ #Baseline scenario model 1 Cholesky decomposition
  #Sample
  load("database.Rdata")
  
  #Interaction variables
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
   dummies <- cbind(dummy1,dummy2,dummy4,dummy5)

} 

if(Sc == 3){ #BP identification
  
  #Sample
  load("database.Rdata")
  
  #Interaction variables
  #iName = c("FRI", "GDY")
  idata = idata[,iName,drop=FALSE]
  
  #VAR variables
  Y = ydata[, c(2,1,3)]              # G, Y, T
  Nglobal <- 0
  
  #Multiplier variables
  mult.nom.var <- 2 #effect on Y...
  mult.den.var <- 1 #...of G shock
  
  A0_non0rest <- matrix(NA, nrow=ncol(Y), ncol = ncol(Y))
  A0 <- matrix(FALSE, ncol(Y), ncol(Y))
  A0[2,1] <- TRUE
  A0[2,3] <- TRUE
  A0 <- t(A0)
  A0_non0rest[3,2] <- -1.85
  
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

if(Sc == 4){ 
  
  #Sample
  load("database.Rdata")
  
  #Interaction variables
  idata = idata[,iName,drop=FALSE]
  
  #VAR variables
  Y = ydata[, c(2,1,3)]              # G, Y, T
  Nglobal <- 0
  
  #Multiplier variables
  mult.nom.var <- 2 #effect on Y...
  mult.den.var <- 1  #...of G shock
  
  # Identification (v3)
  A0_non0rest <- matrix(NA, nrow=ncol(Y), ncol = ncol(Y))
  A0 <- matrix(FALSE, ncol(Y), ncol(Y))
  A0[2,1] <- TRUE
  A0[2,3] <- TRUE
  A0[3,2] <- TRUE
  A0 <- t(A0)
  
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
  dummy6 <- rep(0, nrow(Y))
  dummy6[time_id >= as.Date("2008-07-01")] <- 1
  dummies <- cbind(dummy1,dummy2,dummy3,dummy4,dummy5)
  
}

if(Sc == 5){ 
  #Sample
  load("database.Rdata")
  
  #Interaction variables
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
  dummies <- cbind(dummy1,dummy2,dummy3,dummy4) 
}

if(Sc == 6){ 
  #Sample
  load("database.Rdata")
  
  #Interaction variables
  idata = idata[,iName,drop=FALSE]
  
  #VAR variables
  Y = ydata[, c(7,8,9,2,1,3)]            # YG, PG, RG, G, Y, T 
  Nglobal = 3
  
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

if(Sc == 7){ # openness
  #Sample
  load("database.Rdata")
  
  #Interaction variables
  iName = c("OPY","FRI")
  idata = idata[,iName,drop=FALSE]
  
  #VAR variables
  Y = ydata[, c(2,1,3)]              # G, Y, T
  Nglobal <- 0
  
  #Multiplier variables
  mult.nom.var <- 2 #effect on Y...
  mult.den.var <- 1 #...of G shock
  
  A0 <- matrix(FALSE, ncol(Y), ncol(Y))
  A0_non0rest <- matrix(NA, nrow=ncol(Y), ncol = ncol(Y))
  A0 <- matrix(FALSE, ncol(Y), ncol(Y))
  A0[1,2] <- TRUE
  A0[3,1] <- TRUE
  # A0[2,3] <- TRUE
  # A0[3,1] <- TRUE
  #A0 <- t(A0)
  A0_non0rest[3,2] <- -1.85 
  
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
