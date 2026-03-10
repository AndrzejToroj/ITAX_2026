fnameFrom       <- "paneldata_ipvar_new_1999_2023_v2.RData"

load(fnameFrom)
library(readxl)
# private debt
data_debtpriv <- read_excel("private_debt_consolidated.xlsx", sheet = "Arkusz4")
data_debtpriv$time <- as.Date(data_debtpriv$time, format = "%d.%m.%Y") 
panel_data <- merge(panel_data, data_debtpriv, by = c("geo", "time"), all.x = TRUE)

#Drop negative
panel_data[panel_data$geo %in% "SK","GI"][97]=1
panel_data$GPC <- panel_data$G/panel_data$POP*1000000
panel_data$TPC <- panel_data$T/panel_data$POP*1000000

hpfilter_sensit <- F 
ivar.means <- T
ivar.last <- F
ivar.span <- F
cntr_id          <- c("AT", "BE","BG", "CY", "CZ", "DE", "DK", "EE", "EL", "ES", "FI", "FR", "HR", "HU", "IE", "IT", "LT", "LU", "LV", "MT","NL", "PL", "PT", "RO", "SE", "SI","SK")

panel_data <- panel_data[panel_data$geo %in% cntr_id,]
#Subset countries here if needed


time_id         <- unique(panel_data$time)
#Subset time in 2 rows below if needed
startD          <- as.Date("1999-01-01")
endD            <- as.Date("2023-10-01")
dates           <- c(which(time_id==startD):which(time_id==endD))
time_id         <- time_id[dates]
startDate       <- c(year(startD),month(startD))
#Parameters
Ncntr           <- length(cntr_id)
Nobs            <- length(time_id)
panel_data <- panel_data[panel_data$time %in% time_id,]

#Compute ratios for fiscal multipliers
G_Y_ratio <- panel_data[, c("geo","YN","GN","TN")]
G_Y_ratio$G_Y <- G_Y_ratio$GN / G_Y_ratio$YN; G_Y_ratio$T_Y <- G_Y_ratio$TN / G_Y_ratio$YN; 
G_Y_ratio <- G_Y_ratio[,c("geo", "G_Y", "T_Y")]
G_Y_ratio <- aggregate(G_Y_ratio[,-1], by = list(G_Y_ratio$geo), FUN = mean, na.rm = TRUE)
colnames(G_Y_ratio) <- c("geo", "G_Y", "T_Y")

#Read global variables and adjust sample
dane_USA <- read.xlsx(xlsxFile = "dane_USA.xlsx", sheet = 1)
startUSA <- which(dane_USA$date=="1999Q1")
endUSA <- which(dane_USA$date=="2023Q4")
dane_USA <- as.matrix(dane_USA[startUSA:endUSA,c("YG","PG","RG")])
dane_USA <- as.data.frame(kronecker(as.matrix(rep(1,length(unique(panel_data$geo)))), dane_USA))
colnames(dane_USA) <- c("YG","PG","RG")

#Add global variables (if applicable) as additional columns
panel_data <- cbind(panel_data, dane_USA)



data_all = list()
varNames = c("YPC","GPC","TPC","YD","FRI","GDY","GC","GI","YG","PG","RG","Y","ER","EX","IM","OPY", "DR","BBR","debt_priv","YD")

for(var in varNames){
  LOG = FALSE; SA = FALSE; HP = FALSE; HF = FALSE; SLD1 = FALSE; SLD4 = FALSE; TREND= F;
  #Define transformations
  if(var %in% c("FRI")){
    LOG = FALSE; SA = FALSE; HP = F; HF = FALSE; SLD1 = F; SLD4 = FALSE; TREND= F;
  }
  if(var %in% c("GDY","OPY","ILN")){
    LOG = FALSE; SA = FALSE; HP = FALSE; HF = FALSE; SLD1 = F; SLD4 = FALSE; TREND= F;
  }
  if(var %in% c("YD")){
    LOG = TRUE; SA = FALSE; HP = FALSE; HF = FALSE; SLD1 = FALSE; SLD4 = TRUE; TREND= F;
  }
  if(var %in% c("PG","RG","GDY")) {
    LOG = FALSE; SA = FALSE; HP = FALSE; HF = FALSE; SLD1 = FALSE; SLD4 = FALSE; TREND= F;
  }
  if(var %in% c("YPC","GPC","TPC","GC","GI","YG")){
    if (hpfilter_sensit == FALSE) {
      LOG = T; SA = FALSE; HP = F; HF = F;  SLD1 = T; SLD4 = F; TREND= F;
    } else {
      LOG = TRUE; SA = FALSE; HP = TRUE;  HF = FALSE; SLD1 = FALSE; SLD4 = FALSE;  TREND= FALSE;
    }
  }
  if(var %in% c("Y")) {
    LOG = TRUE; SA = FALSE; HP = FALSE; HF = TRUE; SLD1 = FALSE; SLD4 = FALSE; TREND= FALSE;
  }
  
  
  # Perform transformations
  rawData <- dcast(panel_data, time ~ geo, value.var = var)[,-1]
  Y <- rawData[dates,cntr_id]; Y[,] <- NA # just inheriting class & dimensions
  print(paste(var,dim(rawData)))
  for(i in 1:Ncntr){
    yi    <- rawData[,i]; 
    yits  <- ts(yi,start=startDate,freq=4)
    idxPre <- time(yits)
    yits <- na.omit(yits) #drop original NAs to perform transformations
    if(LOG)  {yits  <- log(yits)}
    if(SA)   {m    <- seas(yits,transform.function = "none"); yits <- predict(m)}
    if(SLD1)  {yits <- diff(yits,1)}
    if(SLD4)  {yits <- diff(yits,4)}
    if(TREND) {t <- time(yits); t2 <- t^2; model2 = lm(yits~t+t2); m <- fitted(model2);
              yits <- ts(m, frequency = 4, start = t[1])}
    if(HP)   {yits <- hpfilter(yits,freq=1600,type="lambda",drift=FALSE)$cycle}
    if(HF)   {yits <- yth_filter(as.xts(yits), h = 8)$y.cycle * 100;
              startTS <- as.Date(time(yits)[1]);
              yits <- ts(yits, frequency = 4, start = c(year(startTS), quarter(startTS)))}
    yits  <- na.omit(yits) #drop NAs created due to transformations
    idxPost <- time(yits)
    
    # interacted variables as sample means
    if (var %in% c("FRI", "GDY","GDSY","ER_IMF","OPY","ILN","debt_priv") & ivar.means == TRUE) {
      yits <- rep(mean(yits, na.rm = TRUE), length(yits))
    }
    
    # interacted variables as sample last # zmieniam na first 
    if (var %in% c("GDY", "GDSY") & ivar.last == TRUE) {
      yits <- rep(yits[1], length(yits)) #yits <- rep(yits[length(yits)], length(yits))
    }
    # interacted variables as country max minus country min
    if (var %in% c("FRI", "GDSY") & ivar.span == TRUE) {
      yits <- rep(max(yits, na.rm = TRUE)-min(yits, na.rm = TRUE), length(yits))
    }
    # if output series shorter than input series due to NAs, put the numbers in right positions
    Y[idxPre %in% idxPost,i] <- as.numeric(yits)
  }
  data_all[[var]] <- Y
}

# Changing into panel structure
time_id <- rep(time_id,Ncntr)
cntr_id <- resize(matrix(cntr_id,Nobs,Ncntr, byrow=TRUE),Nobs*Ncntr,1, across="columns") 

rawData         <- data.frame(time_id = time_id, cntr_id = cntr_id)
for(var in varNames){
  Y  = as.matrix(data_all[[var]])
  rawData[,var] = resize(Y,Nobs*Ncntr,1, across="columns")
}
# Dummy for output gap sign
rawData$gap<-0
for(i in 1:(Nobs*Ncntr)){ 
  if (!is.na(rawData[i,"Y"])){
    if (rawData[i,"Y"]>0) {
      rawData[i,"gap"]= 1
    }
  }
}

#Saving
ydata   = as.matrix(rawData[,c(3,4,5,6,9,10,11,12,13)],drop=F);    colnames(ydata) = colnames(rawData)[c(3,4,5,6,9,10,11,12,13)]
idata   = as.matrix(rawData[,c(7:8,15,18:21)],drop=F);    colnames(idata) = colnames(rawData)[c(7:8,15,18:21)] 

# Saves data
save(list = c("time_id","cntr_id","ydata","idata","Ncntr","Nobs","rawData","data_all","G_Y_ratio"), file="database.Rdata")




