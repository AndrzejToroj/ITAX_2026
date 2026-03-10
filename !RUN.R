# Run under R 4.4.1
###################################################
#graphics.off()
rm(list=ls())
if(!is.null(dev.list())) dev.off()
cat("\014") 

#######################################################
who.runs <- "AT" # RCh, ASz, AT
#######################################################

basedir <- switch(who.runs,
                  "AT" = "C:/Andrzej/OneDrive - SGH/moje_papery/Fiscal_IPVAR/replication_pack",
                  "RCh" = "C:/Users/rafal/OneDrive - SGH/Fiscal_IPVAR/WYNIKI_1_09_2025",
                  "ASz" = "C:/Users/asznajd/OneDrive - SGH/Fiscal_IPVAR/WYNIKI_1_09_2025")
setwd(basedir)
source("0_loadPackages.R")
source("1_IPVARfunctions.R")
source("4_databaseCreate.R") #Endpoint: database.RData
source("5_dataSection.R")
source("5a_draw_map.R")

# Baseline - Fig. 4
#######################################################
Sc <- 1
Fig1 <- 0
FRI_GDY <-1 # change FRI=1, change GDY=2
source("6_Scenarios.R") #Using and transforming database.RData content to be used then in...
source("7_lagSelectIPVAR.R")
P <- 4            
dest_folder <- "model_baseline"
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR.R")
source("8a_fmult_table.R")
#######################################################

# BP identification - Fig. A2
#######################################################
Sc <- 3
FRI_GDY <-1
source("6_Scenarios.R")
P <- 4        
dest_folder <- "model_baseline_BP"
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR.R")
#######################################################

# Scenario 5 pre Covid - Fig. A6
#######################################################
source2("4_databaseCreate.R",1,27)
endD <- as.Date("2019-10-01")
source2("4_databaseCreate.R",29,46)
endUSA <- which(dane_USA$date=="2019Q4")
source2("4_databaseCreate.R",48,152)
#Endpoint: database.RData
FRI_GDY <-1
Sc <- 5
source("6_Scenarios.R")
P <- 4      
dest_folder <- "model_PRE_COVID"
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR.R")
source("8a_fmult_table.R")
#######################################################

### Restoring full sample
source("4_databaseCreate.R") #Endpoint: database.RData
### 

# Scenario 6 global variables - Fig. 5
#######################################################
Sc <- 6
FRI_GDY <-1
source("6_Scenarios.R")
P <- 4         
dest_folder <- "model_global"
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR.R")
#######################################################

# Scenario 8 different rules 
#######################################################
source("4_databaseCreate.R") #Endpoint: database.RData
Sc <- 8.1 # Fig. A9
FRI_GDY <-1
source("6_Scenarios_Different_Rules.R") 
P <- 4         
dest_folder <- "model8a_ER" #8a ER
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR_rules.R") #line 469 to modify (ival 0/1)

Sc <- 8.2 # Fig. A7
FRI_GDY <-1
source("6_Scenarios_Different_Rules.R") 
P <- 4        
dest_folder <- "model8b_BBR" #8a BBR
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR_rules.R") #line 469 to modify (ival 0/1)

Sc <- 8.3 # Fig. A8
FRI_GDY <-1
source("6_Scenarios_Different_Rules.R")
P <- 4           
dest_folder <- "model8c_DR" #8c DR
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR_rules.R") #line 469 to modify (ival 0/1)


# GC AND GI separately - Fig. A5
#######################################################
source2("4_databaseCreate.R",1,11)
panel_data$GPC <- panel_data$GC/panel_data$POP*1000000
source2("4_databaseCreate.R",13,37)
G_Y_ratio <- panel_data[, c("geo","YN","GCN","TN")]
G_Y_ratio$G_Y <- G_Y_ratio$GCN / G_Y_ratio$YN; G_Y_ratio$T_Y <- G_Y_ratio$TN / G_Y_ratio$YN; 
source2("4_databaseCreate.R",40,152)

Sc <- 1
Fig1 <- 0
FRI_GDY <-1
source("6_Scenarios.R")
P <- 4       
dest_folder <- "model_baseline_GC"
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR.R")
#######################################################

#######################################################
source2("4_databaseCreate.R",1,11)
panel_data$GPC <- panel_data$GI/panel_data$POP*1000000
source2("4_databaseCreate.R",13,37)
G_Y_ratio <- panel_data[, c("geo","YN","GIN","TN")]
G_Y_ratio$G_Y <- G_Y_ratio$GIN / G_Y_ratio$YN; G_Y_ratio$T_Y <- G_Y_ratio$TN / G_Y_ratio$YN; 
source2("4_databaseCreate.R",40,152)

Sc <- 1
Fig1 <- 0
FRI_GDY <-1
source("6_Scenarios.R")
P <- 4       
dest_folder <- "model_baseline_GI"
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR.R")
#######################################################

# Scenario 2 FD - Fig. A3
#######################################################
source("4_databaseCreate_FD.R")
#Endpoint: database.RData
FRI_GDY <-1
Sc <- 1
source("6_Scenarios.R")
P <- 4      
dest_folder <- "model_FD"
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR.R")
#######################################################

### Restoring sample
source("4_databaseCreate.R") #Endpoint: database.RData
### 

# MAXIMUM LIKELIHOOD - Fig. A1
#######################################################
Sc <- 4
Fig1 <- 0
FRI_GDY <-1
source("6_Scenarios.R")
P <- 4            
dest_folder <- "model_ML"
dir.create(file.path(basedir, dest_folder))
source("8_mainIPVAR.R")
source("8a_fmult_table.R")
#######################################################
