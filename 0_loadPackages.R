#MAIN
if(!require("dplyr")) {install.packages("dplyr"); library(dplyr)}
if(!require("zoo")) {install.packages("zoo"); library(zoo)}
if(!require("openxlsx")) {install.packages("openxlsx"); library(openxlsx)}
if(!require("ggplot2")) {install.packages("ggplot2"); library(ggplot2)}
if(!require("grid")) {install.packages("grid"); library(grid)}
if(!require("lubridate")) {install.packages("lubridate"); library(lubridate)}
if(!require("gridExtra")) {install.packages("gridExtra"); library(gridExtra)}
if(!require("neverhpfilter")) {install.packages("neverhpfilter"); library(neverhpfilter)}
if(!require("tidyr")) {install.packages("tidyr"); library(tidyr)}
if(!require("moments")) {install.packages("moments"); library(moments)}
if(!require("reshape2")) {install.packages("reshape2"); library(reshape2)}
if(!require("ramify")) {install.packages("ramify"); library(ramify)}
if(!require("mFilter")) {install.packages("mFilter"); library(mFilter)}
if(!require("xts")) {install.packages("xts"); library(xts)}
if(!require("seasonal")) {install.packages("seasonal"); library(seasonal)}
if(!require("ks")) {install.packages("ks"); library(ks)}
if(!require("psych")) {install.packages("psych"); library(psych)}
if(!require("TSA")) {install.packages("TSA"); library(TSA)}
if(!require("tseries")) {install.packages("tseries"); library(tseries)}


# require(rsdmx, lib.loc = "C:/Andrzej/OneDrive - SGH/R-4.2.1/library")
# require(tidyr, lib.loc = "C:/Andrzej/OneDrive - SGH/R-4.2.1/library")
# require(knitr, lib.loc = "C:/Andrzej/OneDrive - SGH/R-4.2.1/library")
# require(RColorBrewer, lib.loc = "C:/Andrzej/OneDrive - SGH/R-4.2.1/library")
# require(psych, lib.loc = "C:/Andrzej/OneDrive - SGH/R-4.2.1/library")
# require(ks, lib.loc = "C:/Andrzej/OneDrive - SGH/R-4.2.1/library")
# 
# #LOAD OECD DATA
# library(readr)
# 
# #DESCRIPTIVES
# require(urca, lib.loc = "C:/Andrzej/OneDrive - SGH/R-4.2.1/library")

Sys.setlocale("LC_TIME", "English")
