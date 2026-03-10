temp <- dcast(panel_data, time ~ geo, value.var = "FRI")[,-1]
temp1 <- resize(temp,Nobs*Ncntr,1, across="columns")

dat           <- cbind(cntr_id,time_id,data.frame(cbind(ydata,idata,temp1)))
names(dat)[1] <- "cntr_id"
y             <- dat
cnt_sel       <- unique(y$cntr_id)
time_sel      <- unique(y$time_id)

#### FRI time series

library(data.table)
library(ggplot2)

# Data prep
panel_data <- as.data.table(panel_data)
panel_data[, time := as.Date(time)] 

# Milestones X axis
break_years <- c(2000, 2005, 2010, 2015, 2020)
breaks_vec  <- as.Date(paste0(break_years, "-01-01"))

# Plot
p <- ggplot(panel_data, aes(x = time, y = FRI, color = geo, group = geo)) +
  geom_line(linewidth = 0.9, show.legend = FALSE) +
  facet_wrap(~ geo, scales = "free_y") +
  scale_x_date(
    breaks = breaks_vec,
    labels = function(d) format(d, "%Y"),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(x = "Time", y = "FRI", title = "FRI") +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(size = 7)
  )

# PDF
ggsave(
  filename = "FRI_panels.pdf",
  plot = p,
  device = cairo_pdf,
  width = 12, height = 9
)

# Belgium	(BE)	Greece	(EL)	Lithuania	(LT)	Portugal	(PT)
# Bulgaria	(BG)	Spain	(ES)	Luxembourg	(LU)	Romania	(RO)
# Czechia	(CZ)	France	(FR)	Hungary	(HU)	Slovenia	(SI)
# Denmark	(DK)	Croatia	(HR)	Malta	(MT)	Slovakia	(SK)
# Germany	(DE)	Italy	(IT)	Netherlands	(NL)	Finland	(FI)
# Estonia	(EE)	Cyprus	(CY)	Austria	(AT)	Sweden	(SE)
# Ireland	(IE)	Latvia	(LV)	Poland	(PL)

# Descriptive statistics
##################################################

desStat <- do.call(rbind,lapply(cnt_sel,function(cn){
  dt  <- y %>%
    filter(cntr_id==cn) %>%
    select(time_id,FRI,GPC) %>%
    na.omit()
    c(mean(dt$FRI),sd(dt$FRI),skewness(dt$FRI),kurtosis(dt$FRI),acf(dt$FRI,plot=FALSE,na.action=na.pass)$acf[2],
      mean(dt$GPC) ,sd(dt$GPC),skewness(dt$GPC),kurtosis(dt$GPC),acf(dt$GPC,plot=FALSE,na.action=na.pass)$acf[2])
}))
colnames(desStat) <- c("FRIm","FRIs","FRISkew","FRIkurt","FRIrho","Gm","Gsd","GSkew","Gkurt","Grho")
rownames(desStat) <- cnt_sel

write.csv(desStat,"_Table1.csv")


# Figure 1

figs = list()
tempFig = "grid.arrange("


for(plN in 1:length(cnt_sel)){
  cn = cnt_sel[plN]
  dt  <- y %>% 
    filter(cntr_id==cn) %>%
    mutate(t=as.numeric(as.yearmon(time_id,format="%YM%m"))) %>% na.omit()

  figs[[plN]] <- ggplot(dt, aes(x=t,colour=t)) + 
    geom_line(aes(y=FRI), colour="black") + 
    theme_bw()+
    theme(text = element_text(size=8),
          plot.title = element_text(hjust = 0.5))+
    labs(title=cn, y="", x="", caption="")+
    geom_hline(yintercept=0)+
    theme(plot.margin=unit(c(0.2,0.3,-0.5,0), "cm"))+
    ylim(-2,2)

  # axis handling
  if(plN%%4 != 1){figs[[plN]] <- figs[[plN]] + theme(axis.text.y=element_blank())}
  if(plN    < 21){figs[[plN]] <- figs[[plN]] + theme(axis.text.x=element_blank())} #Manual change
  
  # grid.arrange command expansion
  tempFig <- paste0(tempFig,"figs[[",plN,"]],")
  
}



tempFig <- paste0(tempFig,"ncol=4)")
eval(parse(text = tempFig))

pdf(file="_Fig1TimeSeries1a.pdf", width = 6, height = 8) 
eval(parse(text = tempFig))
dev.off()


# Figure 2


dat2 <- dat[dat$time_id == as.Date("2023-10-01"), c("cntr_id", "FRI", "GDY")]
f1 <- ggplot(dat2,aes(x= reorder(cntr_id,-FRI),FRI))+geom_bar(stat ="identity")
f2 <- ggplot(dat2,aes(x= reorder(cntr_id,-GDY),GDY))+geom_bar(stat ="identity")

pdf(file="_Fig2Interacting.pdf", width = 12, height = 6) 
grid.arrange(f1, f2, ncol = 2)
dev.off()
