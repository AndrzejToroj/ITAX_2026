#sample means
panel_data <- aggregate(panel_data[,-(1:2)], by = list(geo = panel_data$geo), FUN = mean)

mapa <- read_sf("mapa_UE", "NUTS_RG_20M_2021_4326")
mapa <- st_transform(mapa, "+proj=longlat")
mapa <- mapa[mapa$LEVL_CODE == 0, ]
cntr_id         <- unique(panel_data$geo)
#plot(st_geometry(mapa), xlim= c(-2,30), ylim = c(35,70))

#Put the spatial and economic databases together, remove the partial databases
spatial_data <- merge(y = panel_data, x = mapa, by.y = "geo", by.x = "NUTS_ID", all.x = TRUE)

#illustrate variable

green_area <- rgb(24, 121, 104, 80, names = NULL, maxColorValue = 255)
pal <- colorRampPalette(c("red", green_area), bias = 1)

# save to PDF - Fig. 1
pdf("FRI_means.pdf")

plot(
  spatial_data[,"FRI"],
  key.pos = 4,
  pal = pal,
  xlim = c(-2, 30),
  ylim = c(35, 70),
  main = ""
)

dev.off()



