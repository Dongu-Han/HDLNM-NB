rm(list=ls())

library(lubridate)
library(splines)
library(dlnm)
library(mvmeta)
library(crs)
library(moments)
library(usmap)
library(ggplot2)

## Import Data

confirmed <- read.csv("Data/response_confirmed.csv")
rownames(confirmed) <- confirmed[,1]; confirmed <- confirmed[,-1]
temp <- read.csv("Data/predictor_temperature.csv")
rownames(temp) <- temp[,1]; temp <- temp[,-1]
dates <- as.Date(rownames(temp), "%Y.%m.%d")
states <- which(colnames(temp) %in%
                  c("Colorado","Washington.D.C.","South.Carolina","Florida"))
states <- states[c(1,4,3,2)]

### Fig 1-(a) : Map with mean confirmed cases

pdf(file = "Fig1-(a).pdf", width=10,height=8)
par(mar = c(7,4,4,2) + 0.1)
abbr <- statepop$abbr; abbr <- abbr[c(1:8,10:48,9,49:51)]
coord <- usmap_transform(data.frame(lon = c(-104.95,-77.015,-80.07,-81.51),
                                    lat = c(39.74,38.895,33.95,27.66)))

plot_usmap(data = data.frame(state=abbr,casemean=apply(confirmed,2,mean)), values = "casemean",
           color="white",label_color = "white")  +
  scale_fill_gradient(low = "#DDDDDD", high = "#555555", name = "Mean Confirmed Cases") +
  theme(legend.position = "top")+ 
  geom_point(data=coord,
             aes(x=unlist(coord$geometry)[c(1,3,5,7)],y=unlist(coord$geometry)[c(2,4,6,8)]), 
             color = c(4,2,6,3)) 
dev.off()

#### Fig 1-(b) : Confirmed cases with lines

pdf(file = "Fig1-(b).pdf", width=10,height=8)
par(mar = c(7,4,4,2) + 0.1)
plot(dates, confirmed[,states[1]], ylim=c(0,20000),xaxt = "n", ann = FALSE,col=4,type='l',lwd=2)
for (i in 2:length(states)) {
  lines(dates,confirmed[,states[i]],col=c(4,2,6,3)[i],lwd=2)
}
labDates <- seq(dates[1], tail(dates, 1), by = "months")
axis.Date(side = 1, as.Date(rownames(temp), "%Y.%m.%d"), at = labDates, format = "%b/%Y", las = 2)
title(ylab = "Daily Confirmed Cases")
title(xlab = "Dates", line = 5)
legend("topleft",legend=colnames(temp)[states],col=c(4,2,6,3),lwd=2)
dev.off()

#### Fig 1-(c) : Temperature with lines

pdf(file = "Fig1-(c).pdf", width=10,height=8)
par(mar = c(7,4,4,2) + 0.1)
plot(dates, temp[,states[1]],  ylim=c(-20,40), xaxt = "n", ann = FALSE,col=4,type='l',lwd=2)
for (i in 2:length(states)) {
  lines(dates,temp[,states[i]],col=c(4,2,6,3)[i],lwd=2)
}
labDates <- seq(dates[1], tail(dates, 1), by = "months")
axis.Date(side = 1, as.Date(rownames(temp), "%Y.%m.%d"), at = labDates, format = "%b/%Y", las = 2)
title(ylab = "Daily Mean Temperature (°C)")
title(xlab = "Dates", line = 5)
legend("topright",legend=colnames(temp)[states],col=c(4,2,6,3),lwd=2)
dev.off()