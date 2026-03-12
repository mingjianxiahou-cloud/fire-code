########## part1 ##########

library(raster)
ascii_data <- read.table("C:/Users/dell/Desktop/literature/nature reviews earth & environment/koppen_ascii/koppen_ascii.txt", header=F, sep=" ")[,1:3600]
r <- raster(as.matrix(ascii_data, nrow=1800, ncol=3600))

extent(r) <- extent(-180, 180, -90, 90)
res(r) <- c(0.1, 0.1)
crs(r) <- "+proj=longlat +datum=WGS84"  # Replace with your desired CRS
writeRaster(r, 'E:/fire regime/koppen_new.tif')

library(raster)
burn <- stack('E:/fire regime/srad.tif')
koppen <- raster('E:/fire regime/koppen_10000.tif')
#koppen <- resample(koppen,burn,method='ngb')

result <- data.frame(koppen=1:32)
for (i in 1:19) {
  sta <- zonal(burn[[i]], koppen, fun="mean")
  result <- cbind(result,sta[,2])
  print(i)
}
write.csv(result, 'E:/fire regime/srad.csv')

library(raster)
burn <- stack('E:/fire regime/burn_lc.tif')
koppen <- raster('E:/fire regime/koppen_new.tif')
koppen <- resample(koppen,burn, method='ngb')

result <- data.frame(koppen=1:32)
for (i in 1:228) {
  for (j in 1:32) {
    koppen_new <- koppen
    koppen_new[koppen_new!=j,] <- 0
    koppen_new[koppen_new==j,] <- 1
    burn_koppen <- koppen_new*burn[[i]]
    connected <- clump(burn_koppen)
    if (length(c(unique(connected)))>0) {
      patch <- hist(connected, breaks=c(unique(connected)), plot=F, maxpixels=1000000000000)
      result[j,i+1] <- mean(unlist(patch[2]))
    }
    else {
      result[j,i+1] <- 0
    }
  }
  print(i)
}
write.csv(result, 'E:/fire regime/size_koppen_lc.csv')


burn_koppen <- read.csv('E:/fire regime/burn_koppen_lc.csv')
result <- data.frame(koppen=1:32)

for (i in 2:20) {
  for (j in 1:32) {
    burn <- burn_koppen[j,i:(i+11)]
    burn <- sort(burn, decreasing=T)
    sum <- cumsum(c(burn[1,]))
    if (length(unique(sum))>3) {
      curve <- smooth.spline(c(1:12) ~ sum, spar=0.5)
      result[j,i] <- predict(curve, sum[12]*0.8)$y
    }
    else if (length(unique(sum))>1) {
      curve <- lm(c(1:12) ~ sum)
      result[j,i] <- predict(curve, data.frame(sum[12]*0.8))[1]
    }
    else { result[j,i] <- 0 }
  }
}
write.csv(result, 'E:/fire regime/season_koppen.csv')

aa <- (read.csv('E:/fire regime/tmax.csv')[3:230] + read.csv('E:/fire regime/tmin.csv')[3:230])/2
bb <- cc <- data.frame(matrix(NA,32,21))
for (n in 1:19) {
  nn <- (n-1)*12+1
  for (m in 1:32) {
    bb[m,n] <- sum(aa[m,c(nn:c(nn+11))])
    cc[m,n] <- sd(aa[m,c(nn:c(nn+11))]) / sum(aa[m,c(nn:c(nn+11))]) / 12 * 100
  }
}
bb <- bb[c(-1,-31,-32),]
cc <- cc[c(-1,-31,-32),]
for (j in 1:29) {
  bb[j,20] <- coef(lm(as.numeric(bb[j,1:19])~c(1:19)))[2]
  bb[j,21] <- sum(as.numeric(bb[j,1:19]))
  cc[j,20] <- coef(lm(as.numeric(cc[j,1:19])~c(1:19)))[2]
  cc[j,21] <- sum(as.numeric(cc[j,1:19]))
}
write.csv(cc, 'E:/fire regime/temp_new.csv')


########## part2 ##########

data <- read.csv('E:/fire regime/correlation.csv',header=T)
row.names(data) <- data$biome

library(corrplot)
cm <- cor(apply(data[2:7], 2, as.numeric), method="spearman",use='pairwise.complete.obs')
library(RColorBrewer)
corrplot(cm, method='number', type='upper', order="original", col=rev(brewer.pal(10,"RdYlBu")), tl.col="black", tl.srt=90, diag=F, number.cex=1)

dist_matrix <- dist(data[2:7], method="euclidean")
hc <- hclust(dist_matrix, method="complete")
plot(hc, hang=-1)

pca_result <- prcomp(data[,2:7], scale.=F)
summary(pca_result)
plot(pca_result, type = "l")

pca_result$rotation[,1]
pca_result$rotation[,2]
pca_result$rotation[,3]

pc_scores <- pca_result$x[,1:3]
pc_scores[,1] <- pc_scores[,1]*-1
#pc_scores[,3] <- pc_scores[,3]*-1
data <- cbind(data, pc_scores)
write.csv(data, 'E:/fire regime/pc.csv', row.names=F)

library(car)
model1 <- lm(burnarea_trend ~ prec_trend+temp_trend+npp_trend+lai_trend+fragmentation_trend+tree_trend+nontree_trend+aet_trend+pet_trend+soil_trend+pdsi_trend+srad_trend+vpd_trend+vs_trend, data)
vif_values <- vif(model1)
vif_values

library(corrplot)
library(RColorBrewer)
cm <- cor(apply(data[2:30], 2, as.numeric), method="spearman",use='pairwise.complete.obs')
corrplot(cm, method='number', type='upper', order="original", col=rev(brewer.pal(10,"RdYlBu")), tl.col="black", tl.srt=90, diag=F, number.cex=0.8)

library(stats)
model <- lm(PC1 ~ prec_trend+temp_trend+npp_trend+lai_trend+fragmentation_trend+tree_trend+nontree_trend+aet_trend+pet_trend+soil_trend+srad_trend+vpd_trend+vs_trend, data=data)
model <- step(model, direction="both", trace=0)
summary(model)

model <- lm(PC2 ~ prec_trend+temp_trend+npp_trend+lai_trend+fragmentation_trend+tree_trend+nontree_trend+aet_trend+pet_trend+soil_trend+srad_trend+vpd_trend+vs_trend, data=data)
model <- step(model, direction="both", trace=0)
summary(model)

model <- lm(PC3 ~ prec_trend+temp_trend+npp_trend+lai_trend+fragmentation_trend+tree_trend+nontree_trend+aet_trend+pet_trend+srad_trend+soil_trend+vpd_trend+vs_trend, data=data)
model <- step(model, direction="both", trace=0)
summary(model)

#model1 <- lm(PC1 ~ prec_trend+prec_season_trend+temp_trend+temp_season_trend+tmax_trend+npp_trend+gpp_trend+lai_trend+fragmentation_trend+tree_trend+nontree_trend+aet_trend+pet_trend+def_trend+pdsi_trend+srad_trend+soil_trend+vap_trend+vpd_trend+vs_trend, data)


data <- read.csv('E:/fire regime/correlation.csv',header=T)
row.names(data) <- data$biome

library(vegan)
model <- varpart(PC1, ~ npp_trend, ~ pet_trend, ~ soil_trend, ~ vpd_trend, data=data)
print(model)


library(gbm)
gbm_model <- gbm(PC1 ~ prec_trend+temp_trend+npp_trend+lai_trend+fragmentation_trend+tree_trend+nontree_trend+aet_trend+pet_trend+soil_trend+srad_trend+vpd_trend+vs_trend, data=data, n.trees=100, bag.fraction=1, distribution="gaussian")
summary(gbm_model)

gbm_model <- gbm(PC2 ~ prec_trend+temp_trend+npp_trend+lai_trend+fragmentation_trend+tree_trend+nontree_trend+aet_trend+pet_trend+soil_trend+srad_trend+vpd_trend+vs_trend, data=data, n.trees=100, bag.fraction=1, distribution="gaussian")
summary(gbm_model)

gbm_model <- gbm(PC3 ~ prec_trend+temp_trend+npp_trend+lai_trend+fragmentation_trend+tree_trend+nontree_trend+aet_trend+pet_trend+soil_trend+srad_trend+vpd_trend+vs_trend, data=data, n.trees=100, bag.fraction=1, distribution="gaussian")
summary(gbm_model)



data <- read.csv('E:/fire regime/cluster.csv',header=T)
row.names(data) <- data$biome
library(ggplot2)
library(gridExtra)
p1 <- ggplot(data, aes(x=burnarea_trend, y=biome)) + geom_bar(stat="identity", fill="#ff7f00", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p2 <- ggplot(data, aes(x=frequency_trend, y=biome)) + geom_bar(stat="identity", fill="#fddc02", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p3 <- ggplot(data, aes(x=intensity_trend, y=biome)) + geom_bar(stat="identity", fill="#1f78b4", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p4 <- ggplot(data, aes(x=size_trend, y=biome)) + geom_bar(stat="identity", fill="#a6cee3", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p5 <- ggplot(data, aes(x=season_trend, y=biome)) + geom_bar(stat="identity", fill="#33a02c", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p6 <- ggplot(data, aes(x=peak_trend, y=biome)) + geom_bar(stat="identity", fill="#a2df68", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
grid.arrange(p1,p2,p3,p4,p5,p6, ncol=6)

data <- read.csv('E:/fire regime/figures1.csv',header=T)
row.names(data) <- data$biome
library(ggplot2)
library(gridExtra)
p1 <- ggplot(data, aes(x=burnarea_sum, y=biome)) + geom_bar(stat="identity", fill="#767676", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p2 <- ggplot(data, aes(x=frequency_sum, y=biome)) + geom_bar(stat="identity", fill="#d2d2d2", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p3 <- ggplot(data, aes(x=burnarea_ratio, y=biome)) + geom_bar(stat="identity", fill="#ff7f00", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p4 <- ggplot(data, aes(x=frequency_ratio, y=biome)) + geom_bar(stat="identity", fill="#fddc02", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p5 <- ggplot(data, aes(x=intensity, y=biome)) + geom_bar(stat="identity", fill="#1f78b4", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p6 <- ggplot(data, aes(x=size, y=biome)) + geom_bar(stat="identity", fill="#a6cee3", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p7 <- ggplot(data, aes(x=season, y=biome)) + geom_bar(stat="identity", fill="#33a02c", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p8 <- ggplot(data, aes(x=peak_ratio, y=biome)) + geom_bar(stat="identity", fill="#a2df68", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
grid.arrange(p1,p2,p3,p4,p5,p6,p7,p8, ncol=8)

data <- read.csv('E:/fire regime/figure3.csv',header=T)
row.names(data) <- data$biome
data$size_trend <- data$size_trend*1.5
data$season_trend <- data$season_trend*1.5
p1 <- ggplot(data[1:7], aes(x=burnarea_trend, y=biome)) + geom_bar(stat="identity", fill="#ff7f00", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p2 <- ggplot(data[1:7], aes(x=frequency_trend, y=biome)) + geom_bar(stat="identity", fill="#fddc02", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p3 <- ggplot(data[1:7], aes(x=intensity_trend, y=biome)) + geom_bar(stat="identity", fill="#1f78b4", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p4 <- ggplot(data[1:7], aes(x=size_trend, y=biome)) + geom_bar(stat="identity", fill="#a6cee3", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p5 <- ggplot(data[1:7], aes(x=season_trend, y=biome)) + geom_bar(stat="identity", fill="#33a02c", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p6 <- ggplot(data[1:7], aes(x=peak_trend, y=biome)) + geom_bar(stat="identity", fill="#a2df68", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
grid.arrange(p1,p2,p3,p4,p5,p6, ncol=6)

library(raster)
koppen <- raster('E:/fire regime/koppen_10000.tif')
table <- read.csv('E:/fire regime/figure2.csv')

burnarea <- reclassify(koppen, table[,c(1:2,3)])
frequency <- reclassify(koppen, table[,c(1:2,4)])
intensity <- reclassify(koppen, table[,c(1:2,5)])
size <- reclassify(koppen, table[,c(1:2,6)])
season <- reclassify(koppen, table[,c(1:2,7)])
peak <- reclassify(koppen, table[,c(1:2,8)])
PC1 <- reclassify(koppen, table[,c(1:2,9)])
PC2 <- reclassify(koppen, table[,c(1:2,10)])
PC3 <- reclassify(koppen, table[,c(1:2,11)])

map <- stack(burnarea,frequency,intensity,size,season,peak,PC1,PC2,PC3)
writeRaster(map, 'E:/fire regime/map.tif')

plot(map[[p]], main=names(map)[p], breaks=c(5,0.8,0.6,0.4,0.2,0,-0.2,-0.4,-0.6,-0.8,-5), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=F)

library(RColorBrewer)
par(mfrow=c(3,1), mar=c(2,2,2,2))
names(map) <- c('Burned area','Fire frequency','Fire intensity','Burned patch size','Burned season length','Burned peak','-PC1','PC2','-PC3')
for (p in 7:9) {
  plot(map[[p]], main=names(map)[p], breaks=c(5,0.8,0.6,0.4,0.2,0,-0.2,-0.4,-0.6,-0.8,-5), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=F)
}
plot(map[[1]], main=names(map)[1], breaks=c(1,0.8,0.6,0.4,0.2,0,-0.2,-0.4,-0.6,-0.8,-1), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=T)
plot(map[[2]], main=names(map)[2], breaks=c(1,0.7,0.4,0.2,0.1,0,-0.1,-0.2,-0.4,-0.7,-1), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=T)
plot(map[[3]], main=names(map)[3], breaks=c(1,0.8,0.6,0.4,0.2,0,-0.2,-0.4,-0.6,-0.8,-1), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=T)
plot(map[[4]], main=names(map)[4], breaks=c(1,0.8,0.6,0.4,0.2,0,-0.2,-0.4,-0.6,-0.8,-1), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=T)
plot(map[[5]], main=names(map)[5], breaks=c(1,0.8,0.6,0.4,0.2,0,-0.2,-0.4,-0.6,-0.8,-1), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=T)
plot(map[[6]], main=names(map)[6], breaks=c(1,0.5,0.1,0.05,0.01,0,-0.01,-0.05,-0.1,-0.5,-1), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=T)
plot(map[[7]], breaks=c(1.7,1.2,0.9,0.6,0.3,0,-0.3,-0.6,-0.9,-1.2,-1.5), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=T)
plot(map[[8]], breaks=c(1,0.8,0.6,0.4,0.2,0,-0.2,-0.4,-0.6,-0.8,-1), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=T)
plot(map[[9]], breaks=c(1,0.8,0.6,0.4,0.2,0,-0.2,-0.4,-0.6,-0.8,-1), col=rev(brewer.pal(10,"RdYlBu")), cex.main=2, legend=T)

data <- read.csv('E:/fire regime/cluster.csv',header=T)
row.names(data) <- data$biome
library(ggplot2)
library(gridExtra)
p1 <- ggplot(data, aes(x=npp_trend, y=biome)) + geom_bar(stat="identity", fill="#414141", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p2 <- ggplot(data, aes(x=lai_trend, y=biome)) + geom_bar(stat="identity", fill="#8c8c8c", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p3 <- ggplot(data, aes(x=fragmentation_trend, y=biome)) + geom_bar(stat="identity", fill="#d2d2d2", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p4 <- ggplot(data, aes(x=tree_trend, y=biome)) + geom_bar(stat="identity", fill="#ff5335", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p5 <- ggplot(data, aes(x=nontree_trend, y=biome)) + geom_bar(stat="identity", fill="#f6b102", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p6 <- ggplot(data, aes(x=prec_trend, y=biome)) + geom_bar(stat="identity", fill="#fddc02", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p7 <- ggplot(data, aes(x=temp_trend, y=biome)) + geom_bar(stat="identity", fill="#1f78b4", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p8 <- ggplot(data, aes(x=aet_trend, y=biome)) + geom_bar(stat="identity", fill="#01abff", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p9 <- ggplot(data, aes(x=pet_trend, y=biome)) + geom_bar(stat="identity", fill="#a6cee3", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
#p10 <- ggplot(data, aes(x=pdsi_trend, y=biome)) + geom_bar(stat="identity", fill="#006e0e", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p11 <- ggplot(data, aes(x=soil_trend, y=biome)) + geom_bar(stat="identity", fill="#006e0e", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p12 <- ggplot(data, aes(x=srad_trend, y=biome)) + geom_bar(stat="identity", fill="#31c400", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
#p13 <- ggplot(data, aes(x=vap_trend, y=biome)) + geom_bar(stat="identity", fill="#8057a9", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p14 <- ggplot(data, aes(x=vpd_trend, y=biome)) + geom_bar(stat="identity", fill="#b2df8a", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
p15 <- ggplot(data, aes(x=vs_trend, y=biome)) + geom_bar(stat="identity", fill="#8057a9", width=0.6) + theme(axis.title.y=element_blank(), axis.text.y=element_blank(), axis.ticks.y=element_blank(), panel.background=element_blank())
grid.arrange(p1,p2,p3,p4,p5,p6,p7,p8,p9,p11,p12,p14,p15, ncol=13)
# #b670fb #dcb9ff
data <- read.csv('E:/fire regime/correlation.csv',header=T)

library(ggplot2)
library(gridExtra)
p1 <- ggplot(data, aes(x=lai_trend, y=PC1)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="LAI")
p2 <- ggplot(data, aes(x=vpd_trend, y=PC1)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="VPD")
p3 <- ggplot(data, aes(x=pet_trend, y=PC1)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="PET")
p4 <- ggplot(data, aes(x=soil_trend, y=PC2)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="SOIL")
p5 <- ggplot(data, aes(x=prec_trend, y=PC2)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="PR")
p6 <- ggplot(data, aes(x=vap_trend, y=PC2)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="VAP")
p7 <- ggplot(data, aes(x=aet_trend, y=PC3)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="AET")
p8 <- ggplot(data, aes(x=vs_trend, y=PC3)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="VS")
p9 <- ggplot(data, aes(x=prec_trend, y=PC3)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="PR")
grid.arrange(p1,p2,p3,p4,p5,p6,p7,p8,p9, ncol=3)

ggplot(data, aes(x=temp_trend, y=PC1)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="TEMP")
ggplot(data, aes(x=soil_trend, y=PC2)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="SOIL")
ggplot(data, aes(x=aet_trend, y=PC3)) + geom_point(size=3) + geom_smooth(method="lm", color="red", size=2) + theme(panel.background=element_rect(fill="white"), panel.border=element_rect(color="black", fill=NA, size=1), axis.text=element_text(size=20), axis.title=element_text(size=20)) + labs(x="AET")

# zone
lc <- raster('E:/global fire forest/data/landcover_10000.tif')
lc[lc==1|lc==2|lc==3|lc==4|lc==5] <- 1
lc[lc==6|lc==7] <- 2
lc[lc==8|lc==9] <- 3
lc[lc==10] <- 4
lc[lc==11|lc==12|lc==13|lc==14] <- NA

group <- raster('E:/fire regime/koppen_10000.tif')
group[group==0|group==30] <- NA
group[group==1|group==2|group==4|group==6|group==8|group==11|group==12|group==14|group==15|group==17|group==25] <- 100
group[group==5|group==16|group==21] <- 200
group[group==3] <- 300
group[group==7|group==9|group==13|group==26|group==27|group==29|group==31|group==32] <- 400
group[group==18|group==19|group==24|group==28] <- 500
group[group==20|group==22|group==23] <- 600
group[group==300] <- 1
group[group==400] <- 2
group[group==100] <- 3
group[group==200] <- 4
group[group==600] <- 5
group[group==500] <- 6

group <- resample(group, lc, method="ngb")
data <- data.frame(cor=getValues(lc), group=as.factor(getValues(group)))
data <- na.omit(data)

count_data <- data %>% group_by(group, cor) %>% summarise(pixel_count=n()) %>% ungroup()
count_data <- count_data %>% group_by(group) %>% mutate(total_pixels=sum(pixel_count), proportion=pixel_count/total_pixels) %>% ungroup()

color <- c('#ff7f00','#fddc02',"#33a02c",'#1f78b4')
p8 <- ggplot(count_data, aes(x=factor(group), y=proportion, fill=factor(cor))) + scale_fill_manual(values=color) +
  geom_bar(stat="identity", position="stack") + labs(x="Group", y="Proportion") + theme_minimal() +
  theme( panel.grid.major=element_blank(), panel.grid.minor=element_blank(), 
         axis.text=element_text(size=25, angle=90, hjust=1), axis.line=element_line(size=1, color="black"), 
         axis.title.y = element_text(size=30, angle=180), axis.title.x = element_text(size=30, angle=180)) + scale_y_continuous(position="right")
ggsave(filename="", plot=p6, width=5.5, height=5, dpi=300)
#legend.position="none",

# figure s1
library(raster)
koppen <- raster('E:/fire regime/koppen_10000.tif')
table <- read.csv('E:/fire regime/figure1.csv')

burnarea <- reclassify(koppen, table[,c(1:2,3)])
frequency <- reclassify(koppen, table[,c(1:2,4)])
intensity <- reclassify(koppen, table[,c(1:2,5)])
size <- reclassify(koppen, table[,c(1:2,6)])
season <- reclassify(koppen, table[,c(1:2,7)])
peak <- reclassify(koppen, table[,c(1:2,8)])
map <- stack(burnarea,frequency,intensity,size,season,peak)

library(RColorBrewer)
pdf("E:/fire regime/figure_new/figure s1.pdf", width=8, height=6)
par(mfrow = c(3, 2), mar = c(2, 2, 2, 2))
brks <- c(1,0.9,0.8,0.7,0.6,0.5,0.4,0.3,0.2,0.1,0)
cols <- rev(brewer.pal(10, "RdYlBu"))
for(i in 1:6){plot(map[[i]], main = names(map)[i], breaks = brks, col = cols, cex.main = 1.5, legend=T)}
dev.off()

# figure s2
df <- read.csv('E:/fire regime/figure1.csv',header=T)
vars <- setdiff(names(df), "biome")   # 雷达图的变量列
X <- df[vars[3:8]]
max_row <- apply(X, 2, max, na.rm=T)
min_row <- apply(X, 2, min, na.rm=T)

library(fmsb)
pdf("E:/fire regime/figure_new/figure1b.pdf", width=16, height=16) 
par(mfrow = c(5, 6))
for (i in seq_len(nrow(df))) {
  one <- X[i, , drop = F]
  plot_df <- rbind(max_row, min_row, one)
  rownames(plot_df) <- c("max", "min", "value")
  
  biome_i <- as.character(df$biome[i])
  op <- par(mar = c(2, 2, 4, 2))
  radarchart(
    plot_df,
    axistype = 1,
    title = biome_i,
    pcol = "#1f77b4", pfcol = adjustcolor("#1f77b4", alpha.f = 0.25),
    plwd = 2,
    cglcol = "grey80", cglty = 1, cglwd = 1,
    axislabcol = "grey40",
    vlcex = 0.9
  )
  par(op)
}
dev.off()

#num_df <- df[, 4:9]
#cor_mat <- cor(num_df, method = "spearman", use = "pairwise.complete.obs")
#library(corrplot)
#corrplot(cor_mat, method = "color", type = "upper", tl.col = "black", tl.cex = 0.9, addCoef.col = "black", number.cex = 0.7, sig.level = 0.05, insig = "blank")

# figure s3
library(dplyr)
library(tidyr)
library(ggplot2)

df <- read.csv("E:/fire regime/figures3.csv", header=T, check.names=F)
names(df)[1] <- "metric"
metrics <- c('Burned area ratio','Fire frequency ratio','Fire intensity','Burn patch size','Burn season','Burn peak')

dat_long <- df %>%
  filter(metric %in% metrics) %>%
  pivot_longer(cols = matches("^\\d{4}$"), names_to = "year", values_to = "value") %>%
  mutate(
    year  = as.integer(year),
    value = as.numeric(value),
    metric = factor(metric, levels = metrics),
    biome_id = suppressWarnings(as.integer(substr(biome, 1, 2)))
  ) %>%
  filter(!is.na(biome_id), biome_id >= 1, biome_id <= 30) %>%
  arrange(biome_id, year)

pal <- c('Burned area ratio' = "#ff7f00", 'Fire frequency ratio' = "#fddc02", 'Fire intensity' = "#1f77b4",
         'Burn patch size' = "#a6cee3", 'Burn season' = "#33a02c", 'Burn peak' = "#a2df68")
names(pal) <- metrics

p <- ggplot(dat_long, aes(x = year, y = value, color = metric, group = metric)) +
  geom_line(linewidth = 0.6) +
  geom_smooth(method = "lm", se=F, linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = pal, drop=F) + facet_wrap(~ biome, ncol = 4) +
  labs(x = "Year", y = "Value", color = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.text = element_text(size = 10), panel.grid.minor = element_blank(),
    strip.text = element_text(size = 10), axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 10), axis.title = element_text(size = 10))

pdf("E:/fire regime/figure_new/figure s3.pdf", width = 12, height = 18)
print(p)
dev.off()

# figure s4
library(dplyr)
library(tidyr)
library(ggplot2)

df <- read.csv("E:/fire regime/figures4.csv", header=T, check.names=F)
names(df)[1] <- "metric"
metrics <- c('Burned area ratio','Fire frequency ratio','Fire intensity','Burn patch size','Burn season','Burn peak')

dat_long <- df %>%
  filter(metric %in% metrics) %>%   # 自动去掉空行/NA行
  pivot_longer(cols = matches("^\\d{4}$"), names_to = "year", values_to = "value") %>%
  mutate(
    year  = as.integer(year),
    value = as.numeric(value),
    metric = factor(metric, levels = metrics),
    biome  = factor(biome, levels = paste0("g", 1:6))   # biome列其实是g1-g6
  ) %>%
  arrange(biome, metric, year)

group_levels <- paste0("g", 1:6)
group_labels <- c(
  "G1: Savanna contraction pathway",
  "G2: Cold stable pathway",
  "G3: Moderate contraction pathway",
  "G4: Patch fragmentation pathway",
  "G5: Asian fire suppression pathway",
  "G6: High-latitude amplification pathway"
)

dat_long <- dat_long %>%
  mutate(
    biome = factor(biome, levels = group_levels, labels = group_labels)
  )

pal <- c('Burned area ratio' = "#ff7f00", 'Fire frequency ratio' = "#fddc02", 'Fire intensity' = "#1f77b4",
         'Burn patch size' = "#a6cee3", 'Burn season' = "#33a02c", 'Burn peak' = "#a2df68")
names(pal) <- metrics

p <- ggplot(dat_long, aes(x = year, y = value, color = metric, group = metric)) +
  geom_line(linewidth = 0.6) +
  geom_smooth(method = "lm", se=F, linetype = "dashed", linewidth = 0.5) +
  scale_color_manual(values = pal, drop=F) + facet_wrap(~ biome, ncol = 3) +
  labs(x = "Year", y = "Value", color = NULL) +
  theme_bw(base_size = 10) +
  theme(legend.position = "bottom", legend.text = element_text(size = 10), panel.grid.minor = element_blank(),
        strip.text = element_text(size = 10), axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 10), axis.title = element_text(size = 10))

pdf("E:/fire regime/figure_new/figure s4.pdf", width=15, height=8)
print(p)
dev.off()

# figure s5
df <- read.csv("E:/fire regime/figures6.csv", header=T, check.names=F)
num_df <- df[, 2:7]
cor_mat <- cor(num_df, method = "spearman", use = "pairwise.complete.obs")
p_mat <- cor.mtest(num_df, conf.level = 0.95)$p  # 计算p值

get_stars <- function(p) {
  ifelse(p < 0.001, "***",
         ifelse(p < 0.01,  "**",
                ifelse(p < 0.05,  "*", "")))
}
stars_mat <- apply(p_mat, MARGIN = c(1, 2), FUN = get_stars)

library(corrplot)
pdf("E:/fire regime/figure_new/figure s6.pdf", width=8, height=8)
corrplot(cor_mat, method = "color", type = "upper", tl.col = "black", tl.cex = 1.2,
    addCoef.col = "black", number.cex = 1.2, sig.level = 0.05, 
    insig = "blank", diag = T, col = rev(brewer.pal(10, "RdBu")))
dev.off()

# figure s6
df <- read.csv("E:/fire regime/figures7.csv", header=T, check.names=F)
cor_mat <- cor(df, method = "spearman", use = "pairwise.complete.obs")
p_mat <- cor.mtest(df, conf.level = 0.95)$p

get_stars <- function(p) {
  ifelse(p < 0.001, "***",
         ifelse(p < 0.01,  "**",
                ifelse(p < 0.05,  "*", "")))
}
stars_mat <- apply(p_mat, MARGIN = c(1, 2), FUN = get_stars)

library(corrplot)
library(RColorBrewer)
pdf("E:/fire regime/figure_new/figure s7.pdf", width=15, height=15)
corrplot(cor_mat, method = "color", type = "upper", tl.col = "black", tl.cex = 1.2,
         addCoef.col = "black", number.cex = 1, sig.level = 0.05, 
         insig = "blank", diag = F, col = rev(brewer.pal(10, "RdBu")))
dev.off()

# figure s7
df <- read.csv("E:/fire regime/figures8.csv", header=T, check.names=F)
cor_mat <- cor(df, method = "spearman", use = "pairwise.complete.obs")
p_mat <- cor.mtest(df, conf.level = 0.95)$p

get_stars <- function(p) {
  ifelse(p < 0.001, "***",
         ifelse(p < 0.01,  "**",
                ifelse(p < 0.05,  "*", "")))
}
stars_mat <- apply(p_mat, MARGIN = c(1, 2), FUN = get_stars)

library(corrplot)
library(RColorBrewer)
pdf("E:/fire regime/figure_new/figure s8.pdf", width=15, height=15)
corrplot(cor_mat, method = "color", type = "upper", tl.col = "black", tl.cex = 1.2,
         addCoef.col = "black", number.cex = 1, sig.level = 0.05, 
         insig = "blank", diag = F, col = rev(brewer.pal(10, "RdBu")))
dev.off()

# figure s8
library(ggplot2)
library(dplyr)
library(gridExtra)

df <- read.csv("E:/fire regime/figures8.csv")
pc1_vars <- c("TEMP", "LAI", "VPD", "PET", "VS", "NPP")
pc2_vars <- c("SOIL", "PET", "AET", "NTC", "PREC", "NPP")
pc3_vars <- c("AET", "LAI", "SRAD", "TEMP", "VPD", "NPP")
plot_list_pc1 <- plot_list_pc2 <- plot_list_pc3 <- list()

for (var in pc1_vars) {
  p1 <- ggplot(df, aes_string(x = var, y = "PC1")) +
    geom_point(color = "black") +
    geom_smooth(method = "lm", se = TRUE, color = "red") +
    labs(x = var, y = "-PC1", title = paste("-PC1 vs", var)) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 8)
    )
  plot_list_pc1[[var]] <- p1
}

for (var in pc2_vars) {
  p2 <- ggplot(df, aes_string(x = var, y = "PC2")) +
    geom_point(color = "black") +
    geom_smooth(method = "lm", se = TRUE, color = "red") +
    labs(x = var, y = "PC2", title = paste("PC2 vs", var)) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 8)
    )
  plot_list_pc2[[var]] <- p2
}

for (var in pc3_vars) {
  p3 <- ggplot(df, aes_string(x = var, y = "PC3")) +
    geom_point(color = "black") +
    geom_smooth(method = "lm", se = TRUE, color = "red") +
    labs(x = var, y = "-PC3", title = paste("-PC3 vs", var)) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),
      axis.title = element_text(size = 10),
      axis.text = element_text(size = 8)
    )
  plot_list_pc3[[var]] <- p3
}

pdf("E:/fire regime/figure_new/figure s9.pdf", width=10, height=15)
grid.arrange(
  grobs = c(plot_list_pc1[[1]], plot_list_pc2[[1]], plot_list_pc3[[1]],  # 第一行：PC1, PC2, PC3
            plot_list_pc1[[2]], plot_list_pc2[[2]], plot_list_pc3[[2]],  # 第二行：变量1
            plot_list_pc1[[3]], plot_list_pc2[[3]], plot_list_pc3[[3]],  # 第三行：变量2
            plot_list_pc1[[4]], plot_list_pc2[[4]], plot_list_pc3[[4]],  # 第四行：变量3
            plot_list_pc1[[5]], plot_list_pc2[[5]], plot_list_pc3[[5]],  # 第五行：变量4
            plot_list_pc1[[6]], plot_list_pc2[[6]], plot_list_pc3[[6]]), # 第六行：变量5
  ncol = 3, nrow = 6
)
dev.off()










