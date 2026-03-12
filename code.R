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
pc_scores[,3] <- pc_scores[,3]*-1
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


