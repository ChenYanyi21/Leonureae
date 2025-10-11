#使用conda环境，因为ggtree的缘故
#conda activate

library(quiblR)

library("ggplot2")
library("ape")
library("hash")
library("ggtree")
library("ggpubr")
library("dplyr")

#读取数据
sptree = read_speciesTree("scog_38s_astral.nwk")
Quiblres = read_csv_quibl("res.csv")
genetree = read.tree("rooted_genetrees.nwk")

totalTrees <- sum(Quiblres$count)/length(unique(Quiblres$triplet))

Quiblres_10 <-mutate(Quiblres,
                isDiscordant = as.integer(! apply(Quiblres, 1, isSpeciesTree, sTree=sptree)),
                isSignificant = as.integer(apply(Quiblres, 1, testSignificance, threshold=10)),
                totalIntrogressionFraction=(mixprop2*count*isDiscordant)/totalTrees)

Quiblres_20 <-mutate(Quiblres,
                isDiscordant = as.integer(! apply(Quiblres, 1, isSpeciesTree, sTree=sptree)),
                isSignificant = as.integer(apply(Quiblres, 1, testSignificance, threshold=20)),
                totalIntrogressionFraction=(mixprop2*count*isDiscordant)/totalTrees)

#储存表格
write.csv(Quiblres_10,file="Quiblres_10.csv")
write.csv(Quiblres_20,file="Quiblres_20.csv")

introgressionSummary_10 <- getIntrogressionSummary(Quiblres_10,sptree)
introgressionSummary_20 <- getIntrogressionSummary(Quiblres_20,sptree)

#储存
write.csv(introgressionSummary_10,file="introgressionSummary_10.csv")
write.csv(introgressionSummary_20,file="introgressionSummary_20.csv")

#绘制热图
pdf("introgressionSummary_10.pdf",width=40,height=40)
summaryMatrix <- ggplot(data = introgressionSummary_10, aes(tax1, tax2, fill = value))+
 geom_tile(color = "white")+
 scale_fill_gradient2(low = "white", high = "red", mid = "yellow",na.value = "grey50",
   midpoint = max(introgressionSummary_10$value)/2, limit = c(0,max(introgressionSummary_10$value)),
   name="Average introgression fraction") +
geom_abline(slope = 1, intercept=0)+
  geom_vline(xintercept=seq(1.5,nrow(introgressionSummary_10)+0.5,1), alpha=0.6)+
  geom_hline(yintercept=seq(1.5,nrow(introgressionSummary_10)+0.5,1), alpha=0.6)+
  labs(x="", y="")+
  #scale_x_discrete(position = "top") +
 theme(panel.grid = element_blank(),legend.position = "none")


#summaryMatrix

speciesTreeSubset <- ggtree(extractTripletTree(sptree, unique(introgressionSummary_10$tax1)))

speciesTreeSubset_down <- ggtree(extractTripletTree(sptree, unique(introgressionSummary_10$tax1)))+ coord_flip()

#speciesTreeSubset

ggarrange(  speciesTreeSubset, summaryMatrix,NULL, speciesTreeSubset_down,
          ncol = 2,nrow=2, heights=c(2,1), widths=c(1,2), align="hv",common.legend = TRUE)
dev.off()

pdf("introgressionSummary_20.pdf",width=40,height=40)
summaryMatrix <- ggplot(data = introgressionSummary_20, aes(tax1, tax2, fill = value))+
 geom_tile(color = "white")+
 scale_fill_gradient2(low = "white", high = "red", mid = "yellow",na.value = "grey50",
   midpoint = max(introgressionSummary_20$value)/2, limit = c(0,max(introgressionSummary_20$value)),
   name="Average introgression fraction") +
geom_abline(slope = 1, intercept=0)+
  geom_vline(xintercept=seq(1.5,nrow(introgressionSummary_20)+0.5,1), alpha=0.6)+
  geom_hline(yintercept=seq(1.5,nrow(introgressionSummary_20)+0.5,1), alpha=0.6)+
  labs(x="", y="")+
  #scale_x_discrete(position = "top") +
 theme(panel.grid = element_blank(),legend.position = "none")


#summaryMatrix

speciesTreeSubset <- ggtree(extractTripletTree(sptree, unique(introgressionSummary_20$tax1)))

speciesTreeSubset_down <- ggtree(extractTripletTree(sptree, unique(introgressionSummary_20$tax1)))+ coord_flip()

#speciesTreeSubset

ggarrange(  speciesTreeSubset, summaryMatrix,NULL, speciesTreeSubset_down,
          ncol = 2,nrow=2, heights=c(2,1), widths=c(1,2), align="hv",common.legend = TRUE)
dev.off()

