library(MSCquartets)

csptr=read.tree("RAxML_bipartitions.con_GTRCAT")

#非冲突模式四分CF期望分布
pdf(file="expectedCDs.pdf")
expectedCFs(csptr, plot = TRUE, model = "T3", cex = 1)
dev.off()

#读取树文件
sptree = read.tree("scog_38s_astral.nwk")
gtrees = read.tree("genetree.nwk")

tnames = taxonNames(gtrees)

#统计四分
QT=quartetTable(gtrees)

#将未解决树平均分配至三个拓扑计数中
RQT=quartetTableResolved(QT)

#获取 p_T3 （或更改为T1模型）
pTable=quartetTreeTestInd(RQT,"T3")
#pTable=quartetTreeTestInd(RQT,"T1")
#获取 p_star （按理说这一步应该先检验，但是实际运行上似乎没有影响）
pTable=quartetStarTestInd(pTable)
#获取 p_cut
pTable=quartetCutTestInd(pTable)

#保存pTable
write.csv(pTable, file = "pTable.csv")

#统计pval分布，辅助选择后续统计检验阈值强度的α和β的值
pdf(file="T3_pHist.pdf", width = 14, height = 10)
pvalHist(pTable,"T3")
dev.off()

pdf(file="T3_pHist-10.pdf", width = 14, height = 10)
pvalHist(pTable,"T3",pmin=0.00000000001)
dev.off()

pdf(file="star_pHist.pdf", width = 14, height = 10)
pvalHist(pTable,"star")
dev.off()

pdf(file="star_pHist-2.pdf", width = 14, height = 10)
pvalHist(pTable,"star",pmin=0.01)
dev.off()

#绘制分布图
pdf(file = "T3_qtest.pdf", width=14, height=10)
quartetTestPlot(pTable, "T3", alpha = 0.000001, beta = 0.05)
dev.off()

#绘制隐性网状关系图（建议使用splittree进行最后图像的绘制）
pdf(file = "NANUQ_a-6_b.05.pdf", width=14, height=10)
NANUQ(pTable, outfile = "NANUQdist",alpha = 0.000001, beta = 0.05, plot = T)
dev.off()

#绘制blob树图
pdf(file = "blobstr_a-6,b.05.pdf", width=40, height=35)
TINNIK(pTable, test = "cut", alpha = 0.000001, beta = 0.05, plot =TRUE)
dev.off()
