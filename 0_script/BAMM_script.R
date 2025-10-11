########## Priors_setting ##########
#R
#install.packages('ape')
#install.packages('phytools')
#install.packages('BAMMtools')
#install.packages('plot')

library(ape)
library(phytools)

trfn = "nctree_no_out.nwk"
tr = read.tree(trfn)
pdf("nctree_no_out.pdf")
plot(tr)
axisPhylo()
dev.off()

#去除外类群
#outgroup <- c(""," ",..)
#tr <- drop.tip(tr,outgroup)

is.ultrametric(tr)
is.binary(tr)

#强制超度量
#tr = force.ultrametric(tr, method = "extend")

#检查最短枝长，枝长单位应为百万年
min(tr$edge.length)

library(BAMMtools)
packageDescription('BAMMtools')
setBAMMpriors(tr)

#source("/home/chenyanyi/softwares/bamm-master/tools/chainSwapPercent.R")
#chainSwapPercent(bammPath = 'bamm', controlfile = 'divcontrol_Vitaceae.txt',
#    nChains = c(2, 4, 6), deltaT = c(0.01, 0.05,0.1),
#    swapPeriod = c(100, 1000), nGenerations = 20000,
#    burnin = 0.2, deleteTempFiles = TRUE)

########## Delta_test ##########
library(ape)
library(phytools)
library(BAMMtools)

source("/home/chenyanyi/softwares/bamm-master/tools/chainSwapPercent.R")
chainSwapPercent(bammPath = 'bamm', controlfile = 'divcontrol.txt',
                nChains = c(2, 4, 6), deltaT = c(0.01, 0.05,0.1),
                swapPeriod = c(100, 1000), nGenerations = 20000,
                burnin = 0.2, deleteTempFiles = TRUE)


############################################################################
#运行BAMM
############################################################################

########## BAMM_res_analysis ##########
#检查MCMC是否收敛
mcmcout<-read.csv("mcmc_out.txt",header=T)
pdf(file = "mcmc_logLik_trace.pdf")
plot(mcmcout$logLik ~ mcmcout$generation)
dev.off()

burnstart <- floor(0.2 * nrow(mcmcout)) #舍弃前20%
postburn <- mcmcout[burnstart:nrow(mcmcout), ]

#ESS检测
library(coda)
effectiveSize(postburn$N_shifts)
effectiveSize(postburn$logLik)

library(BAMMtools)
tr = read.tree("nctree_no_out.nwk")
tr <- ladderize(tr, right = FALSE)
edata = getEventData(tr, eventdata = "event_data.txt", burnin = 0.2)
summary(edata)

#绘制平均分化速率图
q <- plot(edata, breaksmethod='linear', lwd=2)
addBAMMshifts(edata, cex=2)
addBAMMlegend(q, location='topleft')

q <- plot(edata,breaksmethod='linear', logcolor = TRUE, lwd=2)
addBAMMshifts(edata, cex=2)
addBAMMlegend(q, location='topleft')


q <- plot(edata, breaksmethod='jenks', lwd=2)
addBAMMshifts(edata, cex=2)
addBAMMlegend(q, location='topleft')

pdf("Mean_phylorate_linear.pdf", width = 8, height = 10)
q <- plot(edata, breaksmethod='linear', lwd=2)
addBAMMshifts(edata, cex=2)
addBAMMlegend(q, location='topleft')
dev.off()

#速率变换次数的概率分布图
post_probs <- table(postburn$N_shifts) / nrow(postburn)
names(post_probs)
post_probs[1] / post_probs[2]
shift_probs <- summary(edata)
shift_probs
write.csv(shift_probs, "shift_probs.csv")

bfmat <- computeBayesFactors(mcmcout, expectedNumberOfShifts=1, burnin=0.1)
pdf("shift_prior_v_posterior.pdf")
plotPrior(mcmcout, expectedNumberOfShifts=1)
dev.off()

#速率转变点先验分布
#branch_priors <- getBranchShiftPriors(tre, expectedNumberOfShifts = 1)
#plot.phylo(branch_priors)

#速率转变点边际后验分布
#marg_probs <- marginalShiftProbsTree(edata)
#plot.phylo(marg_probs)

#筛选置信数据集
css <- credibleShiftSet(edata, expectedNumberOfShifts=1, set.limit = 0.95)
css$number.distinct #the number of distinct shift configurations in the data
summary(css)
pdf("0.95CI_shift_set.pdf")
plot(css, breaksmethod='jenks', legend = TRUE)
dev.off()


#速率-时间曲线绘制
pdf("RTTplot_sep.pdf", width = 8, height = 20)
par(mfrow = c(3,1))
plotRateThroughTime(edata, ratetype="speciation", intervalCol="blue", avgCol="blue", ylim=c(0,0.5), cex.axis=2)
plotRateThroughTime(edata, ratetype="extinction", intervalCol="red", avgCol="red", ylim=c(0,0.5), cex.axis=2)
plotRateThroughTime(edata, ratetype="netdiv", intervalCol="green", avgCol="green", ylim=c(0,0.5), cex.axis=2)
dev.off()

pdf("RTTplot_coal.pdf",width = 8, height = 7)
plotRateThroughTime(edata, ratetype="speciation", intervalCol="blue", avgCol="blue", ylim=c(0,0.5), cex.axis=2)
plotRateThroughTime(edata, ratetype="extinction", intervalCol="red", avgCol="red", ylim=c(0,0.5), cex.axis=2, add = TRUE)
plotRateThroughTime(edata, ratetype="netdiv", intervalCol="green", avgCol="green", ylim=c(0,0.5), cex.axis=2, add = TRUE)
dev.off()

#群组分析（分支间进化速率异同）
cmat <- getCohortMatrix(edata)
pdf("Macroevolutionary_cohort_matrix.pdf", width=10, height=12)
cohorts(cmat, edata, lwd=3, pal="temperature", use.plot.bammdata=TRUE)
dev.off()
