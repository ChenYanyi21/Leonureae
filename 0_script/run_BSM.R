library(parallel)
library(GenSA)
library(FD)
library(rexpokit)
library(cladoRcpp)
library(BioGeoBEARS)


library("tidyverse")
library("dplyr")
library("ggplot2")

#树文件
trfn = "nctree.nwk"
tr = read.tree(trfn)

# truncate tiplabels to fit page
tr$tip.label = str_sub(tr$tip.label, 1, 18)

#地理数据文件
geogfn = "geog.txt"
tipranges = getranges_from_LagrangePHYLIP(lgdata_fn=geogfn)
tipranges

species = rownames(tipranges@df)

#加载最佳模型的结果
model_name = "DIVALIKE*"
load("DIVALIKE.Rdata")

clado_events_tables = NULL
ana_events_tables = NULL
lnum = 0

BSMinputs_runslow = TRUE
BSM_inputs_fn = "BSM_inputs_file.Rdata"
if (BSMinputs_runslow == TRUE)
 {
    stochastic_mapping_inputs_list = get_inputs_for_stochastic_mapping(res=res)
    save(stochastic_mapping_inputs_list, file=BSM_inputs_fn)
} else {
    load(BSM_inputs_fn)
} 

#检查输入
names(stochastic_mapping_inputs_list)
stochastic_mapping_inputs_list$phy2
stochastic_mapping_inputs_list$COO_weights_columnar
stochastic_mapping_inputs_list$unconstr
set.seed(seed=as.numeric(Sys.time()))

#运行随机map
BSM_runslow = TRUE
if (BSM_runslow == TRUE)
    {
        BSM_output = runBSM(res, stochastic_mapping_inputs_list=stochastic_mapping_inputs_list, 
                            maxnum_maps_to_try=100, nummaps_goal=100, maxtries_per_branch=40000, 
                            save_after_every_try=TRUE, savedir=getwd(), seedval=12345, wait_before_save=0.01)

    RES_clado_events_tables = BSM_output$RES_clado_events_tables
    RES_ana_events_tables = BSM_output$RES_ana_events_tables
    } else {
        load(file="RES_clado_events_tables.Rdata")
        load(file="RES_ana_events_tables.Rdata")
        BSM_output = NULL
    BSM_output$RES_clado_events_tables = RES_clado_events_tables
    BSM_output$RES_ana_events_tables = RES_ana_events_tables
    } 

clado_events_tables = BSM_output$RES_clado_events_tables
ana_events_tables = BSM_output$RES_ana_events_tables
# head(clado_events_tables[[1]])
# head(ana_events_tables[[1]])
# length(clado_events_tables)
# length(ana_events_tables)

#绘图设置
include_null_range = FALSE
areanames = names(tipranges@df)
areas = areanames
max_range_size = 5

states_list_0based = rcpp_areas_list_to_states_list(areas=areas, maxareas=max_range_size, 
                                                    include_null_range=include_null_range)

########################
TF = rep(TRUE, 31)
TF[7] = FALSE	#AC
TF[8] = FALSE	#AD
TF[9] = FALSE	#AE
TF[11] = FALSE	#BD
TF[17] = FALSE	#ABD
TF[19] = FALSE	#ACD
TF[20] = FALSE	#ACE
TF[21] = FALSE	#ADE
TF[29] = FALSE	#ACDE
states_list_0based = states_list_0based[TF]
########################

colors_list_for_states = get_colors_for_states_list_0based(areanames=areanames, states_list_0based=states_list_0based, 
                                                            max_range_size=max_range_size, plot_null_range=TRUE)

colors_list_for_states[colors_list_for_states == "#FFFFFF"] = "#FFF5EE"


scriptdir = np(system.file("extdata/a_scripts", package="BioGeoBEARS"))
stratified = FALSE
clado_events_table = clado_events_tables[[1]]
ana_events_table = ana_events_tables[[1]]

#绘制一个结果
pdffn = paste0(model_name, "_single_stochastic_map_n1.pdf")
pdf(file=pdffn, width=6, height=6)
master_table_cladogenetic_events = clado_events_tables[[1]]
resmod = stochastic_map_states_into_res(res=res, master_table_cladogenetic_events=master_table_cladogenetic_events, 
                                        stratified=stratified)

plot_BioGeoBEARS_results(results_object=resmod, analysis_titletxt="Stochastic map", addl_params=list("j"), 
                        label.offset=0.5, plotwhat="text", cornercoords_loc=scriptdir, root.edge=TRUE, 
                        colors_list_for_states=colors_list_for_states, skiptree=FALSE, show.tip.label=TRUE)

paint_stochastic_map_branches(res=resmod, master_table_cladogenetic_events=master_table_cladogenetic_events, 
                                colors_list_for_states=colors_list_for_states, lwd=5, lty=par("lty"), 
                                root.edge=TRUE, stratified=stratified)

plot_BioGeoBEARS_results(results_object=resmod, analysis_titletxt="Stochastic map", addl_params=list("j"), 
                        plotwhat="text", cornercoords_loc=scriptdir, root.edge=TRUE, 
                        colors_list_for_states=colors_list_for_states, skiptree=TRUE, show.tip.label=TRUE)

dev.off()


#绘制所有100个随机映射的结果
pdffn = paste0(model_name, "_", length(clado_events_tables), "BSMs_v1.pdf")

pdf(file=pdffn, width=8, height=10)
nummaps_goal = 100
for (i in 1:nummaps_goal)
    {
        clado_events_table = clado_events_tables[[i]]
        analysis_titletxt = paste0(model_name, " - Stochastic Map #", i, "/", nummaps_goal)
        plot_BSM(results_object=res, clado_events_table=clado_events_table, stratified=stratified,
                analysis_titletxt=analysis_titletxt, addl_params=list("j"), label.offset=0.5, 
                plotwhat="text", cornercoords_loc=scriptdir, root.edge=TRUE, 
                colors_list_for_states=colors_list_for_states, show.tip.label=TRUE, include_null_range=include_null_range)
    }

dev.off()


#随机映射结果汇总表
# length(clado_events_tables)
# length(ana_events_tables)

# head(clado_events_tables[[1]][,-20])
# tail(clado_events_tables[[1]][,-20])

# head(ana_events_tables[[1]])
# tail(ana_events_tables[[1]])

areanames <- names(tipranges@df)
actual_names <- areanames
actual_names

# Get the dmat and times (if any)
dmat_times = get_dmat_times_from_res(res=res, numstates=NULL)
dmat_times

# Extract BSM output
clado_events_tables <- BSM_output$RES_clado_events_tables
ana_events_tables <- BSM_output$RES_ana_events_tables

BSMs_w_sourceAreas = simulate_source_areas_ana_clado(res, clado_events_tables, ana_events_tables, areanames)
clado_events_tables = BSMs_w_sourceAreas$clado_events_tables
ana_events_tables = BSMs_w_sourceAreas$ana_events_tables

# Count all anagenetic and cladogenetic events
# NOTE: THE DATA HERE ARE VEY USEFUL TO HISTOGRAMS!!（适合绘制直方图）
counts_list = count_ana_clado_events(clado_events_tables, ana_events_tables, areanames, actual_names)

summary_counts_BSMs = counts_list$summary_counts_BSMs
print(conditional_format_table(summary_counts_BSMs))
hist_event_counts(counts_list, pdffn=paste0(model_name, "_histograms_of_event_counts.pdf"))


# Print counts to files
tmpnames = names(counts_list)
cat("\n\nWriting tables* of counts to tab-delimited text files:\n(* = Tables have dimension=2 (rows and columns). Cubes (dimension 3) and lists (dimension 1) will not be printed to text files.) \n\n")
for (i in 1:length(tmpnames))
    {
    cmdtxt = paste0("item = counts_list$", tmpnames[i])
    eval(parse(text=cmdtxt))

    # Skip cubes
    if (length(dim(item)) != 2)
        {
        next()
        }

    outfn = paste0(tmpnames[i], ".txt")
    if (length(item) == 0)
        {
        cat(outfn, " -- NOT written, *NO* events recorded of this type", sep="")
        cat("\n")
        } else {
        cat(outfn)
        cat("\n")
        write.table(conditional_format_table(item), file=outfn, quote=FALSE, sep="\t", col.names=TRUE, row.names=TRUE)
        } # END if (length(item) == 0)
    } # END for (i in 1:length(tmpnames))
cat("...done.\n")

#检查BSM的结果是否符合之前跑模型算的结果（For 95% CIs on BSM counts）
library(MultinomialCI)
check_ML_vs_BSM(res, clado_events_tables, model_name, tr=NULL, plot_each_node=FALSE, linreg_plot=TRUE, MultinomialCI=TRUE)

# Extract extra info from tables
# Get data on type of cladogenetic event for each node,
# for each of 100 BSM realizations, and plot on tree
# using piecharts
#cite：Vasconcellos, M. M., Colli, G. R., & Cannatella, D. C. (2020). Paleotemperatures and recurrent habitat shifts drive diversification of treefrogs across distinct biodiversity hotspots in sub‐Amazonian South America. Journal of Biogeography, 48(2), 305-320. https://doi.org/10.1111/jbi.13997 


myData = dplyr::as_tibble(matrix(NA, ncol = 36, nrow = 100))
for (i in 1:100) {
  for (j in 1:36) {
    colnames(myData)[j] <- paste0("node", j+37)
    myData[i, j] <- clado_events_tables[[i]]$clado_event_type[j+37]
  }
}

myTidyData = pivot_longer(myData, everything(), names_to = "node", values_to = "rangeshift")
# make a two-way table to use as source for piechart data on tree
myTable = table(myTidyData$node, myTidyData$rangeshift)
myTable = as.matrix(myTable)
# calculate proportions from raw numbers
yTable = myTable/100
tr = tr


write.csv(myTable, "myTable.csv")
myTable_df = read.csv("myTable.csv")
myTable_df$s_y_z <- paste(myTable_df$subset..s., myTable_df$sympatry..y., myTable_df$vicariance..v., sep = '/')

# Set colors for piecharts and subtitle of plot
if (model_name == "DIVALIKEj")  {
  plot_subtitle <-  "red=jump, white=subset, gray=sympatry, green=vicariance"
  myColors <- c("red", "white", "gray", "green")
}  else {   # DIVALIKE
  plot_subtitle <-  "white=subset, gray=sympatry, green=vicariance"
  myColors <- c("gray", "green") #subset = 0
}

pdffn = paste0(model_name, "_Cladogenetic_Events.pdf")
pdf(file=pdffn, width=8.8, height=10)
plot(tr, sub = plot_subtitle)
title(paste0(model_name, ": Prob of types of cladogenetic events"))
axisPhylo()
nodelabels(pie = myTable, piecol = myColors, cex = 0.7)
dev.off()

plot_subtitle <- "subset/sympatry/vicariance"

pdffn = paste0(model_name, "_Cladogenetic_Events_df.pdf")
pdf(file=pdffn, width=8.8, height=10)
plot(tr, sub = plot_subtitle)
title(paste0(model_name, ": Prob of types of cladogenetic events"))
axisPhylo()
nodelabels(myTable_df$s_y_z, adj = 0.5, cex = 0.7)


dev.off()

### END ###
