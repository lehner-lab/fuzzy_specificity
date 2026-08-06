################################################################################################
#Source code for Figure 4-5 (+ related supplementary material) from 
#"A complete map of specificity encoding enables reprogramming of a protein interaction"
#updated Aug. 2026
#Zarin, T, Hidalgo-Carcedo, C. and Lehner, B. bioRxiv doi: 10.1101/2024.04.25.591103 
################################################################################################
#please download required data (Zenodo link) + see instructions/required packages at 
#https://github.com/lehner-lab/fuzzy_specificity/
################################################################################################
#remember to set directory 
#e.g. setwd("dir_containing_fuzzy_specificity_code_dir_AND_fuzzy_specificity_data_dir")
################################################################################################
setwd("C:/Users/tzarin/OneDrive - CRG - Centre de Regulacio Genomica/2026-08-04-data_code_submission/")
source("./fuzzy_specificity_code/source_functions/basic_functions_fuzzy_specificity_TZ.R")
pdz_trans_lib <- read.delim("./fuzzy_specificity_data/pdz3b1b2_norm_for_mochi.tsv")
#pdz repro and other libs
pdz_repro_cript_repro <- "./fuzzy_specificity_data/reprogramming_data/pdz_repro_jul29_stage_4_5_fitness_replicates.RData"
load(pdz_repro_cript_repro)
pdz_repro_cript_repro_vars <- all_variants
pdz_repro_cript_repro_vars_wsyn <- rbind(all_variants, synonymous[-which(synonymous$WT==T)])
rm(all_variants)
#designed_library_df -- this is the dataframe of designed library sequences
designed_seqs_repro_lib <- read.delim("./fuzzy_specificity_data/reprogramming_data/pdz_cript_repro_variant_file.txt")
designed_seqs_repro_lib_translated <- unlist(lapply(designed_seqs_repro_lib$barcode,FUN=function(x){c2s(seqinr::translate(s2c(x)))}))
designed_seqs_repro_lib_compared_w_wt <- lapply(designed_seqs_repro_lib_translated,FUN=function(x){list.string.diff(x,pdz_repro_cript_repro_vars$aa_seq[which(pdz_repro_cript_repro_vars$WT==T)])})
designed_seqs_repro_lib_compared_w_wt_aaham <- unlist(lapply(designed_seqs_repro_lib_compared_w_wt, FUN=function(x){nrow(x)}))
#add appropriate aa plus minus the seqs since mutations start at N326 and end at L379, add back in the WT N and C terminus of PDZ  
beg_of_pdz_repro <- "GEEDIPREPRRIVIHRGSTGLGF"
end_of_pdz_repro <- "KNAGQTVTIIAQYKPEEYSRFEA"
pdz_repro_vars_adjusted_seq <- unlist(lapply(pdz_repro_cript_repro_vars_wsyn$aa_seq, FUN=function(x){paste(beg_of_pdz_repro,str_sub(x,1,54),end_of_pdz_repro,str_sub(x,55,62),sep="")}))
get_just_pdz_seq_from_repro <- function(x){paste(beg_of_pdz_repro, str_sub(x,1,54),end_of_pdz_repro,sep="")}
#now put back into the relevant dfs#########################
pdz_repro_df <- pdz_repro_cript_repro_vars_wsyn
pdz_repro_df$aa_seq <- pdz_repro_vars_adjusted_seq
################################################################
#compare in fitness space to previous trans data set (shared variants)
matched_pdz_trans_repro_libs <- match_and_plot_fitness(pdz_repro_df, pdz_trans_lib, "density_plot")
#############################################################################
#replicate correlations
pdz_repro_cript_repro_vars_df <- as.data.frame(pdz_repro_cript_repro_vars)
fitcorr_plot_pdz_repro_cript_repro <- get_fitness_corr_matrix(pdz_repro_cript_repro_vars_df)
repcounts_plot_pdz_repro_cript_repro <- get_rep_corr_matrix(pdz_repro_cript_repro_vars_df)
repro_fitcorr_mat <- ggpairs(pdz_repro_cript_repro_vars_df[,grep("fitness[0-9]",colnames(pdz_repro_cript_repro_vars_df))],
                             lower = list(continuous = "hexbin", combo = "facethist", discrete = "facetbar", na =  "na"))+theme_bw()
#pdf()
repro_fitcorr_mat
#dev.off()
#####################################
#programmed positions
df_of_positives_muts <- data.frame(Var1=c("V328R","V328R","E331N","S339D","S339D","H372G","H372G","H372G","H372G","N326R","N326R","N326R","N326R","N326R","N326R","L379G","L379G","L379G"), 
                                   Var2=c("Y-5D", "Y-5E","K-4E","Q-3K","Q-3R","T-2F","T-2W","T-2Y","T-2R","S-1D","S-1W","S-1L","S-1M","S-1I","S-1N","V0I","V0L","V0M"))
df_of_positives_muts_collapsed <- apply(df_of_positives_muts,1,FUN=function(x){paste(x,collapse = "_")})
#############################################
#find the mutational diffs for eg the 12muts:
wt_aa_seq <- pdz_repro_cript_repro_vars$aa_seq[which(pdz_repro_df$WT==T)]
mut_diffs_vs_all <- lapply(pdz_repro_cript_repro_vars$aa_seq, list.string.diff, wt_aa_seq)
#instead of using just aaham, want to look at the number of muts in pdz and the number of muts in cript separately
#number of pdz vs cript mutations
pdz_muts_per_var <- lapply(mut_diffs_vs_all, FUN=function(x){length(which(1:54 %in% x$position))})
cript_muts_per_var <- lapply(mut_diffs_vs_all, FUN=function(x){length(which(55:62 %in% x$position))})
repro_variant_df <- cbind(pdz_repro_cript_repro_vars, unlist(pdz_muts_per_var), unlist(cript_muts_per_var))
colnames(repro_variant_df)[c(ncol(repro_variant_df)-1, ncol(repro_variant_df))] <- c("num_pdz_muts", "num_cript_muts")
pdz_mut_per_var_real_prot_positions <- lapply(mut_diffs_vs_all, FUN=function(x){
  pdz_positions <- which(x$position %in% 1:54)
  cript_positions <- which(x$position %in% 55:62)
  prot_coord <- rep(0,nrow(x))
  df_with_prot_coord <- cbind(x,prot_coord)
  if(length(pdz_positions)>0){
    df_with_prot_coord$prot_coord[pdz_positions] <- x$position[pdz_positions]+325
  }else{}
  if(length(cript_positions)>0){
    df_with_prot_coord$prot_coord[cript_positions] <- x$position[cript_positions]-62
  }else{}
  return(df_with_prot_coord)
})
#separate programmed stop codons in pdz vs. cript since they have different effects 
repro_variant_df$stop_cript_pdz <- rep("none",nrow(repro_variant_df))
repro_variant_df$stop_cript_pdz[which(str_locate(repro_variant_df$aa_seq, "\\*")[,1]==1)] <- "pdz"
repro_variant_df$stop_cript_pdz[which(str_locate(repro_variant_df$aa_seq, "\\*")[,1]==57)] <- "cript"


###################################################################################
#dead vs alive threshold-based; add into main df
#want to check predictions
mean_stops <- mean(repro_variant_df$fitness[which(repro_variant_df$STOP==T)])
dead_var_cutoff <- mean_stops+2*sd(repro_variant_df$fitness[which(repro_variant_df$STOP==T)])
#alive vs dead
repro_variant_df$alive_or_not <- rep(0, nrow(repro_variant_df))
repro_variant_df$alive_or_not[(which(repro_variant_df$fitness>dead_var_cutoff))] <- 1

#####################################
wt_cript_muts <- repro_variant_df[which(repro_variant_df$num_cript_muts==0),]
all_cript_seqs <- unlist(lapply(repro_variant_df$aa_seq, FUN=function(x){substr(x,55,62)}))
all_pdz_seqs <- unlist(lapply(repro_variant_df$aa_seq, FUN=function(x){get_pdz_reprogrammed_positions_reprodata(x)}))
#aaham vs fitness and other plots
#general aaham vs fitness plot
aaham_fitness_all_densplot <- make_gg_density_with_aa_ham(repro_variant_df, "fitness","Nham_aa")
#make density plot with stops
density_plot_with_stops_aaham <- make_gg_density_with_aa_ham_wstop(repro_variant_df,repro_variant_df,"fitness","Nham_aa","plot")

###plot the number of variants in each nham_aa group (N=): designed, and in the actual library
aaham_numbers_designed_vs_recovered <- make_aaham_plot_multibar(repro_variant_df[-which(repro_variant_df$Nham_aa==0),],designed_seqs_repro_lib_compared_w_wt_aaham[-which(designed_seqs_repro_lib_compared_w_wt_aaham==0)])
plot_grid_aaham <- plot_grid(density_plot_with_stops_aaham+theme(legend.position = "none"),aaham_numbers_designed_vs_recovered+theme(legend.position = "none"),nrow=2, align = "hv", rel_heights = c(1.5,1))
#pdf()
plot_grid_aaham
#dev.off()


#thermodynamic modeling - 1st order model with no interactions between mutations
###################################################################################
#read in the mochi results first order interactions
data_path_mochi <- "./fuzzy_specificity_data/reprogramming_data/pdz_repro_v1_1intxn/task_1/predictions/predicted_phenotypes_all.txt"
mochi_pdz_cript_repro_merged <- combine_read_delim_heldout_pred(data_path_mochi)
mod_perf_pdzcript_repro <- make_gg_scatter_with_xy_line(mochi_pdz_cript_repro_merged$fitness, mochi_pdz_cript_repro_merged$predicted_phen, "observed pdz_merged", "predicted")
addtrait_pdzcript_repro <- make_gg_scatterplot(apply(mochi_pdz_cript_repro_merged[,49:58], 1, mean), mochi_pdz_cript_repro_merged$fitness, "additive trait pdz merged", "fitness")
###read in weights for first order model, compare to n/c first order weights 
pdz_repro_1st_order_weights <- "./fuzzy_specificity_data/reprogramming_data/pdz_repro_v1_1intxn/task_1/weights/weights_Folding.txt"
pdz_repro_merged_weights <- read.delim("./fuzzy_specificity_data/reprogramming_data/pdz_repro_v1_1intxn/task_1/weights/weights_Folding.txt")
pdz_repro_merged_weights_idchange <- pdz_repro_merged_weights
pdz_repro_merged_weights_idchange$id <- unlist(lapply(pdz_repro_merged_weights_idchange$id, change_mut_numbers, +325))
#read in the mochi energies
all_dgs_1storder <- pdz_repro_merged_weights_idchange[-which(pdz_repro_merged_weights_idchange$id=="WNAT"),]
sm_conf_dgs_1storder <- all_dgs_1storder[which(nchar(all_dgs_1storder$id)<6),]
single_mut_df_1storder <- data.frame(mean_kcal.mol=sm_conf_dgs_1storder$mean_kcal.mol, ci95_kcal.mol=sm_conf_dgs_1storder$ci95_kcal.mol)
single_mut_df_1storder$pos <- unlist(lapply(sm_conf_dgs_1storder$id, get_mut_pos))
single_mut_df_1storder$pdz_cript <- rep("pdz", nrow(single_mut_df_1storder))
single_mut_df_1storder$pdz_cript[which(single_mut_df_1storder$pos>379)] <- "cript"
single_mut_df_1storder$pos[which(single_mut_df_1storder$pdz_cript=="cript")] <- single_mut_df_1storder$pos[which(single_mut_df_1storder$pdz_cript=="cript")] - 387
single_mut_df_1storder$mut <- str_sub(sm_conf_dgs_1storder$id, -1,-1)
single_mut_df_1storder$mut <- factor(single_mut_df_1storder$mut, levels=new_order_aa)
pheat_sm_1storder_pdz <- ggplot(single_mut_df_1storder[which(single_mut_df_1storder$pdz_cript=="pdz"),],aes(x=pos,y=mut, fill=mean_kcal.mol))+
  geom_tile()+
  scale_fill_gradient2(low="orangered", mid="white", high="midnightblue", na.value = "darkgrey", midpoint=0, name="ddG")+
  theme(axis.text.x = element_text(size = 10,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 90),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  xlab("Position")+ylab("Mutation")+
  theme_bw()+theme(legend.key.width = unit(0.3,"cm"))
pheat_sm_1storder_cript <- ggplot(single_mut_df_1storder[which(single_mut_df_1storder$pdz_cript=="cript"),],aes(x=pos,y=mut, fill=mean_kcal.mol))+
  geom_tile()+
  scale_fill_gradient2(low="orangered", mid="white", high="midnightblue", na.value = "darkgrey", midpoint=0, name="ddG")+
  theme(axis.text.x = element_text(size = 10,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 90),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  xlab("Position")+ylab("Mutation")+
  theme_bw()+theme(legend.key.width = unit(0.3,"cm"))

#thermodynamic modeling - 2nd order model with interactions between mutations
#################################################
mochi_repro_order2 <- "./fuzzy_specificity_data/reprogramming_data/pdz_repro_v1_2intxn/task_1/predictions/predicted_phenotypes_all.txt"
mochi_repro_order2_merged <- combine_read_delim_heldout_pred(mochi_repro_order2)
mod_perf_pdzcript_repro_order2 <- make_gg_scatter_with_xy_line(mochi_repro_order2_merged$fitness, mochi_repro_order2_merged$predicted_phen, "observed pdz_merged", "predicted")
addtrait_pdzcript_order2 <- make_gg_scatterplot(apply(mochi_repro_order2_merged[,49:58], 1, mean), mochi_repro_order2_merged$fitness, "additive trait pdz merged", "fitness")
perf_summary_order1_order2_pdz_repro <- plot_grid(mod_perf_pdzcript_repro,mod_perf_pdzcript_repro_order2,addtrait_pdzcript_repro,addtrait_pdzcript_order2)
perf_summary_order2_pdz_repro <- plot_grid(mod_perf_pdzcript_repro_order2,addtrait_pdzcript_order2)

pdz_repro_merged_weights_order2 <- read.delim("./fuzzy_specificity_data/reprogramming_data/pdz_repro_v1_2intxn/task_1/weights/weights_Folding.txt")
#compare ddgs across the 2 datasets
matched_ddgs_1st_2ndorder_pdzrepro <- match_datasets_dgs(pdz_repro_merged_weights[-which(pdz_repro_merged_weights$id=="WT"),], 
                                                         pdz_repro_merged_weights_order2[-which(pdz_repro_merged_weights_order2$id=="WT"),])
ddgs_1st_2ndsorder_pdzrepro_plot <- make_scatterplot_errorbars(matched_ddgs_1st_2ndorder_pdzrepro,
                                                               xaxis = matched_ddgs_1st_2ndorder_pdzrepro$x_mean_kcal.mol,
                                                               yaxis = matched_ddgs_1st_2ndorder_pdzrepro$y_mean_kcal.mol,
                                                               lbl=matched_ddgs_1st_2ndorder_pdzrepro$lab,
                                                               error_x = matched_ddgs_1st_2ndorder_pdzrepro$x_95ci,
                                                               error_y = matched_ddgs_1st_2ndorder_pdzrepro$y_95ci, 
                                                               xname = "1st order model", yname="2nd order model")

#pdf()
perf_summary_order1_order2_pdz_repro
#dev.off()

#pdf()
perf_summary_order1_order2_pdz_repro
#dev.off()


#plot 1st order terms
###read in weights for first order model 
pdz_repro_merged_weights_order2_1mut <- pdz_repro_merged_weights_order2[which(nchar(pdz_repro_merged_weights_order2$id)<6 & 2<nchar(pdz_repro_merged_weights_order2$id)),]
pdz_repro_merged_weights_order2_1mut_idchange <- pdz_repro_merged_weights_order2_1mut
pdz_repro_merged_weights_order2_1mut_idchange$id <- unlist(lapply(pdz_repro_merged_weights_order2_1mut_idchange$id, change_mut_numbers, +325))
#read in the mochi energies
sm_conf_dgs_1storder_2ndordermodel <- pdz_repro_merged_weights_order2_1mut_idchange
single_mut_df_1storder_2ndordermodel <- data.frame(mean_kcal.mol=sm_conf_dgs_1storder_2ndordermodel$mean_kcal.mol, ci95_kcal.mol=sm_conf_dgs_1storder_2ndordermodel$ci95_kcal.mol)
single_mut_df_1storder_2ndordermodel$pos <- unlist(lapply(sm_conf_dgs_1storder_2ndordermodel$id, get_mut_pos))
single_mut_df_1storder_2ndordermodel$pdz_cript <- rep("pdz", nrow(single_mut_df_1storder_2ndordermodel))
single_mut_df_1storder_2ndordermodel$pdz_cript[which(single_mut_df_1storder_2ndordermodel$pos>379)] <- "cript"
single_mut_df_1storder_2ndordermodel$pos[which(single_mut_df_1storder_2ndordermodel$pdz_cript=="cript")] <- single_mut_df_1storder_2ndordermodel$pos[which(single_mut_df_1storder_2ndordermodel$pdz_cript=="cript")] - 387
single_mut_df_1storder_2ndordermodel$mut <- str_sub(sm_conf_dgs_1storder_2ndordermodel$id, -1,-1)
single_mut_df_1storder_2ndordermodel$mut <- factor(single_mut_df_1storder_2ndordermodel$mut, levels=new_order_aa)
pheat_sm_1storder_2ndordermodel_pdz <- ggplot(single_mut_df_1storder_2ndordermodel[which(single_mut_df_1storder_2ndordermodel$pdz_cript=="pdz"),],aes(x=pos,y=mut, fill=mean_kcal.mol))+
  geom_tile()+
  scale_fill_gradient2(low="orangered", mid="white", high="midnightblue", na.value = "darkgrey", midpoint=0, name="ddG")+
  theme(axis.text.x = element_text(size = 10,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 90),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  xlab("Position")+ylab("Mutation")+
  theme_bw()+theme(legend.key.width = unit(0.3,"cm"))
pheat_sm_1storder_2ndordermodel_cript <- ggplot(single_mut_df_1storder_2ndordermodel[which(single_mut_df_1storder_2ndordermodel$pdz_cript=="cript"),],aes(x=pos,y=mut, fill=mean_kcal.mol))+
  geom_tile()+
  scale_fill_gradient2(low="orangered", mid="white", high="midnightblue", na.value = "darkgrey", midpoint=0, name="ddG")+
  theme(axis.text.x = element_text(size = 10,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 90),
        panel.border = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+
  xlab("Position")+ylab("Mutation")+
  theme_bw()+theme(legend.key.width = unit(0.3,"cm"))


#2nd order terms
pdz_repro_merged_weights_order2_2mut <- pdz_repro_merged_weights_order2[which(nchar(pdz_repro_merged_weights_order2$id)>6),]
#change ids and get to heatmap
pdz_repro_merged_weights_order2_2mut$mut1 <- unlist(lapply(pdz_repro_merged_weights_order2_2mut$id_ref, FUN=function(x){strsplit(x, "_")[[1]][1]}))
pdz_repro_merged_weights_order2_2mut$mut2 <- unlist(lapply(pdz_repro_merged_weights_order2_2mut$id_ref, FUN=function(x){strsplit(x, "_")[[1]][2]}))
change_to_real_prot_coord_repro <- function(x){
  if(x<55){
    y <- x+325
  }else{
    y <- x-62}
  return(y)
}
type_of_intxn_pdz_cript <- function(x,y){
  if(x & y > 1){
    z <- "pdz_pdz"
  }else{if(x>1 & y<1){
    z <- "pdz_cript"}
    else{if(x<1 & y<1){
      z <- "cript_cript"}
      else{if(x<1 & y>1){
        z <- "cript_pdz"}
      }}}}
pdz_repro_merged_weights_order2_2mut$pos1_realprot <- unlist(lapply(unlist(lapply(pdz_repro_merged_weights_order2_2mut$mut1,get_mut_pos)), change_to_real_prot_coord_repro))
pdz_repro_merged_weights_order2_2mut$pos2_realprot <- unlist(lapply(unlist(lapply(pdz_repro_merged_weights_order2_2mut$mut2,get_mut_pos)), change_to_real_prot_coord_repro))
type_of_intx_vec <- NULL
for(i in 1:nrow(pdz_repro_merged_weights_order2_2mut)){
  type_of_intx_vec[[i]] <- type_of_intxn_pdz_cript(pdz_repro_merged_weights_order2_2mut$pos1_realprot[i], pdz_repro_merged_weights_order2_2mut$pos2_realprot[i])
}
pdz_repro_merged_weights_order2_2mut$type_intxn <- unlist(type_of_intx_vec)
####split up the interactions by type
pdz_pdz_intxns <- pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="pdz_pdz"),]
#change mut numbers by constant to match real prot coordinates
pdz_pdz_intxns$mut1_realprot <- unlist(lapply(pdz_pdz_intxns$mut1, change_mut_numbers, +325))
pdz_pdz_intxns$mut2_realprot<- unlist(lapply(pdz_pdz_intxns$mut2, change_mut_numbers, +325))
order_pdz_muts_1 <- pdz_pdz_intxns$mut1_realprot[order(unlist(lapply(pdz_pdz_intxns$mut1_realprot, get_mut_pos)), decreasing=F)]
order_pdz_muts_2 <- pdz_pdz_intxns$mut2_realprot[order(unlist(lapply(pdz_pdz_intxns$mut2_realprot, get_mut_pos)), decreasing=F)]
pdz_cript_intxns <- pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="pdz_cript"),]
#change mut numbers by constant to match real prot coordinates
pdz_cript_intxns$mut1_realprot <- unlist(lapply(pdz_cript_intxns$mut1, change_mut_numbers, +325))
pdz_cript_intxns$mut2_realprot <- unlist(lapply(pdz_cript_intxns$mut2, change_mut_numbers, -62))
order_cript_pdz_muts_1 <- pdz_cript_intxns$mut1_realprot[order(unlist(lapply(pdz_cript_intxns$mut1_realprot, get_mut_pos)), decreasing=F)]
order_cript_pdz_muts_2 <- pdz_cript_intxns$mut2_realprot[order(unlist(lapply(pdz_cript_intxns$mut2_realprot, FUN=function(x){-(get_mut_pos(x))})), decreasing=F)]
cript_cript_intxns <- pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="cript_cript"),]
#change mut numbers by constant to match real prot coordinates
cript_cript_intxns$mut1_realprot <- unlist(lapply(cript_cript_intxns$mut1, change_mut_numbers, -62))
cript_cript_intxns$mut2_realprot <- unlist(lapply(cript_cript_intxns$mut2, change_mut_numbers, -62))
order_cript_cript_muts_1 <- cript_cript_intxns$mut1_realprot[order(unlist(lapply(cript_cript_intxns$mut1_realprot, FUN=function(x){-(get_mut_pos(x))})), decreasing=F)]
order_cript_cript_muts_2 <- cript_cript_intxns$mut2_realprot[order(unlist(lapply(cript_cript_intxns$mut2_realprot, FUN=function(x){-(get_mut_pos(x))})), decreasing=F)]


pheat_pdz_intxns <- ggplot(pdz_pdz_intxns, aes(x=factor(mut1_realprot, levels=unique(order_pdz_muts_1)), y=factor(mut2_realprot, levels=unique(order_pdz_muts_2))))+
  geom_tile(aes(fill=mean_kcal.mol))+
  scale_fill_gradient2(low="orangered", mid="white", high="midnightblue", na.value="lightgrey", midpoint=0, name="dddG",limits=c(-0.32,0.32))+
  scale_x_discrete(name="Mutation 1")+
  scale_y_discrete(name="Mutation 2")+
  theme_bw()+
  theme(axis.text.x = element_text(size = 8,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 90),
        axis.text.y = element_text(size = 8,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 0),
        legend.key.width = unit(0.3,"cm"),
        panel.border = element_rect(colour="black",fill=NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

pheat_pdz_cript_intxns <- ggplot(pdz_cript_intxns, aes(x=factor(mut1_realprot, levels=unique(order_cript_pdz_muts_1)), y=factor(mut2_realprot, levels=unique(order_cript_pdz_muts_2))))+
  geom_tile(aes(fill=mean_kcal.mol))+
  scale_fill_gradient2(low="orangered", mid="white", high="midnightblue", na.value="lightgrey", midpoint=0, name="dddG",limits=c(-0.32,0.32))+
  scale_x_discrete(name="Mutation 1")+
  scale_y_discrete(name="Mutation 2")+
  theme_bw()+
  theme(axis.text.x = element_text(size = 8,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 90),
        axis.text.y = element_text(size = 8,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 0),
        legend.key.width = unit(0.3,"cm"),
        panel.border = element_rect(colour="black",fill=NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

pheat_cript_cript_intxns <- ggplot(cript_cript_intxns, aes(x=factor(mut1_realprot, levels=unique(order_cript_cript_muts_1)), y=factor(mut2_realprot, levels=unique(order_cript_cript_muts_2))))+
  geom_tile(aes(fill=mean_kcal.mol))+
  scale_fill_gradient2(low="orangered", mid="white", high="midnightblue", na.value="lightgrey", midpoint=0, name="dddG",limits=c(-0.32,0.32))+
  scale_x_discrete(name="Mutation 1")+
  scale_y_discrete(name="Mutation 2")+
  theme_bw()+
  theme(axis.text.x = element_text(size = 8,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 90),
        axis.text.y = element_text(size = 8,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 0),
        legend.key.width = unit(0.3,"cm"),
        panel.border = element_rect(colour="black",fill=NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())

#match the ddG pdz_cript with the residuals from the trans library
pdzcript_trans_data <- read.delim("./fuzzy_specificity_data/reprogramming_data/df_resids_without_apca_mochi_pdz3cript_trans.txt")
df_with_all_intxns <- rbind(pdz_pdz_intxns, pdz_cript_intxns, cript_cript_intxns)
pasted_muts <- NULL
pasted_muts_rev <- NULL
for(i in 1:nrow(df_with_all_intxns)){
  pasted_muts[[i]] <- paste(df_with_all_intxns$mut1_realprot[i], df_with_all_intxns$mut2_realprot[i], sep ="_")
  pasted_muts_rev[[i]] <- paste(df_with_all_intxns$mut2_realprot[i], df_with_all_intxns$mut1_realprot[i], sep ="_")
}
df_with_all_intxns$mut1_mut2 <- unlist(pasted_muts)
df_with_all_intxns$mut2_mut1 <- unlist(pasted_muts_rev)

match_dm_interactions <- function(x, y){
  x_matched_indices <- match(intersect(x$mut1_mut2_realprot_coord, y$mut1_mut2), x$mut1_mut2_realprot_coord)
  y_matched_indices <- match(intersect(x$mut1_mut2_realprot_coord, y$mut1_mut2), y$mut1_mut2)
  if(identical(x$mut1_mut2_realprot_coord[x_matched_indices],y$mut1_mut2[y_matched_indices])==T){
    df_x_y <- data.frame(xlab=x$mut1_mut2_realprot_coord[x_matched_indices],
                         x_zscore=x$zscore_dm[x_matched_indices], 
                         pos_epi=x$positive_epi[x_matched_indices],
                         resid=x$pdz3cript_resids.pdz3cript_double_mut_pos.[x_matched_indices],
                         fitness_over_wt=x$wt_pdz_mut_pdz_diff[x_matched_indices],
                         y_lab=y$mut1_mut2[y_matched_indices],
                         y_ddg=y$mean_kcal.mol[y_matched_indices])
    return(df_x_y)
  }else{print("x and y do not match, plz try again -- rmb first argument resid df, second argument ddg df")}
}

matched_interactions_residuals_vs_ddgs <- match_dm_interactions(pdzcript_trans_data,df_with_all_intxns)
scatter_resids_vs_repro <- make_gg_scatterplot_choose_cor(matched_interactions_residuals_vs_ddgs$resid, matched_interactions_residuals_vs_ddgs$y_ddg, xname = "residuals trans muts", yname="ddGs repro muts", cor_method = "pearson")
scatter_vswt_vs_repro <- make_gg_scatterplot_choose_cor(matched_interactions_residuals_vs_ddgs$fitness_over_wt, matched_interactions_residuals_vs_ddgs$y_ddg, xname = "fitness over wt trans muts", yname="ddGs repro muts", cor_method = "pearson")
scatter_resids_vs_wt <- make_gg_scatterplot_choose_cor(matched_interactions_residuals_vs_ddgs$resid, matched_interactions_residuals_vs_ddgs$fitness_over_wt, xname="residuals trans muts", yname="fitness over wt", cor_method="pearson")
#########################
residuals_with_pos_epi <- matched_interactions_residuals_vs_ddgs[which(matched_interactions_residuals_vs_ddgs$pos_epi==1),"y_lab"]
df_with_all_intxns$pos_epi_trans_data <- rep(0,nrow(df_with_all_intxns))
df_with_all_intxns$pos_epi_trans_data[which(df_with_all_intxns$mut1_mut2 %in% matched_interactions_residuals_vs_ddgs[which(matched_interactions_residuals_vs_ddgs$pos_epi==1),"y_lab"])] <- 1
pdz_cript_subset <- df_with_all_intxns[which(df_with_all_intxns$type_intxn=="pdz_cript"),]
#pheat_pdz_intxns_wsubset <- ggplot(pdz_cript_subset, aes(x=factor(mut1_realprot, levels=unique(order_cript_pdz_muts_1)), y=factor(mut2_realprot, levels=unique(order_cript_pdz_muts_2))))+
pheat_pdz_intxns_wsubset <- ggplot(pdz_cript_subset, aes(x=factor(mut1_realprot, levels=unique(df_of_positives_muts$Var1)), y=factor(mut2_realprot, levels=unique(order_cript_pdz_muts_2))))+
  geom_tile(aes(fill=mean_kcal.mol))+
  scale_fill_gradient2(low="orangered", mid="white", high="midnightblue", na.value="lightgrey", midpoint=0, name="dddG", limits=c(-0.1,0.1))+
  scale_x_discrete(name="Mutation 1")+
  scale_y_discrete(name="Mutation 2")+
  geom_tile(data=pdz_cript_subset[which(pdz_cript_subset$pos_epi_trans_data==1),],
            aes(x=mut1_realprot, y=mut2_realprot), color="black", fill="transparent", linewidth=0.1)+
  theme_bw()+
  theme(axis.text.x = element_text(size = 8,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 90),
        axis.text.y = element_text(size = 8,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 0),
        legend.key.width = unit(0.3,"cm"),
        panel.border = element_rect(colour="black",fill=NA),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())


################################################################################
#following from the above, want to highlight the subset that have matched residues:
matched_interactions_residuals_vs_ddgs$match_or_not <- matched_interactions_residuals_vs_ddgs$xlab
matched_interactions_residuals_vs_ddgs$match_or_not[which(is.na(match(matched_interactions_residuals_vs_ddgs$xlab, names(reprogrammed_vars_colour_vec))))] <- "non_matching"
scatter_dddG_resids_with_colors <- make_gg_scatterplot_choose_cor_withsubset(matched_interactions_residuals_vs_ddgs,
                                                                             matched_interactions_residuals_vs_ddgs$resid,
                                                                             matched_interactions_residuals_vs_ddgs$y_ddg,
                                                                             "Energetic coupling trans double mutants",
                                                                             "dddG reprogramming mutants", "pearson",
                                                                             matched_interactions_residuals_vs_ddgs$match_or_not,
                                                                             reprogrammed_vars_colour_vec)+theme(legend.position="none")

#put all together
perf_summary_order1_order2_pdz_repro_no_addtrait <- plot_grid(mod_perf_pdzcript_repro,mod_perf_pdzcript_repro_order2,nrow=2)
dddg_summary <- plot_grid(pheat_pdz_intxns_wsubset,scatter_dddG_resids_with_colors,nrow=2)

#pdf()
perf_summary_order1_order2_pdz_repro_no_addtrait
#dev.off()
#pdf()
pheat_pdz_intxns_wsubset
#dev.off()
#pdf()
scatter_dddG_resids_with_colors
#dev.off()
#pdf()
perf_summary_order2_pdz_repro
#dev.off()

###############################################################################
#re-run second order model but only considering pdz-cript interactions (between each other)
names_of_ids_included_2nd_order_repro_rerun_pdzcript <- c("Folding", "WT", pdz_repro_merged_weights_order2_1mut$id, pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="pdz_cript"),]$id)
#writeLines()
##do the same for pdz-pdz and cript-cript
#re-run second order model but only considering pdz-cript interactions (between each other)
names_of_ids_included_2nd_order_repro_rerun_pdzpdz <- c("Folding", "WT", pdz_repro_merged_weights_order2_1mut$id, pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="pdz_pdz"),]$id)
#writeLines()
#also only on cript-cript interactions
names_of_ids_included_2nd_order_repro_rerun_criptcript <- c("Folding", "WT", pdz_repro_merged_weights_order2_1mut$id, pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="cript_cript"),]$id)
#writeLines()
####################
#which coefficients to include in 2nd order model
names_of_ids_included_2nd_order_repro_rerun_pdzcript_pdzpdz <- c("Folding", "WT", pdz_repro_merged_weights_order2_1mut$id, pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="pdz_cript"),]$id,
                                                                 pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="pdz_pdz"),]$id)
names_of_ids_included_2nd_order_repro_rerun_pdzcript_criptcript <- c("Folding", "WT", pdz_repro_merged_weights_order2_1mut$id, pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="pdz_cript"),]$id,
                                                                     pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="cript_cript"),]$id)
names_of_ids_included_2nd_order_repro_rerun_pdzpdz_criptcript <- c("Folding", "WT", pdz_repro_merged_weights_order2_1mut$id, pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="cript_cript"),]$id,
                                                                   pdz_repro_merged_weights_order2_2mut[which(pdz_repro_merged_weights_order2_2mut$type_intxn=="pdz_pdz"),]$id)

#results of leaving out coefficients from model
###############################################################################
###check results here

pdzcript_repro_order2 <- "./fuzzy_specificity_data/reprogramming_data/pdz_repro_v1_2intxn/task_1/predictions/predicted_phenotypes_all.txt"
pdzcript_repro_weights_order2 <- "./fuzzy_specificity_data/reprogramming_data/pdz_repro_v1_2intxn/task_1/weights/weights_Folding.txt"

#combinations
pdzcript_repro_order2_pdzcript_criptcript <- "./fuzzy_specificity_data/reprogramming_data/pdzrepro_pdzcript_criptcript/task_1/predictions/predicted_phenotypes_all.txt"
pdzcript_repro_weights_order2_pdzcript_criptcript <- "./fuzzy_specificity_data/reprogramming_data/pdzrepro_pdzcript_criptcript/task_1/weights/weights_Folding.txt"

pdzcript_repro_order2_pdzcript_pdzpdz <- "./fuzzy_specificity_data/reprogramming_data/pdzrepro_pdzcript_pdzpdz/task_1/predictions/predicted_phenotypes_all.txt"
pdzcript_repro_weights_order2_pdzcript_pdzpdz <- "./fuzzy_specificity_data/reprogramming_data/pdzrepro_pdzcript_pdzpdz/task_1/weights/weights_Folding.txt"

pdzcript_repro_order2_pdzpdz_criptcript <- "./fuzzy_specificity_data/reprogramming_data/pdzrepro_pdzpdz_criptcript/task_1/predictions/predicted_phenotypes_all.txt"
pdzcript_repro_weights_order2_pdzpdz_criptcript <- "./fuzzy_specificity_data/reprogramming_data/pdzrepro_pdzpdz_criptcript/task_1/weights/weights_Folding.txt"


summarize_mochi_results <- function(mochi_performance_file,mochi_weights_file,name_model_order,file_to_compare_weights,name_x,name_y){
  mochi_performance_merged <- combine_read_delim_heldout_pred(mochi_performance_file)
  mod_perf_plot <- make_gg_scatter_with_xy_line(mochi_performance_merged$fitness, mochi_performance_merged$predicted_phen, "observed", "predicted")
  addtrait_plot <- make_gg_scatterplot(apply(mochi_performance_merged[,49:58], 1, mean), mochi_performance_merged$fitness, "additive trait", "fitness")
  weights_file <- read.delim(mochi_weights_file)
  matched_ddgs_df <- match_datasets_dgs(weights_file[-which(weights_file$id=="WT"),], file_to_compare_weights[-which(file_to_compare_weights$id=="WT"),])
  matched_ddgs_plot <- make_scatterplot_errorbars(matched_ddgs_df,
                                                  xaxis = matched_ddgs_df$x_mean_kcal.mol,
                                                  yaxis = matched_ddgs_df$y_mean_kcal.mol,
                                                  lbl=matched_ddgs_df$lab,
                                                  error_x = matched_ddgs_df$x_95ci,
                                                  error_y = matched_ddgs_df$y_95ci, 
                                                  xname = name_x, yname=name_y)
  plot_grid(mod_perf_plot,addtrait_plot,matched_ddgs_plot,nrow=3, labels = c(name_model_order,"",""), label_y = -1)
}

pdzcript_plots_2ndorder <- summarize_mochi_results(pdzcript_repro_order2,pdzcript_repro_weights_order2,"pdzcript repro 2nd order",pdz_repro_merged_weights,"2nd order", "1st order")
#combinations
pdzcript_plots_2ndorder_pdzcript_criptcript <- summarize_mochi_results(pdzcript_repro_order2_pdzcript_criptcript,pdzcript_repro_weights_order2_pdzcript_criptcript,"pdzcript repro 2nd order pdz-pdz intxns", pdz_repro_merged_weights_order2,"2nd order pdz-cript + cript-cript only","2nd order all intxns")
pdzcript_plots_2ndorder_pdzcript_pdzpdz <- summarize_mochi_results(pdzcript_repro_order2_pdzcript_pdzpdz,pdzcript_repro_weights_order2_pdzcript_pdzpdz,"pdzcript repro 2nd order pdz-pdz intxns", pdz_repro_merged_weights_order2,"2nd order pdz-cript + pdz-pdz only","2nd order all intxns")
pdzcript_plots_2ndorder_pdzpdz_criptcript <- summarize_mochi_results(pdzcript_repro_order2_pdzpdz_criptcript,pdzcript_repro_weights_order2_pdzpdz_criptcript,"pdzcript repro 2nd order pdz-pdz intxns", pdz_repro_merged_weights_order2,"2nd order pdz-pdz + cript-cript only","2nd order all intxns")

#get just the performance of the model for a barplot
get_corr_mochi_results <- function(mochi_performance_file, mochi_weights_file, name_model_order, coeff_or_perf){
  mochi_performance_merged <- combine_read_delim_heldout_pred(mochi_performance_file)
  mod_perf_corr <- round((cor(mochi_performance_merged$fitness, mochi_performance_merged$predicted_phen)^2), digits=3)
  weights_file <- read.delim(mochi_weights_file)
  num_coeff <- nrow(weights_file[-which(weights_file$id=="WT"),])
  if(coeff_or_perf=="coeff"){
    return(num_coeff)
  }else if(coeff_or_perf=="perf"){
    return(mod_perf_corr)
  }else{
    paste("coeff or perf, choose one")
  }
}

order1_perf <- get_corr_mochi_results(data_path_mochi,pdz_repro_1st_order_weights, "pdzcript repro 1st order", "perf")
order1_coeffs <- get_corr_mochi_results(data_path_mochi,pdz_repro_1st_order_weights, "pdzcript repro 1st order", "coeff")

order2_perf <- get_corr_mochi_results(pdzcript_repro_order2,pdzcript_repro_weights_order2,"pdzcript repro 2nd order","perf")
order2_coeffs <- get_corr_mochi_results(pdzcript_repro_order2,pdzcript_repro_weights_order2,"pdzcript repro 2nd order","coeff")

order2_pdzcript_nopdzpdz_perf <- get_corr_mochi_results(pdzcript_repro_order2_pdzcript_criptcript,pdzcript_repro_weights_order2_pdzcript_criptcript,"2nd order no pdz-pdz", "perf")
order2_pdzcript_nopdzpdz_coeffs <- get_corr_mochi_results(pdzcript_repro_order2_pdzcript_criptcript,pdzcript_repro_weights_order2_pdzcript_criptcript,"2nd order no pdz-pdz", "coeff")

order2_pdzcript_nocriptcript_perf <- get_corr_mochi_results(pdzcript_repro_order2_pdzcript_pdzpdz,pdzcript_repro_weights_order2_pdzcript_pdzpdz,"2nd order no cript-cript","perf")
order2_pdzcript_nocriptcript_coeffs <- get_corr_mochi_results(pdzcript_repro_order2_pdzcript_pdzpdz,pdzcript_repro_weights_order2_pdzcript_pdzpdz,"2nd order no cript-cript", "coeff")

order2_pdzcript_nopdzcript_perf <- get_corr_mochi_results(pdzcript_repro_order2_pdzpdz_criptcript,pdzcript_repro_weights_order2_pdzpdz_criptcript,"2nd order no pdz-cript","perf")
order2_pdzcript_nopdzcript_coeffs <- get_corr_mochi_results(pdzcript_repro_order2_pdzpdz_criptcript,pdzcript_repro_weights_order2_pdzpdz_criptcript,"2nd order no pdz-cript", "coeff")

df_barplot_performances_coeffs <- rbind(c("1st order (no intxns)", "2nd order no ligand-ligand intxns", "2nd order no domain-domain intxns", "2nd order no domain-ligand intxns", "2nd order (all intxns)"),
                                        c(order1_perf, order2_pdzcript_nocriptcript_perf, order2_pdzcript_nopdzpdz_perf, order2_pdzcript_nopdzcript_perf, order2_perf),
                                        c(order1_coeffs, order2_pdzcript_nocriptcript_coeffs, order2_pdzcript_nopdzpdz_coeffs, order2_pdzcript_nopdzcript_coeffs, order2_coeffs),
                                        c(nrow(read.delim(data_path_mochi)), nrow(read.delim(pdzcript_repro_order2_pdzcript_pdzpdz)), nrow(read.delim(pdzcript_repro_order2_pdzcript_criptcript)), nrow(read.delim(pdzcript_repro_order2_pdzpdz_criptcript)), nrow(read.delim(pdzcript_repro_order2))))

df_for_plotting_perf_coeffs <- data.frame(df_barplot_performances_coeffs[c(2:3),])
colnames(df_for_plotting_perf_coeffs) <- df_barplot_performances_coeffs[1,]
rownames(df_for_plotting_perf_coeffs) <- c("performance", "num_coeffs")
df_for_plotting_perf_coeffs_melted <- reshape2::melt(t(df_for_plotting_perf_coeffs))
df_for_plotting_perf_coeffs_melted$value <- as.numeric(df_for_plotting_perf_coeffs_melted$value)
model_performances_intxns <- ggplot(df_for_plotting_perf_coeffs_melted[which(df_for_plotting_perf_coeffs_melted$Var2=="performance"),], aes(x=Var1, y=value, fill=value))+
  geom_bar(position="dodge", stat="identity", colour="black")+
  scale_fill_viridis(option = "A")+
  scale_x_discrete(name=" ")+
  scale_y_continuous(name=bquote(R^2 ~ .(" ")))+
  coord_cartesian(ylim=c(0.6,0.85))+
  theme_bw()+
  theme(axis.text.x = element_text(size = 8,
                                   vjust = 0.5,
                                   hjust = 0.5,
                                   angle = 90),
        axis.text.y = element_text(size=8),
        legend.key.width = unit(0.3, "cm"),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())
#pdf()
model_performances_intxns
#dev.off()


###############################################################################
#quantify the number of "correctly paired" mutations (according to trans mut couplings/repro library design)
mut_diffs_expanded <- mut_diffs_vs_all
mut_diffs_expanded <- lapply(mut_diffs_expanded, FUN=function(x){
  x$position_real <- unlist(lapply(x$position,change_to_real_prot_coord_repro))
  x$mut_id <- paste(x$poly.seq.b,x$position_real,x$poly.seq.a,sep="")
  return(x)
})
#programmed positions
df_of_positives <- data.frame(Var1=c(328,331,339,372,326,379), Var2=c(-5,-4,-3,-2,-1,0))
df_of_positives_collapsed <- apply(df_of_positives,1,FUN=function(x){paste(x,collapse = "_")})
#go through and match with mut_diffs_expanded
number_of_matches_mut_diffs <- lapply(mut_diffs_expanded, FUN=function(x){
  ones_that_match <- match(apply(expand.grid(x$position_real, x$position_real),1, FUN=function(x){paste(x,collapse="_")}), df_of_positives_collapsed)
  return(length(which(!is.na(ones_that_match))))
})
repro_variant_df$num_matching_repro_muts <- unlist(number_of_matches_mut_diffs)
repro_variant_df$max_num_matches <- apply(repro_variant_df[,c("num_pdz_muts","num_cript_muts")],1,min)
repro_variant_df$fraction_matches <- repro_variant_df$num_matching_repro_muts/repro_variant_df$max_num_matches
repro_variant_df$fraction_matches <- round(repro_variant_df$fraction_matches,2)

#trying with specific mutations included
#go through and match with mut_diffs_expanded
number_of_matches_mut_diffs <- lapply(mut_diffs_expanded, FUN=function(x){
  ones_that_match <- match(apply(expand.grid(x$mut_id, x$mut_id),1, FUN=function(x){paste(x,collapse="_")}), df_of_positives_muts_collapsed)
  return(length(which(!is.na(ones_that_match))))
})
repro_variant_df$number_of_matches_spec_muts <- unlist(number_of_matches_mut_diffs)
id_of_matches_mut_diffs <- lapply(mut_diffs_expanded, FUN=function(x){
  expanded_grid_muts <- apply(expand.grid(x$mut_id, x$mut_id),1, FUN=function(x){paste(x,collapse="_")})
  ones_that_match <- expanded_grid_muts[which(expanded_grid_muts %in% df_of_positives_muts_collapsed)]
  return(ones_that_match)
})
specific_mut_found <- NULL
vars_with_specific_mut <- NULL
vplots_specific_mut <- NULL
for(i in df_of_positives_muts_collapsed){
  specific_mut_found[[i]] <- lapply(id_of_matches_mut_diffs,FUN=function(x){grep(i,x)})
  vars_with_specific_mut[[i]] <- which(unlist(lapply(specific_mut_found[[i]],length))>0)
  vplots_specific_mut[[i]] <-make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[vars_with_specific_mut[[i]],],repro_variant_df,"fitness","number_of_matches_spec_muts", "plot","not")
}
plots_each_matched_mut <- plot_grid(plotlist=vplots_specific_mut,labels = df_of_positives_muts_collapsed,label_size = 10,nrow=6)


#eg designed ligand across mutational orders/pdz mutation matches
top_design_mut <- "KNDERWWL"
vioplots_with_topdesign_mutation <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[grep(top_design_mut, all_cript_seqs),], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript"),],"fitness", "number_of_matches_spec_muts","plot","dots")
#pdf()
vioplots_with_topdesign_mutation
#dev.off()

##############################################################################################
#for the top designed ligand, look at the predicted vs. observed across orders of mutations:
top_designed_muts_cript <- which(all_cript_seqs==top_design_mut)
full_seq_top_designed_muts_cript <- repro_variant_df[top_designed_muts_cript,]
full_seq_top_designed_muts_cript <- full_seq_top_designed_muts_cript[-which(full_seq_top_designed_muts_cript$STOP==T),]
full_seq_top_designed_muts_cript_aa <- full_seq_top_designed_muts_cript$aa_seq
mochi_repro_order2_merged_top_design_muts_cript <- mochi_repro_order2_merged[match(full_seq_top_designed_muts_cript_aa,mochi_repro_order2_merged$aa_seq),]
full_seq_top_designed_muts_cript <- as.data.frame(full_seq_top_designed_muts_cript)
full_seq_top_designed_muts_cript$predicted_fit_2ndorder_model <- mochi_repro_order2_merged_top_design_muts_cript$mean
full_seq_top_designed_muts_cript$observed_fit_2ndorder_model <- mochi_repro_order2_merged_top_design_muts_cript$fitness
cript_scatter_observed_pred_top_designed_with_colors <- make_gg_scatterplot_choose_cor_withsubset(full_seq_top_designed_muts_cript,
                                                                                                  full_seq_top_designed_muts_cript$observed_fit_2ndorder_model,
                                                                                                  full_seq_top_designed_muts_cript$predicted_fit_2ndorder_model,
                                                                                                  "Observed fitness 2nd order model",
                                                                                                  "Predicted fitness 2nd order model", "pearson",
                                                                                                  full_seq_top_designed_muts_cript$num_pdz_muts,
                                                                                                  matching_pdz_cript_vars_colour_vec)

#do the same for the top designed PDZ (i.e. the 1 6-mutant PDZ):
top_design_pdz <- "RNDGRG"
top_designed_muts_pdz <- which(all_pdz_seqs==top_design_pdz)
full_seq_top_designed_muts_pdz <- repro_variant_df[top_designed_muts_pdz,]
full_seq_top_designed_muts_pdz <- full_seq_top_designed_muts_pdz[-which(full_seq_top_designed_muts_pdz$STOP==T),]
full_seq_top_designed_muts_pdz_aa <- full_seq_top_designed_muts_pdz$aa_seq
mochi_repro_order2_merged_top_design_muts_pdz <- mochi_repro_order2_merged[match(full_seq_top_designed_muts_pdz_aa,mochi_repro_order2_merged$aa_seq),]
full_seq_top_designed_muts_pdz <- as.data.frame(full_seq_top_designed_muts_pdz)
full_seq_top_designed_muts_pdz$predicted_fit_2ndorder_model <- mochi_repro_order2_merged_top_design_muts_pdz$mean
full_seq_top_designed_muts_pdz$observed_fit_2ndorder_model <- mochi_repro_order2_merged_top_design_muts_pdz$fitness
pdz_scatter_observed_pred_top_designed_with_colors <- make_gg_scatterplot_choose_cor_withsubset(full_seq_top_designed_muts_pdz,
                                                                                                full_seq_top_designed_muts_pdz$observed_fit_2ndorder_model,
                                                                                                full_seq_top_designed_muts_pdz$predicted_fit_2ndorder_model,
                                                                                                "Observed fitness 2nd order model",
                                                                                                "Predicted fitness 2nd order model", "pearson",
                                                                                                full_seq_top_designed_muts_pdz$num_cript_muts,
                                                                                                matching_pdz_cript_vars_colour_vec)
split_df_top_designed_muts_pdz <- split.data.frame(full_seq_top_designed_muts_pdz,full_seq_top_designed_muts_pdz$num_cript_muts)
scatterplots_df_top_designed_muts_pdz <- lapply(split_df_top_designed_muts_pdz, FUN=function(x){make_gg_scatter_with_xy_line(x$observed_fit_2ndorder_model,
                                                                                                                             x$predicted_fit_2ndorder_model,
                                                                                                                             "Observed fitness 2nd order model",
                                                                                                                             "Predicted fitness 2nd order model")})


summary_design_across_orders <- plot_grid(pdz_scatter_observed_pred_top_designed_with_colors+theme(legend.position = "none"),cript_scatter_observed_pred_top_designed_with_colors,nrow=1)
#pdf()
summary_design_across_orders
#dev.off()

no_neg_intxns_design <- "KN[DE]E[KR][YWF][WNMIDL][MIL]"
design_no_negintxn_mut <- "KN[DE]E[KR][YWF]W[MIL]"
design_negintxn_mut <- "KN[DE]E[KR]R[NMIDL][MIL]"
any_design_mut <- "KN[DE]E[KR][RYWF][WNMIDL][MIL]"
wt_pdz_pos_mut <- "VESHNL"
#plot distributions
vioplots_with_neg_epi_mutations_all_designed <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[grep(design_negintxn_mut, all_cript_seqs),], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript")],"fitness", "number_of_matches_spec_muts","plot","not")
vioplots_with_no_neg_epi_mutations_all_designed <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[grep(design_no_negintxn_mut, all_cript_seqs),], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript")],"fitness", "number_of_matches_spec_muts","plot","not")
vioplots_with_any_designed_mutations_all_designed <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[grep(any_design_mut, all_cript_seqs),], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript")],"fitness", "number_of_matches_spec_muts","plot","not")
#df underlying violin plot for statistical tests
vioplots_with_neg_epi_mutations_all_designed_df <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[grep(design_negintxn_mut, all_cript_seqs),], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript")],"fitness", "number_of_matches_spec_muts","df_tab","not")
vioplots_with_no_neg_epi_mutations_all_designed_df <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[grep(design_no_negintxn_mut, all_cript_seqs),], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript")],"fitness", "number_of_matches_spec_muts","df_tab","not")
vioplots_with_any_designed_mutations_all_designed_df <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[grep(any_design_mut, all_cript_seqs),], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript")],"fitness", "number_of_matches_spec_muts","df_tab","not")

# WT is VESHNL
# 6MUT is RNDGRG
any_design_mut <- "KN[DE]E[KR][RYWF][WNMIDL][MIL]"
pdz_seqs_non_neg_epi <- grep("V.D.R.", all_pdz_seqs)
pdz_seqs_yes_neg_epi <- grep("R.D.R.", all_pdz_seqs)
cript_seq_non_neg_epi <- grep(".....[YWF]W.",all_cript_seqs)
cript_seq_neg_epi <- grep("....RW.",all_cript_seqs)

#designed mut with no neg epistasis pdz muts and no neg epistasis cript-cript intxns, up to 5 mutants
#non-neg_epi together
pdz_seqs_non_neg_epi_designed <- grep("V.....", all_pdz_seqs)
cript_seqs_non_neg_epi_designed <- grep(".....[YWF]W.", all_cript_seqs)
pdz_cript_non_neg_epi_designed <- intersect(pdz_seqs_non_neg_epi_designed,cript_seqs_non_neg_epi_designed)
#neg_epi together
pdz_seqs_neg_epi_designed <- grep("R.....", all_pdz_seqs)
cript_seqs_neg_epi_designed <- grep(".....RW.", all_cript_seqs)
pdz_cript_neg_epi_designed <- intersect(pdz_seqs_neg_epi_designed,cript_seqs_neg_epi_designed)

no_neg_epi_both <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[pdz_cript_non_neg_epi_designed,], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript"),],"fitness", "number_of_matches_spec_muts","plot","not")+geom_hline(yintercept=0,linetype="dashed",col="darkgrey")
neg_epi_both <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[pdz_cript_neg_epi_designed,], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript"),],"fitness", "number_of_matches_spec_muts","plot","not")+geom_hline(yintercept=0,linetype="dashed",col="darkgrey")

v328_wt <- grep("V.S.N.", all_pdz_seqs)
v328r_wt <- grep("R.S.N.", all_pdz_seqs)
v328_mut <- grep("V.D.R.",all_pdz_seqs)
v328r_mut <- grep("R.D.R.",all_pdz_seqs)

no_neg_epi_domain <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[v328_mut,], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript"),],"fitness", "number_of_matches_spec_muts","plot","not")+geom_hline(yintercept=0,linetype="dashed",col="darkgrey")
neg_epi_domain <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[v328r_mut,], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript"),],"fitness", "number_of_matches_spec_muts","plot","not")+geom_hline(yintercept=0,linetype="dashed",col="darkgrey")


make_ggseq_general_pdz <- function(x,y){
  ggseqlogo(x, col_scheme=zappo_col_scheme)+theme(legend.position = "none")+scale_x_continuous(breaks=1:6, labels=c("V328", "E331", "S339", "H372", "N326", "L379"))+ggtitle(as.character(y))
}


no_neg_epi_domain_pwm_notitle <- ggseqlogo(all_pdz_seqs[v328_mut], col_scheme=zappo_col_scheme)+theme(legend.position = "none")+scale_x_continuous(breaks=1:6, labels=c("V328", "E331", "S339", "H372", "N326", "L379"))+theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
neg_epi_domain_pwm_notitle <- ggseqlogo(all_pdz_seqs[v328r_mut], col_scheme=zappo_col_scheme)+theme(legend.position = "none")+scale_x_continuous(breaks=1:6, labels=c("V328", "E331", "S339", "H372", "N326", "L379"))+theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

#########################################################################################

t2_wt <- grep(".....TS.", all_cript_seqs)
t2r_wt <- grep(".....RS.", all_cript_seqs)
t2_s1w <- grep(".....TW.",all_cript_seqs)
t2r_s1w <- grep(".....RW.",all_cript_seqs)

make_ggseq_general_cript <- function(x,y){
  ggseqlogo(x, col_scheme=zappo_col_scheme)+theme(legend.position = "none")+scale_x_continuous(breaks=1:8, labels=order_cript)+ggtitle(as.character(y))
}
make_ggseq_general_cript_notitle <- function(x){
  ggseqlogo(x, col_scheme=zappo_col_scheme)+theme(legend.position = "none")+scale_x_continuous(breaks=1:8, labels=order_cript)
}

#plot violins with and without the regex for negative intxns:

any_design_vplot <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[grep(any_design_mut,all_cript_seqs),], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript"),],"fitness", "number_of_matches_spec_muts","plot","not")+geom_hline(yintercept=0,linetype="dashed",col="darkgrey")+scale_y_continuous(limits=c(-3,1))
no_t2r_s1w <- "KN[DE]E[KR][YWF]W[MIL]"
no_neg_intxn_vplot <- make_gg_violin_with_aa_ham_wstop_sampsize_dots_flipped(repro_variant_df[grep(no_t2r_s1w,all_cript_seqs),], repro_variant_df[which(repro_variant_df$stop_cript_pdz=="cript"),],"fitness", "number_of_matches_spec_muts","plot","not")+geom_hline(yintercept=0,linetype="dashed",col="darkgrey")+scale_y_continuous(limits=c(-3,1))

any_design_pwm <- make_ggseq_general_cript_notitle(all_cript_seqs[grep(any_design_mut,all_cript_seqs)])+theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
no_neg_intxn_pwm <- make_ggseq_general_cript_notitle(all_cript_seqs[grep(no_t2r_s1w,all_cript_seqs)])+theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))

summary_vplots_neg_intxn_vs_not_wpdz <- plot_grid(plot_grid(neg_epi_domain_pwm_notitle,no_neg_epi_domain_pwm_notitle,neg_epi_domain,no_neg_epi_domain,any_design_pwm,no_neg_intxn_pwm,any_design_vplot,no_neg_intxn_vplot,plot_grid(neg_epi_domain_pwm_notitle, any_design_pwm),plot_grid(no_neg_epi_domain_pwm_notitle, no_neg_intxn_pwm),neg_epi_both, no_neg_epi_both, nrow=6, ncol=2,rel_heights = c(1.5,2)))

#plot showing negative inxn vs not for pdz and cript epistatic pairs of sites
#pdf()
summary_vplots_neg_intxn_vs_not_wpdz
#dev.off()

#looking at epistatic sites in fitness space
repro_variant_df_plus <- repro_variant_df
repro_variant_df_plus$pdz_seq <- all_pdz_seqs
repro_variant_df_plus$cript_seq <- all_cript_seqs
repro_variant_df_plus$has_v328r <- rep(0,nrow(repro_variant_df_plus))
repro_variant_df_plus$has_v328r[which(unlist(lapply(repro_variant_df_plus$pdz_seq, FUN=function(x){str_sub(x, 1,1)}))=="R")] <- 1
repro_variant_df_plus$has_n326r <- rep(0,nrow(repro_variant_df_plus))
repro_variant_df_plus$has_n326r[which(unlist(lapply(repro_variant_df_plus$pdz_seq, FUN=function(x){str_sub(x, 5,5)}))=="R")] <- 1
repro_variant_df_plus$has_l379g <- rep(0,nrow(repro_variant_df_plus))
repro_variant_df_plus$has_l379g[which(unlist(lapply(repro_variant_df_plus$pdz_seq, FUN=function(x){str_sub(x, 6,6)}))=="G")] <- 1
repro_variant_df_plus$has_s339d <- rep(0,nrow(repro_variant_df_plus))
repro_variant_df_plus$has_s339d[which(unlist(lapply(repro_variant_df_plus$pdz_seq, FUN=function(x){str_sub(x, 3,3)}))=="D")] <- 1
repro_variant_df_plus$has_h372g <- rep(0,nrow(repro_variant_df_plus))
repro_variant_df_plus$has_h372g[which(unlist(lapply(repro_variant_df_plus$pdz_seq, FUN=function(x){str_sub(x, 4,4)}))=="G")] <- 1
repro_variant_df_plus$has_e331n <- rep(0,nrow(repro_variant_df_plus))
repro_variant_df_plus$has_e331n[which(unlist(lapply(repro_variant_df_plus$pdz_seq, FUN=function(x){str_sub(x, 2,2)}))=="N")] <- 1

#input cript seqs can be given as one or a vector of cript seqs as in unique(repro_variant_df_plus$cript_seq)
#input pdz seqs can be given as vector in form of e.g. c("VESHNL", "VESHRL", "VEDHRL", "VEDHNL") for S339D and N326R in wildtype pdz background
get_epistasis_plots_mutation_ids <- function(input_cript_seqs, input_pdz_seqs){
  all_reprogrammed_df_together_plus_eg <- NULL
  epistasis_plot_intermediate <- NULL
  for (i in unique(input_cript_seqs)){
    all_reprogrammed_df_together_plus <- repro_variant_df_plus[which(all_cript_seqs==i),]
    all_reprogrammed_df_together_plus_eg[[i]] <- all_reprogrammed_df_together_plus[-which(all_reprogrammed_df_together_plus$STOP==T),]
    all_reprogrammed_df_together_plus_eg[[i]] <- all_reprogrammed_df_together_plus_eg[[i]][which(all_reprogrammed_df_together_plus_eg[[i]]$pdz_seq %in% input_pdz_seqs)]
    epistasis_plot_intermediate[[i]] <- ggplot(all_reprogrammed_df_together_plus_eg[[i]], aes(x=num_pdz_muts, y=fitness, label=pdz_seq))+
      geom_point()+
      geom_errorbar(aes(ymin=fitness-sigma, ymax=fitness+sigma),width=0.05)+
      xlab("Number of PDZ mutations")+
      scale_x_continuous(breaks=seq(0,2,1))+
      ylab("Fitness")+
      theme_bw()+
      geom_text(hjust=1, vjust=1, size=3)+
      geom_hline(yintercept=0, colour="darkgrey", linetype="dashed")+
      geom_hline(yintercept=dead_var_cutoff,colour="red", linetype="dashed")+
      geom_hline(yintercept=all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_pdz_muts==0)]+sum(all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_pdz_muts==1)][1]-all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_pdz_muts==0)],
                                                                                                                                                    all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_pdz_muts==1)][2]-all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_pdz_muts==0)]),colour="blue", linetype="dashed")
  }
  return(epistasis_plot_intermediate)
}

epi_plots_s339d_n326r_knderwwl <- get_epistasis_plots_mutation_ids("KNDERWWL", c("VESHNL", "VESHRL", "VEDHRL", "VEDHNL"))
epi_plots_v328r_n326r_knderwwl <- get_epistasis_plots_mutation_ids("KNDERWWL", c("VESHNL", "VESHRL", "RESHNL", "RESHRL"))
epi_plots_v328r_s339d_knderwwl <- get_epistasis_plots_mutation_ids("KNDERWWL", c("VESHNL", "RESHNL", "VEDHNL", "REDHNL"))
epi_plots_l379g_n326r_knderwwl <- get_epistasis_plots_mutation_ids("KNDERWWL", c("VESHNL", "VESHRL", "VESHNG", "VESHRG"))
epi_plots_l379g_s339d_knderwwl <- get_epistasis_plots_mutation_ids("KNDERWWL", c("VESHNL", "VESHNG", "VEDHNL", "VEDHNG"))

get_epistasis_plots_mutation_ids_cript <- function(input_cript_seqs, input_pdz_seqs){
  all_reprogrammed_df_together_plus_eg <- NULL
  epistasis_plot_intermediate <- NULL
  for (i in unique(input_pdz_seqs)){
    all_reprogrammed_df_together_plus <- repro_variant_df_plus[which(all_pdz_seqs==i),]
    all_reprogrammed_df_together_plus_eg[[i]] <- all_reprogrammed_df_together_plus
    all_reprogrammed_df_together_plus_eg[[i]] <- all_reprogrammed_df_together_plus_eg[[i]][which(all_reprogrammed_df_together_plus_eg[[i]]$cript_seq %in% input_cript_seqs)]
    epistasis_plot_intermediate[[i]] <- ggplot(all_reprogrammed_df_together_plus_eg[[i]], aes(x=num_cript_muts, y=fitness, label=cript_seq))+
      geom_point()+
      geom_errorbar(aes(ymin=fitness-sigma, ymax=fitness+sigma),width=0.05)+
      xlab("Number of CRIPT mutations")+
      scale_x_continuous(breaks=seq(0,2,1))+
      ylab("Fitness")+
      theme_bw()+
      geom_text(hjust=1, vjust=1, size=3)+
      geom_hline(yintercept=0, colour="darkgrey", linetype="dashed")+
      geom_hline(yintercept=dead_var_cutoff,colour="red", linetype="dashed")+
      geom_hline(yintercept=all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_cript_muts==0)]+sum(all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_cript_muts==1)][1]-all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_cript_muts==0)],
                                                                                                                                                      all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_cript_muts==1)][2]-all_reprogrammed_df_together_plus_eg[[i]]$fitness[which(all_reprogrammed_df_together_plus_eg[[i]]$num_cript_muts==0)]),colour="blue", linetype="dashed")
  }
  return(epistasis_plot_intermediate)
}


epi_plots_t2r_s1w_rndgrg <- get_epistasis_plots_mutation_ids_cript(c("KNYKQTSV", "KNYKQTWV", "KNYKQRSV", "KNYKQRWV"), "RNDGRG")

intxn_figure_epi_plots <- plot_grid(epi_plots_t2r_s1w_rndgrg$RNDGRG+ggtitle("T-2R | S-1W repro PDZ"), 
                                    epi_plots_s339d_n326r_knderwwl$KNDERWWL+ggtitle("S339D N326R repro CRIPT"),
                                    epi_plots_v328r_n326r_knderwwl$KNDERWWL+ggtitle("V328R N326R repro CRIPT"), 
                                    epi_plots_v328r_s339d_knderwwl$KNDERWWL+ggtitle("V328R S339D repro CRIPT"), nrow=1, ncol=4)
#pdf()
intxn_figure_epi_plots
#dev.off()