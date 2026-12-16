rm(list = ls())

library(cowplot)
library(ggpubr)
library(ggplot2)
library(dplyr)
library(ggpointdensity) 
library(ggrepel)
library(GGally)
library(forcats)
library('gplots')
library(remotes)
library(writexl)
# library(org.Hs.eg.db)
# library(clusterProfiler)

options(error = function() { traceback(2); q(status = 1) })

print("please input your data info by turns: 1.group_id 2.confidence score 3.map_reads_file 4.cover_reads_file 5.edited_reads_file 6.outdir 7.edit_type 8.experimental label 9.control label 10.parent_dir")
args <- commandArgs(trailingOnly = T)
outDir<-args[6]
figDir<-args[6]
samplename<-args[1]
conf<-args[2]
pare <- args[10]
map_file <- args[3]
reads_file <- args[4]
edited_reads_file <- args[5]
sample_remcontrols <- strsplit(args[8], ",")[[1]]
control<-strsplit(args[9], ",")[[1]]
genetype <- args[11]
lfc <- as.numeric(args[12])
padj <- as.numeric(args[13])
sample_remcontrols
control

# if(args[7]=="ct"){
#   labels <- "padj<0.05\n|LFC|>0.5"
#   add_color_01<-function(dat){
#     dat$color <-c("grey")
#     dat$color[which(dat$padj<0.05 & dat$`log2FoldChange_mean0.0001plus`<=(-0.5))] <-c("blue")
#     dat$color[which(dat$padj<0.05 & dat$`log2FoldChange_mean0.0001plus`>=0.5)] <-c("red")
#     return(dat)
#   }
# }
# if(args[7]=="ag"){
#   labels <- "padj<0.05\n|LFC|>1" ###lfc>2?
#   add_color_01<-function(dat){
#     dat$color <-c("grey")
#     dat$color[which(dat$padj<0.05 & dat$`log2FoldChange_mean0.0001plus`<(-1))] <-c("blue")
#     dat$color[which(dat$padj<0.05 & dat$`log2FoldChange_mean0.0001plus`>=1)] <-c("red")
#     return(dat)
#   }
# }
labels <- paste0("padj<",padj,"\n|LFC|>",lfc) ###lfc>2?
add_color_01<-function(dat){
    dat$color <-c("grey")
    dat$color[which(dat$padj < padj & dat$`log2FoldChange_mean0.0001plus` < -(lfc))] <-c("blue")
    dat$color[which(dat$padj < padj & dat$`log2FoldChange_mean0.0001plus` >= lfc)] <-c("red")
    return(dat)
}

calculate_mean <- function(data) {    
  if (is.data.frame(data)) {  
    if (ncol(data) > 1) {    
      # 如果数据框有多列，则使用rowMeans计算每行的平均值    
      return(rowMeans(data, na.rm = TRUE))    
    } else {    
      return(data)  # 返回原始数据框  
    }    
  } else {  
    # 如果输入不是数据框，则将其转换为数据框  
    data <- as.data.frame(data)  
    return(data)  
  }  
}  

map_reads <- read.csv(map_file,sep="\t",header = T,skip = 1,row.names=1,check.names=FALSE)
map_reads <- map_reads[,-c(1,2,3,4,6)]
kb <- map_reads$Length / 1000
countdata <- map_reads[,-1]
rpk <- countdata / kb
tpm <- t(t(rpk)/colSums(rpk) * 1000000)
# tpm <- tpm[rowSums(tpm > 1) == ncol(tpm), ] 
tpm <- tpm[rowSums(tpm > 1) > 0, ] 
express_gene_bg <- data.frame(rownames(tpm))

#########################ES=(edited_reads)/(reads)
######step00 data
#################gene which TPM>1
colnames(express_gene_bg)<-"gene_name"
print("express_gene_bg:")
dim(express_gene_bg)

###################read counts after reads filtering; which is Denominator of ES
reads_counts<-read.csv(reads_file,sep = "\t" ,header = T,skip = 1,row.names = 1,check.names=FALSE)
pattern <- paste0("(^",pare,"/",samplename,"\\/)(.*)(_result.*)")   
colnames(reads_counts) <- gsub(pattern,"reads_\\2", colnames(reads_counts))   



#################sampledata
# samplename<-"samplename"
targets<-list()

#############edited reads (reads with specific variants); which is molecular of ES
edits<- read.csv(edited_reads_file,sep = "\t" ,header = T, skip = 1,row.names = 1,check.names=FALSE)
colnames(edits) <- gsub("(.*dir\\/)(.*)(_edits_.*)","edited_reads_\\2",colnames(edits))
##################################################################
#### step01.filter
##########################
#### filter.tpm>1
reads_counts_tpm_filter_raw<-reads_counts[rownames(reads_counts)%in% express_gene_bg$gene_name ,-c(1:6)]
####################################################merge
reads_counts_tpm_filter_raw_edits<-merge(edits,reads_counts_tpm_filter_raw,by="row.names")
#### filter.edited read>0 in any 1 sample
edits_col<-grep("edited_reads",colnames(reads_counts_tpm_filter_raw_edits))
reads_counts_tpm_filter_raw_edits1<-reads_counts_tpm_filter_raw_edits[apply(reads_counts_tpm_filter_raw_edits[,edits_col] > 0, 1, any), ]
print(dim(reads_counts_tpm_filter_raw_edits1))


####################################ES=(edited_reads)/(reads)
sample<-gsub("edited_reads_","",grep("edited_reads",colnames(reads_counts_tpm_filter_raw_edits1),value = T))
sample

col_num<-ncol(reads_counts_tpm_filter_raw_edits1)
reads_counts_tpm_filter_raw_edits1_div<-data.frame("gene"=reads_counts_tpm_filter_raw_edits1$Row.names)
for (k in 1:length(sample)) {
  ###############get sample name at first
  sample_col<-grep(sample[k],colnames(reads_counts_tpm_filter_raw_edits1),value = T)
  ###############get sample edits and reads and get div
  sample_div<-reads_counts_tpm_filter_raw_edits1[,sample_col[1]]/reads_counts_tpm_filter_raw_edits1[,sample_col[2]]
  print(paste0("sample_div:",sample_col[1],"      ",sample_col[2]))
  ###############merge into raw dataset
  reads_counts_tpm_filter_raw_edits1<-cbind(reads_counts_tpm_filter_raw_edits1,sample_div)
  colnames(reads_counts_tpm_filter_raw_edits1)[k+col_num]<-paste0("ES_",sample[k])
}
reads_counts_tpm_filter_raw_edits1 <- na.omit(reads_counts_tpm_filter_raw_edits1)
write.csv(reads_counts_tpm_filter_raw_edits1,paste0(outDir,samplename,"conf",conf,"_",genetype,"_edit.reads.div.reads_in_genename_computing_tpm1any_edits1any1.csv"),row.names = F)
##########
reads_counts_tpm_filter_raw_edits1_div<-reads_counts_tpm_filter_raw_edits1[,grep("ES",colnames(reads_counts_tpm_filter_raw_edits1))]

##########################ES correlation between replicates
sample_uniq <- unique(sort(gsub("[-_][a-zA-Z0-9]$", "", sample)))
print("sample_uniq:")
sample_uniq
ES_corr<-list()
for (k in 1:length(sample_uniq)) {
  datas <- grep(paste0("ES_",sample_uniq[k]),colnames(reads_counts_tpm_filter_raw_edits1))
  if (length(datas) == 1) {
    next
  }
  print(head(reads_counts_tpm_filter_raw_edits1[,datas[1]],3))
  ES_corr[[k]]<-ggplot(reads_counts_tpm_filter_raw_edits1,aes_string(reads_counts_tpm_filter_raw_edits1[,datas[1]],reads_counts_tpm_filter_raw_edits1[,datas[2]])) +
    geom_point(size = 0.001) +
    xlab("replicate 1") +
    geom_pointdensity(size = 0.001) +
    ylab("replicate 2") +
    geom_abline(intercept = 0, slope = 1,linetype="dashed",alpha=0.5)+
    ggtitle(paste0("Edited score","\n",sample_uniq[k],"\nn=",nrow(reads_counts_tpm_filter_raw_edits1)))+
    stat_cor(method = "pearson")+
    theme_bw()+
    theme(plot.title = element_text(size=9),panel.grid.minor = element_blank(),panel.grid.major = element_blank())+
    scale_x_continuous(breaks = seq(0,0.4,0.1),limits = c(0,0.4))+
    scale_y_continuous(breaks = seq(0,0.4,0.1),limits = c(0,0.4))
  
}
# ES_corr
if (length(ES_corr) > 0){
  ES_corrall<-plot_grid(plotlist = ES_corr,ncol = 4)

  ggsave(paste0(figDir,samplename,"conf",conf,"_",genetype,"_edit.reads.div.reads_in_gene_tpmany1_editsany1_",
                "replicates.correlation.pdf"),width = 4*5,height = ceiling(length(sample_uniq)/4)*4.5,ES_corrall)
}
#############if only need ES, we could skip the step as follows
# GO_please=T
# if(GO_please){

######################################step02
######################################################################fisher's exact test
rownames(reads_counts_tpm_filter_raw_edits1)<-reads_counts_tpm_filter_raw_edits1$Row.names
print("colnames of reads_counts_tpm_filter_raw_edits1:")
colnames(reads_counts_tpm_filter_raw_edits1)
# print(head(reads_counts_tpm_filter_raw_edits1, 2))  
rownames(reads_counts_tpm_filter_raw_edits1_div) = rownames(reads_counts_tpm_filter_raw_edits1)

###########################please replace value to your data_name
# sample_remcontrols[k]<-"RBP-ADAR-induced"

#########################if we have multiple RBP-induced sample, we could use list
# reads_counts_tpm_filter_raw_edits1_div_select<-list()
# reads_counts_tpm_filter_raw_edits1_select_merge<-list()
# reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]<-list()
# record_num<-data.frame()
# wb <- createWorkbook(    
print(colnames(reads_counts_tpm_filter_raw_edits1_div))
for (p in 1:length(control)){
  div_plots <- list()
  condition <- list()
  reads_counts_tpm_filter_raw_edits1_select_merge_div <- list()
  for (k in 1:length(sample_remcontrols)){
    # match_found <- FALSE
    print("check:")
    print(sample_remcontrols[k])
    print(control[p])
    if (sample_remcontrols[k]==control[p]) {
          # match_found <- TRUE
          next
        }
    reads_counts_tpm_filter_raw_edits1_div_select<-list()
    reads_counts_tpm_filter_raw_edits1_select_merge<-list()
    record_num<-data.frame()
    condition[[length(condition)+1]]<-gsub("2\\d+_","",paste0(sample_remcontrols[k],"&",control[p]))
    treat_rep<-grep(sample_remcontrols[k],colnames(reads_counts_tpm_filter_raw_edits1_div),value = T); treat_rep = gsub("ES_","",treat_rep)
    control_rep<-grep(control[p],colnames(reads_counts_tpm_filter_raw_edits1_div),value = T); control_rep = gsub("ES_","",control_rep)
    ##########check
    print(treat_rep)
    print(control_rep)

    # str(lt)
    ######################################if RBP-induced have 2rep(1,2) and ctrl(3,4) have 2rep; we should have 4 comparisons: 13 14 23 24
    reads_counts_tpm_filter_raw_edits1_select<-list()
    for (i in 1:length(treat_rep)) {
      for (j in 1:length(control_rep)) {
        reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]<-reads_counts_tpm_filter_raw_edits1[,c(grep(treat_rep[i],colnames(reads_counts_tpm_filter_raw_edits1),value = T),
                                                                                                                        grep(control_rep[j],colnames(reads_counts_tpm_filter_raw_edits1),value = T))]
        reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,-grep("ES",colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))]
        names(reads_counts_tpm_filter_raw_edits1_select)[j+(i-1)*length(control_rep)]<-paste0(treat_rep[i],"_vs_",control_rep[j])


        ###################fisher's exact
        for (z in 1:nrow(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]])) {
          edited_reads_select<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,grep(paste0("edited_reads_",treat_rep[i]),colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))][z]
          reads_select<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,grep(paste0("^reads_",treat_rep[i]),colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))][z]
          control_editedreads_select<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,grep(paste0("edited_reads_",control_rep[j]),colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))][z]
          control_reads_select<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,grep(paste0("^reads_",control_rep[j]),colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))][z]
          # write.csv(reads_select-edited_reads_select,paste0(outDir,samplename,"reads_select-edited_reads_select.csv"))
          # write.csv(control_reads_select-control_editedreads_select,paste0(outDir,samplename,"control_reads_select-control_editedreads_select.csv"))
          # print(z)
          # print(fisher.test(matrix(c(edited_reads_select,reads_select-edited_reads_select,control_editedreads_select,control_reads_select-control_editedreads_select),nrow=2,ncol=2))$p.value)
          reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]$fisher_pvalue[z]<-fisher.test(matrix(c(edited_reads_select,
                                                                                                                          reads_select-edited_reads_select,
                                                                                                                          control_editedreads_select,
                                                                                                                          control_reads_select-control_editedreads_select),nrow=2,ncol=2))$p.value
        }

        reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]$gene_name<-rownames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]])

        #########################change colname to distinguish comparisons
        colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]])[grep('fisher_pvalue',colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))]<-paste0('fisher_pvalue_',names(reads_counts_tpm_filter_raw_edits1_select)[j+(i-1)*length(control_rep)])

      }
    }

    ################################merge group
    reads_counts_tpm_filter_raw_edits1_select_merge<-Reduce(merge,reads_counts_tpm_filter_raw_edits1_select)
    #####################################Log2foldchange (mean Log2foldchange)
    reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)+1]]<-merge(reads_counts_tpm_filter_raw_edits1_select_merge,reads_counts_tpm_filter_raw_edits1_div,by.x="gene_name",by.y="row.names")

    reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]['log2FoldChange_mean0.0001plus']<-(log2(calculate_mean(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]][grep(paste0("ES_.*",sample_remcontrols[k]),colnames(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]))]+0.0001))-
      log2(calculate_mean(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]][grep(paste0("ES_.*",control[p]),colnames(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]))]+0.0001)))
    print(colnames(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]))
    ############################Log2foldchange>|1|,FDR<0.05 and fisher_pvalue_max
    pvalue_col<-grep('fisher_pvalue_',colnames(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]])) 
    print(pvalue_col)
    reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]$`fisher_pvalue_max`<-apply(
      reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]][, pvalue_col,drop = FALSE],1, max,na.rm = TRUE)
    reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]$padj<-p.adjust(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]$`fisher_pvalue_max`,method = "BH")

    reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]<-add_color_01(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]])
        
    # print("after log2:")
    # print(colnames(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]))
    # print(head(reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div,3)]]))
    #############################################step03
    #################vocanol plot
    dat<-reads_counts_tpm_filter_raw_edits1_select_merge_div[[length(reads_counts_tpm_filter_raw_edits1_select_merge_div)]]
    # if (!match_found) {  
    div_plots[[length(div_plots) + 1]] <- ggplot(
      dat,aes(x=log2FoldChange_mean0.0001plus,y=-log10(padj),colour=color))+
      geom_point(alpha=0.5,size=0.2)+
      scale_color_manual(values = sort(unique(dat$color)))+
      geom_vline(xintercept = c(-lfc,lfc),lty=4,col="black")+
      geom_hline(yintercept = -log10(padj),lty=4,col="black")+
      labs(x="log2(fold change)",
          y="-log10(pvalue)")+
      theme_bw()+
      theme(legend.position="none")+
      ggtitle(paste0(condition[[length(condition)]],"\n(genes=",nrow(dat),")"))+
      theme(plot.title = element_text(size=8))+
      annotate("text",
              # x=max(dat$`log2FoldChange_mean0.0001plus`[!is.nan(unlist(dat['log2FoldChange_mean0.0001plus'])) & !is.infinite(unlist(dat["log2FoldChange_mean0.0001plus"]))])/7*6,
              x=max(dat$`log2FoldChange_mean0.0001plus`[!is.infinite(unlist(dat["log2FoldChange_mean0.0001plus"]))])/7*6,
              y=max(-log10(dat$padj[dat$padj != 0]))/5*4,
              label=paste0("up",sum(dat$color=="red"),
                            "\ndown",sum(dat$color=="blue")),size=4,color='black')+
      annotate("text",
              # x=min(dat$`log2FoldChange_mean0.0001plus`[!is.nan(unlist(dat['log2FoldChange_mean0.0001plus'])) & !is.infinite(unlist(dat["log2FoldChange_mean0.0001plus"]))])/7*4,
              x=min(dat$`log2FoldChange_mean0.0001plus`[!is.infinite(unlist(dat["log2FoldChange_mean0.0001plus"]))])/7*4,
              y=max(-log10(dat$padj[dat$padj != 0]))/10*9,
              label=labels,size=3,color='black')
      print(paste0("x:",min(dat$`log2FoldChange_mean0.0001plus`[!is.infinite(unlist(dat["log2FoldChange_mean0.0001plus"]))]),"--",
            max(dat$`log2FoldChange_mean0.0001plus`[!is.infinite(unlist(dat["log2FoldChange_mean0.0001plus"]))]),"max y:",max(-log10(dat$padj[dat$padj != 0]))))

  # } else {
  #   next
  # }
  }  
  if (length(div_plots) > 0) {
    div_plotall <- plot_grid(plotlist = div_plots, ncol = 4)
  } else {
    warning("没有符合条件的数据集")
  }

  ggsave(paste0(figDir,samplename,"conf",conf,"vs_",control[p],"_fisher_LFC",lfc,"padj",padj,"_volcano.plot.pdf"),
        width = 4*5,height = ceiling(length(sample_remcontrols)/4)*4.5,div_plotall)
  print(length(reads_counts_tpm_filter_raw_edits1_select_merge_div))
  print(condition)
  names(reads_counts_tpm_filter_raw_edits1_select_merge_div) <- condition
  write_xlsx(reads_counts_tpm_filter_raw_edits1_select_merge_div, path = paste0(outDir,samplename,"_conf",conf,"vs_",control[p],"_edited_genes_fisher.xlsx"))
}

