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

print("please input your data info by turns: 1.group_id 2.confidence score 3.map_reads_file 4.cover_reads_file 5.edited_reads_file 6.outdir 7.threshold of padj 8.threshold of LFC 9.sample list 10.parent dir")

args <- commandArgs(trailingOnly = T)
outDir<-args[6]
figDir<-args[6]
samplename<-args[1]
samplelist<-strsplit(args[9], ",")[[1]]
conf<-args[2]
pare <- args[10]
map_file <- args[3]
reads_file <- args[4]
edited_reads_file <- args[5]
padj <-args[7]
lfc <- args[8]


labels <- paste0("padj<",padj,"\n|LFC|>",lfc)
add_color_01<-function(dat){
  dat$color <-c("grey")
  dat$color[which(dat$padj<padj & dat$`log2FoldChange_mean0.001plus`<=(-lfc))] <-c("blue")
  dat$color[which(dat$padj<padj & dat$`log2FoldChange_mean0.001plus`>=lfc)] <-c("red")
  return(dat)
}

calculate_mean <- function(data_frame) {  
  if (ncol(data_frame) > 1) {  
    # 如果数据框有多列，则使用rowMeans计算每行的平均值  
    return(rowMeans(data_frame, na.rm = TRUE))  
  } else {  
    # 如果数据框只有一列，则使用mean计算这一列的平均值  
    return(data_frame)  
  }  
} 

map_reads <- read.csv(map_file,sep="\t",header = T,skip = 1,row.names=1,check.names=FALSE)
map_reads <- map_reads[,-c(1,2,3,4,6)]
kb <- map_reads$Length / 1000
countdata <- map_reads[,-1]
rpk <- countdata / kb
tpm <- t(t(rpk)/colSums(rpk) * 1000000)
tpm <- tpm[rowSums(tpm > 1) == ncol(tpm), ] 
express_gene_bg <- data.frame(rownames(tpm))

#########################ES=(edited_reads)/(reads)
######step00 data
#################gene which TPM>1
colnames(express_gene_bg)<-"gene_name"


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
  ###############merge into raw dataset
  reads_counts_tpm_filter_raw_edits1<-cbind(reads_counts_tpm_filter_raw_edits1,sample_div)
  colnames(reads_counts_tpm_filter_raw_edits1)[k+col_num]<-paste0("edited_reads_div_",sample[k])
}
reads_counts_tpm_filter_raw_edits1 <- na.omit(reads_counts_tpm_filter_raw_edits1)

reads_counts_tpm_filter_raw_edits1_div<-reads_counts_tpm_filter_raw_edits1[,grep("div",colnames(reads_counts_tpm_filter_raw_edits1))]

##########################ES correlation between replicates
sample_uniq<-unique(sort(gsub("\\-[a-zA-Z0-9]$","",sample)))
print("sample_uniq:")
sample_uniq

######################################################################fisher's exact test
rownames(reads_counts_tpm_filter_raw_edits1)<-reads_counts_tpm_filter_raw_edits1$Row.names
print("colnames of reads_counts_tpm_filter_raw_edits1:")
colnames(reads_counts_tpm_filter_raw_edits1)
# print(head(reads_counts_tpm_filter_raw_edits1, 2))  
rownames(reads_counts_tpm_filter_raw_edits1_div) = rownames(reads_counts_tpm_filter_raw_edits1)

###########################please replace value to your data_name
# samplelist[k]<-"RBP-ADAR-induced"

#########################if we have multiple RBP-induced sample, we could use list
# reads_counts_tpm_filter_raw_edits1_div_select<-list()
# reads_counts_tpm_filter_raw_edits1_select_merge<-list()
# reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]<-list()
# record_num<-data.frame()
condition <- list()
reads_counts_tpm_filter_raw_edits1_select_merge_div <- list()
# wb <- createWorkbook()
for (p in 1:(length(samplelist)-1)){
  div_plots <- list()
  match_found <- FALSE
  for (k in (p+1):length(samplelist)){
    # if (samplelist[k]==samplelist[p]) {
    #       match_found <- TRUE
    #       next
    #     }
    reads_counts_tpm_filter_raw_edits1_div_select<-list()
    reads_counts_tpm_filter_raw_edits1_select_merge<-list()
    reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]<-list()
    record_num<-data.frame()
    condition[[k]]<-gsub("2\\d+_","",paste0(samplelist[k],"_vs_",samplelist[p]))
    print(condition[[k]])
    treat_rep<-grep(samplelist[k],colnames(reads_counts_tpm_filter_raw_edits1_div),value = T); treat_rep = gsub("edited_reads_div_","",treat_rep)
    control_rep<-grep(samplelist[p],colnames(reads_counts_tpm_filter_raw_edits1_div),value = T); control_rep = gsub("edited_reads_div_","",control_rep)
    ##########check
    # print(treat_rep)
    # print(control_rep)

    # str(lt)
    ######################################if RBP-induced have 2rep(1,2) and ctrl(3,4) have 2rep; we should have 4 comparisons: 13 14 23 24
    reads_counts_tpm_filter_raw_edits1_select<-list()
    for (i in 1:length(treat_rep)) {
      for (j in 1:length(control_rep)) {
        reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]<-reads_counts_tpm_filter_raw_edits1[,c(grep(treat_rep[i],colnames(reads_counts_tpm_filter_raw_edits1),value = T),
                                                                                                                        grep(control_rep[j],colnames(reads_counts_tpm_filter_raw_edits1),value = T))]
        reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,-grep("div",colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))]
        names(reads_counts_tpm_filter_raw_edits1_select)[j+(i-1)*length(control_rep)]<-paste0(treat_rep[i],"_vs_",control_rep[j])


        ###################fisher's exact
        for (z in 1:nrow(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]])) {
          edited_reads_select<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,grep(paste0("edited_reads_",treat_rep[i]),colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))][z]
          reads_select<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,grep(paste0("^reads_",treat_rep[i]),colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))][z]
          control_editedreads_select<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,grep(paste0("edited_reads_",control_rep[j]),colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))][z]
          control_reads_select<-reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]][,grep(paste0("^reads_",control_rep[j]),colnames(reads_counts_tpm_filter_raw_edits1_select[[j+(i-1)*length(control_rep)]]))][z]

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
    reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]<-merge(reads_counts_tpm_filter_raw_edits1_select_merge,reads_counts_tpm_filter_raw_edits1_div,by.x="gene_name",by.y="row.names")

    reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]$`log2FoldChange_mean0.001plus`<-log2(calculate_mean(reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]][grep(paste0("edited_reads_div_.*",samplelist[k]),colnames(reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]))]+0.001))-
      log2(calculate_mean(reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]][grep(paste0("edited_reads_div_.*",samplelist[p]),colnames(reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]))]+0.001))

    ############################Log2foldchange>|1|,FDR<0.05 and fisher_pvalue_max
    pvalue_col<-grep('fisher_pvalue_',colnames(reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]])) 
    if(length(pvalue_col) == 1) {  
      reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]$fisher_pvalue_max <- reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]][, pvalue_col]  
    } else {  
      reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]$fisher_pvalue_max <- apply(reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]][, pvalue_col], 1, max)  
    }  
    # reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]$`fisher_pvalue_max`<-apply(reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]][,pvalue_col],1,max)
    reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]$padj<-p.adjust(reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]$`fisher_pvalue_max`,method = "BH")

    reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]<-add_color_01(reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]])

    #############################################step03
    #################vocanol plot
    
    dat<-reads_counts_tpm_filter_raw_edits1_select_merge_div[[k]]
    dat$`log2FoldChange_mean0.001plus` <- as.numeric(unlist(dat$`log2FoldChange_mean0.001plus`))  
    if (!match_found) {  
      div_plots[[k-p]]<-ggplot(
        dat,aes(x=log2FoldChange_mean0.001plus,y=-log10(fisher_pvalue_max),colour=color))+
        geom_point(alpha=0.5,size=0.2)+
        scale_color_manual(values = sort(unique(dat$color)))+
        geom_vline(xintercept = c(-1,1),lty=4,col="black")+
        geom_hline(yintercept = -log10(0.05),lty=4,col="black")+
        labs(x="log2(fold change)",
            y="-log10(pvalue)")+
        theme_bw()+
        theme(legend.position="none")+
        ggtitle(paste0(condition[[k]],"\n(genes=",nrow(dat),")"))+
        theme(plot.title = element_text(size=8))+
        annotate("text",
                x = max(dat$`log2FoldChange_mean0.001plus`[(!is.na(dat$`log2FoldChange_mean0.001plus`) & !is.infinite(dat$`log2FoldChange_mean0.001plus`))]) / 7 * 6,
                # x=max(dat$`log2FoldChange_mean0.001plus`[(!is.nan(unlist(dat$`log2FoldChange_mean0.001plus`)) & !is.infinite(unlist(dat$`log2FoldChange_mean0.001plus`)))])/7*6,
                y=max(-log10(dat$fisher_pvalue_max[dat$fisher_pvalue_max != 0]))/5*4,
                label=paste0("up",sum(dat$color=="red"),
                              "\ndown",sum(dat$color=="blue")),size=4,color='black')+
        annotate("text",
                x=min(dat$`log2FoldChange_mean0.001plus`[(!is.nan(dat$`log2FoldChange_mean0.001plus`) & !is.infinite(dat$`log2FoldChange_mean0.001plus`))])/7*4,
                y=max(-log10(dat$fisher_pvalue_max[dat$fisher_pvalue_max != 0]))/10*9,
                label=labels,size=3,color='black')

  }}
  div_plotall<-plot_grid(plotlist = div_plots,ncol = 4)

  ggsave(paste0(figDir,samplename,"conf",conf,"vs_",samplelist[p],"_fisher_LFC1padj05_volcano.plot.pdf"),
        width = 4*5,height = ceiling((length(samplelist))/4)*4.5,div_plotall)
  names(reads_counts_tpm_filter_raw_edits1_select_merge_div) <- condition
  write_xlsx(reads_counts_tpm_filter_raw_edits1_select_merge_div, path = paste0(outDir,samplename,"_conf",conf,"vs_",samplelist[p],"_edited_genes_fisher.xlsx"))
}
 
