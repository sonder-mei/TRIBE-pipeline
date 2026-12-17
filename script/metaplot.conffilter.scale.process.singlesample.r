#!~/miniconda3/envs/r4.1/bin/R/Rscript
library("scales")
library(rlist)


##################################################################
######step01  data
#####################cv0.5.sort without rm bg
# old.dir <- getwd()
print("please input your data info by turns: 1.setwd 2.confidence score 3.sample 4.ifdual 5.outdir")
args <- commandArgs(trailingOnly = T)

print(paste0("1:",args[1]))
print(paste0("2:",args[2]))
print(paste0("3:",args[3]))
print(paste0("4:",args[4]))

# setwd(args[1])
# conf<-args[2]
# singleordual<-args[4]
# outDir <-args[1]
# dist.anno_fileName<-args[3]

outDir <- normalizePath(args[5], mustWork = TRUE)
setwd(args[1])
conf<-args[2]
singleordual<-args[4]
# outDir <- "metaplot_conffilter/metaplot.conffilter.scale.process"
######################### outDir <- "metaplot.conffilter.scale.process"
#outDir <- "cv0.3_metaplot/metaplot.cv0.3.scale.process"
dist.anno_fileName<-args[3]

#dist.anno_fileName <- list.files(path = "metaplot_conffilter",pattern = paste0("^",args[2],".*cv",conf,".sort.annotated.dist.measures.txt"))
dist.anno_sample <- gsub("(.*)(_annot.*)","\\1",dist.anno_fileName) 
dist.anno_sample
############################################2
dist.anno <- list()
for(k in 1:length(dist.anno_fileName)){
  dist.anno[[k]] <- read.csv(paste(dist.anno_fileName[k],sep = ""),sep = "\t")
  names(dist.anno)[k] <- dist.anno_sample[k]
}

##################################################################
######step02 process data
dist.anno.after <- list()
dist.plot<-list()
trx_len <- list()
utr5.dist.anno<-list()
cds.dist.anno<-list()
utr3.dist.anno<-list()
metagene.coord<-list()

for (i in 1:length(dist.anno_fileName)) {
  # Determine longest length transcript for each gene
  trx_len <- dist.anno[[i]]$utr5_size + dist.anno[[i]]$cds_size + dist.anno[[i]]$utr3_size # Determine transcript length
  temp <- data.frame(dist.anno[[i]]$gene_name, dist.anno[[i]]$refseqID, trx_len)
  colnames(temp) <- c("gene_name", "gid", "trx_len") 
  temp.df <- temp[order(temp$gene_name, -temp$trx_len),]
  temp.df <- temp.df[!duplicated(temp.df$gene_name),]
  
  # limit data to one transcript per gene (longest)
  dist.anno.after[[i]] <- dist.anno[[i]][dist.anno[[i]]$refseqID %in% temp.df$gid,]

  
  #summary(data.frame(dist.anno.after[[i]]$utr5_size, dist.anno.after[[i]]$cds_size, dist.anno.after[[i]]$utr3_size))
  ## `stat_bin()` using `bins = 30`. Pick better value with `binwidth`.
  
  utr5.SF <- median(dist.anno[[i]]$utr5_size, na.rm = T)/median(dist.anno[[i]]$cds_size, na.rm = T)
  utr3.SF <- median(dist.anno[[i]]$utr3_size, na.rm = T)/median(dist.anno[[i]]$cds_size, na.rm = T)
  
  # assign the regions to new dataframes
  utr5.dist.anno[[i]] <- dist.anno[[i]][dist.anno[[i]]$rel_location < 1, ]
  cds.dist.anno[[i]] <- dist.anno[[i]] [dist.anno[[i]]$rel_location < 2 & dist.anno[[i]]$rel_location >= 1, ]
  utr3.dist.anno[[i]] <- dist.anno[[i]][dist.anno[[i]]$rel_location >= 2, ]
  
  # rescale 5'UTR and 3'UTR
  
  utr5.dist.anno[[i]]$rel_location <- rescale(utr5.dist.anno[[i]]$rel_location, to = c(1-utr5.SF, 1), from = c(0,1))
  utr3.dist.anno[[i]]$rel_location <- rescale(utr3.dist.anno[[i]]$rel_location, to = c(2, 2+utr3.SF), from = c(2,3))
  # Combine and plot
  ## Histogram
  metagene.coord[[i]] <- data.frame("coord"=c(utr5.dist.anno[[i]]$rel_location, cds.dist.anno[[i]]$rel_location, utr3.dist.anno[[i]]$rel_location))
  metagene.coord[[i]]$sample <- dist.anno_sample[i]
  
}

###save re_location data before rescale and plot in python
if(singleordual %in% "single_deaminase"){

for (i in 1:length(dist.anno_sample)){
  write.csv(dist.anno.after[[i]]$rel_location, paste0(outDir,"/before_rescale_",dist.anno_sample[i],".rel_locationt_annot_cv",conf,".sort.annotated.dist.measures.csv"),row.names = F)
}


#after_rescale
dist.anno_sample
for (i in 1:length(dist.anno_sample)){
  write.csv(metagene.coord[[i]]$coord, paste0(outDir,"/metagene.cord.sum_",dist.anno_sample[i],".rel_locationt_annot_cv",conf,".sort.annotated.dist.measures.csv"),row.names = F)
}
}


if(!(singleordual %in% "single_deaminase")){
for (i in 1:length(dist.anno_sample)){
  write.csv(dist.anno.after[[i]]$rel_location, paste0(outDir,"/before_rescale_",dist.anno_sample[i],".rel_locationt_annot_",singleordual,".cv",conf,".sort.annotated.dist.measures.csv"),row.names = F)
}


#after_rescale
dist.anno_sample
for (i in 1:length(dist.anno_sample)){
  write.csv(metagene.coord[[i]]$coord, paste0(outDir,"/metagene.cord.sum_",dist.anno_sample[i],".rel_locationt_annot_",singleordual,".cv",conf,".sort.annotated.dist.measures.csv"),row.names = F)
}

}
