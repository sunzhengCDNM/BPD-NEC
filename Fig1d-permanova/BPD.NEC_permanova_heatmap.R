##  library packages
library(psych)
library(pheatmap)
library(reshape2)

##  read table
pmt <-read.table(file = "plot_permanova_p1.txt", sep = "\t", header = T,row.names=1)
cmt <-read.table(file = "plot_permanova_f1.txt", sep = "\t", header = T,row.names=1)

## Judge P value, p<0.01 marker "**"; 0.01<p<0.05 marker "*"
if (!is.null(pmt)){
  ssmt <- pmt< 0.01
  pmt[ssmt] <-'**'
  smt <- pmt >0.01& pmt <0.05
  pmt[smt] <- '*'
  pmt[!ssmt&!smt]<- ''
} else {
  pmt <- F
}

## Define color
mycol<-colorRampPalette(c("#33ABC1","#FDE725FF","#ED8828"))(800)

## Plot
pheatmap(cmt,scale = "none",cluster_row = F, cluster_col = F, border=NA,
         display_numbers = pmt,fontsize_number = 6, number_color = "white",
         fontsize = 6,
         cellwidth = 8, cellheight =8,color=mycol)