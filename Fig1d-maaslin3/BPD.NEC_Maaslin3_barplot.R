##  .Plot BPD.NEC Barplot -2026.0302 #################################################################
library(ggplot2)
library(RColorBrewer)
setwd("C:/Users/asus/Desktop/aDist/ChildHospital/")

ma <- read.table("output/6 MaAsLin3/plot_maaslin3_barplot.txt", header = T, sep = "\t",row.names = 1)

ggplot(ma, aes(Value, Factors, fill= Index))+
  geom_col()+
  theme_test()+
  facet_wrap(~Index, ncol=6, scales = "free", labeller = label_both)+
  scale_fill_manual(values = c(brewer.pal(7, "Dark2")))