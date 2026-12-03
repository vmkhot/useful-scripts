library(vegan)
library(ggplot2)

#setwd("../../Transcriptomics/")
pc = read.csv("genes_RPKM_250_merged.tsv",header=TRUE,sep='\t')

#make community matrix - extract columns with abundance information
com = pc[,6:ncol(pc)]

#turn abundance data frame into a matrix
m_com = as.matrix(com)

set.seed(123)
nmds = metaMDS(m_com, distance = "bray")
nmds

#extract NMDS scores (x and y coordinates) for sites from newer versions of vegan package
data.scores = as.data.frame(scores(nmds)$sites)


#add columns to data frame 
data.scores$sample = pc$sample
data.scores$group = pc$group
data.scores$diel = pc$diel
data.scores$stage = pc$stage
data.scores$day = pc$day

head(data.scores)

xx = ggplot(data.scores, aes(x = NMDS1, y = NMDS2)) + 
  geom_point(size = 4, aes( shape = day, colour = group))+ 
  theme(axis.text.y = element_text(colour = "black", size = 12, face = "bold"), 
        axis.text.x = element_text(colour = "black", face = "bold", size = 12), 
        legend.text = element_text(size = 12, face ="bold", colour ="black"), 
        legend.position = "right", axis.title.y = element_text(face = "bold", size = 14), 
        axis.title.x = element_text(face = "bold", size = 14, colour = "black"), 
        legend.title = element_text(size = 14, colour = "black", face = "bold"), 
        panel.background = element_blank(), panel.border = element_rect(colour = "black", fill = NA, size = 1.2),
        legend.key=element_blank()) + 
  labs(x = "NMDS1", colour = "group", y = "NMDS2", shape = "day")  + 
  scale_colour_manual(values=c("#3A9F1F","#226FD4"))

xx

,"#2E8364","#287587","#2167A9"

#~~~~~~~~~~~~~~~~ANOSIM TEST ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~#

ano = anosim(m_com, pc$day, distance = "bray", permutations = 9999)
ano


