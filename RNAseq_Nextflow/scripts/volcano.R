
library(ggplot2)


# Avoid stupid MASS package to mask dplyr functions
select <- dplyr::select
filter <- dplyr::filter


args = commandArgs(trailingOnly=TRUE)

filtered_deg<-args[1]
log2fc<-args[2]
de_pval<-args[3]
contrast<-args[4]
out1<-args[5]
out2<-args[6]
d<-args[7]

filtered_deg<-read.delim(filtered_deg)
de_pval<-as.numeric(de_pval)
log2fc<-as.numeric(log2fc)

source(file.path(d, "custom_functions.R"))

#------------------------------------------------------------------------------------------
# Plot
#------------------------------------------------------------------------------------------

p <- VolcanoPlot(filtered_deg, 
                    xlim      = c(-8,8),
                    ylim      = c(0,18),
                    main      = gsub("_", " ", contrast),
                    labelSize = 8,
                    pval      = de_pval,
                    log2FC    = log2fc)

ggsave(out1, p, width = 6, height = 6)
ggsave(out2, p, width = 6, height = 6)
