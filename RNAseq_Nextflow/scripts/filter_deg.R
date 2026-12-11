#################
## Read inputs ##
#################
args = commandArgs(trailingOnly=TRUE)

# log <- args[1]
table <- args[1]
log2fc <- args[2]
pvalue <- args[3]
fpkm_filt <- args[4]
out1 <- args[5]
d <- args[6]

# for (a in args) {
#     print(a)
# }

# log_file <- file(log, open = "wt")

# Redirect output and messages to the log file
# sink(log_file)
# sink(log_file, type = "message")

# Source the custom functions from the same directory as the script
source(file.path(d, "custom_functions.R"))
library(dplyr)


#-----------------------------------------------------------------------------
# Annot DE analysis and add fpkm information
#-----------------------------------------------------------------------------
contrast <- read.delim(table)

log2fc    <- as.numeric(log2fc)
pval      <- as.numeric(pvalue)
fpkm_filt <- as.numeric(fpkm_filt)

contrast_annot <- contrast %>% 
  Annot_DE(log2FC = log2fc, padjust = pval, fpkm = fpkm_filt) %>%
  dplyr::select(-baseMean, -lfcSE, -pvalue)

write.table( contrast_annot, file=out1, sep = "\t", quote = F, row.names = F )