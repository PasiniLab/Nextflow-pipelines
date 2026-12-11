# ORDER: parse - log - library()

#################
## Read inputs ##
#################
args = commandArgs(trailingOnly=TRUE)

log <- args[1]
rds <- args[2]
group1 <- args[3]
group2 <-args[4]

lfcShrink <- args[5]
sample_params <- args[6]
exclude_params <- args[7]
fpkm <- args[8]
annot <- args[9]
column_used <- args[10]
column_toAdd <- args[11]
name_annotation <- args[12]
table <- args[13]
ma_plot <- args[14]
pval_hist <- args[15]
d <- args[16]


# for (a in args) {
#     print(a)
# }

#####################
# log file creation #
#####################

log_file <- file(log, open = "wt")  # 'wt' will create the file if it doesn't exist

# Redirect output and messages to the log file
sink(log_file)
sink(log_file, type = "message")

library("DESeq2")
library("IHW")
library("apeglm")
library("dplyr")
library("ggplot2")
library("tibble")
library("tidyr")

# Source the custom functions from the same directory as the script
source(file.path(d, "custom_functions.R"))


#------------------------------------------------------------------------------------------
# Read data and set contrast
#------------------------------------------------------------------------------------------
dds      <- readRDS(rds)
# contrast <- gsub(pattern = " ", replacement = "_", set_contrast)

#set_contrast is in the form CTR_T vs CTR_NT so if we split considering " " we have set_contrast[1]=CTR_T, set_contrast[3]=CTR_NT

contrast <- paste("condition_", group1, "_vs_", group2, sep = "")

# Set as reference for the GLM model the sample that is going to act as a control in the contrast
dds$condition <- relevel(dds$condition, group2)
dds           <- nbinomWaldTest(dds)



#------------------------------------------------------------------------------------------
# Apply IHW to weight p-values based on baseMean
#------------------------------------------------------------------------------------------
# https://bioconductor.org/packages/release/bioc/vignettes/IHW/inst/doc/introduction_to_ihw.html
res <- results(dds, name=contrast, filterFun = ihw, alpha = 0.05)


#------------------------------------------------------------------------------------------
# Shrink fold changes with apeglm method of DESeq2 if it was set in config file.
#------------------------------------------------------------------------------------------
do_lfcShrink <- as.logical(lfcShrink)

if (do_lfcShrink == TRUE) {
  # https://academic.oup.com/bioinformatics/advance-article/doi/10.1093/bioinformatics/bty895/5159452
  res <- lfcShrink(dds = dds, coef = contrast, res = res, type = "apeglm")
}

#-----------------------------------------------------------------------------
# Read fpkm table and calculate the average of replicates
#-----------------------------------------------------------------------------
# Get samples from the conditions of the contrast


colData <- read.table(sample_params, header=TRUE, fill = TRUE)
colData <- distinct(colData, sample, .keep_all = TRUE)

# Remove unwanted samples (outliers, for example)
if(!is.null(exclude_params) && exclude_params != "NULL") {
    exclude_vec <- unlist(strsplit(exclude_params, split = "\\s*,\\s*"))

    stopifnot(all(exclude_vec %in% colData$sample))

    colData <- colData %>% filter( !sample %in% exclude_vec )
}

colData <- colData %>%
  filter( condition %in% c(group1,group2) ) 

if(!is.null(exclude_params)) {
    colData <- colData %>% filter( !sample %in% exclude_params )
}

fpkm <- read.delim(fpkm, header = TRUE, check.names = FALSE)

fpkm_table <- fpkm %>%
  pivot_longer(cols =  -"Geneid") %>%
  filter(name %in% colData$sample) %>%
  left_join(colData, by = c("name" = "sample")) %>%
  group_by(condition, Geneid) %>%
  summarise(FPKM = mean(value)) %>%
  ungroup %>%
  mutate(condition = paste(condition, "_FPKM", sep = "")) %>%
  pivot_wider(names_from = condition,
              values_from = FPKM)


#------------------------------------------------------------------------------------------
# Tidy output: Merge FPKM data, sort by p-value, Geneid to column, round to 2 deciamls
#------------------------------------------------------------------------------------------
res.tidy <- as.data.frame(res) %>%
  rownames_to_column(var = "Geneid") %>%
  left_join(fpkm_table) %>%
  arrange(padj) %>%
  mutate_at(vars(-Geneid, -pvalue, -padj), list(~ round(., 2))) %>%
# Transform padj values that are 1 to NA (just to make nicer the volcano),
# this was the default behaviour of DESeq2, but IHW doesn't do it
  mutate(padj = ifelse(padj == 1, NA, padj)) 


#-----------------------------------------------------------------------------
# Add other annotations (ENSEMBL, ENTREZ...)
#-----------------------------------------------------------------------------
if(!is.null(annot)) {
  file     <- as.character(annot)
  col_used <- as.numeric(column_used)
  col_add  <- as.numeric(column_toAdd)
  name_add <- as.character(name_annotation)

  res.tidy <- read.delim(file, skip = 1, header = FALSE) %>%
                select(!!col_used, !!col_add) %>%
                setNames(c("Geneid", name_add)) %>%
                right_join(res.tidy) %>%
                # Remove any potential duplicates due to
                # the addition of the new annotation
                distinct(Geneid, .keep_all = TRUE) %>%
                arrange(padj) # Sort by pvalue because this changes this order
                
}

#-----------------------------------------------------------------------------
# Save data and plot log2fc with plotMA from deseq2. Save pvalue distribution
#-----------------------------------------------------------------------------
# store results
pdf(ma_plot)
plotMA(res, ylim=c(-4,4))
dev.off()

pdf(pval_hist)
qplot(res.tidy$pvalue, xlab = "p-value", ylab = "count")
dev.off()

write.table( res.tidy, file = table, sep = "\t", quote = F, row.names = F ) 
