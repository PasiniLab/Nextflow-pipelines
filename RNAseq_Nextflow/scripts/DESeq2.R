#################
## Read inputs ##
#################
args = commandArgs(trailingOnly=TRUE)

parse.arguments <- function(args) {
    input <- NA
    sample_params <- NA
    exclude_params <- NA
    out1 <- NA
    out2 <- NA

    # Parse arguments   
	for (each.arg in args) {
		
		if (grepl('^-c=',each.arg)) { 

            arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				input <- arg.split[2] 
			} else {
				stop('No raw counts files has been provided for parameter -c=')
			}

        } else if (grepl('^-s=',each.arg)) { 

            arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				sample_params <- arg.split[2] 
			} else {
				stop('No sample sheet has been provided for parameter -s=')
			}

        } else if (grepl('^-e=',each.arg)) { #-e=<exclude.list>
			
			arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =

			if (! is.na(arg.split[2]) && arg.split[2] != "NULL") {
				exclude_params <- arg.split[2]
			} else {
				exclude_params <- NULL
			}

        } else if (grepl('^-out1=',each.arg)) { #-out1=<rds.file>
			
			arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				out1 <- arg.split[2] 
			} else {
				stop('No rds file name provided for parameter -out1=')
			}

        } else if (grepl('^-out2=',each.arg)) { #-out2=<normalized_counts.file>
			
			arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				out2 <- arg.split[2] 
			} else {
				stop('No normalized counts file name provided for parameter -out2=')
			}
			
		}  
    }
    return(list(input=input, exclude_params=exclude_params, sample_params=sample_params, out1=out1, out2=out2))
}

iparams <- parse.arguments(args)

cat(
  "input:", iparams$input, "\n",
  "exclude_params:", iparams$exclude_params, "\n",
  "sample_params:", iparams$sample_params, "\n",
  "out1:", iparams$out1, "\n",
  "out2:", iparams$out2, "\n"
)

library(DESeq2)
library(dplyr)
library(tibble)


#------------------------------------------------------------------------------------------
# Read count table
#------------------------------------------------------------------------------------------
counts <- read.delim(iparams$input, check.names = FALSE) %>%
    column_to_rownames("Geneid")


#------------------------------------------------------------------------------------------
# DESeq2 workflow
#------------------------------------------------------------------------------------------
colData <- read.table(iparams$sample_params, header=TRUE, fill = TRUE)
# Remove unwanted samples (outliers, for example)

if (!is.null(iparams$exclude_params) && iparams$exclude_params != "NULL") {
    exclude_vec <- unlist(strsplit(iparams$exclude_params, "\\s*,\\s*"))

    stopifnot(all(exclude_vec %in% colData$sample))

    colData <- colData %>%
      dplyr::filter(!sample %in% exclude_vec)
}

# Collapse duplicated metadata safely
colData_unique <- colData %>%
  dplyr::distinct(sample, .keep_all = TRUE)

# Enforce correctness
stopifnot(!anyDuplicated(colData_unique$sample))

colData_unique$condition <- factor(colData_unique$condition)
rownames(colData_unique) <- colData_unique$sample

# Align counts
counts_ordered <- counts[, rownames(colData_unique), drop = FALSE]
stopifnot(identical(colnames(counts_ordered), rownames(colData_unique)))

dds <- DESeqDataSetFromMatrix(
  countData = counts_ordered,
  colData   = colData_unique,
  design    = ~ condition
)
dds <- DESeq(dds)

#### Median of ratios method
#norm_counts <- counts(dds, normalized = T) %>% 
#                data.frame %>% 
#                round(3) %>% 
#                rownames_to_column(var = "Geneid")

#### Regularized Log Transformation
rlog_counts <- rlog(dds, blind = FALSE)

norm_counts_rlog <- assay(rlog_counts) %>%  
  data.frame %>% 
  round(3) %>% 
  rownames_to_column(var = "Geneid")


#------------------------------------------------------------------------------------------
# Save output
#------------------------------------------------------------------------------------------
#write.table(norm_counts, snakemake@output[["norm_counts"]], sep = "\t", quote = F, row.names = FALSE)

cat("Output files expected:\n")
cat("out1 (RDS):", iparams$out1, "\n")
cat("out2 (normalized counts):", iparams$out2, "\n")

write.table(norm_counts_rlog, iparams$out2, sep = "\t", quote = F, row.names = FALSE)
saveRDS(dds, file=iparams$out1)
