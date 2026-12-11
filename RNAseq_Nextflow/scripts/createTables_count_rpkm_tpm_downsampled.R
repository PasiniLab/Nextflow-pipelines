# This script is a little bit different from the other createTables because
# we need to have a matrix with all samples to perform the downsampling.
# In the other script fpkm and tpm are first calculated for every sample
# and later the different data.frames are merged. Here first we have to merge
# all the counts and then perform the downsampling and fpkm/tpm.

library(dplyr)
library(tibble)

#################
## Read inputs ##
#################
args = commandArgs(trailingOnly=TRUE)

parse.arguments <- function(args) {
    d <- NA
    input <- NA
    exclude <- NA
	seed <- NA
    out1 <- NA
    out2 <- NA
    out3 <- NA

    # Parse arguments   
	for (each.arg in args) {
		
		if (grepl('^-d=',each.arg)) { #-d=<d.dir>

            arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				d <- arg.split[2] # second part is d.dir
			} else {
				stop('No external script folder provided for parameter -d=')
			}

        } else if (grepl('^-i=',each.arg)) { #-i=<input.list>

            arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				input <- strsplit((arg.split[2]), ",")[[1]] # second part is input.file
			} else {
				stop('No list of .featureCount files has been provided for parameter -i=')
			}

        } else if (grepl('^-s=',each.arg)) { #-s=<seed.value>

            arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				seed <- as.numeric(arg.split[2])
			} else {
				stop('No seed has been provided for parameter -s=')
			}

        } else if (grepl('^-e=',each.arg)) { #-e=<exclude.list>
			
			arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =

			if (! is.na(arg.split[2]) && arg.split[2] != "NULL") {
				exclude <- arg.split[2]
			} else {
				exclude <- NULL
			}

        } else if (grepl('^-out1=',each.arg)) { #-out1=<Raw_counts.file>
			
			arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				out1 <- arg.split[2] # second part is Raw_counts.file
			} else {
				stop('No Raw_counts file name provided for parameter -out1=')
			}

        } else if (grepl('^-out2=',each.arg)) { #-out2=<fpkm.file>
			
			arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				out2 <- arg.split[2] # second part is fpkm.file
			} else {
				stop('No fpkm file name provided for parameter -out2=')
			}
			
        } else if (grepl('^-out3=',each.arg)) { #-out3=<tpm.file>
			
			arg.split <- strsplit(each.arg,'=',fixed=TRUE)[[1]] # split on =
			if (! is.na(arg.split[2]) ) {
				out3 <- arg.split[2] # second part is tpm.file
			} else {
				stop('No tpm file name provided for parameter -out3=')
			}
			
		}  
    }
    return(list(d=d, input=input, exclude=exclude, out1=out1, out2=out2, out3=out3, seed=seed))
}

iparams <- parse.arguments(args)

# Source the custom functions from the same directory as the script
source(file.path(iparams$d, "custom_functions.R"))


# set seed
set.seed(iparams$seed)


sample_names <- iparams$input %>%
  basename() %>%
  sub("\\.featureCounts$", "", .)


#------------------------------------------------------------------------------------------
# Preapre count table
#------------------------------------------------------------------------------------------
counts <- iparams$input %>%
  purrr::map(read.delim, header = TRUE, skip = 1) %>% # Ignore first line of featureCounts output
  purrr::map(select, 1,6,7) %>% # Select geneid, length and counts
  purrr::map(setNames, c("Geneid", "Length", "Counts"))  %>%
  plyr::join_all(type='inner', by = c("Geneid", "Length")) %>%
  setNames(c("Geneid", "Length", sample_names))


#------------------------------------------------------------------------------------------
# Remove excluded samples in case they are defined in config file prior to downsample
#------------------------------------------------------------------------------------------

exclude_vec <- character(0)

if (!is.null(iparams$exclude) && iparams$exclude != "NULL") {
    exclude_vec <- unlist(strsplit(iparams$exclude, split = "\\s*,\\s*"))
    stopifnot(all(exclude_vec %in% colnames(counts)))
    counts <- counts %>% select(-one_of(exclude_vec))
}

sample_names <- setdiff(sample_names, exclude_vec)

#------------------------------------------------------------------------------------------
# Downsample counts and calculate fpkm / tpm
#------------------------------------------------------------------------------------------
# Downsample count matrix to the sample with less reads
counts_downsampled <- cbind(
  select(counts, Geneid, Length),
  Down_Sample_Matrix( select(counts, -Geneid, -Length) )
)

fpkm_downsampled <- counts_downsampled %>%
  mutate_at( vars(sample_names), list(~ do_fpkm(., Length)) ) %>%
  select(-Length)


tpm_downsampled <- counts_downsampled %>%
  mutate_at( vars(sample_names), list(~ do_tpm(., Length)) ) %>%
  select(-Length)

counts_downsampled <- select(counts_downsampled, - Length)


#------------------------------------------------------------------------------------------
# Write output
#------------------------------------------------------------------------------------------
write.table(counts_downsampled, iparams$out1, sep = "\t", quote = F, row.names = FALSE)
write.table(fpkm_downsampled, iparams$out2, sep = "\t", quote = F, row.names = FALSE)
write.table(tpm_downsampled, iparams$out3, sep = "\t", quote = F, row.names = FALSE)