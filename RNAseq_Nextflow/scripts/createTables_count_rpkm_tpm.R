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
    return(list(d=d, input=input, exclude=exclude, out1=out1, out2=out2, out3=out3))
}

iparams <- parse.arguments(args)

# Source the custom functions from the same directory as the script
source(file.path(iparams$d, "custom_functions.R"))


#------------------------------------------------------------------------------------------
# Prepare count table
#------------------------------------------------------------------------------------------
read_files <- iparams$input %>%
  purrr::map(read.delim, header = TRUE, skip = 1) %>%
  purrr::map(select, 1,6,7) %>% # Select geneid, length and counts
  purrr::map(setNames, c("Geneid", "Length", "Counts")) %>%
  purrr::map(~ mutate(.x, fpkm = do_fpkm(Counts,Length))) %>%
  purrr::map(~ mutate(.x, tpm  = do_tpm(Counts,Length)))


sample_names <- iparams$input %>%
  basename() %>%
  sub("\\.featureCounts$", "", .)                             # drop extension


# Create a df with raw counts, fpkm and tpm
counts <- read_files %>%
  purrr::map(select, Geneid, Counts) %>%
  plyr::join_all(type='inner', by = "Geneid") %>% 
  setNames(c("Geneid", sample_names))

fpkm <- read_files %>%
  purrr::map(select, Geneid, fpkm) %>%
  plyr::join_all(type='inner', by = "Geneid") %>% 
  setNames(c("Geneid", sample_names))

tpm <- read_files %>%
  purrr::map(select, Geneid, tpm) %>%
  plyr::join_all(type='inner', by = "Geneid") %>% 
  setNames(c("Geneid", sample_names)) 


#------------------------------------------------------------------------------------------
# Remove excluded samples in case they are defined in config file
#------------------------------------------------------------------------------------------

if (!is.null(iparams$exclude) && iparams$exclude != "NULL") {
    exclude_vec <- unlist(strsplit(iparams$exclude, "\\s*,\\s*"))

	stopifnot(all(exclude_vec %in% colnames(counts)))
    stopifnot(all(exclude_vec %in% colnames(fpkm)))
    stopifnot(all(exclude_vec %in% colnames(tpm)))
	
    counts <- counts %>% select(-one_of(exclude_vec))
	fpkm   <- fpkm %>% select(-one_of(exclude_vec))
    tpm    <- tpm %>% select(-one_of(exclude_vec))
}



#------------------------------------------------------------------------------------------
# Write output
#------------------------------------------------------------------------------------------
write.table(counts, iparams$out1, sep = "\t", quote = F, row.names = FALSE)
write.table(fpkm, iparams$out2, sep = "\t", quote = F, row.names = FALSE)
write.table(tpm, iparams$out3, sep = "\t", quote = F, row.names = FALSE)