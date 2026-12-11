library(tidyverse)
library(clusterProfiler)
library(ReactomePA)
library(org.Hs.eg.db)
library(org.Mm.eg.db)
library(openxlsx)
library(msigdbr)

args = commandArgs(trailingOnly=TRUE)

filtered_deg<-args[1]
genome<-args[2]
enrich_pval<-args[3]
enrich_qval<-args[4]
set_universe<-args[5]
fpkm<-args[6]
out1<-args[7]
d<-args[8]

DEA_annot<-read.delim(filtered_deg)

enrich_pval<- as.numeric(enrich_pval)
enrich_qval <- as.numeric(enrich_qval)
set_universe<-as.logical(set_universe)
fpkm<-as.numeric(fpkm)

source(file.path(d, "custom_functions.R"))

#------------------------------------------------------------------------------------------
# Read files and parameters
#------------------------------------------------------------------------------------------


# Set mouse or human references for the databases
if (genome == "mouse") { 
  kegg.genome <- "mmu"
  pa.genome   <- "mouse"
  db          <- "org.Mm.eg.db"
  m_df.h      <- msigdbr(species = "Mus musculus", category = "H") %>%
                   dplyr::select(gs_name, entrez_gene) %>%
                   as.data.frame()
  m_df.c2     <- msigdbr(species = "Mus musculus", category = "C2") %>%
                   dplyr::select(gs_name, entrez_gene) %>%
                   as.data.frame()
} else if (genome == "human") {
  kegg.genome <- "hsa"
  pa.genome   <- "human"
  db          <- "org.Hs.eg.db"
  m_df.h      <- msigdbr(species = "Homo sapiens", category = "H") %>%
                   dplyr::select(gs_name, entrez_gene) %>%
                   as.data.frame()
  m_df.c2     <- msigdbr(species = "Homo sapiens", category = "C2") %>%
                   dplyr::select(gs_name, entrez_gene) %>%
                   as.data.frame()
}

#------------------------------------------------------------------------------------------
# Prepare data
#------------------------------------------------------------------------------------------
# Get UP and DOWN-regulated 
UP <- DEA_annot %>% 
  dplyr::filter(DEG == "Upregulated") %>% 
  dplyr::select(Geneid) %>% 
  pull %>%
  bitr(fromType = "SYMBOL",toType = c("ENTREZID"), OrgDb = db) %>%
  pull(ENTREZID)

DWN <- DEA_annot %>% 
  dplyr::filter(DEG == "Downregulated") %>% 
  dplyr::select(Geneid) %>% 
  pull %>%
  bitr(fromType = "SYMBOL",toType = c("ENTREZID"), OrgDb = db) %>%
  pull(ENTREZID)

# Get universe of genes. Genes that have been considered for differential expression.
if (set_universe == TRUE) {
  universe <- DEA_annot %>%
    mutate(max_fpkm = purrr::reduce(dplyr::select(., contains("_FPKM")), pmax)) %>%
    dplyr::filter(max_fpkm > fpkm) %>%
    dplyr::select(Geneid) %>% 
    pull %>%
    bitr(fromType = "SYMBOL", toType = c("ENTREZID"), OrgDb = db) %>%
    pull(ENTREZID)
} else {
  universe <- DEA_annot %>%
    dplyr::select(Geneid) %>% 
    pull %>%
    bitr(fromType = "SYMBOL", toType = c("ENTREZID"), OrgDb = db) %>%
    pull(ENTREZID)
}

#------------------------------------------------------------------------------------------
# Perform enrichments
#------------------------------------------------------------------------------------------
UP.go      <- goEnrichment(UP, ont = "BP", db = db, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe)
DWN.go     <- goEnrichment(DWN, ont = "BP", db = db, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe)
#UP.kegg    <- KEGGenrichment(UP, org = kegg.genome, db = db, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe)
#DWN.kegg   <- KEGGenrichment(DWN, org = kegg.genome, db = db, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe)
UP.pa      <- PAenrichment(UP, org = pa.genome, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe)
DWN.pa     <- PAenrichment(DWN, org = pa.genome, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe)
UP.msig_h  <- msig_db_enrichment(UP, db = db, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe, term2gene = m_df.h)
DWN.msig_h <- msig_db_enrichment(DWN, db = db, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe, term2gene = m_df.h)
UP.msig_c2 <- msig_db_enrichment(UP, db = db, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe, term2gene = m_df.c2)
DWN.msig_c2<- msig_db_enrichment(DWN, db = db, pvalue = enrich_pval, qvalue = enrich_qval, universe = universe, term2gene = m_df.c2)
GSEA.hall  <- GSEA_enrichment(DEA_annot, paste0(d, "/../resources/h.all.v6.2.symbols.gmt"))
GSEA.c2all <- GSEA_enrichment(DEA_annot, paste0(d, "/../resources/c2.all.v6.2.symbols.gmt"))
GSEA.c3tft <- GSEA_enrichment(DEA_annot, paste0(d, "/../resources/c3.tft.v6.2.symbols.gmt"))


#------------------------------------------------------------------------------------------
# save outputs to xls
#------------------------------------------------------------------------------------------
get_enrich_result <- function(obj) {
  if (inherits(obj, "enrichResult")) {
    result <- obj@result
  } else if (is.data.frame(obj)) {
    result <- obj
  } else {
    return(tibble::tibble(p.adjust = numeric(0)))
  }

# Return empty df if result doesn't have the needed column
  if (!"p.adjust" %in% colnames(result)) {
    return(tibble::tibble(p.adjust = numeric(0)))
  }

  return(result)
}

head(UP)
head(universe)
head(get_enrich_result(UP.go))
list_of_datasets <- list( "GO Upregulated"                 = get_enrich_result(UP.go) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(), 
                          "GO Downregulated"               = get_enrich_result(DWN.go) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(),
                          #"KEGG Upregulated"               = get_enrich_result(UP.kegg) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(),
                          #"KEGG Downregulated"             = get_enrich_result(DWN.kegg) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(),
                          "Reactome Upregulated"           = get_enrich_result(UP.pa) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(),
                          "Reactome Downregulated"          = get_enrich_result(DWN.pa) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(),
                          "MSigDB_Hallmarks Upregulated"   = get_enrich_result(UP.msig_h) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(),
                          "MSigDB_Hallmarks Downregulated" = get_enrich_result(DWN.msig_h) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(),
                          "MSigDB_C2all Upregulated"       = get_enrich_result(UP.msig_c2) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(),
                          "MSigDB_C2all Downregulated"     = get_enrich_result(DWN.msig_c2) %>% dplyr::filter(p.adjust < !!enrich_pval) %>% add_row(),                          
                          "GSEA Hallmarks"                 = GSEA.hall %>% dplyr::filter(padj < 0.25) %>% dplyr::select(-c(leadingEdge,nMoreExtreme)) %>% arrange(pval) %>% add_row(),
                          "GSEA c2all"                     = GSEA.c2all %>% dplyr::filter(padj < 0.25) %>% dplyr::select(-c(leadingEdge,nMoreExtreme)) %>% arrange(pval) %>% add_row(),
                          "GSEA c3tft"                     = GSEA.c3tft %>% dplyr::filter(padj < 0.25) %>% dplyr::select(-c(leadingEdge,nMoreExtreme)) %>% arrange(pval) %>% add_row()
                          )

write.xlsx(list_of_datasets, file = out1)
