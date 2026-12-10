##########################
## package installation
##########################
library(rehh)
install.packages('R.utils')
library(readxl)
library(ggplot2)
library(tidyverse)

############################################################
## loop for running iPS and XP-EHH by chromosome ##
############################################################

## for Atlantic dataset
chrlist <- c()
n <- 20
xplist <- vector("list", length = n)
rsblist <- vector("list", length = n)
# make list of chromosome names

for (i in 1:n) {
  chrom <- ifelse(i < 10, paste("Chr0",i, sep=""), paste("Chr",i, sep=""))
  chrlist[i] <- chrom
}

# iPS, XP-EHH, Rsb loop
for (i in 1:n){
  # pop 1
  dune_hh <- data2haplohh(hap_file = "dune_atl_phased.vcf.gz",
                         polarize_vcf = FALSE, chr.name = chrlist[i],
  )
  # pop 2
  inland_hh <- data2haplohh(hap_file = "inland_atl_phased.vcf.gz",
                          polarize_vcf = FALSE, chr.name = chrlist[i],
  )
  
  # filter on MAF
  dune_hh_f <- subset(dune_hh, min_maf = 0.001)
  inland_hh_f <- subset(inland_hh, min_maf = 0.001)
  
  # perform scans
  dune_scan <- scan_hh(dune_hh_f, polarized = FALSE)
  inland_scan <- scan_hh(inland_hh_f, polarized = FALSE)
  
  # perform xp-ehh
  dune_inland <- ies2xpehh(dune_scan, inland_scan,
                        popname1 = "Dune", popname2 = "Inland")
  # perform Rsb
  rsb_dune_inland <- ines2rsb(scan_pop1 = dune_scan,
                           scan_pop2 = inland_scan,
                           popname1 = "Dune",
                           popname2 = "Inland")
  
  xplist[[i]] <- dune_inland
  rsblist[[i]] <- rsb_dune_inland
}

xpehh_wg_atl <- do.call(rbind, xplist)
rsb_wg_atl <- do.call(rbind, rsblist)

xpehh_p_atl <- quantile(xpehh_wg_atl$LOGPVALUE, 0.9995, na.rm = TRUE)
rsb_p_atl <- quantile(rsb_wg_atl[4], 0.9995, na.rm = TRUE)

## for Gulf dataset
chrlist <- c()
n <- 20
xplist <- vector("list", length = n)
rsblist <- vector("list", length = n)
# make list of chromosome names

for (i in 1:n) {
  chrom <- ifelse(i < 10, paste("Chr0",i, sep=""), paste("Chr",i, sep=""))
  chrlist[i] <- chrom
}

# iPS, XP-EHH, Rsb loop
for (i in 1:n){
  # pop 1
  dune_hh <- data2haplohh(hap_file = "dune_gulf_phased.vcf.gz",
                          polarize_vcf = FALSE, chr.name = chrlist[i],
  )
  # pop 2
  inland_hh <- data2haplohh(hap_file = "inland_gulf_phased.vcf.gz",
                            polarize_vcf = FALSE, chr.name = chrlist[i],
  )
  
  # filter on MAF
  dune_hh_f <- subset(dune_hh, min_maf = 0.001)
  inland_hh_f <- subset(inland_hh, min_maf = 0.001)
  
  # perform scans
  dune_scan <- scan_hh(dune_hh_f, polarized = FALSE)
  inland_scan <- scan_hh(inland_hh_f, polarized = FALSE)
  
  # perform xp-ehh
  dune_inland <- ies2xpehh(dune_scan, inland_scan,
                           popname1 = "Dune", popname2 = "Inland")
  # perform Rsb
  rsb_dune_inland <- ines2rsb(scan_pop1 = dune_scan,
                              scan_pop2 = inland_scan,
                              popname1 = "Dune",
                              popname2 = "Inland")
  
  xplist[[i]] <- dune_inland
  rsblist[[i]] <- rsb_dune_inland
}

xpehh_wg_gulf <- do.call(rbind, xplist)
rsb_wg_gulf <- do.call(rbind, rsblist)

xpehh_p_gulf <- quantile(xpehh_wg_gulf$LOGPVALUE, 0.9995, na.rm = TRUE)
rsb_p_gulf <- quantile(rsb_wg_gulf[4], 0.9995, na.rm = TRUE)

#####################
## Manhattan plots
#####################
# Atlantic
colnames(xpehh_wg_atl) <- c("CHR", "POSITION", "XPEHH_dune_inland", "LOGPVALUE")
manhattanplot(xpehh_wg_atl,
              main = "XP-EHH (Atlantic Dune x Inland Populations)",
              pval = TRUE,
              threshold = xpehh_p_atl)
#cr = cand_regions_xp_gulf)
manhattanplot(rsb_wg_atl,
              main = "Rsb (Atlantic Dune x Inland Populations)",
              pval = TRUE,
              threshold = rsb_p_atl)

# Gulf
colnames(xpehh_wg_gulf) <- c("CHR", "POSITION", "XPEHH_dune_inland", "LOGPVALUE")
manhattanplot(xpehh_wg_gulf,
              main = "XP-EHH (Gulf Dune x Inland Populations)",
              pval = TRUE,
              threshold = xpehh_p_gulf)
              #cr = cand_regions_xp_gulf)
manhattanplot(rsb_wg_gulf,
              main = "Rsb (Gulf Dune x Inland Populations)",
              pval = TRUE,
              threshold = rsb_p_gulf)

#####################################
## scanning for candidate regions
#####################################
# Atlantic
cand_regions_xp_atl <- calc_candidate_regions(xpehh_wg_atl, threshold = xpehh_p_atl,
                                          window_size = 50000, overlap = 10000,
                                          min_n_extr_mrk = 3, pval = TRUE, ignore_sign = TRUE) %>%
  dplyr::select(CHR, START, END) 

write_tsv(cand_regions_xp_atl, "XPEHH_cand_regions_atl.tsv")                                          

cand_regions_rsb_atl <-  calc_candidate_regions(rsb_wg_atl, threshold = rsb_p_atl,
                                                 window_size = 50000, overlap = 10000,
                                                 min_n_extr_mrk = 3, pval = TRUE, ignore_sign = TRUE) %>%
  dplyr::select(CHR, START, END)                         

write_tsv(cand_regions_rsb_atl, "Rsb_cand_regions_atl.tsv")

# Gulf
cand_regions_xp_gulf <- calc_candidate_regions(xpehh_wg_gulf, threshold = xpehh_p_gulf,
                                              window_size = 50000, overlap = 10000,
                                              min_n_extr_mrk = 3, pval = TRUE, ignore_sign = TRUE) %>%
  dplyr::select(CHR, START, END) 

write_tsv(cand_regions_xp_gulf, "XPEHH_cand_regions_gulf.tsv")                                          

cand_regions_rsb_gulf <-  calc_candidate_regions(rsb_wg_gulf, threshold = rsb_p_gulf,
                                                window_size = 50000, overlap = 10000,
                                                min_n_extr_mrk = 3, pval = TRUE, ignore_sign = TRUE) %>%
  dplyr::select(CHR, START, END)                         

write_tsv(cand_regions_rsb_gulf, "Rsb_cand_regions_gulf.tsv")

######################################################
## import gene annotations and create background set
######################################################

# read in the gff
gff <-  read_table("Ilex_Hap1.filter.gff3", col_names = FALSE, comment = "#")
# subset and clear up the gff - add names
colnames(gff) <- c("chr", "source", "feature", "start", "end", "score",
                   "strand", "frame", "attribute")

# select genes only
gene_gff <- gff %>% 
  filter(feature == "gene")

# make a gene mid point variable
gene_gff <- gene_gff %>% 
  mutate(mid = start + (end-start)/2)

## Add functional annotations from DIAMOND BLAST ##
blast_results <- read_tsv("gene_annotations_swissprot.txt", col_names = FALSE)
colnames(blast_results) <- c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore")
blast_results_1 <- blast_results %>% 
  distinct(qseqid, .keep_all = TRUE)
blast_results_1 %>%
  select(sseqid) %>%
  write_tsv("ann_gis.txt")
gene_gff <- gff %>% 
  filter(feature == "gene") %>%
  arrange(start, end)

gene_gff <- separate_wider_delim(gene_gff, cols = attribute, delim = ";", names = c("ID", "locus"))
gene_gff$ID <- substr(gene_gff$ID, 4, 16)
blast_results_1$qseqid <- substr(blast_results_1$qseqid, 1, 13)
ann_gene_gff <- gene_gff %>% 
  mutate(ann = blast_results_1[match(gene_gff$ID,blast_results_1$qseqid),2])
ann_gene_gff <- ann_gene_gff %>%
  mutate(ann = paste("Name=",ann$sseqid, sep = ""))
ann_gene_gff <- ann_gene_gff %>%
  mutate(attribute = paste(ID,locus,ann, sep=";"))

# make background gene set 
random_gene_gff <- ann_gene_gff[sample(nrow(ann_gene_gff), 5000), ]
random_gene_gff$ann <- substr(random_gene_gff$ann, 6, 1000)
write_tsv(random_gene_gff, "background_gene_set5000.tsv", col_names = FALSE)

#######################################
## find genes in region (XP-EHH) ##
#######################################

## read in EHH/Rsb candidate regions/SNPs ##

EHH_regions_atl <- read_tsv("XPEHH_cand_regions_atl.tsv")
EHH_regions_gulf <- read_tsv("XPEHH_cand_regions_gulf.tsv")
rsb_regions_atl <- read_tsv("Rsb_cand_regions_atl.tsv")
rsb_regions_gulf <- read_tsv("Rsb_cand_regions_gulf.tsv")

# Atlantic
atl_regions_list <- vector("list", length = nrow(EHH_regions_atl))
for (i in 1:nrow(EHH_regions_atl)) {
  chrom <- as.character(EHH_regions_atl[i,1])
  lower_bound <- as.numeric(EHH_regions_atl[i,2]-1000)
  upper_bound <- as.numeric(EHH_regions_atl[i,3]+1000)
  hits <- ann_gene_gff %>% 
    filter(chr == chrom, end > lower_bound, start < upper_bound)
  atl_regions_list[[i]] <- hits
}  
# Gulf
gulf_regions_list <- vector("list", length = nrow(EHH_regions_gulf))
for (i in 1:nrow(EHH_regions_gulf)) {
  chrom <- as.character(EHH_regions_gulf[i,1])
  lower_bound <- as.numeric(EHH_regions_gulf[i,2]-1000)
  upper_bound <- as.numeric(EHH_regions_gulf[i,3]+1000)
  hits <- ann_gene_gff %>% 
    filter(chr == chrom, start > lower_bound, end < upper_bound)
  gulf_regions_list[[i]] <- hits
}  

# bind lists of genes together and remove duplicates
gene_hits_regions_atl <- bind_rows(atl_regions_list)
length(gene_hits_regions_atl$attribute[duplicated(gene_hits_regions_atl$attribute)])
gene_hits_regions_atl <- gene_hits_regions_atl[!duplicated(gene_hits_regions_atl$attribute),]
gene_hits_regions_atl$ann <- substr(gene_hits_regions_atl$ann, 6, 1000)
gene_hits_regions_atl$ann <- substr(gene_hits_regions_atl$ann,1,nchar(gene_hits_regions_atl$ann)-2)
write_tsv(gene_hits_regions_atl, "EHHatl_gene_hits_byregions.tsv")

gene_hits_regions_gulf <- bind_rows(gulf_regions_list)
length(gene_hits_regions_gulf$attribute[duplicated(gene_hits_regions_gulf$attribute)])
gene_hits_regions_gulf <- gene_hits_regions_gulf[!duplicated(gene_hits_regions_gulf$attribute),]
gene_hits_regions_gulf$ann <- substr(gene_hits_regions_gulf$ann, 6, 1000)
gene_hits_regions_gulf$ann <- substr(gene_hits_regions_gulf$ann,1,nchar(gene_hits_regions_gulf$ann)-2)
write_tsv(gene_hits_regions_gulf, "EHHgulf_gene_hits_byregions.tsv")  

#######################################
## find genes in region (Rsb) ##
#######################################
atl_regions_list <- vector("list", length = nrow(rsb_regions_atl))
for (i in 1:nrow(rsb_regions_atl)) {
  chrom <- as.character(rsb_regions_atl[i,1])
  lower_bound <- as.numeric(rsb_regions_atl[i,2]-1000)
  upper_bound <- as.numeric(rsb_regions_atl[i,3]+1000)
  hits <- ann_gene_gff %>% 
    filter(chr == chrom, start > lower_bound, end < upper_bound)
  atl_regions_list[[i]] <- hits
}  

gulf_regions_list <- vector("list", length = nrow(rsb_regions_gulf))
for (i in 1:nrow(rsb_regions_gulf)) {
  chrom <- as.character(rsb_regions_gulf[i,1])
  lower_bound <- as.numeric(rsb_regions_gulf[i,2]-1000)
  upper_bound <- as.numeric(rsb_regions_gulf[i,3]+1000)
  hits <- ann_gene_gff %>% 
    filter(chr == chrom, start > lower_bound, end < upper_bound)
  gulf_regions_list[[i]] <- hits
}  

gene_hits_regions_atl <- bind_rows(atl_regions_list)
length(gene_hits_regions_atl$attribute[duplicated(gene_hits_regions_atl$attribute)])
gene_hits_regions_atl <- gene_hits_regions_atl[!duplicated(gene_hits_regions_atl$attribute),]
gene_hits_regions_atl$ann <- substr(gene_hits_regions_atl$ann, 6, 1000)
gene_hits_regions_atl$ann <- substr(gene_hits_regions_atl$ann,1,nchar(gene_hits_regions_atl$ann)-2)
write_tsv(gene_hits_regions_atl, "rsbatl_gene_hits_byregions.tsv")

gene_hits_regions_gulf <- bind_rows(gulf_regions_list)
length(gene_hits_regions_gulf$attribute[duplicated(gene_hits_regions_gulf$attribute)])
gene_hits_regions_gulf <- gene_hits_regions_gulf[!duplicated(gene_hits_regions_gulf$attribute),]
gene_hits_regions_gulf$ann <- substr(gene_hits_regions_gulf$ann, 6, 1000)
gene_hits_regions_gulf$ann <- substr(gene_hits_regions_gulf$ann,1,nchar(gene_hits_regions_gulf$ann)-2)
write_tsv(gene_hits_regions_gulf, "rsbgulf_gene_hits_byregions.tsv")  

########################################
## find genes around RDA SNPs ##
########################################
RDA_snps <- read.csv("rda_cand_snps_full.csv") # from RDA script 
RDA_snps$snp <- substr(RDA_snps$snp,1,nchar(RDA_snps$snp)-2)

RDA_snps_regions <- separate_wider_delim(RDA_snps, 
                                         cols = snp, delim = "_", names = c("CHROM", "POS"))
RDA_snps_regions$POS <- as.numeric(RDA_snps_regions$POS)
RDA_snps_regions <- RDA_snps_regions %>%
  mutate(START = POS - 7500,
         END = POS + 7500)

genes_list_rda <- vector("list", length = nrow(RDA_snps_regions))
for (i in 1:nrow(RDA_snps_regions)) {
  chrom <- as.character(RDA_snps_regions[i,3])
  lower_bound <- as.numeric(RDA_snps_regions[i,16])
  upper_bound <- as.numeric(RDA_snps_regions[i,17])
  hits <- ann_gene_gff %>% 
    filter(chr == chrom, end > lower_bound, start < upper_bound)
  genes_list_rda[[i]] <- hits
}  

# how many SNPs were found near genes? 
which_snps <- vector("list", length = length(genes_list_rda))
for (i in 1:length(genes_list_rda)) {
  l <- nrow(genes_list_rda[[i]])
  which_snps[i] <- l
}
which(which_snps != 0) %>%
  length()

gene_hits_RDA <- bind_rows(genes_list_rda)
length(gene_hits_RDA$attribute[duplicated(gene_hits_RDA$attribute)])
gene_hits_RDA <- gene_hits_RDA[!duplicated(gene_hits_RDA$attribute),]
gene_hits_RDA$ann <- substr(gene_hits_RDA$ann, 6, 1000)
gene_hits_RDA$ann <- substr(gene_hits_RDA$ann,1,nchar(gene_hits_RDA$ann)-2)
gene_hits_RDA %>%
  dplyr::select(ann) %>%
  write_tsv("RDA_GIs.tsv")
write_tsv(gene_hits_RDA, "RDA_gene_hits.tsv")

###########################################
## Quantifying overlap between gene sets ##
###########################################

rsb_genes_atl <- read_tsv("rsbatl_gene_hits_byregions.tsv")
rsb_genes_gulf <- read_tsv("rsbgulf_gene_hits_byregions.tsv")
ehh_genes_atl <- read_tsv("EHHatl_gene_hits_byregions.tsv")
ehh_genes_gulf <- read_tsv("EHHgulf_gene_hits_byregions.tsv")

# get EHH-Rsb overlap
rsb_ehh_atl <- inner_join(ehh_genes_atl,rsb_genes_atl)
rsb_ehh_gulf <- inner_join(ehh_genes_gulf,rsb_genes_gulf)

# get RDA-EHH overlap
EHH_atl_RDA_overlap <- inner_join(gene_hits_RDA, ehh_genes_atl)
EHH_gulf_RDA_overlap <- inner_join(gene_hits_RDA, ehh_genes_gulf)
write_tsv(EHH_atl_RDA_overlap, "EHH_atl_RDA_overlap.tsv")
write_tsv(EHH_gulf_RDA_overlap, "EHH_gulf_RDA_overlap.tsv")

# get RDA-Rsb overlap
Rsb_atl_RDA_overlap <- inner_join(gene_hits_RDA, rsb_genes_atl)
Rsb_gulf_RDA_overlap <- inner_join(gene_hits_RDA, rsb_genes_gulf)
write_tsv(Rsb_atl_RDA_overlap, "Rsb_atl_RDA_overlap.tsv")
write_tsv(Rsb_gulf_RDA_overlap, "Rsb_gulf_RDA_overlap.tsv")

# get Atl/Gulf EHH overlap
EHH_atl_gulf_overlap <- inner_join(ehh_genes_gulf, ehh_genes_atl)
# get Atl/Gulf Rsb overlap
Rsb_atl_gulf_overlap <- inner_join(rsb_genes_gulf, rsb_genes_atl)

# get all three
df_list_atl <- list(ehh_genes_atl,rsb_genes_atl,gene_hits_RDA)
df_list_gulf <- list(ehh_genes_gulf,rsb_genes_gulf,gene_hits_RDA)
triple_overlap_atl <- purrr::reduce(df_list_atl, inner_join)
triple_overlap_gulf <- purrr::reduce(df_list_gulf, inner_join)

# compile genes found in at least two sets 
candidate_genes_atl <- rbind(Rsb_atl_RDA_overlap,EHH_atl_RDA_overlap,rsb_ehh_atl) %>%
  unique() 
write_csv(candidate_genes_atl,"candidate_genes_Atlantic.csv")
candidate_genes_gulf <- rbind(Rsb_gulf_RDA_overlap,EHH_gulf_RDA_overlap,rsb_ehh_gulf) %>%
  unique() 
write_csv(candidate_genes_gulf,"candidate_genes_Gulf.csv")
############################################################################
## test whether RDA SNPs are more elevated in EHH stats than random SNPs ##
############################################################################
xpehh_wg_atl <- xpehh_wg_atl %>% mutate(snp = paste(CHR,"_",POSITION, sep=""))

RDA_in_xp <- xpehh_wg_atl %>% filter(snp %in% RDA_snps$snp)
mean(RDA_in_xp$LOGPVALUE, na.rm = TRUE)

random_xp <- xpehh_wg_atl[sample(nrow(xpehh_wg), 10000), ]
mean(random_xp$LOGPVALUE, na.rm = TRUE)

t.test(random_xp$XPEHH_dune_inland, RDA_in_xp$XPEHH_dune_inland)

####################
## Venn diagrams ##
####################
install.packages("ggVennDiagram")
library(ggVennDiagram)
library(purrr)
df_list <- list(ehh_genes_atl,rsb_genes_atl,gene_hits_RDA)
purrr::reduce(df_list, inner_join)
overlap <- calculate.overlap(
  x = list(
    "XP-EHH" = ehh_genes_atl, 
    "Rsb" = rsb_genes_atl, 
    "RDA" = gene_hits_RDA)
)
names(overlap) <- c("a123", "a12", "a13", "a23", "a1", "a2", "a3")

ggVennDiagram(x=list(ehh_atl$ID, rsb_atl$ID, rda_cand$ID),
              category.names = c("XP-EHH","Rsb","RDA"),
              label = "count",
              label_alpha = 0) +
              scale_fill_gradient(low ="lightblue", high = "lightblue") +
              theme(legend.position = "none")

ggVennDiagram(x=list(ehh_genes_gulf$ID, rsb_genes_gulf$ID, gene_hits_RDA$ID),
              category.names = c("XP-EHH","Rsb","RDA"),
              label = "count",
              label_alpha = 0) +
  scale_fill_gradient(low = "lightblue", high = "lightblue") +
  theme(legend.position = "none")
