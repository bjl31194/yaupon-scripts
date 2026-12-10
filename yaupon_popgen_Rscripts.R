################
## Packages ##
################
install.packages("tidypopgen")
library(paletteer)
require(tidypopgen)
library(rnaturalearth)
library(ggplot2)
library(tidyverse)
library(ggtext)
library(LEA)
library(ggrepel)
library(sf)
library(readxl)
library(sp)
setwd("~/Library/CloudStorage/OneDrive-UniversityofGeorgia/yaupon/vcf/plates1-5")

'%!in%' <- function(x,y)!('%in%'(x,y))
###########################
## Data import/export ##
###########################
gt_as_vcf(Ivom_wild_gt, "Ivom_wild.vcf", overwrite = TRUE)
meta <- Ivom_wild_gt %>%
  select(id, sex, population)
write_tsv(meta, "diyabc_meta.txt")
## import data from VCF to gen tibble ##
# from scratch, whole Ilex dataset
Ilex_gt <- gen_tibble("Ilex1-5_vcftools_filter.vcf.gz", backingfile = "Ilex1-5_vcftools_filter")
# from FBM
Ilex_gt <- gt_load('/Users/ben/Library/CloudStorage/OneDrive-UniversityofGeorgia/yaupon/vcf/plates1-5/Ilex1-5_vcftools_filter.gt')
# IVV intergenic sites for PCA
Ivom_ig_gt <- gen_tibble("Ivom1-5_filter_names.ann.intergenic.vcf")
gt_update_backingfile(Ivom_ig_gt, backingfile = "Ivom_ig_gt")
# only wild dataset from FBM
Ivom_wild_gt <- gt_load("Ivom_wild_gt.rds")
 
## add population metadata ##
pops <- read.csv("Ilex_meta.csv")
wild_pops <- read.csv("Ivom1-5_wild_meta.csv")
pops <- as_tibble(pops)
wild_pops <- as_tibble(wild_pops)
Ivom_wild_gt <- Ivom_wild_gt %>%
  mutate(gen_clust_K2 = wild_pops$gen_cluster_K2)
Ilex_gt <- Ilex_gt %>% left_join(pops, by = "id")
flagged_feral <- c("VA-FR-2","VA-FR-2X","FL-BE-1","VA-FR-1","VA-FR-1X","NC-CB-1","VA-FR-3","VA-FR-3X","NC-KW-2","NC-CB-2")
#Ivom_ig_gt <- Ivom_ig_gt %>% left_join(pops, by = "id")
Ilex_gt %>% glimpse()

################################
## BASIC MAP VISUALIZATIONS ##
################################

# import site coords from file
site_coords <- read.csv("coordinates_Ivom384.csv", header=TRUE)
Ivom_wild_gt <- gt_add_sf(Ivom_wild_gt, c("lon", "lat"))
ehh_sites <- c("FL-FC","GA-DP","SC-HI","GA-JK","AL-CW","AL-PG","FL-SJ","FL-TH")
ehh_coords <- site_coords %>%
  filter(id %in% ehh_sites)
write_csv(ehh_coords, "ehh_sites.csv")
ehh_coords <- read_csv("ehh_sites.csv")
ehh_coords <- st_as_sf(ehh_coords, coords = c("lon","lat"), crs = 4326)

# basic basemap
map <- ne_countries(
  continent = "North America",
  type = "map_units", scale = "medium"
)

ggplot() +
  geom_sf(data = map) +
  
  coord_sf(
    xlim = c(-100, -75),
    ylim = c(25, 37)
  ) +
  theme_minimal()

# ehh sites + RDA sites
RDA_coords <- site_coords %>%
  filter(id %in% wild_pops$site) %>%
  filter(id %!in% ehh_sites)

ggplot() +
  geom_sf(data = map) +
  geom_sf(data = RDA_coords$geometry) +
  geom_sf(data = ehh_coords$geometry, aes(color = ehh_coords$ecology, 
                                          shape = ehh_coords$region)) +
  scale_shape_manual(values = c(15, 17)) +
  
  coord_sf(
    xlim = c(-100, -75),
    ylim = c(25, 37)
  ) +
  theme_minimal() +
  labs(color = "Site Category", shape = "Site Region") 

#ehh sites only
ggplot() +
  geom_sf(data = map) +
  geom_sf(data = ehh_coords$geometry, aes(color = ehh_coords$ecology, 
                                          shape = ehh_coords$region)) +
  coord_sf(
    xlim = c(-90, -75),
    ylim = c(25, 35)
  ) +
  theme_minimal() +
  labs(color = "Site Category", shape = "Site Region") +
  guides(size = "none")

######################################
## DATASET SUBSETTING AND PREP
######################################
# for rooted NJ tree (Chiapas as outgroup)
tree_gt <- Ilex_gt %>%
  filter(spp == "vomitoria" | spp == "mxsubspp") %>%
  filter(population != "cultivated") %>%
  filter(id %!in% flagged_feral) %>%
  filter(site != "MC-AR")
tree_gt <- tree_gt %>% select_loci_if(loci_maf(genotypes) > 0)
tree_gt <- tree_gt %>% select_loci_if(loci_maf(genotypes) > 0.003)
tree_gt <- tree_gt %>% select_loci_if(loci_missingness(genotypes) < 0.2)
tree_gt <- gt_update_backingfile(tree_gt, backingfile = "tree_gt")
tree_gt <- gt_impute_simple(tree_gt, method = "mode")
tree_gt <- tree_gt %>%
  select_loci_if(loci_ld_clump(tree_gt, thr_r2 = 0.2))

gt_as_vcf(tree_gt,"Ivom_wild_mx_outgroup.vcf", overwrite = TRUE)

## for all Ivom data (incl. cultivated) ##
Ivom_gt <- Ilex_gt %>%
  filter(spp == "vomitoria")
# remove monomorphic loci
Ivom_gt <- Ivom_gt %>% select_loci_if(loci_maf(genotypes) > 0)

## for non-cultivated IVV only (if not importing from FBM) ##
Ivom_wild_gt <- Ivom_gt %>%
  filter(population != "cultivated") %>%
  filter(id %!in% flagged_feral) %>%
  filter(site != "MC-AR")
Ivom_wild_gt <- Ivom_wild_gt %>% select_loci_if(loci_maf(genotypes) > 0)
#Ivom_wild_gt <- Ivom_wild_gt %>% filter(indiv_missingness(genotypes) < 0.2)
Ivom_wild_gt <- Ivom_wild_gt %>% select_loci_if(loci_missingness(genotypes) < 0.05)
Ivom_wild_gt <- Ivom_wild_gt %>% select_loci_if(loci_maf(genotypes) > 0.05)

## for RDA input
Ivom_wild_gt <- gt_update_backingfile(Ivom_wild_gt, backingfile = "Ivom_wild_gt")
Ivom_wild_gt <- gt_impute_simple(Ivom_wild_gt, method = "mode")
Ivom_wild_gt <- Ivom_wild_gt %>%
  select_loci_if(loci_ld_clump(Ivom_wild_gt, thr_r2 = 0.2))
gt_uses_imputed(Ivom_wild_gt)
gt_set_imputed(Ivom_wild_gt, TRUE)
gen <- gt_as_genind(Ivom_wild_gt)

# split into east vs west
gen_atl <- Ivom_wild_gt %>%
  filter(gen_clust_K2 == 1) %>%
  select_loci_if(loci_maf(genotypes) > 0) %>%
  gt_as_genind()
gen_gulf <- Ivom_wild_gt %>%
  filter(gen_clust_K2 == 2) %>%
  select_loci_if(loci_maf(genotypes) > 0) %>%
  gt_as_genind()

 
## prepare intergenic dataset ##
Ivom_ig_gt <- Ivom_ig_gt %>%
  filter(id %in% Ivom_wild_gt$id)
#Ivom_ig_gt <- Ivom_ig_gt %>% filter(indiv_missingness(genotypes) < 0.2)
Ivom_ig_gt <- Ivom_ig_gt %>% select_loci_if(loci_missingness(genotypes) < 0.1)
# Ivom_ig_gt <- Ivom_ig_gt %>% select_loci_if(loci_maf(genotypes) > 0.01)
Ivom_ig_gt <- gt_update_backingfile(Ivom_ig_gt, backingfile = "Ivom_ig_gt")
Ivom_ig_gt <- gt_impute_simple(Ivom_ig_gt, method = "mode")
gt_uses_imputed(Ivom_ig_gt)
gt_set_imputed(Ivom_ig_gt, TRUE)

# 'gen' is used as input for RDA in different script 

## prepare data for gemma (sex GWAS) ##
sexed_gt <- Ilex_gt %>%
  filter(spp == "vomitoria") %>%
  filter(population != "cultivated") %>%
  filter(id %!in% flagged_feral) %>%
  filter(site != "MC-AR") %>%
  filter(sex == "M" | sex == "F")
sexed_gt <- sexed_gt %>% select_loci_if(loci_maf(genotypes) > 0.05)
sexed_gt <- sexed_gt %>% select_loci_if(loci_missingness(genotypes) < 0.1)
sexed_gt <- gt_update_backingfile(sexed_gt, backingfile = "sexed_gt.rds")
sexed_gt <- gt_impute_simple(sexed_gt, method = "mode")

gt_as_plink(sexed_gt, file = "Ivom_wild_sexed.bed", type = "bed")
sexed_gt %>%
  select(id,sex) %>%
  write_tsv("Ivom_wild_sex_phenotypes.txt")

## prepare dataset for rangeExpansion ##

rp_gt <- Ilex_gt %>%
  filter(spp == "vomitoria" | spp == "mxsubspp")

rp_gt <- rp_gt %>%
  filter(population != "cultivated") %>%
  filter(id %!in% flagged_feral) %>%
  filter(site != "MC-AR")
rp_gt <- rp_gt %>% select_loci_if(loci_maf(genotypes) > 0)
rp_gt <- rp_gt %>% select_loci_if(loci_maf(genotypes) > 0.05)
rp_gt <- rp_gt %>% select_loci_if(loci_missingness(genotypes) < 0.1)
rp_gt <- gt_update_backingfile(rp_gt, backingfile = "rp_gt.rds")
rp_gt <- gt_impute_simple(rp_gt, method = "mode")
rp_gt <- rp_gt %>%
  select_loci_if(loci_ld_clump(rp_gt, thr_r2 = 0.2))

gt_as_plink(rp_gt, file = "Ivom_wild_rp_out_all.bed", type = "bed")
rp_gt %>%
  select(id,lat,lon,site) %>%
  write_tsv("RangeExp_coords_all.tsv")

###############
## Data QC ##
###############
# for full Ilex data
indiv_qc_Ilex <- Ilex_gt %>% qc_report_indiv()
autoplot(indiv_qc_Ilex, type = "scatter")
loci_qc_Ilex <- Ilex_gt %>% qc_report_loci()
autoplot(loci_qc_Ivom, type = "maf")
autoplot(loci_qc_Ivom, type = "missing")

# check out data by individuals, QC
Ivom_gt %>% show_genotypes(indiv_indices = 1:5, loci_indices = 1:10)
head(Ivom_gt %>% show_loci())
indiv_qc_Ivom <- Ivom_gt %>% qc_report_indiv()
autoplot(indiv_qc_Ivom, type = "scatter")
#filter out individuals with >20% missing data
Ivom_gt <- Ivom_gt %>% filter(indiv_missingness(genotypes) < 0.2)
#Ivom_ig_gt <- Ivom_ig_gt %>% filter(indiv_missingness(genotypes) < 0.2)
# check out data by loci
Ivom_gt <- Ivom_gt %>% group_by(site)
loci_qc_Ivom <- Ivom_gt %>% qc_report_loci()
autoplot(loci_qc_Ivom, type = "maf")
autoplot(loci_qc_Ivom, type = "missing")
#remove loci with greater than XX% missing data and less than X% MAF

Ivom_gt <- Ivom_gt %>% select_loci_if(loci_missingness(genotypes) < 0.1)
Ivom_gt <- Ivom_gt %>% select_loci_if(loci_maf(genotypes) > 0.05) # remove loci only found in a single copy in whole population
#Ivom_ig_gt <- Ivom_ig_gt %>% select_loci_if(loci_missingness(genotypes) < 0.1)
#Ivom_ig_gt <- Ivom_ig_gt %>% select_loci_if(loci_maf(genotypes) > 0.0015)
#update backing file
Ivom_gt <- gt_update_backingfile(Ivom_gt, backingfile = tempfile())
#Ivom_ig_gt <- gt_update_backingfile(Ivom_ig_gt, backingfile = tempfile())
# Impute missing data using mode
Ivom_gt_imp <- gt_impute_simple(Ivom_gt, method = "mode")
#Ivom_ig_gt_imp <- gt_impute_simple(Ivom_ig_gt, method = "mode")

###########################
## Population allele frequencies ##
###########################
Ivom_gt <- Ivom_gt %>%
  group_by(site)
pop_freqs <- loci_alt_freq(Ivom_gt)
Ivom_wild_gt <- Ivom_wild_gt %>%
  group_by(site)
pop_freqs <- Ivom_wild_gt %>%
  group_by(site) %>%
  loci_alt_freq()
snp_freqs <- filter(pop_freqs, loci == "Chr12_24421992")
############
## PCA ##
############
# make Ilex multispecies subset
otherspp <- Ilex_gt %>% 
  filter(spp != "vomitoria") %>%
  select(id)
ivv_list <- c("GA-SP-1","AR-CT-5","TX-LB-1","MS-KO-1","AL-CW-4","FL-AN-1","FL-EF-6","SC-HT-1","NC-BX-4","VA-KP-4")
ivv <- Ilex_gt %>%
  filter(id %in% ivv_list) %>%
  select(id)
redrep <- rbind(otherspp,ivv)
write_tsv(redrep, "redrep_10ivv.txt", col_names = FALSE)

# make reduced gt
redrep_list <- read_tsv("redrep_10ivv.txt", col_names = FALSE)
redrep_gt <- Ilex_gt %>%
  filter(id %in% redrep_list$X1)
redrep_gt <- gt_update_backingfile(redrep_gt, backingfile = tempfile())
redrep_gt <- redrep_gt %>% select_loci_if(loci_maf(genotypes) > 0)
indiv_qc_redrep <- redrep_gt %>% qc_report_indiv()
autoplot(indiv_qc_redrep, type = "scatter")
loci_qc_redrep <- redrep_gt %>% qc_report_loci()
autoplot(loci_qc_redrep, type = "maf")
autoplot(loci_qc_redrep, type = "missing")

redrep_gt <- redrep_gt %>% select_loci_if(loci_missingness(genotypes) < 0.5)

redrep_gt_imp <- gt_impute_simple(redrep_gt, method = "mode")
redrep_gt_imp <- gt_update_backingfile(redrep_gt_imp, backingfile = tempfile())
gt_as_vcf(redrep_gt, "./Ilex_spp.vcf", overwrite = TRUE)

redrep_pca <- gt_pca_partialSVD(redrep_gt_imp, k=10)
autoplot(redrep_pca, type = "screeplot")
autoplot(redrep_pca, type = "scores", k = c(1,3)) +
  aes(color = redrep_gt$spp) +
  labs(color = "spp")

# add pcs to gt data
pcs <- augment(x = redrep_pca, data = redrep_gt)
eigenvalues <- tidy(redrep_pca, "eigenvalues")

xlab <- paste("Axis 1 (", round(eigenvalues[1, 3], 1), " %)",
              sep = ""
)
ylab <- paste("Axis 2 (", round(eigenvalues[2, 3], 1), " %)",
              sep = ""
)

gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}

cols = gg_color_hue(9)
pcs <- pcs %>% rename(species = spp)
ggplot(data = pcs, aes(x = .fittedPC1, y = .fittedPC2)) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_point(aes(fill = species),
             shape = 21, size = 3, stroke = 0.1, show.legend = TRUE
  ) +
  #scale_fill_paletteer_d(palette="lisa::C_M_Coolidge") +
  scale_fill_manual(values = cols) +
  #geom_text_repel(aes(label=id), size=1, max.overlaps=Inf, show.legend=FALSE) +
  labs(x = xlab, y = ylab)
#ggtitle("I. vomitoria PCA")


Ilex_gt_imp <- gt_impute_simple(Ilex_gt, method = "mode")
Ilex_pca <- gt_pca_partialSVD(Ilex_gt_imp, k=8)
autoplot(Ilex_pca, type = "screeplot")
autoplot(Ilex_pca, type = "scores", k = c(1,2)) +
  aes(color = Ilex_gt$spp) +
  labs(color = "spp")

pcs <- augment(x = Ilex_pca, data = redrep_gt)
eigenvalues <- tidy(Ilex_pca, "eigenvalues")

xlab <- paste("Axis 1 (", round(eigenvalues[1, 3], 1), " %)",
              sep = ""
)
ylab <- paste("Axis 2 (", round(eigenvalues[2, 3], 1), " %)",
              sep = ""
)

gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}

cols = gg_color_hue(8)

ggplot(data = pcs, aes(x = .fittedPC1, y = .fittedPC2)) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_point(aes(fill = spp),
             shape = 21, size = 3, stroke = 0.1, show.legend = TRUE
  ) +
  #scale_fill_paletteer_d(palette="lisa::C_M_Coolidge") +
  scale_fill_manual(values = cols) +
  geom_text_repel(aes(label=id), size=1, max.overlaps=Inf, show.legend=FALSE) +
  labs(x = xlab, y = ylab)
#ggtitle("I. vomitoria PCA")

# full set
Ilex_gt_imp <- gt_impute_simple(Ilex_gt, method = "mode")
Ilex_pca <- gt_pca_partialSVD(Ilex_gt_imp, k=8)
autoplot(Ilex_pca, type = "screeplot")
autoplot(Ilex_pca, type = "scores", k = c(1,2)) +
  aes(color = Ilex_gt$spp) +
  labs(color = "spp")

pcs <- augment(x = Ilex_pca, data = redrep_gt)
eigenvalues <- tidy(Ilex_pca, "eigenvalues")

xlab <- paste("Axis 1 (", round(eigenvalues[1, 3], 1), " %)",
              sep = ""
)
ylab <- paste("Axis 2 (", round(eigenvalues[2, 3], 1), " %)",
              sep = ""
)

gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}

cols = gg_color_hue(8)

ggplot(data = pcs, aes(x = .fittedPC1, y = .fittedPC2)) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_point(aes(fill = spp),
             shape = 21, size = 3, stroke = 0.1, show.legend = TRUE
  ) +
  #scale_fill_paletteer_d(palette="lisa::C_M_Coolidge") +
  scale_fill_manual(values = cols) +
  geom_text_repel(aes(label=id), size=1, max.overlaps=Inf, show.legend=FALSE) +
  labs(x = xlab, y = ylab)
#ggtitle("I. vomitoria PCA")

# Vomitoria only

Ivom_pca <- gt_pca_partialSVD(Ivom_gt_imp)
autoplot(Ivom_pca, type = "screeplot")
autoplot(Ivom_pca, type = "scores", k = c(1,2)) +
  aes(color = Ivom_gt$site) +
  labs(color = "site")

#intergenic PCA
Ivom_ig_gt <- Ivom_ig_gt %>% select_loci_if(loci_maf(genotypes) > 0)
Ivom_ig_pca <- gt_pca_partialSVD(Ivom_ig_gt)
autoplot(Ivom_ig_pca, type = "screeplot")
autoplot(Ivom_ig_pca, type = "scores", k = c(1,2)) +
  aes(color = Ivom_ig_gt$population) +
  labs(color = "superpopulation")
pcs <- augment(x = Ivom_ig_pca, data = Ivom_ig_gt)
write_tsv(pcs[, -2], "Ivom1-5_ig_pca.tsv")

#plot with ggplot
pcs <- augment(x = Ivom_pca, data = Ivom_gt)
eigenvalues <- tidy(Ivom_pca, "eigenvalues")
#eigenvalues_ig <- tidy(Ivom_ig_pca, "eigenvalues")
#pcs_ig <- augment(x = Ivom_ig_pca, data = Ivom_ig_gt)

xlab <- paste("Axis 1 (", round(eigenvalues[1, 3], 1), " %)",
              sep = ""
)
ylab <- paste("Axis 2 (", round(eigenvalues[2, 3], 1), " %)",
              sep = ""
)

gg_color_hue <- function(n) {
  hues = seq(15, 375, length = n + 1)
  hcl(h = hues, l = 65, c = 100)[1:n]
}

cols = gg_color_hue(4)

ggplot(data = pcs, aes(x = .fittedPC1, y = .fittedPC2)) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_point(aes(fill = population),
             shape = 21, size = 3, stroke = 0.1, show.legend = TRUE
  ) +
  #scale_fill_paletteer_d(palette="lisa::C_M_Coolidge") +
  scale_fill_manual(values = cols) +
  #geom_text_repel(aes(label=id), size=1, max.overlaps=Inf, show.legend=FALSE) +
  labs(x = xlab, y = ylab)
#ggtitle("I. vomitoria PCA")

# Calculate center for each population
centroid <- aggregate(cbind(.fittedPC1, .fittedPC2, .fittedPC3) ~ population,
                      data = pcs, FUN = mean
)

# Add these coordinates to our augmented pca object
pcs <- left_join(pcs, centroid, by = "population", suffix = c("", ".cen"))
ggplot(data = pcs, aes(x = .fittedPC1, y = .fittedPC2)) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_segment(aes(xend = .fittedPC1.cen, yend = .fittedPC2.cen),
               show.legend = FALSE
  ) +
  geom_point(aes(fill = population),
             shape = 21, size = 3, show.legend = FALSE
  ) +
  geom_label(
    data = centroid,
    aes(label = population, fill = population),
    size = 4, show.legend = FALSE
  ) +
  scale_fill_manual(values = cols) +
  labs(x = xlab, y = ylab) +
  ggtitle("I. vomitoria PCA")

# add PC data to main dataset
Ivom_gt <- augment(Ivom_pca, data = Ivom_gt)
Ivom_gt %>% ggplot(aes(.fittedPC1, .fittedPC2, color = superpop)) +
  geom_point() +
  labs(x = "PC1", y = "PC2", color = "superpop")
#check loadings
autoplot(Ivom_pca, type = "loadings")

flagged_feral <- c("VA-FR-2","VA-FR-2X","FL-BE-1","VA-FR-1","VA-FR-1X","NC-CB-1","VA-FR-3","VA-FR-3X","NC-KW-2","NC-CB-2")



## non-cultivated IVV only ##
Ivom_wild_gt <- Ivom_gt %>%
  filter(population != "cultivated") %>%
  filter(id %!in% flagged_feral) %>%
  filter(site != "MC-AR")
Ivom_wild_gt <- Ivom_wild_gt %>% select_loci_if(loci_maf(genotypes) > 0)
Ivom_wild_gt <- gt_update_backingfile(Ivom_wild_gt, backingfile = tempfile())
Ivom_wild_gt_imp <- gt_impute_simple(Ivom_wild_gt, method = "mode")

Ivom_wild_gt$cluster <- wild_pops$cluster

Ivom_wild_pca <- gt_pca_partialSVD(Ivom_wild_gt_imp)
autoplot(Ivom_wild_pca, type = "screeplot")
autoplot(Ivom_wild_pca, type = "scores", k = c(1,3)) +
  aes(color = Ivom_wild_gt$site) +
  labs(color = "site")

pcs <- augment(x = Ivom_wild_pca, data = Ivom_wild_gt)
eigenvalues <- tidy(Ivom_wild_pca, "eigenvalues")

xlab <- paste("Axis 1 (", round(eigenvalues[1, 3], 1), " %)",
              sep = ""
)
ylab <- paste("Axis 2 (", round(eigenvalues[2, 3], 1), " %)",
              sep = ""
)

cols = gg_color_hue(3)

ggplot(data = pcs, aes(x = .fittedPC1, y = .fittedPC2)) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  geom_point(aes(fill = population),
             shape = 21, size = 3, stroke = 0.1, show.legend = TRUE
  ) +
  #scale_fill_paletteer_d(palette="lisa::C_M_Coolidge") +
  scale_fill_manual(values = cols) +
  #geom_text_repel(aes(label=id), size=1, max.overlaps=Inf, show.legend=FALSE) +
  labs(x = xlab, y = ylab)
#ggtitle("I. vomitoria PCA")

# subset out dune and inland inds
only_dune <- read_tsv("dune.txt", col_names = FALSE)
dune_gt <- Ivom_wild_gt %>%
  filter(id %in% only_dune$X1)
dune_gt <- dune_gt %>% select_loci_if(loci_maf(genotypes) > 0)

only_inland <- read_tsv("inland.txt", col_names = FALSE)
inland_gt <- Ivom_wild_gt %>%
  filter(id %in% only_inland$X1)
inland_gt <- inland_gt %>% select_loci_if(loci_maf(genotypes) > 0)
gt_as_vcf(dune_gt, "dune.vcf", overwrite = TRUE)
gt_as_vcf(inland_gt, "inland.vcf", overwrite = TRUE)

##############
## DAPC ##
##############

# visualize variance explained by PCs
tidy(Ivom_wild_pca, matrix = "eigenvalues") %>%
  ggplot(mapping = aes(x = PC, y = cumulative)) +
  geom_point()

Ivom_clusters <- gt_cluster_pca(Ivom_wild_pca, n_pca = 3, k_clusters = c(2,12))
autoplot(Ivom_clusters)
Ivom_clusters <- gt_cluster_pca_best_k(Ivom_clusters)
Ivom_clusters$best_k <- 3
Ivom_dapc <- gt_dapc(Ivom_clusters)
autoplot(Ivom_dapc, type = "scores")
autoplot(Ivom_dapc, type = "components", group = Ivom_wild_gt$cluster)
autoplot(Ivom_dapc, "loadings")

# plot on map
Ivom_wild_gt <- Ivom_wild_gt %>% 
  ungroup() %>%
  mutate(dapc = Ivom_dapc$grp)
Ivom_wild_gt <- gt_add_sf(Ivom_wild_gt, c("lon", "lat"))


ggplot() +
  geom_sf(data = map) +
  geom_sf(data = Ivom_wild_gt$geometry, aes(color = Ivom_wild_gt$dapc)) +
  coord_sf(
    xlim = c(-105, -75),
    ylim = c(20, 42)
  ) +
  labs(color = "DAPC cluster") +
  theme_minimal()

###############
## SNMF ##
###############

Ivom_snmf <- gt_snmf(
  x = Ivom_gt,
  k = 2:10,
  project = "new",
  n_runs = 3,
  entropy = TRUE,
  alpha = 50,
  percentage = 0.5,
  seed = c(239847,238973,568549)
)

autoplot(Ivom_snmf, type = "cv")
autoplot(Ivom_snmf, type = "barplot", k = 7, run = 1, annotate_group = TRUE,
         arrange_by_group = TRUE, arrange_by_indiv = TRUE,
         reorder_within_groups = TRUE)

q_mat <- get_q_matrix(Ivom_snmf, k = 7, run = 1) 
q_df <- q_mat %>% 
  as_tibble() %>% 
  # add the pops data for plotting
  mutate(individual = pops$ID,
         pop = pops$state,
         superpop = pops$superpop,
         order = pops$order)

q_df_long <- q_df %>% 
  # transform the data to a "long" format so proportions can be plotted
  pivot_longer(cols = starts_with(".Q"), names_to = "prop", values_to = "q") 

q_df_prates <- q_df_long %>% 
  # arrange the data set by the plot order indicated in Prates et al.
  arrange(order) %>% 
  # this ensures that the factor levels for the individuals follow the ordering we just did. This is necessary for plotting
  mutate(individual = forcats::fct_inorder(factor(individual)))

q_df_prates %>% 
  ggplot() +
  geom_col(aes(x = individual, y = q, fill = prop)) +
  #scale_fill_manual(values = q_palette, labels = c("AF", "Eam", "Wam")) +
  #scale_fill_viridis_d() +
  labs(fill = "cluster") +
  theme_minimal() +
  # some formatting details to make it pretty
  theme(panel.spacing.x = unit(0, "lines"),
        axis.line = element_blank(),
        axis.text = element_blank(),
        strip.background = element_rect(fill = "transparent", color = "black"),
        panel.background = element_blank(),
        axis.title = element_blank(),
        panel.grid = element_blank()
  )

#plot the map
na_map <-
  ne_countries(continent = "north america", returnclass = "sf")

snmf_map <- ggplot(data = na_map) +
  geom_sf() +
  geom_point(
    data = anole_locs,
    aes(
      x = longitude,
      y = latitude,
      fill = population,
      size = 2
    ),
    shape = 21
  ) +
  scale_fill_viridis_d(direction = -1) +
  guides(size = FALSE,  #don't want a legend for the size
         fill = guide_legend(override.aes = list(size = 3))) +
  theme_bw(base_size = 16)
anole_map

#########################
## Heterozygosity ##
#########################
#Ivom_gt <- Ivom_wild_gt
Ivom_wild_gt <- Ivom_wild_gt %>% mutate(het_obs = indiv_het_obs(genotypes))
het_obs <- Ivom_wild_gt %>% 
  group_by(site) %>%
  dplyr::summarize(mean = mean(het_obs))

Ivom_wild_gt <- Ivom_wild_gt %>% mutate(het_exp = indiv_het_exp(genotypes))
het_exp <- Ivom_wild_gt %>% 
  group_by(site) %>%
  pop_het_exp()
het <- cbind(het_obs, het_exp)
mean(het$mean)
mean(het$het_exp, na.rm=T)
write.csv(het, "./results_expanded_data/het_by_site_Ivom_wild.csv")

# add site coords
site_coords <- read.csv("coordinates_Ivom384.csv", header=TRUE)
het <- het %>%
  mutate(sitelats = site_coords[match(het$site,site_coords$Site),2],
         sitelons = site_coords[match(het$site,site_coords$Site),3]
  )
het <- st_as_sf(het, coords=c("sitelons", "sitelats"), crs = 4326)

ggplot() +
  geom_sf(data = map) +
  geom_sf(shape = 21, alpha = 0.8, data = het$geometry, aes(fill = het$mean)) +
  coord_sf(
    xlim = c(-105, -75),
    ylim = c(20, 42)
  ) +
  theme_minimal()

############################
## Mantel Test for IBD ##
############################
library(geodist)
Ivom_gulf <- Ivom_wild_gt %>%
  filter(population == "gulf")
Ivom_gulf <- gt_update_backingfile(Ivom_gulf, backingfile = tempfile())

Ivom_gulf_noTX <- Ivom_gulf %>%
  filter(state != "TX")
Ivom_gulf_noTX <- gt_update_backingfile(Ivom_gulf_noTX, backingfile = tempfile())

# generate allele sharing matrix
X <- attr(Ivom_wild_gt$genotypes, "fbm")
GSM <- snp_allele_sharing(X)
Dgen <- dist(GSM)

# calculate Euclidian geographic distances
Dgeo <- dist(cbind(Ivom_wild_gt$lat,Ivom_wild_gt$lon), diag=T, upper=T)


# plot correlation
dist_matrix <- as_tibble(cbind(as.vector(Dgeo), as.vector(Dgen)))

colnames(dist_matrix) <- c("Dgeo","Dgen")

r_val <- 0.5943

ggplot(dist_matrix, aes(x = Dgeo, y = Dgen)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE, color = "blue") +
  labs(
    x = "Geographic Distance",
    y = "Genetic Distance (Pairwise Allele Sharing)") +
  annotate("text", 
           x = Inf, y = Inf, 
           label = paste0("r = ", round(r_val, 3)), 
           hjust = 1.1, vjust = 1.5, 
           size = 5, color = "darkblue")

# Mantel test
Dgeodist <- geodist(cbind(Ivom_wild_gt$lon,Ivom_wild_gt$lat))
mtest <- vegan::mantel(Dgen,Dgeodist, method="spearman")


################
## Fst ##
################

# population Fst
single_sample <- c("FL-BW", "LA-JK","NC-KW","AR-TR","NC-CB")
Ivom_wild_gt <- Ivom_wild_gt %>% 
  group_by(site)
pop_Fst <- as_tibble(pop_fst(Ivom_wild_gt))
pop_Fst <- pop_Fst %>%
  filter(site %!in% single_sample)
write_tsv(pop_Fst, "pop_specific_Fst.tsv")
pop_Fst <- pop_Fst %>%
  mutate(site = het$site, geometry = het$geometry)

## pairwise Fst (Weir and Cockerham 1984) ##

pairwise_site_Fst <- Ivom_wild_gt %>%
  group_by(site) %>%
  filter(site %!in% single_sample) %>%
  pairwise_pop_fst(type="tidy", method="WC84")

pairwise_pop_Fst <- Ivom_wild_gt %>%
  group_by(population) %>%
  filter(site %!in% single_sample) %>%
  pairwise_pop_fst(type="tidy", method="WC84")

Ivom_wild_gt <- Ivom_wild_gt %>% group_by(cluster)
pairwise_cluster_Fst <- pairwise_pop_fst(Ivom_wild_gt, type="tidy", method="WC84")

write.csv(pairwise_pop_Fst, "pairwise_pop_Fst_Ivomwild.csv")
write.csv(pairwise_site_Fst, "pairwise_site_Fst_Ivomwild.csv")

pop_Fst <- pop_Fst %>%
  filter(value != "NaN")
pairwise_pop_Fst <- pairwise_pop_Fst %>%
  filter(value != "NaN")
pairwise_state_Fst <- pairwise_state_Fst %>%
  filter(value != "NaN")
single_ind_sites <- c("AR-TR","LA-JK","FL-BW","NC-CB")
pairwise_pop_Fst <- pairwise_pop_Fst %>%
  filter(site_1 %!in% single_ind_sites) %>%
  filter(site_2 %!in% single_ind_sites)
# plot just site Fst
ggplot() +
  geom_sf(data = map) +
  geom_sf(data = pop_Fst$geometry, aes(color = pop_Fst$value)) +
  scale_fill_viridis_c(option = "viridis", aesthetics = "color") +
  coord_sf(
    xlim = c(-105, -75),
    ylim = c(20, 42)
  ) +
  theme_minimal()

# pairwise Fst plotting
pairwise_pop_Fst <- read_csv("./results_expanded_data/Chapter1/pairwise_site_Fst_Ivomwild.csv")
pairwise_pop_Fst <- pairwise_pop_Fst %>%
  select(site_1,site_2,value)

ggplot(data = pairwise_pop_Fst, aes(x=site_1, y=site_2, fill=value)) + 
  geom_tile() +
  #geom_text(data=pairwise_pop_Fst, aes(label=round(value, 2))) +
  theme_minimal() +
  scale_fill_gradient2(low = "white", high = "red", space = "Lab", name="Fst") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(angle = 45, hjust = 1))

# plot pairwise Fst with pop Fst
hist(pairwise_pop_Fst$value)
pairs_below_0.01 <- pairwise_pop_Fst %>% 
  filter(value < 0.01)

pairs_below_0.01 <- pairs_below_0.01 %>%
  mutate(site1lats = site_coords[match(pairs_below_0.01$site_1,site_coords$Site),2],
         site2lats = site_coords[match(pairs_below_0.01$site_2,site_coords$Site),2],
         site1lons = site_coords[match(pairs_below_0.01$site_1,site_coords$Site),3],
         site2lons = site_coords[match(pairs_below_0.01$site_2,site_coords$Site),3],
         pair_id = row.names(pairs_below_0.01)
  )
pairs_site1 <- pairs_below_0.01 %>%
  select(pair_id,site1lats,site1lons) %>%
  rename(lat = site1lats, lon = site1lons)
pairs_site2 <- pairs_below_0.01 %>%
  select(pair_id,site2lats,site2lons) %>%
  rename(lat = site2lats, lon = site2lons)

pairs <- bind_rows(pairs_site1, pairs_site2)

# plot sites colored by pop specific Fst and lines between pops with pairwise Fst < 0.01
ggplot() +
  geom_sf(data = map) +
  geom_sf(data = pop_Fst$geometry, aes(color = pop_Fst$value)) +
  scale_fill_viridis_c(option = "inferno", aesthetics = "color") +
  #geom_path(data=pairs, aes(x=lon, y=lat, group = pair_id), color="black", size=0.3, alpha = 0.7) +
  coord_sf(
    xlim = c(-105, -75),
    ylim = c(20, 42)
  ) +
  theme_minimal()

######################################
## Genomewide Fst in windows ##
######################################

# import list of curated samples and filter gt 
atlset <- read_csv("atl_EHHset.csv", col_names = FALSE)

atlEHH_gt <- Ivom_wild_gt %>%
  filter(id %in% atlset$X1) %>%
  group_by(ecotype)

window_fst_atl <- windows_pairwise_pop_fst(atlEHH_gt, type = "tidy", 
                                           method = "WC84", window_size = 250000, 
                                           step_size = 10000, size_unit = "bp")

# get lengths of chromosomes and make cumulative base pair counts
fst_pos_cum <- window_fst_atl %>%
  drop_na() %>%
  group_by(chromosome) %>%
  dplyr::summarise(max_bp = max(end)) %>%
  mutate(bp_add = lag(cumsum(max_bp), default = 0)) %>%
  dplyr::select(chromosome, bp_add)

# add cumulative counts back to original df
window_fst_atl <- window_fst_atl %>%
  inner_join(fst_pos_cum, by = "chromosome") %>%
  mutate(bp_cum = as.numeric(end) + as.numeric(bp_add)) 

# make list of chromosomes and their starting positions for x axis
fst_axis_set <- window_fst_atl %>%
  group_by(chromosome) %>%
  summarize(center = mean(bp_cum))

window_fst_atl <- window_fst_atl %>%
  drop_na()

# the plot
genomewide_fst <- ggplot(window_fst_atl, aes(
  x = bp_cum, y = value,
  color = as_factor(stat_name)
)) +
  facet_wrap(~stat_name) +
  geom_hline(
    yintercept = 0, color = "grey40",
    linetype = "dashed"
  ) +
  geom_point(alpha = 0.75) +
  scale_x_continuous(
    label = fst_axis_set$chromosome,
    breaks = fst_axis_set$center
  ) +
  labs(x = "Genomic Position", y = "FST") +
  #theme_minimal() + # for white background
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    #axis.title.y = element_markdown(),
    axis.text.x = element_text(angle = 60, size = 8, vjust = 0.5)
  )
genomewide_fst

n <- 1
top_0.01_atl <- window_fst_atl[window_fst_atl$value > quantile(window_fst_atl$value, prob = 1-n/100),]

## For Gulf set ##

# import list of curated samples and filter gt 
gulfset <- read_csv("gulf_EHHset.csv", col_names = FALSE)

gulfEHH_gt <- Ivom_wild_gt %>%
  filter(id %in% gulfset$X1) %>%
  group_by(ecotype)

window_fst_gulf <- windows_pairwise_pop_fst(gulfEHH_gt, type = "tidy", 
                                            method = "WC84", window_size = 50000, 
                                            step_size = 5000, size_unit = "bp")

# get lengths of chromosomes and make cumulative base pair counts
fst_pos_cum <- window_fst_gulf %>%
  drop_na() %>%
  group_by(chromosome) %>%
  dplyr::summarise(max_bp = max(end)) %>%
  mutate(bp_add = lag(cumsum(max_bp), default = 0)) %>%
  dplyr::select(chromosome, bp_add)

# add cumulative counts back to original df
window_fst_gulf <- window_fst_gulf %>%
  inner_join(fst_pos_cum, by = "chromosome") %>%
  mutate(bp_cum = as.numeric(end) + as.numeric(bp_add)) 

# make list of chromosomes and their starting positions for x axis
fst_axis_set <- window_fst_gulf %>%
  group_by(chromosome) %>%
  summarize(center = mean(bp_cum))

window_fst_gulf <- window_fst_gulf %>%
  drop_na()

# the plot
genomewide_fst <- ggplot(window_fst_gulf, aes(
  x = bp_cum, y = value,
  color = as_factor(stat_name)
)) +
  facet_wrap(~stat_name) +
  geom_hline(
    yintercept = 0, color = "grey40",
    linetype = "dashed"
  ) +
  geom_point(alpha = 0.75) +
  scale_x_continuous(
    label = fst_axis_set$chromosome,
    breaks = fst_axis_set$center
  ) +
  labs(x = "Genomic Position", y = "FST") +
  #theme_minimal() + # for white background
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    #axis.title.y = element_markdown(),
    axis.text.x = element_text(angle = 60, size = 8, vjust = 0.5)
  )
genomewide_fst

n <- 1
top_0.01_gulf <- window_fst_gulf[window_fst_gulf$value > quantile(window_fst_gulf$value, prob = 1-n/100),]



# calculate Fst in windows
Ivom_gt <- Ivom_gt %>% group_by(population)
window_pop_fst <- windows_pairwise_pop_fst(Ivom_gt, type = "tidy", 
                                           method = "WC84", window_size = 10000, 
                                           step_size = 8000, size_unit = "bp")

# get just atlantic-gulf comparisons
gulf_atl_fst <- window_pop_fst %>% 
  filter(stat_name == "fst_atlantic.gulf") %>%
  drop_na()

# get lengths of chromosomes and make cumulative base pair counts
fst_pos_cum <- gulf_atl_fst %>%
  group_by(chromosome) %>%
  summarise(max_bp = max(end)) %>%
  mutate(bp_add = lag(cumsum(max_bp), default = 0)) %>%
  select(chromosome, bp_add)

# add cumulative counts back to original df
gulf_atl_fst <- gulf_atl_fst %>%
  inner_join(fst_pos_cum, by = "chromosome") %>%
  mutate(bp_cum = as.numeric(end) + as.numeric(bp_add)) 

# make list of chromosomes and their starting positions for x axis
fst_axis_set <- gulf_atl_fst %>%
  group_by(chromosome) %>%
  summarize(center = mean(bp_cum))

# get just atlantic-gulf comparisons
gulf_atl_fst <- window_pop_fst %>% 
  filter(stat_name == "fst_atlantic.gulf") %>%
  drop_na()

## do it all again for florida x gulf

# get just fl-gulf comparisons
fl_gulf_fst <- window_pop_fst %>% 
  filter(stat_name == "fst_florida.gulf") %>%
  drop_na()
# get lengths of chromosomes and make cumulative base pair counts
fst_pos_cum <- fl_gulf_fst %>%
  group_by(chromosome) %>%
  summarise(max_bp = max(end)) %>%
  mutate(bp_add = lag(cumsum(max_bp), default = 0)) %>%
  select(chromosome, bp_add)

# add cumulative counts back to original df
fl_gulf_fst <- fl_gulf_fst %>%
  inner_join(fst_pos_cum, by = "chromosome") %>%
  mutate(bp_cum = as.numeric(end) + as.numeric(bp_add))

# make list of chromosomes and their starting positions for x axis
fst_axis_set <- fl_gulf_fst %>%
  group_by(chromosome) %>%
  summarize(center = mean(bp_cum))

# do it for all comparisons

# drop nas
fst_all <- window_pop_fst %>% 
  drop_na()
# get lengths of chromosomes and make cumulative base pair counts
fst_pos_cum <- fst_all %>%
  group_by(chromosome) %>%
  summarise(max_bp = max(end)) %>%
  mutate(bp_add = lag(cumsum(max_bp), default = 0)) %>%
  select(chromosome, bp_add)

# add cumulative counts back to original df
fst_all <- fst_all %>%
  inner_join(fst_pos_cum, by = "chromosome") %>%
  mutate(bp_cum = as.numeric(end) + as.numeric(bp_add))

# make list of chromosomes and their starting positions for x axis
fst_axis_set <- fst_all %>%
  group_by(chromosome) %>%
  summarize(center = mean(bp_cum))

# the plot
genomewide_fst <- ggplot(fst_all, aes(
  x = bp_cum, y = value,
  color = as_factor(stat_name)
)) +
  facet_wrap(~stat_name) +
  geom_hline(
    yintercept = 0, color = "grey40",
    linetype = "dashed"
  ) +
  geom_point(alpha = 0.75) +
  scale_x_continuous(
    label = fst_axis_set$chromosome,
    breaks = fst_axis_set$center
  ) +
  labs(x = "Genomic Position", y = "FST") +
  #theme_minimal() + # for white background
  theme(
    legend.position = "none",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    #axis.title.y = element_markdown(),
    axis.text.x = element_text(angle = 60, size = 8, vjust = 0.5)
  )
genomewide_fst

## plot by chromosome
fst_by_chrom <- gulf_atl_fst %>%
  filter(chromosome == "Chr02")

# the plot
chrom_fst <- ggplot(fst_by_chrom, aes(
  x = bp_cum, y = value,
  color = as_factor(stat_name)
)) +
  #  facet_wrap(~location) +
  geom_hline(
    yintercept = 0, color = "grey40",
    linetype = "dashed"
  ) +
  geom_line(alpha = 0.7) +
  scale_x_continuous(
    label = fst_axis_set$chromosome,
    breaks = fst_axis_set$center
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.title.y = element_markdown(),
    axis.text.x = element_text(angle = 60, size = 8, vjust = 0.5)
  )
chrom_fst

###################################
## nucleotide diversity (pi) ##
###################################
species_pi <- Ivom_wild_gt %>%
  ungroup() %>%
  loci_pi()
mean(species_pi)

cluster_pi <- Ivom_wild_gt %>% 
  group_by(cluster) %>%
  loci_pi()

state_pi <- Ivom_gt %>%
  group_by(state) %>%
  loci_pi()

site_pi <- Ivom_wild_gt %>%
  group_by(site) %>%
  loci_pi()
# calculate averages
cluster_pi_avgs <- cluster_pi %>%
  group_by(group) %>%
  dplyr::summarize(avg_pi = mean(value))
state_pi_avgs <- state_pi %>%
  group_by(group) %>%
  summarize(avg_pi = mean(value))
site_pi_avgs <- site_pi %>%
  group_by(group) %>%
  dplyr::summarize(avg_pi = mean(value))

# map site pi
site_pi_avgs <- site_pi_avgs %>% 
  mutate(lat = site_coords[match(site_pi_avgs$group,site_coords$Site),2],
         lon = site_coords[match(site_pi_avgs$group,site_coords$Site),3]
  ) %>%
  rename(site = group)

site_pi_avgs <- st_as_sf(site_pi_avgs, coords = c(4,3), remove = FALSE, crs = 4326)
st_crs(map) == st_crs(site_pi_avgs)
site_pi_avgs <- site_pi_avgs %>%
  filter(avg_pi != "NaN")

ggplot() +
  geom_sf(data = map) +
  geom_sf(data = site_pi_avgs$geometry, aes(color = site_pi_avgs$avg_pi)) +
  scale_fill_viridis_c(option = "inferno", aesthetics = "color") +
  coord_sf(
    xlim = c(-105, -75),
    ylim = c(20, 42)
  ) +
  theme_minimal()

#plot pi
pi_1 <- separate_wider_delim(superpop_pi, cols = loci, delim = "_", names = c("chr", "bp"))

data_cum <- pi_1 %>%
  group_by(chr) %>%
  summarise(max_bp = max(bp)) %>%
  mutate(bp_add = lag(cumsum(max_bp), default = 0)) %>%
  select(chr, bp_add)

pi_1 <- pi_1 %>%
  inner_join(data_cum, by = "chr") %>%
  mutate(bp_cum = as.numeric(bp) + as.numeric(bp_add))

pi_axis_set <- pi_1 %>%
  group_by(chr) %>%
  summarize(center = mean(bp_cum))
#the plot
genomewide_pi <- ggplot(pi_1, aes(
  x = bp_cum, y = value,
  color = as_factor(group)
)) +
  facet_wrap(~group) +
  geom_hline(
    yintercept = 0, color = "grey40",
    linetype = "dashed"
  ) +
  geom_point(alpha = 0.75) +
  scale_x_continuous(
    label = pi_axis_set$chr,
    breaks = pi_axis_set$center
  ) +
  coord_cartesian(ylim = c(0, 1)) + 
  theme_minimal() +
  theme(
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.title.y = element_markdown(),
    axis.text.x = element_text(angle = 60, size = 8, vjust = 0.5)
  )
genomewide_pi

###################
## Tajima's D ##
###################

Ivom_noMAF_gt <- gen_tibble("Ilex1-5_noMAF.vcf.gz")
Ivom_noMAF_gt <- Ivom_noMAF_gt %>% left_join(pops, by = "id")
Ivom_noMAF_gt <- Ivom_noMAF_gt %>%
  filter(spp == "vomitoria") %>%
  filter(population != "cultivated") %>%
  filter(id %!in% flagged_feral) %>%
  filter(site != "MC-AR")
Ivom_noMAF_gt <- Ivom_noMAF_gt %>% select_loci_if(loci_maf(genotypes) > 0)
#Ivom_noMAF_gt <- Ivom_noMAF_gt %>% select_loci_if(loci_missingness(genotypes) < 0.1)
#Ivom_noMAF_gt <- Ivom_noMAF_gt %>% select_loci_if(loci_maf(genotypes) > 0.002)
## estimate global Tajima's D values by superpop 
taj_d_global <- Ivom_noMAF_gt %>%
  ungroup() %>%
  pop_tajimas_d()

taj_d_by_site <- Ivom_noMAF_gt %>% 
  group_by(site) %>%
  pop_tajimas_d()

taj_d_by_pop <- Ivom_noMAF_gt %>%
  group_by(population) %>%
  pop_tajimas_d()

pop_clusters <- Ivom_noMAF_gt$population %>%
  unique() %>%
  sort()

wild_sites <- Ivom_noMAF_gt$site %>%
  unique() %>%
  sort()

taj_d <- sapply(taj_d_by_site, `[[`, 1)
taj_d <- sapply(taj_d_by_pop, `[[`, 1)
taj_d_by_site_2 <- tibble(wild_sites,taj_d)

write_tsv(taj_d_by_site_2,"tajD_by_site.tsv")
write_tsv(taj_d_by_pop_2,"tajD_by_pop.tsv")
taj_d_by_pop_2 <- tibble(pop_clusters, taj_d)

taj_d_by_site_2 <- taj_d_by_site_2 %>% 
  mutate(lat = site_coords[match(taj_d_by_site_2$wild_sites,site_coords$Site),2],
         lon = site_coords[match(taj_d_by_site_2$wild_sites,site_coords$Site),3]
  )

taj_d_by_site_2 <- st_as_sf(taj_d_by_site_2, coords = c(4,3), remove = FALSE, crs = 4326)
st_crs(map) == st_crs(taj_d_by_site_2)
taj_d_by_site_2 <- taj_d_by_site_2 %>%
  filter(taj_d != "NaN")

taj_d_by_site_2 <- as_tibble(taj_d_by_site_2)

ggplot() +
  geom_sf(data = map) +
  geom_sf(data = taj_d_by_site_2$geometry, aes(color = taj_d_by_site_2$taj_d)) +
  scale_fill_viridis_c(option = "inferno", aesthetics = "color") +
  coord_sf(
    xlim = c(-105, -75),
    ylim = c(20, 42)
  ) +
  theme_minimal()


# compute Tajima's D on a sliding window
sliding_TajD <- Ivom_gt %>% 
  group_by(population) %>%
  windows_pop_tajimas_d(window_size=20, step_size=10, size_unit="snp", min_loci=3)
# in bp windows
sliding_TajD <- Ivom_gt %>% 
  group_by(population) %>%
  windows_pop_tajimas_d(window_size=100000, step_size=50000, size_unit="bp", min_loci=3)


sliding_TajD2 <- sliding_TajD %>%
  pivot_longer(c("atlantic", "cultivated","florida","gulf"),
               names_to = "location")

sliding_TajD2 %>%
  ggplot(aes(x=start)) + 
  geom_line(aes(y=value, color=location), alpha=0.4) +
  facet_wrap(~chromosome)

#plotting genomewide data
pos_cum <- sliding_TajD2 %>%
  group_by(chromosome) %>%
  summarise(max_bp = max(end)) %>%
  mutate(snp_add = lag(cumsum(max_bp), default = 0)) %>%
  select(chromosome, snp_add)

sliding_TajD3 <- sliding_TajD2 %>%
  inner_join(pos_cum, by = "chromosome") %>%
  mutate(snp_cum = end + snp_add)

axis_set <- sliding_TajD3 %>%
  group_by(chromosome) %>%
  summarize(center = mean(snp_cum))


#the plot
genomewide_TajD <- ggplot(sliding_TajD3, aes(
  x = snp_cum, y = value,
  color = as_factor(location)
)) +
  facet_wrap(~location) +
  geom_hline(
    yintercept = 0, color = "grey40",
    linetype = "dashed"
  ) +
  geom_line(alpha = 0.75) +
  scale_x_continuous(
    label = axis_set$chromosome,
    breaks = axis_set$center
  ) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.title.y = element_markdown(),
    axis.text.x = element_text(angle = 60, size = 8, vjust = 0.5)
  )
genomewide_TajD

#plot by chromosome
TajD_by_chrom <- sliding_TajD3 %>%
  filter(chromosome == "Chr01")

fst_by_chrom$value <- (scale(fst_by_chrom$value))
range(fst_by_chrom$value)
# scale data so they can be plotted together
TajD_by_chrom$value <- (scale(TajD_by_chrom$value))^2
range(TajD_by_chrom$value)


# the plot
chrom_TajD <- ggplot(data = TajD_by_chrom, aes(
  x = snp_cum, y = value
  #color = as_factor(location)
)) +
  #  facet_wrap(~location) +
  geom_hline(
    yintercept = 0, color = "grey40",
    linetype = "dashed"
  ) +
  geom_line(alpha = 0.7) +
  scale_x_continuous(
    label = axis_set$chromosome,
    breaks = axis_set$center
  ) +
  #geom_line(data = fst_by_chrom, aes(x = bp_cum, y = value, color = "red")) +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    axis.title.y = element_markdown(),
    axis.text.x = element_text(angle = 60, size = 8, vjust = 0.5)
  )
chrom_TajD

########################
## Private alleles ##
########################

#get frequencies by X and turn them into binary data

allele_freqs <- Ivom_wild_gt %>%
  group_by(cluster) %>%
  loci_maf() %>%
  mutate(present = case_when(value > 0 ~ 1,
                             value == 0 ~ 0), 
         value = NULL
  )


#pivot data 
allele_freqs <- allele_freqs %>% pivot_wider(names_from = group, values_from = present)

#get alleles present only in one pop
private_alleles <- allele_freqs %>% 
  rowwise() %>%
  filter(sum(c_across(cols = 2:length(allele_freqs))) == 1)

private_by_site <- data.frame(colSums(private_alleles[,-1]))
write.csv(private_by_site, "private_by_site.csv")

private_by_pop <- data.frame(colSums(private_alleles[,-1]))
write.csv(private_by_pop, "private_by_pop.csv")

private_by_state <- data.frame(colSums(private_alleles[,-1]))
write.csv(private_by_state, "private_by_state.csv")

# plot on map
private_by_site <- private_by_site %>% 
  mutate(site = row.names(private_by_site))
private_by_site <- private_by_site %>% 
  mutate(lat = site_coords[match(private_by_site$site,site_coords$Site),2],
         lon = site_coords[match(private_by_site$site,site_coords$Site),3]
  ) %>%
  rename(private_allele_count = colSums.private_alleles....1..)

private_by_site <- st_as_sf(private_by_site, coords = c(4,3), remove = FALSE, crs = 4326)

ggplot() +
  geom_sf(data = map) +
  geom_sf(data = private_by_site$geometry, aes(color = private_by_site$private_allele_count)) +
  scale_fill_viridis_c(option = "inferno", aesthetics = "color") +
  coord_sf(
    xlim = c(-105, -75),
    ylim = c(20, 42)
  ) +
  theme_minimal()

# plot by state
all_states <- map_data("state")
private_by_state <- private_by_state %>%
  mutate(region = tolower(state.name[match(rownames(private_by_state), state.abb)]))
#rename(private_allele_count = colSums.private_alleles....1..)


ggplot(private_by_state, aes(map_id = region)) + 
  geom_map(aes(fill = private_allele_count), map = all_states) +
  scale_fill_viridis_c(option = "inferno", aesthetics = "color") +
  coord_sf(
    xlim = c(-105, -75),
    ylim = c(20, 42)
  ) +
  theme_minimal()

###########################
## LD decay plotting script 
###########################

rm(list = ls())
install.packages("tidyverse")
library(tidyverse)

# set path
my_bins <- "./Ivom_chr2.ld_decay_bins"

# read in data
ld_bins <- read_table(my_bins)

# plot LD decay
ggplot(ld_bins, aes(distance, avg_R2)) + geom_line() +
  xlab("Distance (bp)") + ylab(expression(italic(r)^2)) +
  coord_cartesian(xlim = c(0,50000))

####################################################################
## RANGE EXPANSION ANALYSIS (Peter and Slatkin 2015, Evolution) ##
####################################################################

BiocManager::install("snpStats")
library(snpStats)
devtools::install_github("BenjaminPeter/rangeExpansion", ref="package")
library(rangeExpansion)

# import data
snp.file <- "Ivom_wild_rp_out_all.bed"
coord.file <- "rangeExp_coords_all.tsv"
region <- list(NULL, "REGION_1", "REGION_2", c("REGION_1", "REGION_2"))

count(rp_gt$site)

raw.data <- load.data(snp.file, n.snp=40000, coord.file, ploidy=2)
pop <- make.pop(raw.data, ploidy=2)
psi <- get.all.psi(pop)
psi_t <- t(psi)
psi_t[25 ,]
psi_t <- psi_t[-25,-25]
results <- run.single.region(region=c("REGION_1", "REGION_2"), pop=pop, psi=psi_t, xlen=20, ylen=40)
results_reg1 <- run.single.region(region="REGION_1", pop=pop, psi=psi_t, xlen=40, ylen=40)
results_reg2 <- run.single.region(region="REGION_2", pop=pop, psi=psi_t, xlen=10, ylen=20)

summary.origin.results(results)
plot.origin.results(results, add.samples = F, add.sample.het = T)
summary.origin.results(results_reg1)
plot.origin.results(results_reg1)
summary.origin.results(results_reg2)
plot.origin.results(results_reg2)
colnames(psi) <- results[["coords"]][["pop"]]
row.names(psi) <- results[["coords"]][["pop"]]
pop_psi <- rowSums(psi)
pop_psi <- tibble(results[["coords"]][["pop"]],pop_psi)
colnames(pop_psi) <- c("site","psi")

pop_psi <- pop_psi %>%
  mutate(sitelats = site_coords[match(pop_psi$site,site_coords$Site),2],
         sitelons = site_coords[match(pop_psi$site,site_coords$Site),3]
  )
pop_psi <- st_as_sf(pop_psi, coords=c("sitelons", "sitelats"), crs = 4326)

pop_psi <- pop_psi %>%
  filter(site != "LA-JK")

ggplot() +
  geom_sf(data = map) +
  geom_sf(data = pop_psi$geometry, aes(color = pop_psi$psi)) +
  scale_fill_viridis_c(option = "inferno", aesthetics = "color") +
  coord_sf(
    xlim = c(-105, -75),
    ylim = c(20, 42)
  ) +
  theme_minimal()

#################################
## Tree Visualization ##
#################################
BiocManager::install("ggtree")
library(ggtree)

nj_wild_mx_out <- read.tree("./Ivom_wild_mx_outgroup.newick")

nj_wild <- read.tree("./results_expanded_data/Chapter1/Ivom_wild.newick")

ggplot(nj_wild) + geom_tree() + theme_tree()

t1 <- ggtree(nj_wild, layout="circular") %<+% wild_pops +
  geom_tippoint(aes(color=cluster)) +
  scale_color_manual(values=c(Arkansas = "#C77CFF", Atlantic = "#F8766D", Florida = "#7CAE00", Gulf = "#00BFC4"))
t1

