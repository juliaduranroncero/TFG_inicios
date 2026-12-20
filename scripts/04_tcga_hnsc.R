# Descarga TCGA-HNSC y calcula, por gen, el % de pacientes con una mutación que cambia la proteína. Después lo une con los datos de epitelio oral.
source("scripts/01_explorar_lawson.R")
library(tidyverse)
library(TCGAbiolinks)

dir.create("data/tcga", showWarnings = FALSE, recursive = TRUE)

# --- 1. Descarga (la primera vez tarda; luego usa la copia) -----------
rds_tcga <- "data/rds/tcga_hnsc_maf.rds"
if (file.exists(rds_tcga)) {
  maf <- readRDS(rds_tcga)
} else {
  query <- GDCquery(project = "TCGA-HNSC",
                    data.category = "Simple Nucleotide Variation",
                    data.type = "Masked Somatic Mutation")
  GDCdownload(query, directory = "data/tcga")
  maf <- GDCprepare(query, directory = "data/tcga")
  saveRDS(maf, rds_tcga)
}

dim(maf)
head(colnames(maf), 20)
table(maf$Variant_Classification)

# --- 2. % de pacientes con mutación que cambia la proteína ------------
clases_nonsyn <- c("Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation",
                   "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del",
                   "In_Frame_Ins", "Splice_Site", "Translation_Start_Site")

maf <- maf %>% mutate(paciente = substr(Tumor_Sample_Barcode, 1, 12))
n_pacientes <- n_distinct(maf$paciente)
message("Pacientes en TCGA-HNSC: ", n_pacientes)

tumor_gen <- maf %>%
  filter(Variant_Classification %in% clases_nonsyn) %>%
  distinct(Hugo_Symbol, paciente) %>%
  count(Hugo_Symbol, name = "tumores_mutados") %>%
  mutate(pct_tumores = 100 * tumores_mutados / n_pacientes) %>%
  arrange(desc(pct_tumores))

head(tumor_gen, 15)

# --- 3. Unir con el epitelio oral (genes del panel) -------------------
comparativa <- dnds_oral %>%
  transmute(gene_name,
            oral_nonsyn = n_mis + n_non + n_spl + n_ind,
            oral_dnds_mis = wmis_cv) %>%
  left_join(tumor_gen, by = c("gene_name" = "Hugo_Symbol")) %>%
  arrange(desc(pct_tumores))

head(comparativa, 20)
saveRDS(comparativa, "data/rds/comparativa_oral_tumor.rds")