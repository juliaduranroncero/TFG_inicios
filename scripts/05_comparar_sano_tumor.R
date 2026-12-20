# Compara, gen a gen, la selección en epitelio oral sano (dN/dS)
# con la frecuencia en tumores TCGA-HNSC.
source("scripts/01_explorar_lawson.R")
library(tidyverse)

comparativa <- readRDS("data/rds/comparativa_oral_tumor.rds")

# --- 1. Unificar nombres de transcritos (CDKN2A.p14arf -> CDKN2A) ----
tumor_gen <- maf_tumor <- NULL   # se recalcula abajo sin depender del script 04
maf <- readRDS("data/rds/tcga_hnsc_maf.rds")

clases_nonsyn <- c("Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation",
                   "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del",
                   "In_Frame_Ins", "Splice_Site", "Translation_Start_Site")
maf <- maf %>% mutate(paciente = substr(Tumor_Sample_Barcode, 1, 12))
n_pacientes <- n_distinct(maf$paciente)

tumor_gen <- maf %>%
  filter(Variant_Classification %in% clases_nonsyn) %>%
  distinct(Hugo_Symbol, paciente) %>%
  count(Hugo_Symbol, name = "tumores_mutados") %>%
  mutate(pct_tumores = 100 * tumores_mutados / n_pacientes)

oral <- dnds_oral %>%
  mutate(gene = sub("\\..*$", "", gene_name),
         oral_nonsyn = n_mis + n_non + n_spl + n_ind) %>%
  group_by(gene) %>%
  slice_max(oral_nonsyn, n = 1, with_ties = FALSE) %>%   # una fila por gen
  ungroup()

comp <- oral %>%
  select(gene, oral_nonsyn, wmis = wmis_cv, wnon = wnon_cv,
         q_pos = qglobalpos_cv) %>%
  left_join(tumor_gen, by = c("gene" = "Hugo_Symbol")) %>%
  mutate(pct_tumores = replace_na(pct_tumores, 0),
         tumores_mutados = replace_na(tumores_mutados, 0L))

message("Genes del panel: ", nrow(comp), " | CDKN2A: ",
        round(comp$pct_tumores[comp$gene == "CDKN2A"], 1), "% de tumores")

# --- 2. Clasificar genes ----------------------------------------------
# Selección positiva en oral = q global < 0.05; se excluyen los tres genes
# que el artículo atribuye a contaminación con sangre.
contaminacion <- c("DNMT3A", "TET2", "FOXP1")

comp <- comp %>%
  mutate(sel_oral = !is.na(q_pos) & q_pos < 0.05 & !gene %in% contaminacion,
         frecuente_tumor = pct_tumores >= 5,
         grupo = case_when(
           sel_oral & frecuente_tumor  ~ "Seleccionado en sano y frecuente en tumor",
           sel_oral & !frecuente_tumor ~ "Seleccionado en sano, poco frecuente en tumor",
           !sel_oral & frecuente_tumor ~ "No seleccionado en sano, frecuente en tumor",
           TRUE                        ~ "Resto"))

comp %>% count(grupo)
comp %>% filter(grupo != "Resto") %>%
  arrange(grupo, desc(pct_tumores)) %>%
  select(grupo, gene, pct_tumores, wmis, q_pos) %>% print(n = 60)

# --- 3. Figura ---------------------------------------------------------
etiquetas <- comp %>% filter(grupo != "Resto", pct_tumores >= 8 | sel_oral & wmis > 3)

ggplot(comp %>% filter(grupo != "Resto"),
       aes(x = pct_tumores, y = wmis, colour = grupo)) +
  geom_hline(yintercept = 1, linetype = "dashed") +
  geom_point(size = 2.5) +
  geom_text(data = etiquetas, aes(label = gene), vjust = -0.8, size = 3,
            show.legend = FALSE) +
  scale_y_log10() +
  labs(x = "% de tumores HNSC con mutación no sinónima (TCGA)",
       y = "dN/dS de missense en epitelio oral sano (escala log)",
       colour = NULL,
       title = "Selección en epitelio sano frente a frecuencia en tumor") +
  theme(legend.position = "bottom")

ggsave("results/05_sano_vs_tumor.png", width = 8, height = 6, dpi = 300)
write_csv(comp %>% arrange(desc(pct_tumores)), "results/05_comparativa.csv")

#Mapas de mutaciones
library(maftools)
maf_obj <- read.maf(maf = maf)
lollipopPlot(maf_obj, gene = "TP53", AACol = "HGVSp_Short", showMutationRate = TRUE)
lollipopPlot(maf_obj, gene = "NOTCH1", AACol = "HGVSp_Short")