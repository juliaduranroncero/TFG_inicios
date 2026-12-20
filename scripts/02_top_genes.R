# Genes con más mutaciones no sinónimas en epitelio oral (equivalente a Fig. 2c) y comparación con sangre para detectar señal por contaminación.
source("scripts/01_explorar_lawson.R")
library(tidyverse)

# --- 1. Top 15 en epitelio oral ---------------------------------------
top <- dnds_oral %>%
  mutate(n_nonsyn = n_mis + n_non + n_spl + n_ind) %>%
  arrange(desc(n_nonsyn)) %>%
  slice_head(n = 15)

top %>% select(gene_name, n_mis, n_non, n_spl, n_ind, n_nonsyn, wmis_cv, qglobalpos_cv)

# --- 2. Gráfico apilado por tipo de mutación --------------------------
top_largo <- top %>%
  select(gene_name, Missense = n_mis, Nonsense = n_non,
         `Splice` = n_spl, Indel = n_ind) %>%
  pivot_longer(-gene_name, names_to = "tipo", values_to = "n")

orden <- top %>% arrange(n_nonsyn) %>% pull(gene_name)

ggplot(top_largo, aes(x = factor(gene_name, levels = orden), y = n, fill = tipo)) +
  geom_col() +
  coord_flip() +
  labs(x = "Gen", y = "Nº de mutaciones no sinónimas", fill = "Tipo",
       title = "Genes con más mutaciones no sinónimas en epitelio oral")

ggsave("results/02_top_genes_oral.png", width = 7, height = 5, dpi = 300)
write_csv(top, "results/02_top_genes_oral.csv")

# --- 3. Oral frente a sangre (señal de contaminación) -----------------
comparar <- dnds_oral %>%
  transmute(gene_name, oral = n_mis + n_non + n_spl + n_ind) %>%
  inner_join(dnds_sangre %>%
               transmute(gene_name, sangre = n_mis + n_non + n_spl + n_ind),
             by = "gene_name")

# Genes de la sangre bien representados también en oral (el artículo cita
# DNMT3A, TET2 y FOXP1 como posible contaminación)
comparar %>% arrange(desc(sangre)) %>% head(10)
comparar %>% filter(gene_name %in% c("DNMT3A", "TET2", "FOXP1"))