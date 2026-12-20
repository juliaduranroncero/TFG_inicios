# Mapa de mutaciones en la proteína (TP53 y NOTCH1):
#   - Epitelio oral sano: sitios bajo selección (Tabla 4 de Lawson 2025)
#   - Tumor: mutaciones de TCGA-HNSC
source("scripts/01_explorar_lawson.R")
library(tidyverse)

genes <- c("TP53", "NOTCH1")

# --- 1. Epitelio sano (Tabla 4, hoja sitednds_oral) --------------------
t4 <- sitios$sitednds_oral

sano <- t4 %>%
  filter(gene %in% genes, qval < 0.01) %>%
  mutate(AA_pos = as.numeric(str_extract(aachange, "\\d+")),
         Tipo = case_when(
           impact == "Missense"                          ~ "Missense",
           impact %in% c("Nonsense", "Essential_Splice") ~ "Truncante",
           impact == "Synonymous"                        ~ "Sinónima")) %>%
  filter(!is.na(AA_pos)) %>%               # quita los splice (aachange = ".")
  group_by(gene, AA_pos, Tipo) %>%
  summarise(n = sum(freq, na.rm = TRUE), .groups = "drop") %>%
  mutate(fuente = "Epitelio sano (Tabla 4)")

# Sitios de splicing que no se dibujan (no tienen posición de aminoácido)
n_splice <- t4 %>%
  filter(gene %in% genes, impact == "Essential_Splice") %>%
  count(gene, name = "n_splice_sin_dibujar")
print(n_splice)

# --- 2. Tumor (TCGA-HNSC) ----------------------------------------------
maf <- readRDS("data/rds/tcga_hnsc_maf.rds")

tumor <- maf %>%
  filter(Hugo_Symbol %in% genes, !is.na(HGVSp_Short), HGVSp_Short != "") %>%
  mutate(paciente = substr(Tumor_Sample_Barcode, 1, 12),
         gene     = Hugo_Symbol,
         AA_pos   = as.numeric(str_extract(HGVSp_Short, "\\d+")),
         Tipo = case_when(
           Variant_Classification == "Missense_Mutation" ~ "Missense",
           Variant_Classification %in% c("Nonsense_Mutation", "Frame_Shift_Del",
                                         "Frame_Shift_Ins", "Splice_Site") ~ "Truncante",
           Variant_Classification == "Silent" ~ "Sinónima")) %>%
  filter(!is.na(AA_pos), !is.na(Tipo)) %>%
  distinct(paciente, gene, AA_pos, Tipo) %>%   # 1 paciente = 1 cuenta por sitio
  count(gene, AA_pos, Tipo, name = "n") %>%
  mutate(fuente = "Tumor (TCGA-HNSC)")

# --- 3. Unir y pasar a proporción dentro de cada gen y fuente ----------
# Las cifras no son comparables (donantes frente a pacientes), pero sí la forma de la distribución.
todo <- bind_rows(sano, tumor) %>%
  filter(!is.na(Tipo)) %>%
  group_by(fuente, gene) %>%
  mutate(prop = n / sum(n)) %>%
  ungroup()

# Resumen por gen y fuente (útil para la tutoría)
todo %>% group_by(fuente, gene, Tipo) %>%
  summarise(sitios = n(), mutaciones = sum(n), .groups = "drop") %>%
  print(n = 30)

# --- 4. Figura ---------------------------------------------------------
p <- ggplot(todo, aes(x = AA_pos, y = prop, colour = Tipo)) +
  geom_segment(aes(xend = AA_pos, y = 0, yend = prop), linewidth = 0.5) +
  geom_point(size = 1.8, alpha = 0.9) +
  facet_grid(fuente ~ gene, scales = "free_x") +
  scale_colour_manual(values = c(Missense  = "#2b8cbe",
                                 Truncante = "#e34a33",
                                 Sinónima  = "#999999")) +
  labs(x = "Posición del aminoácido en la proteína",
       y = "Proporción de mutaciones",
       colour = "Tipo",
       title = "Distribución de mutaciones en la proteína: sano frente a tumor",
       subtitle = "Los sitios de splicing esenciales no se muestran (sin posición de aminoácido)") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "bottom",
        panel.grid.minor = element_blank(),
        strip.text = element_text(face = "bold"))

print(p)
ggsave("results/06_lollipop_sano_vs_tumor.png", p, width = 11, height = 6.5, dpi = 300)
