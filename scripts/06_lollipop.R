library(readxl)
library(dplyr)
library(ggplot2)
library(maftools)

#Mapas de mutaciones TCGA
library(maftools)
maf_obj <- read.maf(maf = maf)
lollipopPlot(maf_obj, gene = "TP53", AACol = "HGVSp_Short", showMutationRate = TRUE)
lollipopPlot(maf_obj, gene = "NOTCH1", AACol = "HGVSp_Short")

# 1. Cargar la pestaña de epitelio oral sano
t4 <- read_excel("data/Supp_Table4_sitios.xlsx", sheet = "sitednds_oral")

# 2. Filtrar TP53 y NOTCH1 y extraer la posición del aminoácido
t4_plot <- t4 %>%
  filter(gene %in% c("TP53", "NOTCH1"), aachange != ".") %>%
  mutate(
    AA_pos = as.numeric(gsub("[^0-9]", "", aachange)),
    Tipo = ifelse(grepl("missense", impact, ignore.case = TRUE),
                  "Missense", "Truncante (Nonsense / Splice)")
  ) %>%
  filter(!is.na(AA_pos)) %>%
  group_by(gene, AA_pos, Tipo) %>%
  summarise(freq = sum(freq, na.rm = TRUE), .groups = "drop")

# 3. Generar el Lollipop de la Tabla 4 (sano)
p_t4 <- ggplot(t4_plot, aes(x = AA_pos, y = freq, color = Tipo)) +
  geom_segment(aes(xend = AA_pos, y = 0, yend = freq), linewidth = 0.6) +
  geom_point(size = 2.2, alpha = 0.9) +
  facet_wrap(~ gene, scales = "free", ncol = 1) +
  scale_color_manual(values = c("Missense" = "#2b8cbe",
                                "Truncante (Nonsense / Splice)" = "#e34a33")) +
  labs(
    title = "Sitios bajo selección positiva en epitelio oral sano (Tabla 4)",
    subtitle = "Hotspots de mutación en TP53 y NOTCH1 (Lawson et al., 2025 - sitednds_oral)",
    x = "Posición del aminoácido en la proteína",
    y = "Frecuencia (freq)",
    color = "Impacto funcional"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    strip.text = element_text(face = "bold", size = 13)
  )

ggsave("results/Lollipop_Tabla4_sano.png", p_t4, width = 10, height = 6.5, dpi = 300)
