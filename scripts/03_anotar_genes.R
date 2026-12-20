# 03_anotar_genes.R
# Asigna el gen a cada mutación por COORDENADAS (sin usar first/last_bed_row)
# y valida el método con la tabla de sangre, que ya trae el gen.
source("scripts/01_explorar_lawson.R")
library(tidyverse)
library(GenomicRanges)

# --- 1. Intervalos de los genes del panel -----------------------------
limpiar_chr <- function(x) {
  x <- as.character(x)
  x <- sub("^chr", "", x)
  sub("\\.0$", "", x)           # "1.0" -> "1"
}

gr_genes <- GRanges(limpiar_chr(panel_genes$chr),
                    IRanges(panel_genes$bed_start + 1, panel_genes$bed_end),
                    gene = panel_genes$gene)

# --- 2. Función de anotación ------------------------------------------
anotar <- function(df) {
  chr_txt <- limpiar_chr(df$chr)
  gr <- GRanges(ifelse(is.na(chr_txt), "NA", chr_txt),
                IRanges(df$pos, df$pos))
  ov <- findOverlaps(gr, gr_genes)
  df$n_genes_solapan <- tabulate(queryHits(ov), nbins = length(gr))
  primero <- ov[!duplicated(queryHits(ov))]
  df$gene_asignado <- NA_character_
  df$gene_asignado[queryHits(primero)] <- gr_genes$gene[subjectHits(primero)]
  df
}

# --- 3. Validación con sangre -----------------------------------------
mut_sangre <- anotar(mut_sangre)

con_ambos <- !is.na(mut_sangre$gene) & !is.na(mut_sangre$gene_asignado)
message("Sangre: mutaciones con gen en ambas columnas: ", sum(con_ambos))
message("Sangre: % de coincidencia: ",
        round(100 * mean(mut_sangre$gene[con_ambos] == mut_sangre$gene_asignado[con_ambos]), 2))
message("Sangre: con gen de los autores pero sin gen mío: ",
        sum(!is.na(mut_sangre$gene) & is.na(mut_sangre$gene_asignado)))
message("Sangre: mutaciones en solapes de 2 o más genes: ",
        sum(mut_sangre$n_genes_solapan > 1))

# Casos en que no coincide (para investigar)
mut_sangre %>%
  filter(!is.na(gene), !is.na(gene_asignado), gene != gene_asignado) %>%
  count(gene, gene_asignado, sort = TRUE) %>% head(10)

# --- 4. Anotar el epitelio oral ---------------------------------------
mut_oral_gen <- anotar(mut_oral)
message("Oral: mutaciones sin gen asignado: ", sum(is.na(mut_oral_gen$gene_asignado)),
        " de ", nrow(mut_oral_gen))
message("Oral: mutaciones en solapes de 2 o más genes: ",
        sum(mut_oral_gen$n_genes_solapan > 1))

mut_oral_gen %>% count(gene_asignado, sort = TRUE) %>% head(15)

saveRDS(mut_oral_gen, "data/rds/mut_oral_gen.rds")
