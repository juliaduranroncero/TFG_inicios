# 01_cargar_datos.R
# Carga todas las tablas de Lawson et al. 2025 con nombres fijos.
# La primera vez lee los Excel (lento); después usa copias .rds (rápido).
# Para forzar una relectura, borra la carpeta data/rds.

library(tidyverse)
library(readxl)

dir.create("data/rds", showWarnings = FALSE)

# --- Funciones auxiliares ---------------------------------------------

# Busca UN archivo en data/ cuyo nombre contenga el patrón
buscar <- function(patron) {
  f <- list.files("data", pattern = patron, full.names = TRUE, ignore.case = TRUE)
  f <- f[!grepl("^~\\$", basename(f))]   # ignora archivos temporales de Excel
  if (length(f) != 1) {
    stop("Esperaba 1 archivo con '", patron, "' y encontré ", length(f), ": ",
         paste(basename(f), collapse = ", "))
  }
  f
}

# Si existe la copia .rds la usa; si no, ejecuta la lectura y la guarda
cargar_cache <- function(nombre, lectura) {
  rds <- file.path("data/rds", paste0(nombre, ".rds"))
  if (file.exists(rds)) {
    message("[caché]   ", nombre)
    return(readRDS(rds))
  }
  message("[leyendo] ", nombre, "  (", format(Sys.time(), "%H:%M:%S"), ")")
  obj <- lectura
  saveRDS(obj, rds)
  message("[hecho]   ", nombre, "  (", format(Sys.time(), "%H:%M:%S"), ")")
  obj
}

# Convierte a número las columnas de profundidad (venían como texto)
limpiar_mut <- function(df) {
  cols <- intersect(c("depth_norm_fwd", "depth_norm_rev", "depth_fwd", "depth_rev"),
                    names(df))
  df %>% mutate(across(all_of(cols), ~ suppressWarnings(as.numeric(.x))))
}

# Compara dimensiones reales con las esperadas
comprobar <- function(obj, nombre, filas, cols) {
  ok <- nrow(obj) == filas && ncol(obj) == cols
  message(sprintf("%-16s %7d x %-3d %s", nombre, nrow(obj), ncol(obj),
                  ifelse(ok, "OK", paste0("AVISO: se esperaba ", filas, " x ", cols))))
}

# --- 1. Panel de genes ------------------------------------------------
f_panel <- buscar("Targeted panel design")
panel_genes    <- cargar_cache("panel_genes",
                               read_excel(f_panel, sheet = "Gene list"))
panel_regiones <- cargar_cache("panel_regiones",
                               read_excel(f_panel, sheet = "Chromosome coordinates",
                                          skip = 1,
                                          col_types = c("text", "numeric", "numeric")))

# --- 2. Resultados dN/dS por gen --------------------------------------
f_dnds <- buscar("Output of the dNdScv")
dnds_oral       <- cargar_cache("dnds_oral",
                                read_excel(f_dnds, sheet = "dNdScv_output_oral_epithelium"))
dnds_oral_exoma <- cargar_cache("dnds_oral_exoma",
                                read_excel(f_dnds, sheet = "dNdScv_output_oral_epithelium_e"))
dnds_sangre     <- cargar_cache("dnds_sangre",
                                read_excel(f_dnds, sheet = "dNdScv_output_blood"))

# --- 3. Mutaciones (tablas grandes: tardan un par de minutos) ---------
mut_oral   <- cargar_cache("mut_oral",
                           limpiar_mut(read_excel(buscar("Mutations in oral"),
                                                  col_types = c("text", rep("guess", 18)))))
mut_sangre <- cargar_cache("mut_sangre",
                           limpiar_mut(read_excel(buscar("Mutations in blood"),
                                                  col_types = c("text", rep("guess", 31)))))

# --- 4. Tabla 4: sitios seleccionados (todas las hojas) ---------------
f_sitios <- buscar("Table[ _]?4")
hojas <- excel_sheets(f_sitios)
sitios <- cargar_cache("sitios",
                       map(set_names(hojas), ~ read_excel(f_sitios, sheet = .x)))

# --- Comprobaciones ---------------------------------------------------
message("\nDimensiones (filas x columnas):")
comprobar(panel_genes,      "panel_genes",      275, 12)
comprobar(panel_regiones,   "panel_regiones",   3937, 3)
comprobar(dnds_oral,        "dnds_oral",        239, 28)
comprobar(dnds_sangre,      "dnds_sangre",      239, 28)
comprobar(mut_oral,         "mut_oral",         341620, 19)
comprobar(mut_sangre,       "mut_sangre",       75377, 32)
message("dnds_oral_exoma: ", nrow(dnds_oral_exoma), " x ", ncol(dnds_oral_exoma))
message("sitios (hojas): ", paste(names(sitios), collapse = " | "))
iwalk(sitios, ~ message("  ", .y, ": ", nrow(.x), " x ", ncol(.x)))

# Convertir el texto "NA" en NA real
na_texto <- function(df) {
  df %>% mutate(across(where(is.character), ~ na_if(.x, "NA")))
}
mut_oral   <- na_texto(mut_oral)
mut_sangre <- na_texto(mut_sangre)
