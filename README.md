# TFG: mutaciones somáticas de baja frecuencia (NanoSeq)

Comparación de epitelio oral sano (Lawson et al., Nature 2025) con tumores de
cabeza y cuello (TCGA-HNSC): genes, sitios y mapas de mutaciones en la proteína.

## Scripts
- `01_cargar_datos.R`: carga de las tablas suplementarias
- `02_top_genes.R`: genes con más mutaciones no sinónimas
- `03_anotar_genes.R`: anotación de genes por coordenadas (validada con sangre)
- `04_tcga_hnsc.R`: descarga de TCGA-HNSC
- `05_comparar_sano_tumor.R`: dN/dS en sano frente a frecuencia en tumor
- `06_lollipop_sano_vs_tumor.R`: mapas de mutaciones en TP53 y NOTCH1

## Datos
No se incluyen. Las tablas suplementarias están en el artículo y TCGA se
descarga con TCGAbiolinks.
