# Análisis Bioinformático de Mutaciones Somáticas de Baja Frecuencia (NanoSeq)

Repositorio del Trabajo de Fin de Grado (TFG) centrado en el estudio de mutaciones somáticas de baja frecuencia, selección clonal ($dN/dS$), firmas mutacionales y contexto genómico en tejidos humanos y cohortes tumorales de referencia.

## Estructura del proyecto
* `data/`: Datos de entrada (tablas suplementarias de NanoSeq, archivos MAF de TCGA, anotaciones genómicas BED/GTF). *Nota: los archivos pesados se excluyen del control de versiones mediante `.gitignore`.*
* `scripts/`: Código en R y Bash organizado secuencialmente para descarga, filtrado, cálculo de $dN/dS$, firmas mutacionales y visualización.
* `results/`: Figuras generadas, tablas resumen y resultados estadísticos.

## Entorno y dependencias (R / Bioconductor)
* `dndscv` (`im3sanger/dndscv`)
* `maftools`
* `MutationalPatterns`
* `GenomicRanges`
* `rtracklayer`
* `TCGAbiolinks`
