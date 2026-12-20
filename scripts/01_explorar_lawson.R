#Tabla de genes
library(tidyverse)
library(readxl)

archivo <- "data/Targeted panel design for targeted NanoSeq genes and coordinates (genes).xlsx"
excel_sheets(archivo)           # qué hojas tiene

panel <- read_excel(archivo, sheet = 1)
dim(panel)                          # filas y columnas
colnames(panel)                     # nombres de columnas
head(panel)                         # primeras filas

#Tabla mutaciones en sangre
library(tidyverse)
library(readxl)

archivo <- "data/Mutations in blood.xlsx"
excel_sheets(archivo)           # qué hojas tiene

blood <- read_excel(archivo, sheet = 1)
dim(blood)                          # filas y columnas
colnames(blood)                     # nombres de columnas
head(blood)                         # primeras filas

#Tabla mutaciones epitelio
library(tidyverse)
library(readxl)

archivo <- "data/Mutations in oral epithelium.xlsx"
excel_sheets(archivo)           # qué hojas tiene

oral <- read_excel(archivo, sheet = 1)
dim(oral)                          # filas y columnas
colnames(oral)                     # nombres de columnas
head(oral)                         # primeras filas

#Tabla sitios seleccionados
library(tidyverse)
library(readxl)

archivo <- "data/Output of the dNdScv method showing genes under positive and negative selection in oral epithelium and blood (resultados de dNdS).xlsx"
excel_sheets(archivo)           # qué hojas tiene

dnds_oral <- read_excel(archivo, sheet = 1)
dim(dnds_oral)                          # filas y columnas
colnames(dnds_oral)                     # nombres de columnas
head(dnds_oral)                         # primeras filas