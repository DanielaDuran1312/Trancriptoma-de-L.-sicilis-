# Análisis de anotación funcional en RStudio

Se utilizó el programa **RStudio** para realizar el análisis de los resultados de anotación funcional obtenidos mediante Trinotate. Se desarrolló un script en R que permitió organizar, cuantificar y visualizar la información funcional del transcriptoma.

El análisis se dividió en cinco entregables: resumen de genes y transcritos anotados, comparación de bases de datos mediante un diagrama de Venn, análisis de categorías KEGG, identificación de rutas metabólicas y clasificación de funciones Gene Ontology (GO).

## 1. Instalación y carga de librerías

Se utilizaron los paquetes `tidyverse` y `ggvenn` para el procesamiento de los datos, la manipulación de tablas y la generación de gráficos.

```r
paquetes <- c("tidyverse", "ggvenn")
nuevos <- paquetes[!(paquetes %in% installed.packages()[,"Package"])]
if(length(nuevos)) install.packages(nuevos)

library(tidyverse)
library(ggvenn)
```

## 2. Carga y procesamiento del archivo de anotación

Se realizó la lectura del archivo de anotación generado por Trinotate. El script permite identificar automáticamente el separador utilizado en el archivo (tabulaciones o espacios múltiples), así como ajustar los nombres de las columnas.

```r
archivo_input <- "anotacion.txt"

lineas <- readLines(archivo_input)
lineas <- lineas[trimws(lineas) != ""]
lineas[1] <- gsub("^#", "", lineas[1])

if (grepl("\t", lineas[1])) {
  df <- read.delim(text = lineas, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
} else {
  df <- read.table(text = lineas, header = TRUE, sep = "", fill = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
}

colnames(df) <- trimws(colnames(df))
```

### Identificación de anotaciones válidas

Se definió una función para identificar los registros que contienen información de anotación, descartando valores ausentes o representados mediante puntos.

```r
es_anotado <- function(vec) {
  !is.na(vec) & vec != "." & vec != ".." & trimws(as.character(vec)) != ""
}
```

Posteriormente, se identificaron automáticamente las columnas correspondientes a los identificadores de genes y transcritos.

```r
col_gene <- grep("gene.*id", colnames(df), ignore.case = TRUE, value = TRUE)[1]
col_tx <- grep("transcript.*id", colnames(df), ignore.case = TRUE, value = TRUE)[1]

if(is.na(col_gene)) col_gene <- colnames(df)[1]
if(is.na(col_tx)) col_tx <- colnames(df)[2]
```

## 3. Entregable 1: Resumen de genes y proteínas anotados y no anotados

Se realizó un análisis cuantitativo para determinar el número de genes y transcritos que presentaron evidencia de anotación funcional, así como aquellos que no contaron con anotaciones en las bases de datos evaluadas.

Para ello, se identificaron las columnas relacionadas con BLAST, Pfam, Gene Ontology (GO), KEGG, EggNOG y Swiss-Prot.

```r
cols_funcionales <- grep("BLAST|Pfam|GO|KEGG|eggnog|sprot", colnames(df), ignore.case = TRUE, value = TRUE)

df$Anotado <- apply(df[, cols_funcionales, drop = FALSE], 1, function(row) any(es_anotado(row)))
```

Posteriormente, se contabilizaron los genes únicos y los transcritos, clasificándolos de acuerdo con su estado de anotación. Se calcularon los porcentajes correspondientes a cada categoría.

El resultado se almacenó en un archivo CSV denominado `resumen_anotacion_genes_proteinas.csv`.

```r
resumen_genes <- df %>%
  group_by(.data[[col_gene]]) %>%
  summarise(Anotado = any(Anotado), .groups = "drop") %>%
  summarise(
    Anotados = sum(Anotado),
    No_Anotados = sum(!Anotado),
    Total = n(),
    Porc_Anotados = round((Anotados / Total) * 100, 2),
    Porc_No_Anotados = round((No_Anotados / Total) * 100, 2)
  )

resumen_tx <- df %>%
  summarise(
    Anotados = sum(Anotado),
    No_Anotados = sum(!Anotado),
    Total = n(),
    Porc_Anotados = round((Anotados / Total) * 100, 2),
    Porc_No_Anotados = round((No_Anotados / Total) * 100, 2)
  )

tabla_resumen <- data.frame(
  Nivel = c("Genes", "Genes", "Genes", "Transcritos/Proteínas", "Transcritos/Proteínas", "Transcritos/Proteínas"),
  Estado = c("Anotados", "No Anotados", "Total", "Anotados", "No Anotados", "Total"),
  Cantidad = c(resumen_genes$Anotados, resumen_genes$No_Anotados, resumen_genes$Total,
               resumen_tx$Anotados, resumen_tx$No_Anotados, resumen_tx$Total),
  Porcentaje = c(resumen_genes$Porc_Anotados, resumen_genes$Porc_No_Anotados, 100.00,
                 resumen_tx$Porc_Anotados, resumen_tx$Porc_No_Anotados, 100.00)
)

write.csv(tabla_resumen, "resumen_anotacion_genes_proteinas.csv", row.names = FALSE)

print(tabla_resumen)
```

## 4. Entregable 2: Comparación de bases de datos mediante un diagrama de Venn

Se generó un diagrama de Venn para comparar la distribución de las secuencias anotadas mediante tres herramientas: BLASTX, BLASTP y Pfam.

Se identificaron las columnas correspondientes a cada herramienta y se utilizaron los identificadores de los transcritos para establecer las coincidencias y exclusividades entre los conjuntos.

```r
col_bx <- grep("sprot.*BLASTX", colnames(df), ignore.case = TRUE, value = TRUE)[1]
col_bp <- grep("sprot.*BLASTP", colnames(df), ignore.case = TRUE, value = TRUE)[1]
col_pf <- grep("Pfam", colnames(df), ignore.case = TRUE, value = TRUE)[1]

lista_venn <- list()

if(!is.na(col_bx)) lista_venn[["BLASTX (SwissProt)"]] <- df[[col_tx]][es_anotado(df[[col_bx]])]
if(!is.na(col_bp)) lista_venn[["BLASTP (SwissProt)"]] <- df[[col_tx]][es_anotado(df[[col_bp]])]
if(!is.na(col_pf)) lista_venn[["Pfam (Dominios)"]] <- df[[col_tx]][es_anotado(df[[col_pf]])]

if(length(lista_venn) > 0) {
  p_venn <- ggvenn(
    lista_venn,
    fill_color = c("#3182bd", "#31a354", "#e6550d")[1:length(lista_venn)],
    stroke_size = 0.5, set_name_size = 4, text_size = 4
  ) +
    labs(title = "Comparación de Anotaciones por Base de Datos") +
    theme(plot.title = element_text(face = "bold", size = 14, hjust = 0.5))

  ggsave("diagrama_venn_bases_datos.png", plot = p_venn, width = 7, height = 6, dpi = 300)
}
```

El resultado se guardó como `diagrama_venn_bases_datos.png`, con una resolución de 300 dpi.

## 5. Entregables 3 y 4: Análisis de categorías KEGG y rutas metabólicas

Se identificaron las columnas correspondientes a KEGG para recuperar las anotaciones relacionadas con categorías funcionales e información de rutas metabólicas.

```r
cols_kegg <- grep("kegg", colnames(df), ignore.case = TRUE, value = TRUE)
```

### 5.1. Entregable 3: Gráfica de especificaciones KEGG

Se recopilaron las anotaciones KEGG presentes en el archivo y se contabilizaron sus frecuencias. Posteriormente, se seleccionaron las diez categorías o identificadores más frecuentes para representarlos mediante una gráfica de barras.

```r
if(length(cols_kegg) > 0) {

  kegg_vals <- c()

  for(col in cols_kegg) {
    vals <- df[[col]][es_anotado(df[[col]])]
    kegg_vals <- c(kegg_vals, unlist(strsplit(as.character(vals), "`")))
  }

  kegg_vals <- kegg_vals[es_anotado(kegg_vals) & kegg_vals != "."]

  if(length(kegg_vals) > 0) {

    df_kegg <- data.frame(Categoria_KEGG = kegg_vals) %>%
      count(Categoria_KEGG, sort = TRUE) %>%
      head(10)

    p_kegg <- ggplot(df_kegg, aes(x = reorder(Categoria_KEGG, n), y = n)) +
      geom_col(fill = "#2b5c8f", color = "black", width = 0.6) +
      coord_flip() +
      labs(
        title = "Top Especificaciones y Categorías KEGG",
        x = "Categoría / Identificador KEGG",
        y = "Frecuencia de Anotaciones"
      ) +
      theme_bw() +
      theme(
        plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
        axis.text = element_text(size = 10)
      )

    ggsave("especificaciones_kegg.png", plot = p_kegg, width = 8, height = 5, dpi = 300)
  }
}
```

La gráfica resultante se guardó como `especificaciones_kegg.png`.

### 5.2. Entregable 4: Tabla de rutas metabólicas KEGG

Se generó una tabla que relaciona los identificadores de genes y transcritos con las rutas metabólicas asignadas mediante KEGG. Se recuperaron las anotaciones de cada registro y se eliminaron las filas duplicadas.

```r
rutas_list <- list()

for(i in 1:nrow(df)) {
  g_id <- df[[col_gene]][i]
  t_id <- df[[col_tx]][i]

  for(col in cols_kegg) {
    val <- df[[col]][i]

    if(es_anotado(val)) {
      rutas <- unlist(strsplit(as.character(val), "`"))

      for(r in rutas) {
        if(es_anotado(r) & r != ".") {
          rutas_list[[length(rutas_list) + 1]] <- data.frame(
            ID_Gen = g_id,
            ID_Transcrito = t_id,
            Ruta_Metabolica_KEGG = r
          )
        }
      }
    }
  }
}

if(length(rutas_list) > 0) {
  tabla_rutas_kegg <- do.call(rbind, rutas_list) %>% distinct()

  write.csv(tabla_rutas_kegg, "rutas_metabolicas_kegg.csv", row.names = FALSE)
}
```

El resultado se almacenó en el archivo `rutas_metabolicas_kegg.csv`.

## 6. Entregable 5: Clasificación de funciones Gene Ontology (GO)

Se analizaron las anotaciones correspondientes a Gene Ontology (GO) para identificar los términos funcionales más frecuentes en el transcriptoma.

Se recuperaron los términos presentes en las columnas relacionadas con GO y se contabilizaron sus frecuencias. Finalmente, se seleccionaron los doce términos más frecuentes para representarlos mediante una gráfica de barras.

```r
cols_go <- grep("GO|ontology", colnames(df), ignore.case = TRUE, value = TRUE)

if(length(cols_go) > 0) {

  go_terms <- c()

  for(col in cols_go) {
    vals <- df[[col]][es_anotado(df[[col]])]

    if(length(vals) > 0) {
      items <- unlist(strsplit(as.character(vals), "[`,]"))
      terms <- gsub(".*\\^", "", items)
      terms <- terms[es_anotado(terms) & !grepl("^GO:", terms)]
      go_terms <- c(go_terms, terms)
    }
  }

  if(length(go_terms) > 0) {

    df_go <- data.frame(Termino_GO = go_terms) %>%
      count(Termino_GO, sort = TRUE) %>%
      head(12)

    p_go <- ggplot(df_go, aes(x = reorder(Termino_GO, n), y = n)) +
      geom_col(fill = "#27ae60", color = "black", width = 0.6) +
      coord_flip() +
      labs(
        title = "Funciones Gene Ontology (GO) Más Frecuentes",
        x = "Término / Función GO",
        y = "Frecuencia de Asignación"
      ) +
      theme_bw() +
      theme(
        plot.title = element_text(face = "bold", size = 13, hjust = 0.5),
        axis.text = element_text(size = 10)
      )

    ggsave("grafica_gene_ontology.png", plot = p_go, width = 9, height = 5.5, dpi = 300)
  }
}
```

La gráfica se guardó como `grafica_gene_ontology.png`.

## 7. Finalización del análisis

Al finalizar el procesamiento, se mostró un mensaje en consola para indicar la conclusión del script.

```r
cat("\n¡Proceso finalizado con éxito! Todos los archivos fueron guardados correctamente en tu directorio de trabajo.\n")
```