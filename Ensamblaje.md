# Ensamblaje y evaluación de calidad

## 1. Ensamblaje de novo con Trinity

Se utilizó el programa **Trinity** para realizar el ensamblaje *de novo* del transcriptoma, a partir de las lecturas pareadas (*paired-end*) obtenidas después del proceso de limpieza y recorte con Trimmomatic.

### Ensamblaje de las cuatro muestras

```bash
Trinity --seqType fq \
--max_memory 90G \
--right ../resultados/ATX_R2_PE_trimmo.cor.fq.gz,../resultados/PRE_R2_PE_trimmo.cor.fq.gz,../resultados/CAR_R2_PE_trimmo.cor.fq.gz,../resultados/QUE_R2_PE_trimmo.cor.fq.gz \
--left ../resultados/ATX_R1_PE.trimmo.cor.fq.gz,../resultados/PRE_R1_PE_trimmo.cor.fq.gz,../resultados/CAR2_R1_PE_trimmo.cor.fq.gz,../resultados/QUE_R1_PE_trimmo.cor.fq.gz \
--CPU 28 \
--output ../resultados/trinity
```

### Ensamblaje mediante archivo de muestras

```bash
Trinity --seqType fq \
--max_memory 118G \
--samples_file Muestras.txt \
--CPU 30
```

### Evaluación de estadísticas del ensamblaje

Una vez finalizado el ensamblaje, se utilizó la herramienta `TrinityStats.pl` para obtener las estadísticas generales de las secuencias ensambladas.

```bash
TrinityStats.pl resultados/trinity.Trinity.fasta
```

## 2. Evaluación de integridad del ensamblaje con BUSCO

Se utilizó el programa **BUSCO (Benchmarking Universal Single-Copy Orthologs)** para evaluar la integridad del ensamblaje mediante la identificación de genes ortólogos conservados, considerados representativos del contenido génico esperado para el grupo taxonómico estudiado.

Se utilizó la base de datos de referencia correspondiente a artrópodos:

- `arthropoda_odb12.2` (1332 grupos BUSCO).

### Ejecución de BUSCO

```bash
busco \
-i ../resultados/trinity.Trinity.fasta \
-m transcriptome \
-l ../busco_downloads/lineages/arthropoda_odb12.2/ \
-c 30 \
-o ../resultados/busco_Copepodos
```

### Parámetros utilizados en BUSCO

| Parámetro | Descripción |
|---|---|
| `-i` | Archivo de entrada correspondiente al ensamblaje del transcriptoma. |
| `-m transcriptome` | Modo de análisis para transcriptomas. |
| `-l` | Linaje taxonómico utilizado como referencia. |
| `-c 30` | Número de hilos de procesamiento. |
| `-o` | Nombre del directorio de salida de los resultados. |

## 3. Identificación de marcos de lectura abiertos con TransDecoder

Se utilizó **TransDecoder** para identificar los marcos de lectura abiertos (ORF, *Open Reading Frames*) presentes en las secuencias ensambladas. Esta herramienta permite identificar regiones codificantes potenciales mediante la búsqueda de ORF y la evaluación de su evidencia de codificación.

### Identificación de ORF largos

Se empleó `TransDecoder.LongOrfs` para identificar los marcos de lectura abiertos de al menos 100 aminoácidos.

```bash
TransDecoder.LongOrfs \
-t ../resultados/trinity.Trinity.fasta \
-m 100 \
-O ../resultados/resultados_Transdecoder \
--complete_orfs_only
```

### Anotación de ORF mediante BLASTP

Posteriormente, se utilizó **BLASTP** para comparar las secuencias proteicas predichas con la base de datos de proteínas de UniProt/Swiss-Prot, con el propósito de identificar similitudes con proteínas previamente caracterizadas.

```bash
blastp \
-query ../resultados/resultados_Transdecoder/trinity.Trinity.fasta.transdecoder_dir/longest_orfs.pep \
-db ../datos/uniprot_sprot.fasta \
-max_target_seqs 1 \
-outfmt 6 \
-evalue 1e-5 \
-num_threads 28 \
-out ../resultados/resultados_Transdecoder_Blastp.outfmt6
```

### Predicción de proteínas con TransDecoder.Predict

Se utilizó `TransDecoder.Predict` para realizar la predicción de las regiones codificantes, conservando aquellas secuencias que presentaron evidencia de similitud con proteínas identificadas mediante BLASTP.

```bash
nohup TransDecoder.Predict \
-t ../resultados/trinity.Trinity.fasta \
-O ../resultados/resultados_Transdecoder \
--retain_blastp_hits ../resultados/resultados_Transdecoder_Blastp.outfmt6 \
> predict.log 2>&1 &
```

### Incorporación de evidencia de dominios proteicos mediante Pfam

También se consideró la evidencia de dominios proteicos obtenida mediante la base de datos Pfam, utilizando el archivo de resultados `pfam.domtblout` para complementar la predicción de regiones codificantes.

```bash
nohup TransDecoder.Predict \
-t ../resultados/trinity.Trinity.fasta \
-O ../resultados/resultados_Transdecoder \
--retain_blastp_hits ../resultados/resultados_Transdecoder_Blastp.outfmt6 \
--retain_pfam_hits pfam.domtblout \
> predict_combined.log 2>&1 &
```

## 4. Reducción de redundancia con CD-HIT

Se utilizó **CD-HIT** para agrupar secuencias proteicas similares y reducir la redundancia del conjunto de proteínas predichas mediante TransDecoder. Se estableció un umbral de identidad del 95 % para la agrupación de secuencias.

### Ejecución de CD-HIT

```bash
cd-hit \
-i ../resultados/resultados_Transdecoder/trinity.Trinity.fasta.transdecoder.pep \
-o ../resultados/proteinas_cdhit90.fasta \
-c 0.95 \
-n 5 \
-M 64000 \
-T 26
```

### Parámetros utilizados en CD-HIT

| Parámetro | Descripción |
|---|---|
| `-i` | Archivo de entrada con las secuencias proteicas. |
| `-o` | Archivo de salida con las secuencias agrupadas. |
| `-c 0.95` | Umbral de identidad de secuencia del 95 %. |
| `-n 5` | Longitud de palabra utilizada para la comparación de secuencias. |
| `-M 64000` | Memoria máxima asignada, en MB. |
| `-T 26` | Número de hilos de procesamiento. |