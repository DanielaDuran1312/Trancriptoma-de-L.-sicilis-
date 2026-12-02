# Limpieza y calidad de lecturas

## 1. Evaluación inicial de la calidad de las lecturas con FastQC

Para evaluar la calidad inicial de las secuencias obtenidas mediante la plataforma Illumina, se utilizó el programa **FastQC**. Los archivos se encontraban en formato FASTQ comprimido (`.fq.gz`).

```bash
fastqc --outdir ../resultados/ ../datos
```

## 2. Limpieza y recorte de secuencias con Trimmomatic

Se utilizó el programa **Trimmomatic** para realizar el filtrado y recorte de las secuencias, eliminando adaptadores y bases de baja calidad. Debido a que los datos corresponden a lecturas pareadas (*paired-end*), se empleó el modo `PE` (paired-end).

### Muestra ATX

```bash
trimmomatic PE -threads 28 \
../datos/ATX_S8_R1_001.cor.fq.gz \
../datos/ATX_S8_R2_001.cor.fq.gz \
../resultados/ATX_R1_PE.trimmo.cor.fq.gz \
../resultados/ATX_R1_SE_trimmo.cor.fq.gz \
../resultados/ATX_R2_PE_trimmo.cor.fq.gz \
../resultados/ATX_R2_SE_trimmo.cor.fq.gz \
ILLUMINACLIP:/trimmo/bin/TruSeq3-PE.fa:2:30:10 \
LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
```

### Muestra CAR2

```bash
trimmomatic PE -threads 28 \
../datos/CAR2_S12_R1_001.cor.fq.gz \
../datos/CAR2_S12_R2_001.cor.fq.gz \
../resultados/CAR2_R1_PE_trimmo.cor.fq.gz \
../resultados/CAR2_R1_SE_trimmo.cor.fq.gz \
../resultados/CAR_R2_PE_trimmo.cor.fq.gz \
../resultados/CAR2_R2_SE_trimmo.cor.fq.gz \
ILLUMINACLIP:/trimmo/bin/TruSeq3-PE.fa:2:30:10 \
LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
```

### Muestra PRE

```bash
trimmomatic PE -threads 28 \
../datos/PRE_S9_R1_001.cor.fq.gz \
../datos/PRE_S9_R2_001.cor.fq.gz \
../resultados/PRE_R1_PE_trimmo.cor.fq.gz \
../resultados/PRE_R1_SE_trimmo.cor.fq.gz \
../resultados/PRE_R2_PE_trimmo.cor.fq.gz \
../resultados/PRE_R2_SE_trimmo.cor.fq.gz \
ILLUMINACLIP:/trimmo/bin/TruSeq3-PE.fa:2:30:10 \
LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
```

### Muestra QUE

```bash
trimmomatic PE -threads 28 \
../datos/QUE_S10_R1_001.cor.fq.gz \
../datos/QUE_S10_R2_001.cor.fq.gz \
../resultados/QUE_R1_PE_trimmo.cor.fq.gz \
../resultados/QUE_R1_SE_trimmo.cor.fq.gz \
../resultados/QUE_R2_PE_trimmo.cor.fq.gz \
../resultados/QUE_R2_SE_trimmo.cor.fq.gz \
ILLUMINACLIP:/trimmo/bin/TruSeq3-PE.fa:2:30:10 \
LEADING:3 TRAILING:3 SLIDINGWINDOW:4:15 MINLEN:36
```

### Parámetros utilizados en Trimmomatic

| Parámetro | Descripción |
|---|---|
| `PE` | Procesamiento de lecturas pareadas (*paired-end*). |
| `-threads 28` | Utilización de 28 hilos de procesamiento. |
| `ILLUMINACLIP` | Eliminación de secuencias adaptadoras. |
| `2:30:10` | Parámetros para la detección y eliminación de adaptadores. |
| `LEADING:3` | Eliminación de bases de baja calidad al inicio de las lecturas (calidad menor a 3). |
| `TRAILING:3` | Eliminación de bases de baja calidad al final de las lecturas (calidad menor a 3). |
| `SLIDINGWINDOW:4:15` | Recorte mediante una ventana deslizante de 4 bases, con una calidad promedio mínima de 15. |
| `MINLEN:36` | Eliminación de lecturas con una longitud inferior a 36 bases. |

## 3. Evaluación final de la calidad de las lecturas con FastQC

Una vez realizado el proceso de limpieza y recorte con Trimmomatic, se evaluó nuevamente la calidad de las secuencias mediante **FastQC**, con la finalidad de verificar las características de las lecturas obtenidas después del filtrado.

### Muestra ATX

```bash
fastqc --outdir ../resultados/ ../resultados/ATX_R1_PE_trimmo.cor.fq.gz ../resultados/ATX_R1_SE_trimmo.cor.fq.gz ../resultados/ATX_R2_PE_trimmo.cor.fq.gz ../resultados/ATX_R2_SE_trimmo.cor.fq.gz -t 4
```

### Muestra CAR2

```bash
fastqc --outdir ../resultados/ ../resultados/CAR2_R1_PE_trimmo.cor.fq.gz ../resultados/CAR2_R1_SE_trimmo.cor.fq.gz ../resultados/CAR2_R2_PE_trimmo.cor.fq.gz ../resultados/CAR2_R2_SE_trimmo.cor.fq.gz -t 4
```

### Muestra PRE

```bash
fastqc --outdir ../resultados/ ../resultados/PRE_R1_PE_trimmo.cor.fq.gz ../resultados/PRE_R1_SE_trimmo.cor.fq.gz ../resultados/PRE_R2_PE_trimmo.cor.fq.gz ../resultados/PRE_R2_SE_trimmo.cor.fq.gz -t 4
```

### Muestra QUE

```bash
fastqc --outdir ../resultados/ ../resultados/QUE_R1_PE_trimmo.cor.fq.gz ../resultados/QUE_R1_SE_trimmo.cor.fq.gz ../resultados/QUE_R2_PE_trimmo.cor.fq.gz ../resultados/QUE_R2_SE_trimmo.cor.fq.gz -t 4
```

### Parámetros utilizados en FastQC

| Parámetro | Descripción |
|---|---|
| `--outdir` | Directorio donde se almacenan los resultados de FastQC. |
| `-t 4` | Utilización de 4 hilos de procesamiento. |