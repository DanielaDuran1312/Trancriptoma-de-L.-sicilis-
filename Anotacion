# Anotación funcional del transcriptoma

## 1. Anotación funcional con Trinotate

Se utilizó el programa **Trinotate** para realizar la anotación funcional del ensamblaje del transcriptoma. Esta herramienta permite integrar información de similitud con proteínas conocidas, dominios proteicos y otras evidencias funcionales para caracterizar las secuencias ensambladas.

### Inicialización de la base de datos

Primero, se inicializó la base de datos de Trinotate (`mi_trinotate.sqlite`), proporcionando el mapa de correspondencia entre genes y transcritos, el archivo FASTA del ensamblaje y las secuencias proteicas predichas mediante TransDecoder.

```bash
Trinotate --db mi_trinotate.sqlite \
--init \
--gene_trans_map ../resultados/trinity.Trinity.fasta.gene_trans_map \
--transcript_fasta ../resultados/trinity.Trinity.fasta \
--transdecoder_pep ../resultados/resultados_Transdecoder/trinity.Trinity.fasta.transdecoder.pep
```

### Ejecución de la anotación funcional

Posteriormente, se ejecutó Trinotate para realizar los análisis de anotación funcional, utilizando 28 núcleos de procesamiento y la base de datos de referencia correspondiente.

```bash
nohup Trinotate --db mi_trinotate.sqlite \
--CPU 28 \
--transcript_fasta ../resultados/trinity.Trinity.fasta \
--transdecoder_pep ../resultados/resultados_Transdecoder/trinity.Trinity.fasta.transdecoder.pep \
--trinotate_data_dir ../TRINOTATE_DATA_DIR \
--run ALL \
--use_diamond \
> trinotate_run.log 2>&1 &
```

### Generación del reporte de anotación

Una vez finalizado el proceso de anotación, se generó un reporte en formato TSV (valores separados por tabulaciones), que contiene la información funcional obtenida para las secuencias analizadas.

```bash
/usr/local/src/Trinotate/Trinotate \
--db mi_trinotate.sqlite \
--report \
> reporte_anotacion_trinotate.tsv
```

### Creación de la base de datos de Trinotate

También se incluye el siguiente comando para crear la base de datos de Trinotate a partir de los datos de referencia y las opciones de configuración establecidas.

```bash
Trinotate --create \
--db mi_trinotate.sqlite \
--trinotate_data_dir ../TRINOTATE_DATA_DIR \
--use_diamond
```

## 2. Descarga de bases de datos de EggNOG

Para complementar los análisis de anotación funcional, se descargaron las bases de datos de **EggNOG**, utilizadas para la clasificación funcional y la asignación de categorías ortólogas.

Se utilizaron los siguientes comandos para descargar los archivos de referencia:

### Descarga de la base de datos de proteínas

```bash
curl -L -O http://eggnog5.embl.de/download/emapperdb-5.0.2/eggnog_proteins.dmnd.gz
```

### Descarga de la base de datos taxonómica

```bash
curl -L -O http://eggnog5.embl.de/download/emapperdb-5.0.2/eggnog.taxa.tar.gz
```

### Descompresión de los archivos

Finalmente, se descomprimió el archivo correspondiente a la base de datos taxonómica mediante el comando:

```bash
tar -zxf eggnog.taxa.tar.gz
```