# **Guía de Práctica de Filogenómica**

### **Inferencia Filogenómica Basada en Captura de Secuencias**

## **Objetivo**

En esta práctica, aprenderás los pasos principales para hacer inferencia filogenética con datos genómicos. Estos pasos incluyen obtener datos genómicos (para esta práctica será a partir de bases de datos públicas), realizar control de calidad, ensamblar secuencias a partir de datos de lecturas cortas (Illumina), extraer los loci de interés, alinear secuencias, inferir árboles de genes y construir un árbol de especies con soporte basado en frecuencia de cuartetos.

---

## **(Solo para usuarios de Windows) Instalar WSL**

Los programas utilizados en la práctica (y en general para procesar datos genómicos) solo corren en sistemas Unix. Por lo tanto, para quienes usan el sistema opetativo Windows en sus computadores, puede instalar Windows subsystem Linux (WSL) para poder correr estos programas directamente desde Windows.

La instalación es muy sencilla, pueden ver los pasos en esta [página](https://learn.microsoft.com/es-es/windows/wsl/install). También pueden ver algunos detalles más en este [video](https://www.youtube.com/watch?v=lGVJNOdt9J8).


## **Instalar `conda`**

- ¿Que es `conda`?

Conda es un gestor de entornos y paquetes que permite instalar software científico de forma aislada y reproducible. Para más detalles consulte [https://docs.conda.io/projects/conda/en/latest/user-guide/getting-started.html](https://www.google.com/url?q=https%3A%2F%2Fdocs.conda.io%2Fprojects%2Fconda%2Fen%2Flatest%2Fuser-guide%2Fgetting-started.html)

Los comandos que muestro abajo son para instalar `Mamba` que es una reimplementación rápida y ligera de `conda` que acelera la instalación y resolución de dependencias. En la práctica lo usaremos para crear entornos limpios y eficientes donde instalaremos todas las herramientas necesarias para ejecutar sra-tools y CAPTUS.

- Instalación mínima de Micromamba en WSL (Ubuntu)

Estas instrucciones permiten instalar un gestor de entornos tipo `conda` extremadamente ligero, ocupando solo unos pocos MB.

1. Actualizar WSL (opcional pero recomendado)

```bash
wsl --update
```

2. Descargar e instalar Micromamba

```bash
cd ~/Downloads
curl -L https://micro.mamba.pm/api/micromamba/linux-64/latest -o micromamba.tar.bz2
tar -xvjf micromamba.tar.bz2 -C ~/
```

3. Añadir Micromamba al PATH
```bash
mkdir -p ~/.local/bin
ln -s ~/bin/micromamba ~/.local/bin/micromamba
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.bashrc
source ~/.bashrc
```

4. Inicializar Micromamba en el shell
```bash
micromamba shell init -s bash -p ~/micromamba
source ~/.bashrc
```

---

## **1️⃣ Descarga de datos de secuencias**

Para obtener los datos de secuencias de lectura corta, utilizaremos **fastq-dump**, una herramienta del paquete **SRA Toolkit**.

`SRA Toolkit` es un conjunto de herramientas proporcionado por el National Center for Biotechnology Information (NCBI) que permite descargar y manipular datos del Sequence Read Archive (SRA). Este programa es esencial para obtener las secuencias crudas necesarias para los análisis propuestos en esta práctica.

El NCBI es una institución que proporciona acceso a bases de datos biológicas, entre ellas el repositorio de secuencias genómicas y transcriptómicas. Utilizaremos su portal para acceder a datos públicos mediante el SRA Toolkit. SRA es un formato definido por el NCBI para datos NGS.

### **Pasos:**

1. **Crear un ambiente con SRA Toolkit** y activarlo:

   ```bash
   conda create -n sra-tools -c bioconda sra-tools

   conda activate sra-tools
   ```

2. **Descargar los archivos FASTQ**

- Lista de accesiones seleccionadas:
     
Consulta el artículo [Gardner et al. (2021)](https://doi.org/10.1002/tax.12503) y busca la sección del artículo donde se encuentra la información de los códigos de accesión. Selecciona 10 especies y haz una lista con los códigos de accesión de las muestras seleccionadas y sus respectivos IDs separados por tabulaciones. Guarda esta información en un archivo de texto llamado `accesiones.txt`.

📌 Estructura esperada de `accesiones.txt`

Debe contener dos columnas separadas por tabulación y terminar con una linea vacía al final:
```
SRR12283029   Bro_gau_332
SRR12282977   Bro_gla_138
SRR12282974   Bro_gui_545
SRR12282972   Bro_gui_525
SRR13089488   Bro_lac_138
SRR12282971   Bro_lac_220
SRR12282970   Bro_lon_404
SRR12282969   Bro_mul_250
SRR12282963   Bro_oli_364
SRR12282967   Bro_par_amp_381
```
    Columna 1: Número de accesión de NCBI.
    Columna 2: Nombre deseado para los archivos descargados.


   - Descarga las secuencias usando este [script](https://github.com/gsilvaarias/curso-sistematica-biologica/blob/main/download_fastq.sh). Baja el archivo del script y guárdalo en tu carpeta de trabajo.

Este es el contenido del script:

```bash
     #!/bin/bash

     # Verifica si el archivo accesiones.txt existe
     if [[ ! -f "accesiones.txt" ]]; then
         echo "Error: No se encontró accesiones.txt"
         exit 1
     fi

     # Crear un directorio para los archivos descargados
     mkdir -p 00_raw_reads
     cd 00_raw_reads

     # Leer accesiones.txt línea por línea
     while IFS=$'\t' read -r ACC NEW_NAME; do
         echo "Descargando $ACC y renombrándolo como $NEW_NAME"

     # Descargar archivos FASTQ con fastq-dump
     fastq-dump --split-files --gzip "$ACC"

     # Verificar si los archivos se descargaron correctamente
     if [[ -f "${ACC}_1.fastq.gz" && -f "${ACC}_2.fastq.gz" ]]; then
             # Renombrar los archivos según accesiones.txt
             mv "${ACC}_1.fastq.gz" "${NEW_NAME}_R1.fq.gz"
             mv "${ACC}_2.fastq.gz" "${NEW_NAME}_R2.fq.gz"
             echo "Archivos renombrados: ${NEW_NAME}_R1.fq.gz y ${NEW_NAME}_R2.fq.gz"
     else
             echo "Advertencia: No se encontraron archivos para $ACC"
     fi
     done < ../accesiones.txt  # Leer el archivo desde el directorio padre

     echo "Descarga y renombrado completados."

```

Una vez hayas bajado el script ejecútalo con en siguiente comando:

```bash
bash download_fastq.sh
```

Este proceso generará archivos `.fq.gz` para cada accesión descargada con los nombres apropiados para Captus (`_R1`y `_R2`) y los IDs deseados para cada muestra (especie).

---

## **2️⃣ Control de calidad, ensamblado, extracción y alineamiento de genes con Captus**

`CAPTUS` es un pipeline automatizado diseñado para ensamblar de novo secuencias génicas objetivo a partir de datos crudos en formato FASTQ, especialmente útil en estudios de filogenómica. Integra herramientas para control de calidad, ensamblaje, extracción de ortólogos y alineamiento múltiple, facilitando un flujo reproducible desde la obtención/descarga de datos crudos hasta la obtención de matrices filogenéticas listas para análisis. Es compatible con datos provenientes de bibliotecas basadas en captura por hibridación (target enrichment), transcriptomas o secuenciación de genoma completo, adaptándose a estudios desde la escala poblacional a filogenética profunda (Ortiz et al. 2023).

- Documentación completa: [https://edgardomortiz.github.io/captus.docs/](https://www.google.com/url?q=https%3A%2F%2Fedgardomortiz.github.io%2Fcaptus.docs%2F)

### **Instalar Captus**

Crea un nuevo ambiente de conda con la instalación de captus y todas sus dependencias con los [comandos recomendados en el repositorio de captus](https://github.com/edgardomortiz/Captus?tab=readme-ov-file#installation) dependiendo del sistema operativo de tu máquina.


### **2.1 Control de calidad de las lecturas**

A continuación, se procede al control de calidad de las lecturas crudas. Para ello, utiliza el módulo `clean` de `CAPTUS`, que permite realizar de forma automatizada el filtrado, recorte y evaluación de calidad de las secuencias en formato `.fastq.gz`.

Para ejecutar el proceso, asegúrate de indicar correctamente la ruta de la carpeta que contiene los archivos de lecturas crudas descargados y comprimidos (`00_raw_reads`). El módulo identificará automáticamente los pares de archivos correspondientes a cada muestra (sufijos `_R1.fastq.gz` y `_R2.fastq.gz`) y aplicará los filtros de calidad establecidos por defecto o definidos por el usuario.

```bash
captus clean -r 00_raw_reads
```

Esto generará archivos `.fq.gz` limpios en la carpeta `01_clean_reads`. Examina el reporte del proceso de limpieza y control de calidad para **todas las muestras** abriendo en tu explorador el archivo `captus-clean_report.html` (lo vas a encontrar dento de la carpeta `01_clean_reads`).

Adicionalmente, selecciona una muestra específica y analiza en detalle los reportes individuales de `FastQC` generados antes y después del filtrado. Estos se encuentran en las carpetas `01_clean_reads/01_qc_stats_before/` y `01_clean_reads/02_qc_stats_after/`. Dentro de estas, localiza los archivos `fastqc_report.html` correspondientes a la especie seleccionada, antes y después de la limpieza, tanto para las lecturas _forward_ (`R1`) como _reverse_ (`R2`). Evalúa los cambios en la calidad de las lecturas, la presencia de adaptadores y la distribución de longitudes para determinar la efectividad del proceso de limpieza aplicado por `CAPTUS`.

- Usa estas preguntas guía para la presentación y discusión de los resultados del proceso de filtrado de calidad:

> ¿Qué mejoras específicas se observan en los reportes de FastQC después del filtrado en términos de calidad de lectura, presencia de adaptadores y distribución de longitudes, y qué tan efectivas fueron estas mejoras para la muestra analizada?<br>
> ¿Cómo se comparan las métricas globales antes y después del filtrado en el informe consolidado de CAPTUS (e.g., calidad promedio, longitud de lectura, contenido GC, tasa de duplicación) y qué patrones comunes o diferencias se observan entre muestras?<br>
> ¿Qué ventajas ofrece el reporte gráfico de CAPTUS frente a los reportes individuales de FastQC para interpretar resultados a escala de experimento completo?

* Para guiar tu interpretación de los resultados, consulta la [documentación oficial del módulo clean](https://www.google.com/url?q=https%3A%2F%2Fedgardomortiz.github.io%2Fcaptus.docs%2Fassembly%2Fclean%2Freport%2F).


### **2.2 Ensamblado de novo**

Usamos **Captus assemble** para ensamblar las secuencias en contigs:

```bash
captus assemble -r 01_clean_reads --sample_reads_target 2_000_000
```

Este proceso realizará el proceso de ensamblado _de novo_ con base en máximo 2 millones de reads, este submuestreo se realiza en este ejercicio para disminuir el tiempo computacional. Este proceso generará archivos ensamblados en la carpeta `02_assemblies`. Examina el reporte del proceso de ensamblado abriendo en tu explorador el archivo `captus-extract_report.html` (lo vas a encontrar dento de la carpeta `02_assemblies`).

### **2.3 Extracción de genes de interés**

Usamos **Captus extract** para recuperar los genes de interés usando secuencias de referencia que puedes encontrar en el archivo [333genes.fasta](https://github.com/gsilvaarias/curso-sistematica-biologica/blob/main/CTloci.faa). Baja el archivo y guárdalo en tu carpeta de trabajo.

```bash
captus extract -a 02_assemblies -n 333genes.fasta
```

Esto generará archivos FASTA en la carpeta `03_extractions` con las secuencias extraídas del conjunto de contigs ensamblados para cada una de las muestras seleccionadas y cada uno de los loci de referencia. Examina el reporte del proceso de extracción abriendo en tu explorador el archivo `captus-extract_report.html` (lo vas a encontrar dentro de la carpeta `03_extractions`).


### **2.4 Alineamiento de genes**

Usamos **Captus align** para alinear las secuencias extraidas:

```bash
captus align -e 03_extractions
```

Esto generará alineamientos en la carpeta `04_alignments`. Examina el reporte del proceso de alineamiento abriendo en tu explorador el archivo `captus-align_report.html` (lo vas a encontrar dentro de la carpeta `04_alignments`).


---

## **3️⃣ Inferencia de árboles de genes con IQ-TREE**

Para cada uno de los loci alineados, usaremos **IQ-TREE** para inferir árboles filogenéticos.

### Bajar el ejecutable de **IQ-TREE** de la página http://www.iqtree.org/#download

Escoje la opción apropiada para su sistema operativo, descomprima el archivo obtenido y busque el archivo llamado `iqtree2` dentro de la carpeta bin. Para facilidad de ejecusión copie este archivo ejecutable en la carpeta de trabajo. Puede hacer todo desde la terminal así:

```bash
tar -xf iqtree-2.4.0-Linux-intel.tar.gz 
cp iqtree-2.4.0-Linux-intel/bin/iqtree2 iqtree2
```

### **Obtener árboles de genes

Con los alineamientos obtenidos para los loci realizar un análisis de inferencia filogenética con la aproximación de Máxima Verosimilitud implementada en `iqtree2`. Dado que este análisis implica realizar repetidamente el mismo proceso en los archivos `.fna` (alineamientos), puede automatizar el proceso mediante un `loop` que está implementado en este [script](https://github.com/gsilvaarias/curso-sistematica-biologica/blob/main/run_iqtree.sh) (bájelo y guárdelo con el nombre `run_iqtree.sh` en la carpeta de trabajo):

- Contenido del script:
```bash
#!/bin/bash

# Directorio base donde están los archivos fasta con los alineamientos
INPUT_DIR="04_alignments/03_trimmed/04_unfiltered/01_coding_NUC/02_NT/"
# Directorio base donde quedan los archivos de salida de iqtree
OUTPUT_DIR="05_trees/"

# Verifica si la carpeta de salida existe, si no, la crea
if [[ ! -d "$OUTPUT_DIR" ]]; then
    echo "Creando directorio de salida: $OUTPUT_DIR"
    mkdir -p "$OUTPUT_DIR"
fi

# Recorre todos los archivos dentro del directorio de alineamientos
for FILE_PATH in "$INPUT_DIR"*.fna; do
    FILE=$(basename "$FILE_PATH")  # Extrae solo el nombre del archivo
    
    echo "Procesando alineamiento en $FILE"
    
    # Ejecuta IQ-TREE en el archivo correspondiente
    ./iqtree2 -s "$FILE_PATH" -B 1000 -pre "$OUTPUT_DIR${FILE%.fna}"  # Quita la extensión .fna para evitar duplicaciones
    
    echo "Análisis completado para $FILE"
done

echo "Todos los análisis han finalizado."
```

Una vez tengas el script guardado en la carpeta de trabajo ejecútalo en la terminal con el comando:
```bash
bash run_iqtree.sh
```

Esto generará una nueva carpeta llamada `05_trees` con los archivos de salida del análisis filogenético para cada locus. Explore el contenido de los diferentes archivos de salida.

---

## **4️⃣ Inferencia del árbol de especies con ASTRAL-Pro 3**

Usaremos `ASTRAL-Pro 3` para construir un **árbol de especies** con soporte basado en frecuencia de cuartetos.

### **Bajar y compilar** `ASTER`

[Accurate Species Tree EstimatoR (`ASTER`)](https://github.com/chaoszhang/ASTER) contiene una familia de algoritmos de optimización para la inferencia de árboles de especies que incluye `ASTRAL-Pro 3`.

Para iniciar baje el archivo correspondiente para su sistema operativo, descomprima el archivo obtenido y siga las instrucciones indicadas [aquí](https://github.com/chaoszhang/ASTER?tab=readme-ov-file#installation). Puede hacer el proceso directamente desde la terminal ejecutando (uno a uno) los siguientes comandos:
```bash
wget https://github.com/chaoszhang/ASTER/archive/refs/heads/Linux.zip
unzip ASTER-Linux.zip
cd ASTER-Linux
make
```

### **Obtener árbol de especies con **`Astral-pro 3`

A partir del conjunto de árboles de genes obtenidos con `iqtree2` podemos inferir el árbol de especies. Para esto necesitamos dos archivos de entrada:
1. Archivo que contenga todos los árboles génicos en formato Newick, obtenidos con IQ-TREE 2.
2. Tabla de correspondencia genes ↔ especies guardada en un archivo en un archivo de texto llamado `mapping.txt` ([mira este ejemplo del archivo](https://github.com/gsilvaarias/curso-sistematica-biologica/blob/main/mapping.txt)). Este [script](https://github.com/gsilvaarias/curso-sistematica-biologica/blob/main/get_tree_tips.py) te permitirá obtener esta tabla de correspondencias, bájalo y guárdalo en la carpeta de trabajo.

Realice el proceso ejecutando este este [script](https://github.com/gsilvaarias/curso-sistematica-biologica/blob/main/run_astral-pro3.sh) (bájelo y guárdelo con el nombre `run_astral-pro3.sh` en la carpeta de trabajo):

- Contenido del script:
```bash
#!/bin/bash

# Directorio donde están los archivos de árboles generados con IQ-TREE
INPUT_DIR="05_trees/"
OUTPUT_DIR="06_species_tree"

# Verifica si la carpeta de salida existe, si no, la crea
if [[ ! -d "$OUTPUT_DIR" ]]; then
    echo "Creando directorio de salida: $OUTPUT_DIR"
    mkdir -p "$OUTPUT_DIR"
fi

# Archivo donde se concatenarán los árboles génicos
GENE_TREES_FILE="$OUTPUT_DIR/gene_trees.tre"

# Vacía el archivo antes de empezar (si ya existe)
> "$GENE_TREES_FILE"

# Recorre los archivos .treefile en el directorio de IQ-TREE y los concatena
for TREE_FILE in "$INPUT_DIR"*.treefile; do
    if [[ -f "$TREE_FILE" ]]; then
        cat "$TREE_FILE" >> "$GENE_TREES_FILE"
        echo "" >> "$GENE_TREES_FILE"  # Asegura un salto de línea entre árboles
    fi
done

echo "Árboles génicos concatenados en $GENE_TREES_FILE"

# generar archivo mapping.txt
python get_tree_tips.py

# Ejecuta ASTRAL-Pro 3 en C++ para inferir el árbol de especies
./astral-pro3 -i "$GENE_TREES_FILE" -o "$OUTPUT_DIR/species_tree.tre" -a mapping.txt -u 3

echo "Análisis completado. Árbol de especies guardado en $OUTPUT_DIR/species_tree.tre"
```

Una vez tengas el script guardado en la carpeta de trabajo ejecútalo en la terminal con el comando:
```bash
bash run_astral-pro3.sh
```

---

## **5️⃣ Visualización del árbol y análisis de los soportes de nodos basado en frecuencia de cuartetos**

Visualiza los árboles de genes y el árbol de especie inferidos utilizando **FigTree** y examina los valores de soporte en el archivo `freqQuad.csv`.

---

# **Informe de la Práctica de Filogenómica**

Trabajando en parejas preparen un documento que muestre los resultados obtenidos en cada paso y respondan de forma breve y precisa las siguientes preguntas:

## **1️⃣ Control de Calidad con Captus (captus clean)**
- ¿Qué información clave proporciona el reporte `.html` de Captus en esta etapa?
- ¿Qué diferencias esperan observar entre muestras con buena y mala calidad?

## **2️⃣ Ensamblado con Captus (captus assemble)**
- ¿Cuáles son las métricas principales que se deben analizar en el reporte `.html` del ensamblado?
- ¿Por qué la mayoría de contig tienen un tamaño entre 1000 - 2000 pb?

## **3️⃣ Extracción de Genes con Captus (captus extract)**
- ¿Cómo se valida la presencia de los loci de interés en los reportes generados?
- ¿Por qué algunos genes pueden no recuperarse en todas las muestras?
- ¿Qué significa un alto porcentaje de identidad en la búsqueda de genes?
- ¿Qué significa la métrica Total hits (copies) y qué importancia tiene conocer esto para la inferencia filogenética?

## **4️⃣ Alineamiento de Genes con Captus (captus align)**
- ¿Cómo se evalúa la calidad del alineamiento en los reportes `.html`?

## **5️⃣ Inferencia de Árboles de Genes con IQ-TREE**
- ¿Cuántos sitios informativos, constantes y singletons tiene cada alineamiento?
- ¿Qué modelo de sustitución fue seleccionado para cada locus?
- ¿Cuál es el valor de likelihood del árbol de cada locus?
- ¿Cuántas terminales tiene cada árbol y cuál es el número medio de parálogos por locus? 
- ¿Por qué hay diferente número de terminales entre los árboles obtenido? 
- ¿Por qué hay árboles con mayor número de terminales que el número de muestras incluidas en el análisis?

## **6️⃣ Comparación de Árboles de Genes y Árbol de Especies**
- ¿Qué diferencias hay entre las topologías de los árboles de genes y el árbol de especies?
- ¿Qué factores pueden generar discordancias entre los árboles génicos y el árbol de especies?

## **7️⃣ Interpretación del Soporte de Nodos en ASTRAL-Pro 3**
- ¿Qué significa el soporte basado en frecuencia de cuartetos?
- ¿Qué factores pueden afectar los valores de soporte en el árbol de especies? 
- ¿Es posible inferir procesos evolutivos con base en los valores de soporte basado en frecuencia de cuartetos?

Dibuje el árbol de especies obtenido e incluya sobre cada nodo una forma de representar los valores de soporte obtenidos en el archivo `freqQuad.csv`. Pueden hacerlo a mano o con ayuda de un software (para esta segunda opción describa los procesos y software utilizado).






