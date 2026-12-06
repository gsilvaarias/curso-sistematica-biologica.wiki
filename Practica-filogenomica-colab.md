# **Guía de Práctica de Filogenómica**

### **Inferencia Filogenómica Basada en Captura de Secuencias (Google Colab)**

## **Objetivo**

En esta práctica, aprenderás los pasos principales para hacer inferencia filogenética con datos genómicos. Estos pasos incluyen obtener datos genómicos (para esta práctica será a partir de bases de datos públicas), submuestrear las lecturas, realizar control de calidad, ensamblar secuencias a partir de datos de lecturas cortas (Illumina), extraer los loci de interés, alinear secuencias, inferir árboles de genes y construir un árbol de especies con soporte basado en frecuencia de cuartetos.

---

## **Google Colab**

[Google Colaboratory (Colab)](https://colab.research.google.com/) es un servicio gratuito de Google que permite ejecutar notebooks (cuadernos) de Jupyter en la nube, directamente desde el navegador y sin instalar nada en tu computador. Cada notebook se ejecuta en una máquina virtual Linux, lo que permite correr los programas de esta práctica (que solo funcionan en sistemas Unix) desde cualquier sistema operativo.

Aspectos clave a tener en cuenta:

- Los notebooks se componen de **celdas de código** y **celdas de texto** (Markdown).
- Por defecto las celdas de código ejecutan Python. Para ejecutar comandos de la terminal (bash) se antepone `!` a la línea (p. ej. `!ls`) o se usa `%%bash` en la primera línea de la celda para ejecutar la celda completa en bash. Para cambiar de directorio de forma persistente usa `%cd`.
- La máquina virtual es **temporal**: al cerrar la sesión o tras un tiempo de inactividad se borran los archivos y programas instalados. Guarda tus resultados importantes en Google Drive (ver tutorial de entrada/salida de datos abajo) o descárgalos.
- Puedes explorar, subir y descargar archivos desde el panel lateral izquierdo (ícono de carpeta).

Tutoriales y recursos:

- [Bienvenido a Colab (notebook introductorio)](https://colab.research.google.com/notebooks/intro.ipynb)
- [Resumen de funciones básicas de Colab](https://colab.research.google.com/notebooks/basic_features_overview.ipynb)
- [Uso de Markdown en Colab](https://colab.research.google.com/notebooks/markdown_guide.ipynb)
- [Entrada/salida de datos: subir archivos y montar Google Drive](https://colab.research.google.com/notebooks/io.ipynb)
- [Preguntas frecuentes de Colab (límites de uso, recursos, sesiones)](https://research.google.com/colaboratory/faq.html)
- [Video: Get started with Google Colaboratory](https://www.youtube.com/watch?v=inN8seMm7UI)

**Opcional pero recomendado**: monta tu Google Drive para conservar los resultados entre sesiones:

```python
from google.colab import drive
drive.mount('/content/drive')
```

Colab te pedirá autorizar el acceso a tu cuenta de Google. Tu Drive queda disponible en la ruta /content/drive/MyDrive.

- Ver las carpetas de tu Drive

```python
!ls /content/drive/MyDrive
```

- (Opcional) Crear la carpeta de trabajo si aún no existe

```python
!mkdir -p /content/drive/MyDrive/practica_filogenomica
```

- Ubicarse en la carpeta de trabajo

```python
%cd /content/drive/MyDrive/practica_filogenomica
```

**Importante. Usa `%cd` y no `!cd`:** !cd cambia de directorio solo durante esa línea, mientras que %cd mantiene el cambio para las celdas siguientes. **No uses espacios ni caracteres especiales para los nombres de archivo y carpetas**.

- Verificar la ubicación y el contenido

```python
!pwd
!ls -lh
```

Ten en cuenta dos cosas:

**Leer y escribir en Drive es más lento que en el disco local de Colab (/content)**. Por eso conviene correr los pasos pesados (descarga, submuestreo, ensamblado) en /content y copiar los resultados a Drive al final. 

- Para copiarlos: 

```python
!cp -r 02_assemblies /content/drive/MyDrive/practica_filogenomica/
```

Cada vez que la sesión se reinicie o se desconecte, hay que volver a ejecutar los bloques 1 y 4.




---

## **Instalar `conda` en Colab**

- ¿Qué es `conda`?

Conda es un gestor de entornos y paquetes que permite instalar software científico de forma aislada y reproducible. Para más detalles consulte [https://docs.conda.io/projects/conda/en/latest/user-guide/getting-started.html](https://docs.conda.io/projects/conda/en/latest/user-guide/getting-started.html)

En la práctica lo usaremos para crear entornos limpios donde instalaremos todas las herramientas necesarias para ejecutar sra-tools y CAPTUS.

- Instalación de conda en Colab con `condacolab`

Ejecuta lo siguiente en la **primera celda** del notebook:

```python
!pip install -q 'condacolab==0.1.*'
import condacolab
condacolab.install()
```

Al terminar, el entorno de ejecución se **reinicia automáticamente** (aparecerá un aviso de que la sesión falló; es normal). Espera a que se reconecte y verifica la instalación:

```python
import condacolab
condacolab.check()
!conda --version
```

En Colab no es posible "activar" ambientes de conda de forma persistente entre celdas. Por eso, para ejecutar un programa instalado en un ambiente específico usaremos `conda run -n <ambiente> <comando>`.

---

## **1. Descarga de datos de secuencias**

Para obtener los datos de secuencias de lectura corta, utilizaremos **fasterq-dump**, una herramienta del paquete **SRA Toolkit**.

`SRA Toolkit` es un conjunto de herramientas proporcionado por el National Center for Biotechnology Information (NCBI) que permite descargar y manipular datos del Sequence Read Archive (SRA). Este programa es esencial para obtener las secuencias crudas necesarias para los análisis propuestos en esta práctica.

El NCBI es una institución que proporciona acceso a bases de datos biológicas, entre ellas el repositorio de secuencias genómicas y transcriptómicas. Utilizaremos su portal para acceder a datos públicos mediante el SRA Toolkit. SRA es un formato definido por el NCBI para datos NGS.

### **Pasos:**

1. **Crear un ambiente con SRA Toolkit** (incluyendo pigz):

   ```python
   !conda create -y -n sra-tools -c conda-forge -c bioconda sra-tools pigz parallel
   ```

2. **Descargar los archivos FASTQ**

- Lista de accesiones seleccionadas:

Consulta el artículo [Morales-Briones et al. (2018)](https://nph.onlinelibrary.wiley.com/doi/full/10.1111/nph.15099), publicado en *New Phytologist*, y busca donde se encuentra la información de los códigos de accesión. Las secuencias están depositadas en el SRA bajo el código de accesión del proyecto **SRP132080**. Selecciona 10 especies y haz una lista con los códigos de accesión de las muestras seleccionadas y sus respectivos IDs separados por tabulaciones. Para facilidad de explorar y seleccionar las especies a analizar utiliza la [herramienta de búsqueda de accesiones del ENA](https://www.ebi.ac.uk/ena/browser/view/SRP132080) o el [SRA Run Selector del NCBI](https://www.ncbi.nlm.nih.gov/Traces/study/?acc=SRP132080).

Guarda esta información en un archivo de texto llamado `accesiones.txt` y súbelo a la carpeta de trabajo de Colab (`/content`).

📌 Estructura esperada del archivo de texto `accesiones.txt`

Debe contener dos columnas **separadas por tabulación**, **sin espacios** entre los nombres de las especies y terminar con una línea vacía al final:
```
SRR00000000   Especie_001
SRR11111111   Especie_002
SRR22222222   Especie_003
SRR33333333   Especie_004
SRR44444444   Especie_005

```
    Columna 1: Número de accesión de las secuencias.
    Columna 2: Nombre deseado para los archivos descargados.

- Descarga las secuencias usando este [script](https://github.com/gsilvaarias/curso-sistematica-biologica/blob/main/download_fastq.sh). Puedes bajarlo directamente a la carpeta de trabajo con:

```python
!wget -q https://raw.githubusercontent.com/gsilvaarias/curso-sistematica-biologica/main/download_fastq.sh
```

Ejecútalo dentro del ambiente `sra-tools`:

```python
!conda run --live-stream -n sra-tools bash download_fastq.sh
```

Este proceso generará archivos `.fq.gz` para cada accesión descargada con los nombres apropiados para Captus (`_R1` y `_R2`) y los IDs deseados para cada muestra (especie). Verifica que los archivos `.fq.gz` estén completos en la carpeta `00_raw_reads` antes de continuar.

---

## **2. Submuestreo de las lecturas**

Las muestras descargadas del SRA tienen profundidades de secuenciación muy distintas entre sí (desde unos pocos millones hasta decenas de millones de lecturas). Antes de iniciar el análisis vamos a tomar al azar un subconjunto de **800.000 pares de lecturas por muestra**. Esto cumple dos propósitos:

- **Reducir el tiempo de cómputo**, de modo que todos los pasos puedan correrse en la sesión gratuita de Colab.
- **Homogenizar el esfuerzo de secuenciación entre muestras**, para que las diferencias que observemos más adelante (en el ensamblado, la extracción y los alineamientos) no se expliquen simplemente porque unas muestras tienen muchas más lecturas que otras.

Usaremos `reformat.sh`, una de las herramientas de **BBTools** (BBMap), el mismo paquete que `CAPTUS` emplea internamente para el control de calidad de las lecturas. Como BBTools se instala junto con Captus, no necesitamos crear un ambiente adicional: creamos aquí el ambiente `captus`, que usaremos tanto para el submuestreo como para todos los pasos de la sección 3.

Crea el ambiente de conda con la instalación de Captus y todas sus dependencias, siguiendo los [comandos recomendados en el repositorio de captus](https://github.com/edgardomortiz/Captus?tab=readme-ov-file#installation) para Linux, y verifica que la instalación quedó correcta:

```python
!conda create -y -n captus -c bioconda -c conda-forge captus bbmap=39.52
!conda run -n captus captus --version
```

El submuestreo debe hacerse **manteniendo el emparejamiento** de las lecturas: cada lectura _forward_ (`R1`) seleccionada debe ir acompañada de su respectiva lectura _reverse_ (`R2`). `reformat.sh` se encarga de esto automáticamente cuando se le entregan los dos archivos del par (`in1=` e `in2=`), de manera que las lecturas seleccionadas se mantienen sincronizadas en los archivos de salida. La opción `samplereadstarget=500000` fija el número de pares de lecturas que queremos conservar.

La siguiente celda guarda los archivos completos en `00_raw_reads_full` (como respaldo) y deja los archivos submuestreados en `00_raw_reads`, que es la carpeta de entrada que usaremos en el paso siguiente:

```bash
%%bash
mkdir -p 00_raw_reads_full 00_raw_reads
mv 00_raw_reads/*.fq.gz 00_raw_reads_full/

for R1 in 00_raw_reads_full/*_R1.fq.gz; do
  SAMPLE=$(basename "$R1" _R1.fq.gz)
  conda run --live-stream -n captus reformat.sh \
    in1="$R1" \
    in2="00_raw_reads_full/${SAMPLE}_R2.fq.gz" \
    out1="00_raw_reads/${SAMPLE}_R1.fq.gz" \
    out2="00_raw_reads/${SAMPLE}_R2.fq.gz" \
    samplereadstarget=500000 overwrite=t
  echo "${SAMPLE}: submuestreo terminado"
done
```

En la salida de cada ejecución, `reformat.sh` informa el número de lecturas y bases de entrada y de salida, dato que puedes usar para documentar el submuestreo en el informe.

📌 **Sobre la reproducibilidad del submuestreo (opcional).** El muestreo de las lecturas es aleatorio, por lo que si repites el comando obtendrás un subconjunto distinto de lecturas y, en consecuencia, ensamblados, alineamientos y árboles ligeramente diferentes. Si quieres que el proceso sea **exactamente reproducible** —es decir, que tú mismo u otra persona pueda repetir el análisis y obtener los mismos archivos— puedes fijar la semilla del generador de números aleatorios agregando la opción `sampleseed=100` (o cualquier otro número) al comando anterior. Fijar la semilla y reportarla en los métodos es una buena práctica en análisis genómicos, porque permite distinguir las diferencias biológicas o metodológicas reales de las que solo se deben al azar del muestreo.

Verifica el resultado contando las lecturas de los archivos submuestreados (cada lectura ocupa 4 líneas en formato FASTQ, por lo que el número de líneas dividido en 4 corresponde al número de lecturas):

```bash
%%bash
for FQ in 00_raw_reads/*.fq.gz; do
  echo -n "$FQ "
  echo $(( $(zcat "$FQ" | wc -l) / 4 ))
done
```

📌 Si una muestra tiene menos de 500.000 pares de lecturas, `reformat.sh` entrega todas las lecturas disponibles sin generar error; en ese caso el archivo tendrá menos lecturas que el objetivo. Registra este dato, porque es útil para interpretar los resultados de los pasos siguientes.

---

## **3. Control de calidad, ensamblado, extracción y alineamiento de genes con Captus**

`CAPTUS` es un pipeline automatizado diseñado para ensamblar de novo secuencias génicas objetivo a partir de datos crudos en formato FASTQ, especialmente útil en estudios de filogenómica. Integra herramientas para control de calidad, ensamblaje, extracción de ortólogos y alineamiento múltiple, facilitando un flujo reproducible desde la obtención/descarga de datos crudos hasta la obtención de matrices filogenéticas listas para análisis. Es compatible con datos provenientes de bibliotecas basadas en captura por hibridación (target enrichment), transcriptomas o secuenciación de genoma completo, adaptándose a estudios desde la escala poblacional a filogenética profunda (Ortiz et al. 2023).

- Documentación completa: [https://edgardomortiz.github.io/captus.docs/](https://edgardomortiz.github.io/captus.docs/)

El ambiente `captus` ya fue creado en la sección 2 (submuestreo), así que todos los módulos de esta sección se ejecutan desde ese mismo ambiente con `conda run -n captus`. Si la sesión de Colab se desconectó o reinició, vuelve a ejecutar la celda de instalación de la sección 2 antes de continuar.

Captus está organizado en módulos que se ejecutan de forma consecutiva (`clean`, `assemble`, `extract` y `align`), y cada uno toma como entrada la carpeta de salida del módulo anterior.

### **3.1 Control de calidad de las lecturas**

A continuación, se procede al control de calidad de las lecturas crudas. Para ello, utiliza el módulo `clean` de `CAPTUS`, que permite realizar de forma automatizada el filtrado, recorte y evaluación de calidad de las secuencias en formato `.fastq.gz`.

Para ejecutar el proceso, asegúrate de indicar correctamente la ruta de la carpeta que contiene los archivos de lecturas submuestreados y comprimidos (`00_raw_reads`). El módulo identificará automáticamente los pares de archivos correspondientes a cada muestra (sufijos `_R1.fastq.gz` y `_R2.fastq.gz`) y aplicará los filtros de calidad establecidos por defecto o definidos por el usuario.

```python
!conda run --live-stream -n captus captus clean -r 00_raw_reads
```

Esto generará archivos `.fq.gz` limpios en la carpeta `01_clean_reads`. Examina el reporte del proceso de limpieza y control de calidad para **todas las muestras** abriendo en tu explorador el archivo `captus-clean_report.html` (lo vas a encontrar dentro de la carpeta `01_clean_reads`; descárgalo desde el panel de archivos de Colab para abrirlo).

Adicionalmente, selecciona una muestra específica y analiza en detalle los reportes individuales de `FastQC` generados antes y después del filtrado. Estos se encuentran en las carpetas `01_clean_reads/01_qc_stats_before/` y `01_clean_reads/02_qc_stats_after/`. Dentro de estas, localiza los archivos `fastqc_report.html` correspondientes a la especie seleccionada, antes y después de la limpieza, tanto para las lecturas _forward_ (`R1`) como _reverse_ (`R2`). Evalúa los cambios en la calidad de las lecturas, la presencia de adaptadores y la distribución de longitudes para determinar la efectividad del proceso de limpieza aplicado por `CAPTUS`.

- Usa estas preguntas guía para la presentación y discusión de los resultados del proceso de filtrado de calidad:

> ¿Qué mejoras específicas se observan en los reportes de FastQC después del filtrado en términos de calidad de lectura, presencia de adaptadores y distribución de longitudes, y qué tan efectivas fueron estas mejoras para la muestra analizada?
>
> ¿Cómo se comparan las métricas globales antes y después del filtrado en el informe consolidado de CAPTUS (e.g., calidad promedio, longitud de lectura, contenido GC, tasa de duplicación) y qué patrones comunes o diferencias se observan entre muestras?
>
> ¿Qué ventajas ofrece el reporte gráfico de CAPTUS frente a los reportes individuales de FastQC para interpretar resultados a escala de experimento completo?

* Para guiar tu interpretación de los resultados, consulta la [documentación oficial del módulo clean](https://edgardomortiz.github.io/captus.docs/assembly/clean/report/).


### **3.2 Ensamblado de novo**

Usamos **Captus assemble** para ensamblar las secuencias en contigs:

```python
!conda run --live-stream -n captus captus assemble -r 01_clean_reads
```

Como las lecturas ya fueron submuestreadas a 800.000 pares por muestra, esta opción no elimina lecturas adicionales; se mantiene de forma explícita para dejar registrado en la línea de comando el número máximo de lecturas usado en el ensamblado. Este proceso generará archivos ensamblados en la carpeta `02_assemblies`. Examina el reporte del proceso de ensamblado abriendo en tu explorador el archivo `captus-assemble_report.html` (lo vas a encontrar dentro de la carpeta `02_assemblies`).

- Usa estas preguntas guía para la presentación y discusión de los resultados del proceso de ensamblado:

> ¿Cómo varía la calidad del ensamblaje (número y longitud de contigs, N50, cobertura, contenido GC ...) entre muestras, y cómo se relacionan estas métricas con los resultados previos del control de calidad de lecturas?
>
> ¿Existen muestras cuyo ensamblaje fue claramente deficiente? Si es así, ¿qué factores en los datos de entrada podrían explicarlo (lecturas de baja calidad, baja cobertura, alta duplicación, etc.)?
>
> Dado que todas las muestras partieron del mismo número de lecturas, ¿qué otros factores pueden explicar las diferencias observadas en el ensamblado entre muestras?


------------------------------------
### **3.2.1 Obtención de los ensamblados de las especies seleccionadas**

Teniendo en cuenta que los pasos de limpieza y ensamblado son los que más tiempo de cómputo requieren. Por eso, para esta práctica ya se ejecutaron para **32 especies** del estudio de Morales-Briones et al. (2018), con los mismos comandos de las secciones 3.1 y 3.2. Los resultados están en esta carpeta pública de Google Drive:

🔗 [Ensamblados y reportes de la práctica](https://drive.google.com/drive/folders/1XAjLcaR62rca94drYRggnWuBZqPsMY9W?usp=sharing)

La carpeta contiene:

- **Un archivo comprimido por especie** con su ensamblado, con el nombre `[Especie]__captus-asm.tar.gz`.
- **El reporte de limpieza** (`captus-clean_report.html`) y **el reporte de ensamblado** (`captus-assemble_report.html`) de las 32 especies.

En esta sección vas a **seleccionar 10 especies**, copiar sus ensamblados a Colab y descomprimirlos en la carpeta `02_assemblies`. Esa carpeta es la entrada del módulo `extract` de Captus.

#### **Paso 1. Revisar los reportes de limpieza y ensamblado**

Descarga los dos reportes `.html` desde el enlace y ábrelos en tu navegador. Google Drive no muestra estos archivos correctamente en la vista previa, así que hay que descargarlos. Úsalos para:

- Responder las preguntas guía de las secciones 3.1 y 3.2, concentrándote en las 10 especies que selecciones.
- Apoyar tu selección de especies: considera la calidad de las lecturas y del ensamblado de cada una, además de su posición en la filogenia del artículo.

#### **Paso 2. Agregar la carpeta a tu Drive**

La carpeta es de acceso libre con el enlace. Aun así, Colab solo puede leer carpetas que estén en **Mi unidad**, así que primero agrega un acceso directo:

1. Abre el [enlace de la carpeta](https://drive.google.com/drive/folders/1XAjLcaR62rca94drYRggnWuBZqPsMY9W?usp=sharing) con la sesión de tu cuenta de Google iniciada. **Debe ser la misma cuenta que usas en Colab**.
2. Haz clic en el nombre de la carpeta, en la parte superior, y selecciona **Organizar → Agregar acceso directo**.
3. Elige **Mi unidad** como ubicación.

#### **Paso 3. Montar Drive e indicar dónde están los ensamblados**

```python
from google.colab import drive
drive.mount('/content/drive')
```

Define la ruta del acceso directo. Si el acceso directo tiene otro nombre en tu Drive, ajústala. Puedes ver el nombre en el panel de archivos de Colab, dentro de `drive/MyDrive`:

```python
import os
os.environ['ENSAMBLADOS_DRIVE'] = '/content/drive/MyDrive/02_assemblies'
%cd /content
```

Vamos a trabajar en `/content` (el disco local de Colab) y no directamente en Drive, porque leer y escribir allí es mucho más rápido.

#### **Paso 4. Ver las especies disponibles**

```bash
%%bash
ls "$ENSAMBLADOS_DRIVE"/*.tar.gz | xargs -n1 basename | sed 's/__captus-asm.tar.gz//'
echo "Total de especies disponibles: $(ls "$ENSAMBLADOS_DRIVE"/*.tar.gz | wc -l)"
```

#### **Paso 5. Seleccionar 10 especies**

Escribe los nombres de las 10 especies, uno por línea, exactamente como aparecen en la lista anterior (sin el sufijo `__captus-asm.tar.gz`). La línea `%%writefile` debe ser la primera de la celda:

```python
%%writefile especies_seleccionadas.txt
Especie_01
Especie_02
Especie_03
Especie_04
Especie_05
Especie_06
Especie_07
Especie_08
Especie_09
Especie_10
```

📌 Escoge las 10 especies que vas a incluir en el análisis y no olvides incluir entre estas al menos una que pueda servir como **grupo externo**: la necesitarás para enraizar el árbol de especies al final de la práctica. Justifica tu selección en el informe.

#### **Paso 6. Copiar y descomprimir los ensamblados**

```bash
%%bash
mkdir -p 02_assemblies

while read -r SP; do
  SP=$(echo "$SP" | tr -d '\r')
  [ -z "$SP" ] && continue
  F="$ENSAMBLADOS_DRIVE/${SP}__captus-asm.tar.gz"
  if [ -f "$F" ]; then
    tar -xzf "$F" -C 02_assemblies
    echo "${SP}: listo"
  else
    echo "${SP}: NO ENCONTRADO, revisa el nombre en especies_seleccionadas.txt"
  fi
done < especies_seleccionadas.txt
```

Cada archivo se descomprime como una carpeta `[Especie]__captus-asm` dentro de `02_assemblies`. Es la misma estructura que habría generado `captus assemble`.

#### **Paso 7. Verificar**

```bash
%%bash
echo "Especies en 02_assemblies: $(ls -d 02_assemblies/*__captus-asm | wc -l)"
ls 02_assemblies
```

Deben aparecer las 10 especies. Si falta alguna, corrige su nombre en `especies_seleccionadas.txt` y vuelve a ejecutar el paso 6.

Con los ensamblados en `02_assemblies`, continúa con la extracción de genes (sección 3.3). El comando de `captus extract` no cambia.


-------------------------------



### **3.3 Extracción de genes de interés**

Usamos **Captus extract** para recuperar los genes de interés usando las secuencias de referencia del archivo `target_genes.fa`. 
Puedes bajarlo directamente a la carpeta de trabajo con:

```python
!wget -q https://raw.githubusercontent.com/gsilvaarias/curso-sistematica-biologica/refs/heads/main/target_genes.fa
```
Y ejecutar el módulo extract con el siguiente comando:

```python
!conda run --live-stream -n captus captus extract -a 02_assemblies -d target_genes.fa
```

Esto generará archivos FASTA en la carpeta `03_extractions` con las secuencias extraídas del conjunto de contigs ensamblados para cada una de las muestras seleccionadas y cada uno de los loci de referencia. Examina el reporte del proceso de extracción abriendo en tu explorador el archivo `captus-extract_report.html` (lo vas a encontrar dentro de la carpeta `03_extractions`).

- Usa estas preguntas guía para la presentación y discusión de los resultados del proceso de extracción:

> ¿Cómo se valida la presencia de los genes de referencia en los reportes generados?
>
> ¿Todos los genes de referencia se recuperaron en todas las especies (muestras) incluidas en el análisis? En caso que no, ¿por qué algunos genes no se recuperaron en todas las muestras?
>
> ¿Qué significa un alto porcentaje de identidad en la búsqueda de genes?
>
> ¿Qué significa la métrica Total hits (copies) y qué importancia tiene conocer esto para la inferencia filogenética?


### **3.4 Alineamiento de genes**

Usamos **Captus align** para alinear las secuencias extraídas:

```python
!conda run --live-stream -n captus captus align -e 03_extractions
```

Esto generará alineamientos en la carpeta `04_alignments`. Examina el reporte del proceso de alineamiento abriendo en tu explorador el archivo `captus-align_report.html` (lo vas a encontrar dentro de la carpeta `04_alignments`).

Antes de responder las preguntas, explora la estructura de la carpeta `04_alignments` e identifica las subcarpetas que corresponden a las distintas **etapas del procesamiento** (alineamientos sin filtrar, alineamientos después de la remoción de parálogos y alineamientos recortados), así como los distintos **tipos de marcador** y **formatos de secuencia** (nucleótidos y aminoácidos) generados por Captus. El reporte `.html` presenta las métricas de cada alineamiento organizadas por etapa y por tipo de marcador, de modo que puedes comparar el efecto de cada filtro sobre el conjunto de datos.

- Usa estas preguntas guía para la presentación y discusión de los resultados del proceso de alineamiento:

> ¿Cómo se evalúa la calidad del alineamiento en los reportes `.html`? ¿Qué métricas reporta Captus para cada alineamiento y qué información aporta cada una (número de secuencias y de muestras, longitud del alineamiento, proporción de datos faltantes y de gaps, identidad promedio por pares, sitios informativos)?
>
> ¿Qué etapas de filtrado aplica el módulo `align` y cuántos alineamientos quedan disponibles al final de cada una? ¿Qué criterio usa Captus para descartar un alineamiento o una secuencia?
>
> ¿Cómo cambian la longitud del alineamiento, la proporción de gaps y el número de sitios informativos entre los alineamientos sin filtrar y los recortados (_trimmed_)? ¿Qué se gana y qué se pierde con el recorte?
>
> ¿Qué efecto tiene la remoción de parálogos sobre el número de secuencias por alineamiento y sobre el número de muestras representadas en cada locus? ¿En qué loci fue más fuerte este efecto y por qué?
>
> ¿Qué relación existe entre la identidad promedio por pares y el número de sitios informativos de un locus? Identifica los loci más conservados y los más variables, y discute para qué escala filogenética (relaciones profundas vs. relaciones entre especies cercanas) resulta más informativo cada tipo.
>
> ¿Cuáles loci presentan la mayor proporción de datos faltantes y cuáles muestras están ausentes con mayor frecuencia? ¿Cómo se relacionan estos patrones con los resultados de los pasos de control de calidad, ensamblado y extracción?
>
> ¿Hay diferencias en las métricas entre los alineamientos de nucleótidos y los de aminoácidos del mismo locus? ¿Cómo se explican esas diferencias y en qué casos convendría usar uno u otro tipo de matriz?
>
> Con base en las métricas del reporte, ¿qué criterios usarías para seleccionar un subconjunto de alineamientos para la inferencia filogenética? Propón umbrales concretos (p. ej. número mínimo de muestras, proporción máxima de datos faltantes, mínimo de sitios informativos) y justifícalos.
>
> ¿Cómo esperas que las características de los alineamientos (número de secuencias, datos faltantes, variación) se reflejen en los árboles de genes del paso siguiente?

Además, este paso genera en la carpeta `04_alignments` el archivo `captus-align_astral-pro.tsv`, que corresponde a la tabla de correspondencia secuencias (parálogos) ↔ especies que usaremos más adelante en ASTRAL-Pro 3.


---

## **4️. Inferencia de árboles de genes con IQ-TREE**

Para cada uno de los loci alineados, usaremos **IQ-TREE** para inferir árboles filogenéticos.

### **4.1 Bajar el ejecutable de IQ-TREE**

Descarga la versión para Linux desde [http://www.iqtree.org/#download](http://www.iqtree.org/#download), descomprime el archivo y copia el ejecutable `iqtree2` (carpeta `bin`) en la carpeta de trabajo:

```python
!wget -q https://github.com/iqtree/iqtree3/releases/download/v3.1.4/iqtree-3.1.4-Linux-intel.tar.gz
!tar -xf iqtree-3.1.4-Linux-intel.tar.gz
!cp iqtree-3.1.4-Linux-intel/bin/iqtree3 iqtree3
!chmod +x iqtree3
```

### **4.2 Obtener árboles de genes**

Con los alineamientos obtenidos para los loci realizar un análisis de inferencia filogenética con la aproximación de Máxima Verosimilitud implementada en `iqtree2`. Dado que este análisis implica realizar repetidamente el mismo proceso en los archivos `.fna` (alineamientos), puede automatizar el proceso mediante un `loop` que está implementado en este [script](https://github.com/gsilvaarias/curso-sistematica-biologica/blob/main/run_iqtree.sh):

```python
!wget -q https://raw.githubusercontent.com/gsilvaarias/curso-sistematica-biologica/main/run_iqtree.sh
!bash run_iqtree.sh
```

Esto generará una nueva carpeta llamada `05_trees` con los archivos de salida del análisis filogenético para cada locus. Explore el contenido de los diferentes archivos de salida.

- Usa estas preguntas guía para la presentación y discusión de los resultados del proceso de inferencia de árboles de genes:

> **Escoja 5 árboles (loci) y responda**:
>
> ¿Cuántos sitios informativos, constantes y singletons tiene cada alineamiento?
>
> ¿Qué modelo de sustitución fue seleccionado para cada locus?
>
> ¿Cuál es el valor de likelihood del árbol de cada locus?
>
> ¿Cuántas terminales tiene cada árbol y cuál es el número medio de parálogos por locus?
>
> ¿Por qué hay diferente número de terminales entre los árboles obtenidos?
>
> ¿Por qué hay árboles con mayor número de terminales que el número de muestras incluidas en el análisis?


---

## **5️. Inferencia del árbol de especies con ASTRAL-Pro 3**

Usaremos `ASTRAL-Pro 3` para construir un **árbol de especies** con soporte basado en frecuencia de cuartetos.

### **5.1. Bajar y compilar `ASTER`**

[Accurate Species Tree EstimatoR (`ASTER`)](https://github.com/chaoszhang/ASTER) contiene una familia de algoritmos de optimización para la inferencia de árboles de especies que incluye `ASTRAL-Pro 3`. Las instrucciones de instalación están [aquí](https://github.com/chaoszhang/ASTER?tab=readme-ov-file#installation). En Colab:

```python
!wget -q -O ASTER-Linux.zip https://github.com/chaoszhang/ASTER/archive/refs/heads/Linux.zip
!unzip -q ASTER-Linux.zip
!cd ASTER-Linux && make
```

### **5.2. Obtener árbol de especies con `ASTRAL-Pro 3`**

A partir del conjunto de árboles de genes obtenidos con `iqtree2` podemos inferir el árbol de especies. Para esto necesitamos dos archivos de entrada:
1. Archivo que contenga todos los árboles génicos en formato Newick, obtenidos con IQ-TREE 2.
2. Tabla de correspondencia secuencias ↔ especies. **No es necesario generarla**: Captus la produce automáticamente en el paso de alineamiento (`04_alignments/captus-align_astral-pro.tsv`).

Realice el proceso ejecutando este [script](https://github.com/gsilvaarias/curso-sistematica-biologica/blob/main/run_astral-pro3.sh), verificando que la ruta del archivo de correspondencia (opción `-a` de ASTRAL-Pro 3) apunte a `04_alignments/captus-align_astral-pro.tsv`:

```python
!wget -q https://raw.githubusercontent.com/gsilvaarias/curso-sistematica-biologica/main/run_astral-pro3.sh
!bash run_astral-pro3.sh
```

### **5.3. Visualización del árbol y análisis de los soportes de nodos basado en frecuencia de cuartetos**

Finalmente, dibuja el árbol de especies obtenido e incluye sobre cada nodo una forma de representar los valores de soporte obtenidos en el archivo `freqQuad.csv`. Pueden hacerlo con ayuda del siguiente script de R.

- En primer lugar debemos activar el uso de R dentro de este cuaderno que está corriendo en un ambiente python e instalar el software necesario:

```python
%load_ext rpy2.ipython

!apt-get -qq update
!DEBIAN_FRONTEND=noninteractive apt-get -qq install -y libmagick++-dev > /dev/null
```
- Enseguida hay que identificar el taxon outgroup para enraizar el árbol. Pon el nombre exato del outgroup de tus muestras seleccionadas:

```r
%%R
# Outgroup name(s): must match the tip labels in species_tree.tre exactly
outgroup <- "Genus_species"

```

- Finalmente, ejecuta este código. Este va a generar un archivo llamado `species_tree.png` en la carpeta `06_species_tree`.

```r
%%R
# --- Instalación de paquetes ---
install.packages("magick")

options(repos = c(CRAN = "https://cloud.r-project.org"))   # evita que pregunte por el mirror de CRAN

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager", quiet = TRUE)

pkgs <- c("treeio", "ggtree", "ggimage")
faltan <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(faltan) > 0)
  BiocManager::install(faltan, update = FALSE, ask = FALSE, quiet = TRUE)

suppressPackageStartupMessages({
  library(treeio)
  library(ggtree)
  library(ggimage)
  library(ggplot2)
})

# --- Árbol ---
tree <- read.astral("06_species_tree/species_tree.tre")

# check that the outgroup exists in the tree
phy <- as.phylo(tree)
missing <- setdiff(outgroup, phy$tip.label)
if (length(missing) > 0) stop("Outgroup not found in tree: ", paste(missing, collapse = ", "))

# root the tree with the outgroup defined above
phy_rooted <- root(phy, outgroup = outgroup, resolve.root = TRUE)

# reattach the ASTRAL data (q1/q2/q3 etc.) by node number
tree_rooted <- treeio::full_join(as.treedata(phy_rooted), as_tibble(tree), by = "node")

# plot the tree with quartet frequencies on nodes
pies <- nodepie(as_tibble(tree_rooted), cols = c("q1", "q2", "q3"))
p <- ggtree(tree_rooted) %<+% as_tibble(tree_rooted) +
  geom_tiplab() +
  geom_inset(pies, width = 0.05, height = 0.05)

p <- p + xlim(0, max(p$data$x) * 1.4)   # extra space so tip labels aren't cut off

# save as PNG
ggsave("06_species_tree/species_tree.png", plot = p, width = 10, height = 8, dpi = 300, bg = "white")

```


- Usa estas preguntas guía para la presentación y discusión de los resultados del proceso de inferencia del árbol de especies:

> ¿Qué diferencias hay entre las topologías de los árboles de genes y el árbol de especies?
>
> ¿Qué factores pueden generar discordancias entre los árboles génicos y el árbol de especies?
>
> ¿Qué significa el soporte basado en frecuencia de cuartetos?
>
> ¿Qué factores pueden afectar los valores de soporte en el árbol de especies?
>
> ¿Es posible inferir procesos evolutivos con base en los valores de soporte basado en frecuencia de cuartetos?


---

## **6. Referencias**

- Morales-Briones DF, Liston A, Tank DC (2018). Phylogenomic analyses reveal a deep history of hybridization and polyploidy in the Neotropical genus Lachemilla (Rosaceae). New Phytologist 218(4) 1668-1684. DOI: [https://doi.org/10.1111/nph.15099](https://doi.org/10.1111/nph.15099)

- Ortiz EM, Höwener A, Shigita G, Raza M, Maurin O, Zuntini A, Forest F, Baker WJ & Schaefer H. (2026). A novel phylogenomics pipeline reveals extensive topological conflict in the evolution of the angiosperm order Cucurbitales. Systematic Biology, syag046. DOI: [https://doi.org/10.1093/sysbio/syag046](https://doi.org/10.1093/sysbio/syag046)

- Nguyen L, Schmidt HA, von Haeseler A, Minh BQ (2015). IQ-TREE: a fast and effective stochastic algorithm for estimating maximum-likelihood phylogenies. Molecular Biology and Evolution. DOI: [https://doi.org/10.1093/molbev/msu300](https://doi.org/10.1093/molbev/msu300)

- Zhang C, Rabiee M, Sayyari E and Mirarab S (2020). ASTRAL-Pro: Quartet-based species-tree inference despite paralogy. Molecular Biology and Evolution. DOI: [https://doi.org/10.1093/molbev/msaa139](https://doi.org/10.1093/molbev/msaa139)

---

# **Informe de la Práctica de Filogenómica**

Trabajando en parejas preparen un informe que muestre los resultados obtenidos en cada paso y respondan de forma breve y precisa las preguntas planteadas en cada paso de la práctica.

La estructura del informe debe incluir una breve **introducción**, una sección de **métodos y resultados unificada** (esta debe ser la sección más desarrollada del informe), una breve **discusión** final y una sección de **referencias** para la literatura citada en el texto.

La sección de **métodos y resultados** debe incluir las líneas de comando ejecutadas para cada paso y las salidas y resultados relevantes. También pueden incluir las tablas y figuras (incluyendo capturas de pantalla) que sirvan para sintetizar y representar los resultados obtenidos. Esta sección debe incluir descripciones de los procesos realizados justificando las opciones incluidas en cada comando y las descripciones de los resultados obtenidos.
