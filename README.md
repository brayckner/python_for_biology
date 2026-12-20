# Python para Biología 🧬

Una introducción práctica a Python para estudiantes de biología **sin experiencia previa en
programación**. Cuatro cuadernos que se ejecutan en Google Colab, sin instalar absolutamente nada.

Todo el curso gira alrededor de un estudio real y publicado: **GSE52778**
([Himes *et al.*, 2014](https://doi.org/10.1371/journal.pone.0099625)), donde se trató músculo liso
de vía aérea humana con **dexametasona** —el corticoide que se usa contra el asma— para ver qué
genes cambia. Los datos se descargan en vivo desde los servidores del NCBI.

## Los cuadernos

Van en orden: cada uno usa lo del anterior.

| # | Cuaderno | De qué se trata | Abrir |
|---|---|---|---|
| 00 | **Introducción** | Variables, tipos, listas, diccionarios, bucles, condicionales y cómo leer un error. Todo con ADN. | [![Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brayckner/python_for_biology/blob/main/notebooks/00_introduccion.ipynb) |
| 01 | **Datos** | Descargar datos reales del NCBI, explorarlos, filtrar, agrupar, limpiar y exportar con pandas. | [![Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brayckner/python_for_biology/blob/main/notebooks/01_datos.ipynb) |
| 02 | **Visualización** | Histogramas, barras y dispersión con matplotlib, hasta armar un **volcano plot** publicable. | [![Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brayckner/python_for_biology/blob/main/notebooks/02_visualizacion.ipynb) |
| 03 | **Funciones y simulación** | Escribir tus propias herramientas de secuencias y **simular experimentos**: ¿cuántas réplicas necesito? | [![Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/brayckner/python_for_biology/blob/main/notebooks/03_funciones_y_simulacion.ipynb) |

Cada cuaderno toma alrededor de una hora e incluye ejercicios marcados con ✏️ **Tu turno**.

## Lo que necesitas

Una **cuenta de Google** y un navegador. Nada más.

Haz clic en cualquier botón *Open in Colab* de la tabla y, apenas se abra, usa
`Archivo → Guardar una copia en Drive`. Así trabajas sobre tu propia copia y lo que escribas no se
pierde.

> El texto está en español y el código en inglés, a propósito: así, cuando busques ayuda en Google
> o en Stack Overflow, todo lo que encuentres va a coincidir con lo que escribes.

## Los datos

| Archivo | Qué es | Origen |
|---|---|---|
| `data/airway_dex_vs_untreated.tsv.gz` | Expresión diferencial, 23.273 genes | **Real** — GEO, [GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) |
| `data/secuencias_cds.csv` | Secuencias codificantes de 10 genes | **Real** — NCBI RefSeq |
| `data/qpcr_crispld2.csv` | Validación por qPCR de CRISPLD2 | **Simulado**, con el tamaño de efecto real (log2FC = 2.70) |

Los cuadernos 01 y 02 descargan la tabla de expresión directamente del NCBI; los archivos de
`data/` son la copia de respaldo por si el servidor no responde. El único dato simulado es la tabla
de qPCR —el detalle pozo por pozo de esa validación no está publicado— y los cuadernos lo advierten
donde se usa.

## Para quien dicta el curso

Regenerar los datos (descarga del NCBI + simulación determinista):

```bash
uv sync
uv run python scripts/make_datasets.py
```

Verificar que los cuatro cuadernos corren completos y sin errores:

```bash
uv run python -c "import nbformat, glob; [nbformat.validate(nbformat.read(p, as_version=4)) for p in glob.glob('notebooks/*.ipynb')]"
uv run jupyter execute notebooks/*.ipynb
```

Los cuadernos se guardan **sin salidas**, para que se ejecuten desde cero en clase.

## Glosario rápido

| Término | Qué es |
|---|---|
| **celda** | cada bloque de un cuaderno; se ejecuta con `Shift + Enter` |
| **librería** | código que otra persona escribió y tú puedes usar (`pandas`, `matplotlib`) |
| **DataFrame** | una tabla dentro de Python, como una hoja de Excel |
| **función** | un bloque de código con nombre, que escribes una vez y reutilizas |
| **índice** | la numeración de las filas de un DataFrame; **empieza en 0** |
| **máscara** | columna de `True`/`False` que se usa para filtrar filas |
| **semilla** | número que fija el azar para que una simulación sea reproducible |
