"""Prepara los datos del curso en data/.

Dos fuentes:

1. **Datos reales** descargados de NCBI:
   - La tabla de expresión diferencial del estudio GSE52778 (Himes et al. 2014):
     músculo liso de vía aérea humana tratado con dexametasona vs. sin tratar.
   - Las secuencias codificantes (CDS) de los genes que salen de ese análisis.
   Se guardan como copia de respaldo por si NCBI no responde durante una clase;
   los cuadernos leen la fuente original directamente.

2. **Datos simulados**: la validación por qPCR de CRISPLD2. No existe públicamente el
   detalle pozo por pozo de ese experimento, así que se genera con el tamaño de efecto
   medido en los datos reales (log2FC = 2.70). El cuaderno 03 lo dice explícitamente.

    uv run python scripts/make_datasets.py
"""

import time
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

DATA_DIR = Path(__file__).resolve().parent.parent / "data"
SEED = 42

URL_GEO = (
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE52nnn/GSE52778/suppl/"
    "GSE52778_Dex_vs_Untreated_gene_exp.diff.gz"
)
URL_EFETCH = (
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
    "?db=nuccore&id={}&rettype=fasta_cds_na&retmode=text"
)

# Genes de respuesta a glucocorticoides que aparecen en el análisis real, más GAPDH
# como gen de referencia. (símbolo -> número de acceso RefSeq del ARNm)
ACCESIONES = {
    "CRISPLD2": "NM_031476",
    "FKBP5": "NM_004117",
    "TSC22D3": "NM_004089",
    "DUSP1": "NM_004417",
    "KLF15": "NM_014079",
    "ZBTB16": "NM_006006",
    "PER1": "NM_002616",
    "SPARCL1": "NM_004684",
    "STEAP4": "NM_024636",
    "GAPDH": "NM_002046",
}

COLUMNAS_SNAPSHOT = [
    "gene", "locus", "sample_1", "sample_2", "value_1", "value_2",
    "log2(fold_change)", "p_value", "q_value", "status",
]


def snapshot_expresion():
    """Descarga la tabla real de GEO y guarda una copia recortada."""
    df = pd.read_csv(URL_GEO, sep="\t")
    recorte = df[COLUMNAS_SNAPSHOT]
    ruta = DATA_DIR / "airway_dex_vs_untreated.tsv.gz"
    recorte.to_csv(ruta, sep="\t", index=False, compression={"method": "gzip", "mtime": 0})
    return ruta, recorte


def descargar_cds(accesion):
    with urllib.request.urlopen(URL_EFETCH.format(accesion), timeout=60) as respuesta:
        texto = respuesta.read().decode()
    lineas = texto.strip().split("\n")
    return "".join(linea for linea in lineas[1:] if not linea.startswith(">"))


def secuencias():
    filas = []
    for simbolo, accesion in ACCESIONES.items():
        secuencia = descargar_cds(accesion)
        if len(secuencia) % 3 != 0 or not secuencia.startswith("ATG"):
            raise ValueError(f"{simbolo} ({accesion}): CDS inesperado de {len(secuencia)} nt")
        filas.append({"gene_name": simbolo, "accesion": accesion, "sequence": secuencia})
        time.sleep(0.4)  # cortesía con la API de NCBI (máx. 3 peticiones por segundo)
    return pd.DataFrame(filas)


def qpcr(rng, n_muestras=6):
    """Validación simulada de CRISPLD2 por qPCR, con el efecto real: 2.70 ciclos."""
    medias = {
        ("control", "CRISPLD2"): 27.5,
        ("dexametasona", "CRISPLD2"): 27.5 - 2.70,
        ("control", "GAPDH"): 18.6,
        ("dexametasona", "GAPDH"): 18.6,
    }
    filas = []
    for grupo, prefijo in (("control", "C"), ("dexametasona", "D")):
        # Cada donante arranca con distinta cantidad de ARN (desplaza los dos genes por
        # igual) y además responde con distinta intensidad (solo CRISPLD2). Se centran
        # para que el efecto promedio del grupo quede en el valor medido de verdad.
        desplazamientos = rng.normal(0, 0.55, n_muestras)
        respuestas = rng.normal(0, 0.6, n_muestras)
        respuestas = respuestas - respuestas.mean()
        for muestra in range(1, n_muestras + 1):
            desplazamiento = desplazamientos[muestra - 1]
            respuesta = respuestas[muestra - 1]
            for gen in ("CRISPLD2", "GAPDH"):
                for replica in range(1, 4):
                    ct = medias[(grupo, gen)] + desplazamiento + rng.normal(0, 0.25)
                    if gen == "CRISPLD2":
                        ct += respuesta
                    filas.append(
                        {
                            "muestra": f"{prefijo}{muestra:02d}",
                            "grupo": grupo,
                            "gen": gen,
                            "replica": replica,
                            "ct": round(ct, 2),
                        }
                    )

    df = pd.DataFrame(filas)

    # Desorden a propósito: así llegan los datos reales de un equipo compartido.
    variantes = {
        "control": ["control", "Control", "CONTROL"],
        "dexametasona": ["dexametasona", "Dexametasona", " dexametasona"],
    }
    df["grupo"] = [variantes[g][i % 3] for i, g in enumerate(df["grupo"])]
    for idx in rng.choice(df.index, 3, replace=False):
        df.loc[idx, "ct"] = np.nan
    return pd.concat([df, df.iloc[[7]]], ignore_index=True)


def main():
    DATA_DIR.mkdir(exist_ok=True)
    rng = np.random.default_rng(SEED)

    ruta, expresion = snapshot_expresion()
    print(f"data/{ruta.name}: {len(expresion)} genes (real, GSE52778)")

    seqs = secuencias()
    seqs.to_csv(DATA_DIR / "secuencias_cds.csv", index=False)
    print(f"data/secuencias_cds.csv: {len(seqs)} secuencias (real, NCBI RefSeq)")

    tabla_qpcr = qpcr(rng)
    tabla_qpcr.to_csv(DATA_DIR / "qpcr_crispld2.csv", index=False)
    print(f"data/qpcr_crispld2.csv: {len(tabla_qpcr)} filas (simulado)")


if __name__ == "__main__":
    main()
