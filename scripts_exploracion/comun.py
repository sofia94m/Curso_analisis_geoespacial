# -*- coding: utf-8 -*-
"""
comun.py  -  Funciones y rutas compartidas por los scripts del curso (01 ... 06).
NO se ejecuta solo: lo importan los demás scripts.

1) EDITA las rutas de la sección RUTAS si tu carpeta es otra.
2) Reproduce EXACTAMENTE el universo y la estandarización de preparar_final.R:
   - quita 'Las Baldias'; universo S33 (complejos con >=1 año con quema + Los Picachos + Miraflores); frac_natural >= 0.5
   - respuesta: quemas = n_quemas, Tper = T  (respuesta "completa")
   - covariables estandarizadas con scale() usando TODAS las filas de ambos periodos juntas (media y DE poblacional muestral, ddof=1 como R)
"""
import os, time, csv
import numpy as np
import pandas as pd

# ------------------------------------------------------------------ RUTAS (editar si hace falta) ------------------------------------------------------------------
CARPETA = os.environ.get("CARPETA_FINAL", r"E:\Análisis_geoespacial\1.MODELO_FINAL")
RUTA_TABLA      = os.environ.get("RUTA_TABLA",      os.path.join(CARPETA, "tabla_modelo_k17_grupos.csv.gz"))
RUTA_CICATRICES = os.environ.get("RUTA_CICATRICES", os.path.join(CARPETA, "cicatrices"))
RUTA_VENTANAS   = os.environ.get("RUTA_VENTANAS",   os.path.join(CARPETA, "ventanas"))
SALIDA          = os.environ.get("SALIDA_CURSO",    os.path.join(CARPETA, "salida_curso"))

COMPLEJO_PILOTO = os.environ.get("COMPLEJO", "Cruz Verde - Sumapaz")   # complejo piloto
PERIODOS = ["2000-2011", "2012-2022"]
PRED = ["d_mosaico", "elev_media", "pend_media", "norte_media", "este_media", "frac_natural"]   # igual que COVARIABLES en modelo_final.R
SEMILLA = 42

def seguro(nombre):
    """Nombre de archivo como lo escribe cicatrices_centroides.py (todo lo que no es letra ASCII, número o guion pasa a '_')."""
    import re
    return re.sub(r"[^A-Za-z0-9\-]+", "_", nombre)

def carpeta_salida(tema):
    d = os.path.join(SALIDA, tema); os.makedirs(d, exist_ok=True); return d

def cargar_modelo(conjunto="S33", umbral=0.5):
    """Tabla celda x periodo del universo del artículo, con covariables estandarizadas (sufijo _z) y xk, yk en km."""
    d = pd.read_csv(RUTA_TABLA)
    d = d[d["complejo"] != "Las Baldias"].copy()
    s31 = set(d.loc[d["anios_con_quema"] >= 1, "complejo"])
    s23 = set(d.loc[d["anios_con_quema"] >= 10, "complejo"])
    s33 = s31 | {"Los Picachos", "Miraflores"}
    conj = {"S23": s23, "S31": s31, "S33": s33}[conjunto]
    d = d[(d["frac_natural"] >= umbral) & (d["complejo"].isin(conj))].copy()
    d["Tper"] = d["T"]; d["quemas"] = d["n_quemas"]
    d = d.dropna(subset=PRED + ["quemas", "Tper", "x", "y"]); d = d[d["Tper"] > 0].copy()
    d["fallos"] = d["Tper"] - d["quemas"]
    for v in PRED:
        d[v + "_z"] = (d[v] - d[v].mean()) / d[v].std(ddof=1)
    d["xk"] = (d["x"] - d["x"].mean()) / 1000.0; d["yk"] = (d["y"] - d["y"].mean()) / 1000.0
    d["rec"] = d["quemas"] / d["Tper"]          # proporción de años del periodo con área quemada
    d = d.reset_index(drop=True)
    return d

def piloto(d, periodo, complejo=None):
    c = complejo or COMPLEJO_PILOTO
    return d[(d["complejo"] == c) & (d["periodo"] == periodo)].reset_index(drop=True)

class Cronometro:
    """with Cronometro('nombre', tema): ...   -> imprime y anota el tiempo en <SALIDA>/tiempos.csv"""
    def __init__(self, paso, tema=""): self.paso, self.tema = paso, tema
    def __enter__(self): self.t0 = time.time(); print(f"[{self.tema}] {self.paso} ...", flush=True); return self
    def __exit__(self, *a):
        seg = time.time() - self.t0
        print(f"[{self.tema}] {self.paso}: {seg/60:.2f} min", flush=True)
        os.makedirs(SALIDA, exist_ok=True); f = os.path.join(SALIDA, "tiempos.csv"); nuevo = not os.path.exists(f)
        with open(f, "a", newline="", encoding="utf-8-sig") as fh:
            w = csv.writer(fh)
            if nuevo: w.writerow(["tema", "paso", "minutos", "momento"])
            w.writerow([self.tema, self.paso, round(seg / 60, 3), time.strftime("%Y-%m-%d %H:%M:%S")])

def guardar_fig(fig, tema, nombre, dpi=200):
    import matplotlib.pyplot as plt
    ruta = os.path.join(carpeta_salida(tema), nombre); fig.savefig(ruta, dpi=dpi, bbox_inches="tight"); plt.close(fig); print("   figura:", ruta); return ruta
