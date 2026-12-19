# -*- coding: utf-8 -*-
"""
mapas_lisa.py : mapas LISA de la recurrencia (HH, LL, HL, LH, no significativo) con el mismo estilo de mapas_articulo.py
(relieve Esri, coordenadas en los margenes, flecha del norte, barra de escala, leyenda en caja).

Entradas : <carpeta>/resultados/moran_lisa/lisa_celdas.csv.gz   (lo escribe lisa_recurrencia(r))
           mapas_articulo.py en la misma carpeta que este script.
Salida   : <carpeta>/figuras_modelo_final/figuras/F_mapa_LISA.png

Uso:
   python mapas_lisa.py "E:/Análisis_geoespacial/1.MODELO_FINAL"
   python mapas_lisa.py "E:/..." --complejos "Cruz Verde - Sumapaz" "Chingaza" "Sierra Nevada del Cocuy" "Nevado del Huila - Moras"
   python mapas_lisa.py "E:/..." --sin-base       (fondo gris)
   python mapas_lisa.py "E:/..." --archivo ruta/lisa_celdas.csv.gz
"""
import os, sys, argparse
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mapas_articulo as MA
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Patch
from matplotlib.collections import PolyCollection

ORD = ["HH", "LL", "HL", "LH", "ns"]
COL = {"HH": "#D7301F", "LL": "#2B83BA", "HL": "#FDAE61", "LH": "#ABD9E9", "ns": "#D9D9D9"}
ETQ = {"HH": "HH alta-alta", "LL": "LL baja-baja", "HL": "HL alta rodeada de baja", "LH": "LH baja rodeada de alta", "ns": "No significativo"}


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("carpeta"); ap.add_argument("--sin-base", action="store_true")
    ap.add_argument("--complejos", nargs="+", default=["Cruz Verde - Sumapaz", "Chingaza", "Sierra Nevada del Cocuy", "Nevado del Huila - Moras"])
    ap.add_argument("--archivo", default=None)
    a = ap.parse_args(); MA.SIN_BASE = a.sin_base; B = a.carpeta
    f = a.archivo or os.path.join(B, "resultados", "moran_lisa", "lisa_celdas.csv.gz")
    if not os.path.exists(f):
        sys.exit("No encuentro %s (corre lisa_recurrencia(r) en R)" % f)
    L = pd.read_csv(f, encoding="utf-8"); V = MA.leer_ventanas(B)
    pers = sorted(L["periodo"].unique())
    dt = [k for k in a.complejos if k in set(L["complejo"])]
    if not dt:
        sys.exit("Ninguno de los complejos pedidos tiene LISA. Disponibles: %s" % ", ".join(sorted(L["complejo"].unique())))
    u = np.sort(np.unique(np.round(L["x"].values))); m = np.median(np.diff(u)); cs = m if (np.isfinite(m) and 100 < m < 2000) else 510.0
    off = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]) * cs / 2
    fig, axs = plt.subplots(len(pers), len(dt), figsize=(4.6 * len(dt) + 0.6, 4.3 * len(pers) + 1.0), squeeze=False,
                            gridspec_kw=dict(wspace=0.2, hspace=0.22, bottom=0.12))

    def verts_de(z):
        return np.stack([np.column_stack(MA.T9377.transform(z["x"].values + dx, z["y"].values + dy)) for dx, dy in off], axis=1)
    for j, k in enumerate(dt):
        zk = L[L.complejo == k]
        for i, p in enumerate(pers):
            z = zk[zk.periodo == p]
            if len(z) == 0: continue
            v = verts_de(z); MA.limites(axs[i, j], [v[..., 0].min(), v[..., 0].max()], [v[..., 1].min(), v[..., 1].max()], 0.07)
        axs[-1, j].set_xlim(axs[0, j].get_xlim()); axs[-1, j].set_ylim(axs[0, j].get_ylim())
    fig.canvas.draw()
    for j, k in enumerate(dt):
        zk = L[L.complejo == k]
        for i, p in enumerate(pers):
            ax = axs[i, j]; z = zk[zk.periodo == p]
            MA.base(ax)
            if k in V:
                ax.add_patch(PathPatch(MA.geom_a_path(V[k]), fc="none", ec="#303030", lw=0.5, zorder=4))
            if len(z) == 0:
                ax.set_title("%s\n%s (no elegible)" % (k, p), fontsize=10); MA.marcas(ax, 7); continue
            z = z.assign(o=(z["clase"] != "ns").astype(int)).sort_values("o")            # los significativos encima
            v = verts_de(z); ns = (z["clase"] == "ns").values
            ax.add_collection(PolyCollection(v, facecolors=[COL[c] for c in z["clase"]], edgecolors="none", linewidths=0, zorder=6,
                                             alpha=np.where(ns, 0.55, 0.95)))
            nhh = int((z["clase"] == "HH").sum()); pq = 100 * z.loc[z["clase"] == "HH", "quemas"].sum() / max(z["quemas"].sum(), 1)
            ax.set_title("%s\n%s  (HH: %d celdas, %.0f %% de las quemas)" % (k, p, nhh, pq), fontsize=9); MA.marcas(ax, 7)
            if i == 0 and j == 0: MA.flecha_norte(ax, 0.02, 0.985, 0.5, 0.8)
            if i == 0: MA.barra_escala(ax, "izq", 7)
    h = [Patch(fc=COL[c], ec="black", lw=0.6) for c in ORD]
    fig.legend(h, [ETQ[c] for c in ORD], title="Agrupamiento local (LISA, FDR 5 %)", loc="lower center", ncol=5, frameon=True, fancybox=False,
               edgecolor="black", fontsize=9, title_fontsize=10, bbox_to_anchor=(0.5, 0.0))
    salida = os.path.join(B, "figuras_modelo_final", "figuras"); os.makedirs(salida, exist_ok=True)
    fig.savefig(os.path.join(salida, "F_mapa_LISA.png"), dpi=MA.DPI, bbox_inches="tight", facecolor="white"); plt.close(fig)
    print("Listo ->", os.path.join(salida, "F_mapa_LISA.png"))


if __name__ == "__main__":
    main()
