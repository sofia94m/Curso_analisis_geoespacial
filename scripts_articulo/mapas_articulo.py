# -*- coding: utf-8 -*-
"""
mapas_articulo.py  -  mapas del artículo con mapa base de relieve (Esri), coordenadas geográficas en los márgenes,
flecha del norte en caja blanca (arriba a la izquierda), barra de escala segmentada y leyenda en caja.

Figuras (en <carpeta>/figuras_modelo_final/figuras/, con los mismos nombres que las hechas en R, así las reemplazan):
  F_mapa_area_estudio.png            los 33 complejos, por cordillera y numerados
  F_mapa_recurrencia_2periodos.png   años con quema de cada celda en 2000-2011 y 2012-2022
  F_mapa_recurrencia_detalle.png     cuatro complejos en detalle, los dos periodos

Entradas:
  <carpeta>/celdas_mapas.csv.gz      se exporta desde R (ver abajo)
  <carpeta>/ventanas/                polígonos de los complejos (indice.csv + WKT en EPSG:9377)
  <carpeta>/tablas/T_desc_complejo_periodo.csv   (cordillera de cada complejo)

Exportar las celdas desde R (una vez, con r creado):
  d <- r$d; z <- data.frame(complejo = as.character(d$complejo), periodo = as.character(d$periodo), x = d$x, y = d$y, quemas = d$quemas, Tper = d$Tper)
  gz <- gzfile(file.path(D, "celdas_mapas.csv.gz"), "w"); write.csv(z, gz, row.names = FALSE); close(gz)

Uso (entorno "paramo"; necesita contextily, pyproj, shapely, matplotlib, pandas):
  pip install contextily pyproj shapely
  python mapas_articulo.py "E:/Análisis_geoespacial/1.MODELO_FINAL"
  python mapas_articulo.py "E:/Análisis_geoespacial/1.MODELO_FINAL" --sin-base      # sin descargar teselas (fondo gris)
  python mapas_articulo.py "E:/..." --detalle "Chingaza" "Las Hermosas" "Tamá" "Sotará"
El mapa base se descarga de internet (teselas Esri World Shaded Relief); si no hay conexión el script avisa y dibuja con fondo gris.
"""
import os, sys, argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.gridspec import GridSpec
from matplotlib.patches import Rectangle, PathPatch, Patch, Polygon as MPoly
from matplotlib.collections import PolyCollection
from matplotlib.path import Path
from shapely import wkt as swkt
from shapely.ops import transform as stransform
from pyproj import Transformer

T9377 = Transformer.from_crs(9377, 3857, always_xy=True)
TLL = Transformer.from_crs(4326, 3857, always_xy=True)
TINV = Transformer.from_crs(3857, 4326, always_xy=True)
CLASES = ["0 años", "1 año", "2 años", "3-4 años", "5 o más años"]
COLS = ["#E0E0E0", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000"]
CORD = {"Oriental": "#8DA0CB", "Central": "#66C2A5", "Occidental": "#FC8D62"}
DPI = 220
SIN_BASE = False


# ---------------------------------------------------------------- utilidades
def clase_rec(q):
    return np.digitize(q, [0.5, 1.5, 2.5, 4.5])          # 0,1,2,3-4,5+


def leer_ventanas(carpeta):
    idx = pd.read_csv(os.path.join(carpeta, "ventanas", "indice.csv"), encoding="utf-8-sig")
    out = {}
    for _, f in idx.iterrows():
        with open(os.path.join(carpeta, "ventanas", f["archivo"]), encoding="utf-8") as fh:
            g = swkt.loads("".join(fh.read().split("\n")).strip())
        out[f["complejo"]] = stransform(T9377.transform, g)
    return out


def geom_a_path(g):
    verts, codes = [], []
    for p in (list(g.geoms) if hasattr(g, "geoms") else [g]):
        for ring in [p.exterior, *p.interiors]:
            xy = np.asarray(ring.coords)
            verts.extend(xy); codes.extend([Path.MOVETO] + [Path.LINETO] * (len(xy) - 2) + [Path.CLOSEPOLY])
    return Path(verts, codes)


def base(ax, zoom="auto"):
    """Mapa base de relieve (teselas Esri). Si no hay conexión o se pidió --sin-base: fondo gris."""
    if SIN_BASE:
        ax.set_facecolor("#E9E9E9"); return False
    try:
        import contextily as ctx
        ctx.add_basemap(ax, source=ctx.providers.Esri.WorldShadedRelief, crs="EPSG:3857", zoom=zoom, attribution=False)
        ax.text(0.995, 0.004, "Teselas © Esri — Source: Esri", transform=ax.transAxes, ha="right", va="bottom", fontsize=6,
                bbox=dict(fc="white", ec="none", alpha=0.7, pad=1.2), zorder=20)
        return True
    except Exception as e:
        print("   (sin mapa base: %s) -> fondo gris" % type(e).__name__); ax.set_facecolor("#E9E9E9"); return False


def paso_bonito(r):
    for p in (0.02, 0.05, 0.1, 0.2, 0.25, 0.5, 1, 2, 5):
        if r / p <= 6:
            return p
    return 5


def fmt_grados(v, eje, p):
    dec = 0 if p >= 1 else (1 if abs(p * 10 - round(p * 10)) < 1e-9 else 2)
    s = ("%.*f" % (dec, abs(v))).replace(".", ",")
    return s + "°" + (("O" if v < 0 else "E") if eje == "x" else ("S" if v < 0 else "N"))


def marcas(ax, fs=8):
    """Solo marcas pequeñas en los cuatro márgenes con coordenadas geográficas (sin cuadrícula sobre el mapa)."""
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    lon0, lat0 = TINV.transform(x0, y0); lon1, lat1 = TINV.transform(x1, y1)
    p = paso_bonito(max(lon1 - lon0, lat1 - lat0))
    lons = np.arange(np.ceil(lon0 / p) * p, lon1, p); lats = np.arange(np.ceil(lat0 / p) * p, lat1, p)
    xs = [TLL.transform(l, (lat0 + lat1) / 2)[0] for l in lons]; ys = [TLL.transform((lon0 + lon1) / 2, l)[1] for l in lats]
    ax.set_xticks(xs); ax.set_xticklabels([fmt_grados(l, "x", p) for l in lons], fontsize=fs)
    ax.set_yticks(ys); ax.set_yticklabels([fmt_grados(l, "y", p) for l in lats], fontsize=fs, rotation=90, va="center")
    ax.tick_params(axis="both", which="major", direction="in", length=5, width=0.9, top=True, right=True, labeltop=True, labelright=True, pad=2)
    ax.grid(False)


def _ejes_pulg(ax):
    fig = ax.figure; pos = ax.get_position(); return pos.width * fig.get_figwidth(), pos.height * fig.get_figheight()


def flecha_norte(ax, x=0.012, tope=0.988, w_in=0.62, h_in=0.95):
    """Caja blanca con aguja mitad negra/mitad blanca y N (arriba a la izquierda); tamaño en pulgadas, independiente de la proporción del mapa."""
    wi, hi = _ejes_pulg(ax); w = w_in / wi; h = h_in / hi; y = tope - h
    ax.add_patch(Rectangle((x, y), w, h, transform=ax.transAxes, fc="white", ec="none", alpha=0.88, zorder=30))
    cx = x + w / 2; ya = y + 0.12 * h; yb = y + 0.70 * h; ancho = 0.22 * w
    ax.add_patch(MPoly([[cx, yb], [cx - ancho, ya], [cx, ya + 0.3 * (yb - ya)]], transform=ax.transAxes, fc="black", ec="black", lw=0.6, zorder=31))
    ax.add_patch(MPoly([[cx, yb], [cx + ancho, ya], [cx, ya + 0.3 * (yb - ya)]], transform=ax.transAxes, fc="white", ec="black", lw=0.6, zorder=31))
    ax.text(cx, y + 0.76 * h, "N", transform=ax.transAxes, ha="center", va="bottom", fontsize=13, fontweight="bold", zorder=32)


def barra_escala(ax, lado="izq", fs=8):
    """Barra segmentada (4 tramos blanco/negro) en caja blanca; la longitud se escoge para ocupar ~25 % del ancho."""
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim(); W, H = x1 - x0, y1 - y0
    lat = TINV.transform((x0 + x1) / 2, (y0 + y1) / 2)[1]; k = 1 / np.cos(np.radians(lat))          # metros de mapa por metro de terreno
    km_ancho = W / k / 1000
    L = max([v for v in (1, 2, 4, 5, 10, 20, 40, 50, 100, 200, 250, 400, 500) if v <= 0.28 * km_ancho] or [1])
    Lm = L * 1000 * k
    bx = x0 + (0.008 * W if lado == "izq" else W - 0.008 * W - (Lm + 0.125 * W)); by = y0 + 0.008 * H
    ax.add_patch(Rectangle((bx, by), Lm + 0.125 * W, 0.052 * H, fc="white", ec="none", alpha=0.88, zorder=30))
    sx = bx + 0.02 * W; sy = by + 0.011 * H; alto = 0.008 * H
    for i in range(4):
        ax.add_patch(Rectangle((sx + i * Lm / 4, sy), Lm / 4, alto, fc="black" if i % 2 == 0 else "white", ec="black", lw=0.6, zorder=31))
    for i in range(5):
        v = L * i / 4; txt = ("%g" % v).replace(".", ",")
        ax.text(sx + i * Lm / 4, sy + alto + 0.005 * H, txt, ha="center", va="bottom", fontsize=fs, zorder=32)
    ax.text(sx + Lm + 0.04 * W, sy - 0.002 * H, "km", ha="left", va="bottom", fontsize=fs + 1, zorder=32)


def leyenda_clases(fig, fs=9):
    """Leyenda de clases debajo de los mapas, centrada (no tapa celdas)."""
    h = [Patch(fc=c, ec="black", lw=0.6) for c in COLS]
    fig.legend(h, CLASES, title="Años con quema", loc="lower center", ncol=5, frameon=True, fancybox=False, edgecolor="black", fontsize=fs, title_fontsize=fs + 1, bbox_to_anchor=(0.5, 0.0))


def limites(ax, xs, ys, margen=0.08):
    x0, x1 = np.min(xs), np.max(xs); y0, y1 = np.min(ys), np.max(ys); mx, my = (x1 - x0) * margen, (y1 - y0) * margen
    ax.set_xlim(x0 - mx, x1 + mx); ax.set_ylim(y0 - my, y1 + my); ax.set_aspect("equal", adjustable="box")


def halo():
    return [pe.withStroke(linewidth=2.2, foreground="white")]


# ---------------------------------------------------------------- figuras
def fig_area(V, cord, salida):
    nombres = list(V.keys())
    rp = {n: V[n].representative_point() for n in nombres}
    orden = sorted(nombres, key=lambda n: -rp[n].y)                      # numeración de norte a sur
    allb = np.array([V[n].bounds for n in nombres])
    asp = (allb[:, 2].max() - allb[:, 0].min() + 0.14 * (allb[:, 2].max() - allb[:, 0].min())) / (allb[:, 3].max() - allb[:, 1].min() + 0.14 * (allb[:, 3].max() - allb[:, 1].min()))
    alto_ax = 9.4; ancho_ax = alto_ax * asp + 0.9          # el eje del mapa se ajusta a su proporción (sin hueco lateral)
    fig = plt.figure(figsize=(ancho_ax + 4.6, 10.2)); gs = GridSpec(1, 2, width_ratios=[ancho_ax, 4.6], wspace=0.0, left=0.04, right=0.99, top=0.97, bottom=0.04)
    ax = fig.add_subplot(gs[0])
    limites(ax, [allb[:, 0].min(), allb[:, 2].max()], [allb[:, 1].min(), allb[:, 3].max()], 0.07)
    fig.canvas.draw(); base(ax)
    for n in nombres:
        ax.add_patch(PathPatch(geom_a_path(V[n]), fc=CORD.get(cord.get(n), "#CCCCCC"), ec="#303030", lw=0.5, alpha=0.88, zorder=5))
    for i, n in enumerate(orden, 1):
        ax.text(rp[n].x, rp[n].y, str(i), fontsize=7.5, fontweight="bold", ha="center", va="center", path_effects=halo(), zorder=9)
    marcas(ax); flecha_norte(ax, w_in=0.7, h_in=1.05); barra_escala(ax, "izq")
    h = [Patch(fc=c, ec="#303030", lw=0.6, alpha=0.88) for c in CORD.values()]
    lg = ax.legend(h, list(CORD.keys()), title="Cordillera", loc="lower right", borderaxespad=0.5, frameon=True, fancybox=False, framealpha=0.95, edgecolor="black", fontsize=9, title_fontsize=10); lg.set_zorder(40)
    ax2 = fig.add_subplot(gs[1]); ax2.axis("off"); ax2.set_xlim(0, 1); ax2.set_ylim(0, 1)
    ax2.text(0.08, 0.985, "Complejos de páramo", fontsize=11, fontweight="bold", va="top")
    paso = 0.95 / (len(orden) + 1)
    for i, n in enumerate(orden, 1):
        ax2.text(0.08, 0.95 - i * paso, "%d. %s" % (i, n), fontsize=9, va="top")
    fig.savefig(os.path.join(salida, "F_mapa_area_estudio.png"), dpi=DPI, bbox_inches="tight", facecolor="white"); plt.close(fig)


def fig_recurrencia(D, V, salida):
    pers = sorted(D["periodo"].unique())
    X, Y = T9377.transform(D["x"].values, D["y"].values); D = D.assign(X=X, Y=Y)
    fig, axs = plt.subplots(1, 2, figsize=(13, 10.4), gridspec_kw=dict(wspace=0.08))
    allb = np.array([g.bounds for g in V.values()])
    for ax, p in zip(axs, pers):
        limites(ax, [allb[:, 0].min(), allb[:, 2].max()], [allb[:, 1].min(), allb[:, 3].max()], 0.05)
    fig.canvas.draw()
    for ax, p in zip(axs, pers):
        z = D[D.periodo == p].sort_values("quemas"); base(ax)
        ax.set_title("%s (T = %d años)" % (p, int(z["Tper"].iloc[0])), fontsize=12)
        for g in V.values():
            ax.add_patch(PathPatch(geom_a_path(g), fc="none", ec="#4A4A4A", lw=0.35, zorder=4))
        c = clase_rec(z["quemas"].values); ax.scatter(z["X"], z["Y"], c=np.array(COLS)[c], s=1.3, marker="s", linewidths=0, zorder=6, rasterized=True)
        marcas(ax, 7.5)
    flecha_norte(axs[0]); barra_escala(axs[0], "der", 7.5); leyenda_clases(fig, 9)
    fig.savefig(os.path.join(salida, "F_mapa_recurrencia_2periodos.png"), dpi=DPI, bbox_inches="tight", facecolor="white"); plt.close(fig)


def fig_detalle(D, V, detalle, salida):
    pers = sorted(D["periodo"].unique()); dt = [k for k in detalle if k in set(D["complejo"])]
    if not dt:
        print("   (ninguno de los complejos de 'detalle' está en los datos)"); return
    u = np.sort(np.unique(np.round(D["x"].values))); m = np.median(np.diff(u)); cs = m if (np.isfinite(m) and 100 < m < 2000) else 510.0
    fig, axs = plt.subplots(2, len(dt), figsize=(4.6 * len(dt) + 0.6, 10.4), squeeze=False, gridspec_kw=dict(wspace=0.2, hspace=0.3, bottom=0.1))
    off = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1]]) * cs / 2
    for j, k in enumerate(dt):
        zk = D[D.complejo == k]
        for i, p in enumerate(pers):
            ax = axs[i, j]; z = zk[zk.periodo == p].sort_values("quemas")
            cx, cy = z["x"].values, z["y"].values
            verts = np.stack([np.column_stack(T9377.transform(cx + dx, cy + dy)) for dx, dy in off], axis=1)       # (n, 4, 2)
            allx, ally = verts[..., 0].ravel(), verts[..., 1].ravel()
            limites(ax, [allx.min(), allx.max()], [ally.min(), ally.max()], 0.07)
        # mismos límites en las dos filas del mismo complejo
        axs[1, j].set_xlim(axs[0, j].get_xlim()); axs[1, j].set_ylim(axs[0, j].get_ylim())
    fig.canvas.draw()
    for j, k in enumerate(dt):
        zk = D[D.complejo == k]
        for i, p in enumerate(pers):
            ax = axs[i, j]; z = zk[zk.periodo == p].sort_values("quemas")
            cx, cy = z["x"].values, z["y"].values
            verts = np.stack([np.column_stack(T9377.transform(cx + dx, cy + dy)) for dx, dy in off], axis=1)
            base(ax)
            if k in V:
                ax.add_patch(PathPatch(geom_a_path(V[k]), fc="none", ec="#303030", lw=0.5, zorder=4))
            ax.add_collection(PolyCollection(verts, facecolors=np.array(COLS)[clase_rec(z["quemas"].values)], edgecolors="none", linewidths=0, zorder=6, alpha=0.95))
            ax.set_title("%s\n%s" % (k, p), fontsize=10); marcas(ax, 7)
            if i == 0 and j == 0:
                flecha_norte(ax, 0.02, 0.985, 0.5, 0.8)
            if i == 0:
                barra_escala(ax, "izq", 7)            # la escala es la misma en las dos filas del mismo complejo
    leyenda_clases(fig, 9)
    fig.savefig(os.path.join(salida, "F_mapa_recurrencia_detalle.png"), dpi=DPI, bbox_inches="tight", facecolor="white"); plt.close(fig)


def main():
    global SIN_BASE
    ap = argparse.ArgumentParser(); ap.add_argument("carpeta"); ap.add_argument("--sin-base", action="store_true")
    ap.add_argument("--detalle", nargs="+", default=["Cruz Verde - Sumapaz", "Chingaza", "Sierra Nevada del Cocuy", "Nevado del Huila - Moras"])
    ap.add_argument("--solo", choices=["area", "recurrencia", "detalle"], default=None)
    a = ap.parse_args(); SIN_BASE = a.sin_base
    B = a.carpeta; salida = os.path.join(B, "figuras_modelo_final", "figuras"); os.makedirs(salida, exist_ok=True)
    D = pd.read_csv(os.path.join(B, "celdas_mapas.csv.gz"), encoding="utf-8")
    V = {k: g for k, g in leer_ventanas(B).items() if k in set(D["complejo"])}
    tb = os.path.join(B, "tablas", "T_desc_complejo_periodo.csv")
    cord = dict(pd.read_csv(tb, encoding="utf-8-sig")[["complejo", "cordillera"]].drop_duplicates().values) if os.path.exists(tb) else {}
    if a.solo in (None, "area"):
        print("mapa del área de estudio ..."); fig_area(V, cord, salida)
    if a.solo in (None, "recurrencia"):
        print("mapa de recurrencia (dos periodos) ..."); fig_recurrencia(D, V, salida)
    if a.solo in (None, "detalle"):
        print("mapa de detalle ..."); fig_detalle(D, V, a.detalle, salida)
    print("Listo ->", salida)


if __name__ == "__main__":
    main()
