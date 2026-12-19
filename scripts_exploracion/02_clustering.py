# -*- coding: utf-8 -*-
"""
02_clustering.py  -  Diapositivas 186-209 (Clustering) | Libro: cap. 08 (Cluster espacial)

Reproduce los bloques de código de las diapositivas, sin añadir métodos:
  A) Clustering jerárquico (diap. 196-201): enlaces single/complete/average/ward, correlación cofenética y silhouette para elegir k; dendrograma Ward.
  B) K-means (diap. 202-207): método del codo y silhouette para k = 2..10, ajuste final.
     A y B se aplican a los 33 complejos (marcas = resumen por complejo y periodo: recurrencia media, % de celdas quemadas >=1 y >=2 años,
     elevación, pendiente, distancia al mosaico, fracción natural), estandarizadas con StandardScaler.
  C) Clustering con restricción espacial (diap. 208-209): Ward restringido a vecindad KNN (k=15) frente a Ward sin restricción,
     en las celdas del complejo piloto, con marcas = rec, elevación, pendiente, d_mosaico, frac_natural.
Uso:  python 02_clustering.py   [complejo]
"""
import sys, warnings
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, dendrogram, fcluster, cophenet
from scipy.spatial.distance import pdist
from sklearn.cluster import KMeans, AgglomerativeClustering
from sklearn.metrics import silhouette_score
from sklearn.preprocessing import StandardScaler
from libpysal import weights
import comun as cm
warnings.filterwarnings("ignore")
TEMA = "02_clustering"

def resumen_complejos(d):
    g = d.groupby(["complejo", "periodo"])
    r = g.agg(rec_media=("rec", "mean"), n_celdas=("rec", "size"), elev=("elev_media", "mean"), pend=("pend_media", "mean"),
              d_mosaico=("d_mosaico", "mean"), frac_natural=("frac_natural", "mean")).reset_index()
    r["pct_ge1"] = g["quemas"].apply(lambda v: 100 * (v >= 1).mean()).values
    r["pct_ge2"] = g["quemas"].apply(lambda v: 100 * (v >= 2).mean()).values
    return r

def parte_AB(d):
    r = resumen_complejos(d); marcas = ["rec_media", "pct_ge1", "pct_ge2", "elev", "pend", "d_mosaico", "frac_natural"]
    for per in cm.PERIODOS:
        s = r[r.periodo == per].reset_index(drop=True); X = StandardScaler().fit_transform(s[marcas]); etiqueta = s["complejo"].values
        with cm.Cronometro(f"jerárquico y k-means {per}", TEMA):
            # --- A) jerárquico: diapositiva 201
            metodos = ["single", "complete", "average", "ward"]; coph = [cophenet(linkage(X, method=m), pdist(X))[0] for m in metodos]
            Z = linkage(X, method="ward"); ks = range(2, 9); sil_h = [silhouette_score(X, fcluster(Z, t=k, criterion="maxclust")) for k in ks]
            f, (a1, a2) = plt.subplots(1, 2, figsize=(13, 5)); a1.bar(metodos, coph); a1.set_title("Correlación cofenética"); a2.plot(list(ks), sil_h, "o-"); a2.set_title("Silhouette (Ward)")
            a2.set_xlabel("k"); cm.guardar_fig(f, TEMA, f"jerarquico_evaluacion_{per}.png")
            k_h = list(ks)[int(np.argmax(sil_h))]
            f, ax = plt.subplots(figsize=(9, 9)); dendrogram(Z, labels=etiqueta, orientation="right", color_threshold=Z[-(k_h - 1), 2], ax=ax)
            ax.set_title(f"Dendrograma (Ward) | complejos | {per} | k = {k_h} (máx. silhouette)"); cm.guardar_fig(f, TEMA, f"dendrograma_{per}.png")
            # --- B) k-means: diapositiva 207
            K = range(2, 11); inercia, sil = [], []
            for k in K:
                km = KMeans(n_clusters=k, n_init=10, random_state=42).fit(X); inercia.append(km.inertia_); sil.append(silhouette_score(X, km.labels_))
            f, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.5)); a1.plot(list(K), inercia, "o-"); a1.set_title("Método del codo"); a2.plot(list(K), sil, "o-"); a2.set_title("Silhouette")
            cm.guardar_fig(f, TEMA, f"kmeans_codo_silhouette_{per}.png"); k_km = list(K)[int(np.argmax(sil))]
            km = KMeans(n_clusters=k_km, n_init=10, random_state=42).fit(X)
        s["grupo_kmeans_k4"] = KMeans(n_clusters=4, n_init=10, random_state=42).fit(X).labels_    # solución con 4 grupos, por si k=2 resulta demasiado simple para mostrar
        s["grupo_kmeans"] = km.labels_; s["grupo_ward"] = fcluster(Z, t=k_h, criterion="maxclust")
        s["k_kmeans"] = k_km; s["k_ward"] = k_h; s["silhouette_kmeans"] = max(sil); s["silhouette_ward"] = max(sil_h)
        s.to_csv(f"{cm.carpeta_salida(TEMA)}/grupos_complejos_{per}.csv", index=False, encoding="utf-8-sig")
        print(f"   {per}: k-means k={k_km} (silhouette {max(sil):.3f}) | Ward k={k_h} (silhouette {max(sil_h):.3f}) | cofenética Ward {coph[3]:.3f}")
        print(s.sort_values("grupo_kmeans")[["complejo", "grupo_kmeans", "grupo_ward", "rec_media", "pct_ge1"]].round(3).to_string(index=False))

def parte_C(d, complejo, n_grupos=8):
    for per in cm.PERIODOS:
        p = cm.piloto(d, per, complejo); marcas = ["rec", "elev_media", "pend_media", "d_mosaico", "frac_natural"]; Xm = StandardScaler().fit_transform(p[marcas])
        with cm.Cronometro(f"Ward con y sin restricción KNN15 {per}", TEMA):
            w = weights.KNN(p[["x", "y"]].values, k=15)
            p["sp"] = AgglomerativeClustering(n_clusters=n_grupos, linkage="ward", connectivity=w.sparse).fit_predict(Xm)     # diap. 209
            p["nsp"] = AgglomerativeClustering(n_clusters=n_grupos, linkage="ward").fit_predict(Xm)
        f, axs = plt.subplots(1, 2, figsize=(14, 7))
        for ax, c, t in zip(axs, ["nsp", "sp"], ["Sin restricción espacial", "Con restricción (KNN 15)"]):
            ax.scatter(p["x"], p["y"], c=p[c], cmap="tab10", s=3, marker="s"); ax.set_title(t); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
        f.suptitle(f"Clustering con restricción espacial | {complejo} {per} | {n_grupos} grupos | marcas: {', '.join(marcas)}"); cm.guardar_fig(f, TEMA, f"restriccion_espacial_{cm.seguro(complejo)}_{per}.png")
        res = p.groupby("sp").agg(n=("rec", "size"), rec_media=("rec", "mean"), elev=("elev_media", "mean"), pend=("pend_media", "mean"), d_mosaico=("d_mosaico", "mean")).round(3)
        res.to_csv(f"{cm.carpeta_salida(TEMA)}/perfil_grupos_restringidos_{cm.seguro(complejo)}_{per}.csv", encoding="utf-8-sig"); print(res.to_string())

if __name__ == "__main__":
    complejo = sys.argv[1] if len(sys.argv) > 1 else cm.COMPLEJO_PILOTO
    with cm.Cronometro("lectura de la tabla", TEMA): d = cm.cargar_modelo()
    parte_AB(d); parte_C(d, complejo)
