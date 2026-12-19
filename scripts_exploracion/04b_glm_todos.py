# -*- coding: utf-8 -*-
"""
04b_glm_todos.py  -  Diapositivas 210-234 | Libro: cap. 04 (GLM con Python)
Igual que 04_glm_comparacion.py, pero con LOS 33 COMPLEJOS A LA VEZ (un solo modelo por periodo, todas las celdas juntas),
como el cap. 04 del libro, que ajusta un solo modelo con todas las unidades (526 cuencas) de la región.
  Logística/binomial (= M1 por periodo) | Poisson (offset log T) | Binomial negativa | Zero-inflated NB
  AIC, AUC (evento = celda con >=1 año quemado), sobredispersión de Poisson, I de Moran de los residuos de Pearson.
La I de Moran usa vecinos (8 más cercanos) SOLO DENTRO DE CADA COMPLEJO: las celdas de un páramo nunca se vinculan con las de otro.
Uso:  python 04b_glm_todos.py
"""
import warnings
import numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.discrete.count_model import ZeroInflatedNegativeBinomialP
from sklearn.metrics import roc_auc_score
from scipy import sparse
from libpysal import weights
from esda.moran import Moran
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import comun as cm
warnings.filterwarnings("ignore")
TEMA = "04b_glm_todos"
ZC = [v + "_z" for v in cm.PRED]

def w_por_complejo(p, k=8):
    """W de k vecinos más cercanos construida dentro de cada complejo (bloques); estandarizada por filas."""
    bloques, pos = [], []
    for c, idx in p.groupby("complejo").indices.items():
        n = len(idx)
        if n < 3: continue                                   # complejo con casi ninguna celda: sin vecinos
        w = weights.KNN.from_array(p.loc[idx, ["x", "y"]].values, k=min(k, n - 1)); w.transform = "R"
        bloques.append(w.sparse); pos.append(idx)
    orden = np.concatenate(pos); W = sparse.block_diag(bloques, format="csr")
    return weights.WSP(W).to_W(), orden

def correr():
    d = cm.cargar_modelo(); filas, coefs, por_c = [], [], []
    for per in cm.PERIODOS:
        p = d[d["periodo"] == per].reset_index(drop=True)
        X = sm.add_constant(p[ZC]); y = p["quemas"].values; T = p["Tper"].values; ev = (y >= 1).astype(int); off = np.log(T)
        print(f"\n=== 33 complejos juntos | {per} | {len(p)} celdas | {100*(y==0).mean():.1f} % de ceros | media {y.mean():.3f} | varianza {y.var():.3f}")
        mods = {}
        with cm.Cronometro(f"binomial/logística {per}", TEMA):
            m = sm.GLM(np.c_[y, T - y], X, family=sm.families.Binomial()).fit(); mods["Logística (binomial)"] = (m, m.predict(X), m.resid_pearson)
        with cm.Cronometro(f"Poisson {per}", TEMA):
            m = sm.GLM(y, X, family=sm.families.Poisson(), offset=off).fit(); mods["Poisson"] = (m, m.predict(X, offset=off) / T, m.resid_pearson)
        with cm.Cronometro(f"binomial negativa {per}", TEMA):
            m = sm.NegativeBinomial(y, X, offset=off).fit(disp=0, maxiter=200); mu = m.predict(X, offset=off); alpha = float(m.params["alpha"])
            mods["Binomial negativa"] = (m, mu / T, (y - mu) / np.sqrt(mu + alpha * mu ** 2))
        with cm.Cronometro(f"zero-inflated NB {per}", TEMA):
            try:
                nb = mods["Binomial negativa"][0]; arranque = np.r_[-3.0, nb.params.values]
                m = ZeroInflatedNegativeBinomialP(y, X, exog_infl=np.ones((len(y), 1)), offset=off, p=2).fit(start_params=arranque, disp=0, maxiter=500, method="bfgs")
                mu = m.predict(X, exog_infl=np.ones((len(y), 1)), offset=off); mods["Zero-inflated NB"] = (m, mu / T, (y - mu) / np.sqrt(np.maximum(mu, 1e-9)))
                print(f"   ZINB: convergió = {m.mle_retvals.get('converged')} | constante de inflación = {m.params['inflate_const']:.2f}")
            except Exception as e: print("   ZINB no convergió:", e)
        pois = mods["Poisson"][0]; disp = float(pois.pearson_chi2 / pois.df_resid)
        with cm.Cronometro(f"W por complejo {per}", TEMA): W, orden = w_por_complejo(p)
        for nom, (m, score, rp) in mods.items():
            with cm.Cronometro(f"Moran residuos {nom} {per}", TEMA):
                mo = Moran(np.asarray(rp)[orden], W, permutations=99)
            npar = len(m.params)
            filas.append(dict(complejo="TODOS (33)", periodo=per, modelo=nom, n_celdas=len(p), n_parametros=npar, logLik=float(m.llf), AIC=float(m.aic) if hasattr(m, "aic") else -2 * m.llf + 2 * npar,
                              AUC_evento_ge1=float(roc_auc_score(ev, score)), Moran_I_residuos=float(mo.I), Moran_p=float(mo.p_sim), sobredispersion_Poisson_chi2_gl=disp))
            if nom == "Logística (binomial)":
                b = m.params; ci = m.conf_int()
                for v in b.index: coefs.append(dict(periodo=per, variable=v.replace("_z", ""), beta=b[v], OR=np.exp(b[v]), OR_inf=np.exp(ci.loc[v, 0]), OR_sup=np.exp(ci.loc[v, 1]), p=float(m.pvalues[v])))
                # resumen por complejo del modelo logístico conjunto: celdas, % con >=1 año quemado, probabilidad media observada y ajustada
                tmp = p.assign(ajustada=score, ev=ev)
                por_c.append(tmp.groupby("complejo").agg(celdas=("ev", "size"), pct_ge1=("ev", lambda s: 100 * s.mean()), prob_obs=("rec", "mean"), prob_ajustada=("ajustada", "mean")).reset_index().assign(periodo=per))
        print(pd.DataFrame(filas)[lambda x: x.periodo == per][["modelo", "AIC", "AUC_evento_ge1", "Moran_I_residuos"]].round(3).to_string(index=False)); print(f"   sobredispersión de Poisson (chi2 Pearson / gl) = {disp:.2f}")
        f, ax = plt.subplots(figsize=(7, 4.5)); ks = np.arange(0, int(max(T)) + 1); obs = np.array([(y == k).mean() for k in ks]); ax.bar(ks - .2, obs, .4, label="observado")
        from scipy.stats import poisson; mu_p = pois.predict(X, offset=off); ax.bar(ks + .2, [poisson.pmf(k, mu_p).mean() for k in ks], .4, label="Poisson ajustado"); ax.set_yscale("log")
        ax.set_xlabel("años quemados en el periodo"); ax.set_ylabel("proporción de celdas"); ax.set_title(f"Ceros y conteos: observado vs Poisson | 33 complejos juntos {per}"); ax.legend()
        cm.guardar_fig(f, TEMA, f"ceros_todos_{per}.png")
    out = cm.carpeta_salida(TEMA)
    pd.DataFrame(filas).to_csv(f"{out}/comparacion_modelos_todos.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(coefs).to_csv(f"{out}/coeficientes_logistica_todos.csv", index=False, encoding="utf-8-sig")
    pd.concat(por_c).to_csv(f"{out}/resumen_por_complejo_logistica.csv", index=False, encoding="utf-8-sig")

if __name__ == "__main__":
    correr()
