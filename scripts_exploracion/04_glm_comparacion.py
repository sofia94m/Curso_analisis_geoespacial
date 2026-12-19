# -*- coding: utf-8 -*-
"""
04_glm_comparacion.py  -  Diapositivas 210-234 (Modelos Lineales Generalizados) | Libro: cap. 04 (GLM con Python)

Ajusta, sobre el complejo piloto y por periodo, las familias que se ven en las diapositivas, con las MISMAS 6 covariables estandarizadas del modelo del artículo:
  1) Regresión logística / binomial (diap. 213, 218):  quemas ~ Binomial(T, p), logit(p) = b0 + sum(bk*xk)      <- es M1 del artículo
  2) Regresión de Poisson (diap. 227-231):               log(mu) = log(T) + b0 + sum(bk*xk)   (log T = exposición: años del periodo)
  3) Regresión binomial negativa (diap. 232):             sobredispersión
  4) Zero-inflated binomial negativa (diap. 233-234):     parte logística de ceros "siempre cero" + parte de conteo
Diagnósticos del cap. 04: sobredispersión de Poisson (chi2 de Pearson / gl), AIC, AUC (evento = celda con >=1 año quemado) y la advertencia de independencia
(la I de Moran de los residuos de Pearson, con 8 vecinos más cercanos).
Uso:  python 04_glm_comparacion.py [complejo]
Requiere: statsmodels, scikit-learn, esda, libpysal  (pip install esda)
"""
import sys, warnings
import numpy as np, pandas as pd
import statsmodels.api as sm
from statsmodels.discrete.count_model import ZeroInflatedNegativeBinomialP
from sklearn.metrics import roc_auc_score
from libpysal import weights
from esda.moran import Moran
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import comun as cm
warnings.filterwarnings("ignore")
TEMA = "04_glm_comparacion"
ZC = [v + "_z" for v in cm.PRED]

def moran_residuos(p, res):
    w = weights.KNN.from_array(p[["x", "y"]].values, k=8); w.transform = "R"; m = Moran(np.asarray(res), w, permutations=199); return float(m.I), float(m.p_sim)

def correr(complejo):
    d = cm.cargar_modelo(); filas, coefs = [], []
    for per in cm.PERIODOS:
        p = cm.piloto(d, per, complejo); X = sm.add_constant(p[ZC]); y = p["quemas"].values; T = p["Tper"].values; ev = (y >= 1).astype(int); off = np.log(T)
        print(f"\n=== {complejo} | {per} | {len(p)} celdas | {100*(y==0).mean():.1f} % de ceros | media {y.mean():.3f} | varianza {y.var():.3f}")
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
                nb = mods["Binomial negativa"][0]; arranque = np.r_[-3.0, nb.params.values]      # valores iniciales: constante de inflación y parámetros de la NB (sin esto el ajuste diverge)
                m = ZeroInflatedNegativeBinomialP(y, X, exog_infl=np.ones((len(y), 1)), offset=off, p=2).fit(start_params=arranque, disp=0, maxiter=500, method="bfgs")
                mu = m.predict(X, exog_infl=np.ones((len(y), 1)), offset=off); mods["Zero-inflated NB"] = (m, mu / T, (y - mu) / np.sqrt(np.maximum(mu, 1e-9)))
                print(f"   ZINB: convergió = {m.mle_retvals.get('converged')} | constante de inflación = {m.params['inflate_const']:.2f} (muy negativa = no hay exceso de ceros más allá de la binomial negativa)")
            except Exception as e: print("   ZINB no convergió:", e)
        pois = mods["Poisson"][0]; disp = float(pois.pearson_chi2 / pois.df_resid)
        for nom, (m, score, rp) in mods.items():
            I, pI = moran_residuos(p, rp); npar = len(m.params)
            filas.append(dict(complejo=complejo, periodo=per, modelo=nom, n_parametros=npar, logLik=float(m.llf), AIC=float(m.aic) if hasattr(m, "aic") else -2 * m.llf + 2 * npar,
                              AUC_evento_ge1=float(roc_auc_score(ev, score)), Moran_I_residuos=I, Moran_p=pI, sobredispersion_Poisson_chi2_gl=disp))
            if nom == "Logística (binomial)":
                b = m.params; ci = m.conf_int()
                for v in b.index: coefs.append(dict(complejo=complejo, periodo=per, variable=v.replace("_z", ""), beta=b[v], OR=np.exp(b[v]), OR_inf=np.exp(ci.loc[v, 0]), OR_sup=np.exp(ci.loc[v, 1])))
        print(pd.DataFrame(filas)[lambda x: x.periodo == per][["modelo", "AIC", "AUC_evento_ge1", "Moran_I_residuos"]].round(3).to_string(index=False)); print(f"   sobredispersión de Poisson (chi2 Pearson / gl) = {disp:.2f}")
        # gráfico: observados vs esperados por valor de y (diagnóstico de ceros, diap. 233-234)
        f, ax = plt.subplots(figsize=(7, 4.5)); ks = np.arange(0, int(max(T)) + 1); obs = np.array([(y == k).mean() for k in ks]); ax.bar(ks - .2, obs, .4, label="observado")
        mu_p = np.exp(pois.predict(X, offset=off, which="linear")) if False else pois.predict(X, offset=off)
        from scipy.stats import poisson; ax.bar(ks + .2, [poisson.pmf(k, mu_p).mean() for k in ks], .4, label="Poisson ajustado"); ax.set_yscale("log"); ax.set_xlabel("años quemados en el periodo"); ax.set_ylabel("proporción de celdas")
        ax.set_title(f"Ceros y conteos: observado vs Poisson | {complejo} {per}"); ax.legend(); cm.guardar_fig(f, TEMA, f"ceros_{cm.seguro(complejo)}_{per}.png")
    out = cm.carpeta_salida(TEMA); pd.DataFrame(filas).to_csv(f"{out}/comparacion_modelos_{cm.seguro(complejo)}.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(coefs).to_csv(f"{out}/coeficientes_logistica_{cm.seguro(complejo)}.csv", index=False, encoding="utf-8-sig")

if __name__ == "__main__":
    correr(sys.argv[1] if len(sys.argv) > 1 else cm.COMPLEJO_PILOTO)
