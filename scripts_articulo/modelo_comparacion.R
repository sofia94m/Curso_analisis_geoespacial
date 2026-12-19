# =====================================================================================================
# modelo_comparacion.R   (ETAPA 8, modelo final alineado con el libro del curso: caps. 04, 11 y 12)
#
# ESTADO: la lógica (fórmulas, spline, rejilla de la curva, índices de celdas ocultas) se probó en el entorno de desarrollo con un INLA FALSO
#         (solo para comprobar el cableado); NO se ha probado con INLA real. Corre primero el piloto con un complejo (ver "Uso").
#
# Qué hace: ajusta, con el MISMO motor (INLA) y los mismos datos, los tres modelos del flujo del profesor (cap. 12, "Modelos con dependencia y
# heterogeneidad espacial": base -> + intercepto por cuenca -> + CAR) para que WAIC/DIC sean comparables:
#   M1  binomial, efectos fijos                                   (= GLM del cap. 04; equivale a la logística con años quemados de T)
#   M2  M1 + intercepto iid por complejo                          (= intercepto aleatorio por cuenca del cap. 12)
#   M3  M2 + efecto espacial BYM2 (CAR; Riebler et al. 2016)      (= BYM del cap. 11 con la reparametrización BYM2)
# Y la forma de la distancia al mosaico:
#   forma_d = "lineal"  -> OR por 1 DE (como en M1/M2 de modelo_final.R)
#   forma_d = "spline"  -> ns(d_mosaico, df = 4); no hay un OR único: se entrega la CURVA de efecto (con IC creíble 95 %) respecto a la distancia
#                          media, y el efecto a 250, 500, 1000, 2000 y 4000 m. Motivo: spline mejora el AIC en 175 (2000-2011) y 198 (2012-2022)
#                          frente a la recta, y el log(d + 30) es PEOR que la recta.
# Criterios del libro (cap. 11 y 12): ΔWAIC > 5 y ΔDIC > 10 como diferencia relevante; Moran de los residuos de Pearson tras añadir el CAR;
#   si el modelo complejo no mejora de forma sustancial, se prefiere el simple.
#
# Uso:
#   source(".../preparar_final.R"); source(".../modelo_final.R"); source(".../modelo_inla.R"); source(".../modelo_comparacion.R")
#   r  <- crear_r_final()
#   # 1) piloto (un complejo, minutos):
#   p  <- comparar_M123(r, "2000-2011", forma_d = "spline", complejos = "Chingaza")
#   # 2) corrida completa (M3 con ~110 mil celdas: del orden de 20-30 min por periodo):
#   c1 <- comparar_M123(r, "2000-2011", forma_d = "spline");  c2 <- comparar_M123(r, "2012-2022", forma_d = "spline")
#   # versión lineal (para reportar OR por 1 DE de d_mosaico):  comparar_M123(r, "2000-2011", forma_d = "lineal")
# =====================================================================================================
if (!exists("COVARIABLES")) stop("Carga primero modelo_final.R")
if (!exists("grafo_celdas")) stop("Carga primero modelo_inla.R")

# media y desviación de la estandarización GLOBAL de una variable (x = mu + sd * z), recuperadas de los propios datos
.mu_sd <- function(s, var) { ab <- coef(lm(s[[var]] ~ s[[.zc(var)]])); c(mu = unname(ab[1]), sd = unname(ab[2])) }

# Columnas de la base spline (dns1..dnsK) para poder usarlas como covariables simples y predecir con ellas en cualquier motor
forma_d_columnas <- function(s, forma_d = c("lineal", "spline"), df = 4, var = "d_mosaico") {
  forma_d <- match.arg(forma_d); zv <- .zc(var)
  if (forma_d == "lineal") return(list(s = s, terminos = zv, base = NULL, df = NA_integer_, var = var))
  b <- splines::ns(s[[zv]], df = df); nm <- paste0("dns", seq_len(df))
  for (j in seq_len(df)) s[[nm[j]]] <- as.numeric(b[, j])
  list(s = s, terminos = nm, base = b, df = df, var = var)
}

# Rejilla de distancias para la curva (percentiles 1-99 + distancias de referencia) y combinaciones lineales B = base(z) - base(0)
.rejilla_curva <- function(s, fd, n = 60, extra = c(250, 500, 1000, 2000, 4000)) {
  ms <- .mu_sd(s, fd$var); xr <- quantile(s[[fd$var]], c(.01, .99))
  x <- sort(unique(c(seq(xr[[1]], xr[[2]], length.out = n), extra[extra >= xr[[1]] & extra <= xr[[2]]])))
  z <- (x - ms[["mu"]]) / ms[["sd"]]; b0 <- as.numeric(predict(fd$base, 0))
  list(x = x, z = z, B = sweep(predict(fd$base, z), 2, b0), mu = ms[["mu"]], extra = extra[extra >= xr[[1]] & extra <= xr[[2]]])
}

.efectos_inla <- function(modelo, con_complejo = TRUE, prior_sd = c(1, 0.01)) {
  # prior_sd = c(u, alfa): prior PC sobre las desviaciones típicas, P(sd > u) = alfa. Por defecto c(1, 0.01) (la de las corridas M123 ya hechas);
  # una prior más laxa, p. ej. c(3, 0.01), permite campos espaciales y efectos de complejo mayores (sensibilidad a la prior).
  pp <- sprintf("c(%g, %g)", prior_sd[1], prior_sd[2])
  hp <- sprintf("hyper = list(prec = list(prior = 'pc.prec', param = %s))", pp)
  e <- character(0)
  if (modelo == "M3") e <- c(e, paste0("f(id, model = 'bym2', graph = g, scale.model = TRUE, constr = TRUE, adjust.for.con.comp = TRUE, ",
                                      "hyper = list(phi = list(prior = 'pc', param = c(0.5, 2/3)), prec = list(prior = 'pc.prec', param = ", pp, ")))"))
  if (modelo %in% c("M2", "M3") && con_complejo) e <- c(e, paste0("f(comp_id, model = 'iid', ", hp, ")"))
  e
}

# ---- un ajuste ---------------------------------------------------------------------------------------------------------------
# ocultar: filas (rownames de r$d) cuya respuesta se pone en NA, para validación (INLA las predice con la estructura aprendida de las demás)
ajustar_inla <- function(r, periodo, modelo = c("M3", "M2", "M1"), forma_d = "lineal", df = 4, covs = COVARIABLES, complejos = NULL,
                         ocultar = NULL, hilos = NULL, verbose = FALSE, n_curva = 60, rapido = FALSE, prior_sd = c(1, 0.01)) {
  modelo <- match.arg(modelo); stopifnot("Instala INLA (ver modelo_inla.R)" = requireNamespace("INLA", quietly = TRUE), "d_mosaico debe estar en covs" = "d_mosaico" %in% covs)
  d <- r$d; d$periodo <- as.character(d$periodo); s <- d[d$periodo == periodo, ]
  if (!is.null(complejos)) s <- s[as.character(s$complejo) %in% complejos, ]
  s$.fila <- rownames(s); s$complejo <- droplevels(factor(s$complejo)); s <- s[order(s$complejo), ]
  s$id <- seq_len(nrow(s)); s$comp_id <- as.integer(s$complejo)
  fd <- forma_d_columnas(s, forma_d, df); s <- fd$s
  s$.oculto <- if (is.null(ocultar)) FALSE else s$.fila %in% ocultar
  s$y_obs <- s$quemas; s$y_obs[s$.oculto] <- NA
  fijos <- c(.zc(setdiff(covs, "d_mosaico")), fd$terminos)
  ef <- .efectos_inla(modelo, con_complejo = nlevels(s$complejo) > 1, prior_sd = prior_sd)
  g <- NULL
  if (modelo == "M3") { A <- grafo_celdas(s); g <- INLA::inla.read.graph(A) }
  fm <- as.formula(paste("y_obs ~", paste(c(fijos, ef), collapse = " + ")))
  lc <- NULL; curva <- NULL
  if (forma_d == "spline") {
    curva <- .rejilla_curva(s, fd, n = n_curva)
    lc <- do.call(INLA::inla.make.lincombs, setNames(lapply(seq_len(fd$df), function(j) curva$B[, j]), fd$terminos))
  }
  t0 <- Sys.time()
  m <- INLA::inla(fm, family = "binomial", Ntrials = s$Tper, data = s, lincomb = lc, num.threads = hilos,
                  control.compute = list(waic = TRUE, dic = TRUE, cpo = TRUE, config = FALSE),
                  control.predictor = list(compute = TRUE, link = 1), verbose = verbose,
                  control.inla = if (rapido) list(strategy = "gaussian", int.strategy = "eb") else list())
  cat(sprintf("   %s (%s) listo en %.1f min\n", modelo, forma_d, as.numeric(difftime(Sys.time(), t0, units = "mins")))); flush.console()
  invisible(list(m = m, datos = s, modelo = modelo, periodo = periodo, forma_d = forma_d, df = df, covs = covs, curva = curva, terminos = fd$terminos))
}

# ---- Moran de los residuos de Pearson por complejo (mismo criterio que diagnostico_modelos: 8 vecinos, complejos con >= 20 celdas con quema) ----
residuos_moran <- function(f, k = 8, min_quemadas = 20) {
  s <- f$datos; p <- f$m$summary.fitted.values$mean; p <- pmin(pmax(p, 1e-9), 1 - 1e-9)
  res <- (s$quemas - s$Tper * p) / sqrt(s$Tper * p * (1 - p)); filas <- list()
  for (cc in levels(s$complejo)) {
    ix <- which(s$complejo == cc); if (length(ix) < 30 || sum(s$quemas[ix] > 0) < min_quemadas) next
    lw <- .lw_knn_f(cbind(s$x[ix], s$y[ix]), k)
    filas[[length(filas) + 1]] <- data.frame(complejo = cc, n = length(ix), I_residuos = unname(spdep::moran(res[ix], lw, n = length(ix), S0 = spdep::Szero(lw), zero.policy = TRUE)$I))
  }
  pc <- do.call(rbind, filas); gl <- nrow(s) - f$m$waic$p.eff
  list(por_complejo = pc, I_mediano = median(pc$I_residuos), I_max = max(pc$I_residuos), pct_I_mayor_0.1 = 100 * mean(pc$I_residuos > 0.1), chi2_por_gl = sum(res^2) / gl)
}

.tabla_hiper <- function(f) { hp <- f$m$summary.hyperpar; if (is.null(hp) || nrow(hp) == 0) return(NULL); data.frame(modelo = f$modelo, parametro = rownames(hp), media = hp$mean, inf95 = hp$`0.025quant`, sup95 = hp$`0.975quant`, row.names = NULL) }

# ---- comparación M1 / M2 / M3 en un periodo ----------------------------------------------------------------------------------
comparar_M123 <- function(r, periodo, forma_d = "lineal", df = 4, modelos = c("M1", "M2", "M3"), complejos = NULL, hilos = NULL, covs = COVARIABLES,
                          guardar_rds = TRUE, devolver_ajustes = FALSE, rapido = FALSE, prior_sd = c(1, 0.01)) {
  etiqueta <- paste0(periodo, "_", forma_d, if (rapido) "_rapido" else "", if (!identical(as.numeric(prior_sd), c(1, 0.01))) paste0("_prior", prior_sd[1]) else "", if (!is.null(complejos)) paste0("_", gsub("[^A-Za-z0-9]+", "", paste(complejos, collapse = "")) ) else "")
  cat(sprintf("[%s] forma de d_mosaico: %s\n", periodo, forma_d)); flush.console()
  fits <- list(); comp <- list(); coefs <- list(); hips <- list(); curvas <- list(); moran_pc <- list()
  for (md in modelos) {
    f <- ajustar_inla(r, periodo, md, forma_d, df, covs, complejos, hilos = hilos, rapido = rapido, prior_sd = prior_sd); fits[[md]] <- f; mo <- residuos_moran(f)
    comp[[md]] <- data.frame(periodo = periodo, forma_d = forma_d, modelo = md, WAIC = f$m$waic$waic, p_eff_WAIC = f$m$waic$p.eff, DIC = f$m$dic$dic,
                             I_mediano_residuos = mo$I_mediano, I_max_residuos = mo$I_max, pct_complejos_I_mayor_0.1 = mo$pct_I_mayor_0.1, chi2_por_gl = mo$chi2_por_gl,
                             CPO_fallidos = sum(f$m$cpo$failure > 0, na.rm = TRUE), row.names = NULL)
    moran_pc[[md]] <- cbind(modelo = md, mo$por_complejo)
    fx <- f$m$summary.fixed; v <- rownames(fx); lin <- v != "(Intercept)" & !(v %in% f$terminos[grepl("^dns", f$terminos)])
    coefs[[md]] <- data.frame(periodo = periodo, forma_d = forma_d, modelo = md, variable = sub("_z$", "", v[lin]), OR = exp(fx$mean[lin]),
                              OR_inf = exp(fx$`0.025quant`[lin]), OR_sup = exp(fx$`0.975quant`[lin]), row.names = NULL)
    th <- .tabla_hiper(f); if (!is.null(th)) hips[[md]] <- cbind(periodo = periodo, forma_d = forma_d, th)
    if (!is.null(f$curva)) { lcs <- f$m$summary.lincomb.derived
      curvas[[md]] <- data.frame(periodo = periodo, modelo = md, d_mosaico_m = f$curva$x, efecto_logit = lcs$mean, inf95 = lcs$`0.025quant`, sup95 = lcs$`0.975quant`,
                                 OR = exp(lcs$mean), OR_inf = exp(lcs$`0.025quant`), OR_sup = exp(lcs$`0.975quant`), row.names = NULL) }
    if (guardar_rds) { dir.create(file.path(.tablas_dir(r), "rds"), showWarnings = FALSE)
      saveRDS(list(summary.fixed = f$m$summary.fixed, summary.hyperpar = f$m$summary.hyperpar, waic = f$m$waic, dic = f$m$dic, cpo_failure = f$m$cpo$failure,
                   lincomb = f$m$summary.lincomb.derived, fitted = f$m$summary.fitted.values$mean, curva = f$curva,
                   datos = f$datos[, c(".fila", "complejo", "x", "y", "quemas", "Tper")], periodo = periodo, forma_d = forma_d, modelo = md),
              file.path(.tablas_dir(r), "rds", paste0("M123_", md, "_", etiqueta, ".rds"))) }
  }
  tb <- do.call(rbind, comp); tb$dWAIC_vs_M1 <- if ("M1" %in% tb$modelo) tb$WAIC - tb$WAIC[tb$modelo == "M1"] else NA; tb$dDIC_vs_M1 <- if ("M1" %in% tb$modelo) tb$DIC - tb$DIC[tb$modelo == "M1"] else NA
  td <- .tablas_dir(r); co <- do.call(rbind, coefs); hi <- do.call(rbind, hips); mp <- do.call(rbind, moran_pc)
  write.csv(tb, file.path(td, paste0("T_comparacion_M123_", etiqueta, ".csv")), row.names = FALSE)
  write.csv(co, file.path(td, paste0("T_coef_M123_", etiqueta, ".csv")), row.names = FALSE)
  write.csv(hi, file.path(td, paste0("T_hiper_M123_", etiqueta, ".csv")), row.names = FALSE)
  write.csv(mp, file.path(td, paste0("T_moran_residuos_M123_", etiqueta, ".csv")), row.names = FALSE)
  cat(sprintf("\n[%s] Comparación (libro: ΔWAIC > 5 y ΔDIC > 10 = diferencia relevante; negativo = mejor que M1):\n", periodo)); print(format(tb, digits = 5), row.names = FALSE)
  cat("\nOR por 1 DE de los efectos lineales (IC creíble 95 %):\n"); print(format(co[, c("modelo", "variable", "OR", "OR_inf", "OR_sup")], digits = 3), row.names = FALSE)
  cat("\nHiperparámetros (precisión = 1/sd^2; phi = peso de la parte espacial en BYM2):\n"); print(format(hi[, c("modelo", "parametro", "media", "inf95", "sup95")], digits = 3), row.names = FALSE)
  if (length(curvas)) {
    cu <- do.call(rbind, curvas); write.csv(cu, file.path(td, paste0("T_curva_d_mosaico_M123_", etiqueta, ".csv")), row.names = FALSE)
    ex <- fits[[1]]$curva$extra; sel <- cu[cu$d_mosaico_m %in% ex, ]
    cat(sprintf("\nEfecto de d_mosaico respecto a la distancia media (%.0f m): OR a distancias de referencia (IC creíble 95 %%):\n", fits[[1]]$curva$mu))
    print(format(sel[, c("modelo", "d_mosaico_m", "OR", "OR_inf", "OR_sup")], digits = 3), row.names = FALSE)
    fgr <- file.path(td, paste0("F_curva_d_mosaico_M123_", etiqueta, ".png")); png(fgr, width = 1500, height = 1000, res = 200)
    cols <- c(M1 = "grey40", M2 = "#2166AC", M3 = "#B2182B"); mm <- names(curvas); yl <- range(sapply(curvas, function(z) range(z$inf95, z$sup95)))
    plot(NA, xlim = range(cu$d_mosaico_m), ylim = yl, xlab = "d_mosaico (m)", ylab = "efecto sobre el logit de quemarse (relativo a la distancia media)", main = paste("d_mosaico |", periodo), font.main = 1)
    abline(h = 0, col = "grey85"); for (mdl in mm) { z <- curvas[[mdl]]; polygon(c(z$d_mosaico_m, rev(z$d_mosaico_m)), c(z$inf95, rev(z$sup95)), col = adjustcolor(cols[[mdl]], .15), border = NA); lines(z$d_mosaico_m, z$efecto_logit, col = cols[[mdl]], lwd = 3) }
    legend("topright", legend = mm, col = cols[mm], lwd = 3, bty = "n"); dev.off(); cat("Figura:", fgr, "\n")
  }
  invisible(list(comparacion = tb, coef = co, hiper = hi, curvas = if (length(curvas)) do.call(rbind, curvas), moran = mp, ajustes = if (devolver_ajustes) fits))
}
