# =====================================================================================================
# modelo_final.R   (ETAPA 8, Objetivos 1 y 3: cómo varía la recurrencia con la distancia al mosaico, la elevación y la pendiente)
#
# Respuesta: años quemados de T por celda de ~510 m (T = 12 en 2000-2011, T = 11 en 2012-2022).  Se ajusta un modelo POR PERIODO.
# Covariables (estandarizadas con TODAS las filas, así los coeficientes de los dos periodos son comparables, por 1 desviación estándar):
#   d_mosaico  (distancia al mosaico agropecuario, al inicio de cada periodo)  <- la "frontera" del objetivo 3
#   elev_media, pend_media             (objetivo 3)
#   norte_media, este_media            (orientación; control topográfico)
#   frac_natural                       (cobertura natural al inicio del periodo; control)
# Sin clima, sin tendencia, sin anomalías.
#
# Modelos (cada uno añade solo lo que el anterior no resuelve):
#   M1  GLM binomial:            cbind(quemas, T - quemas) ~ covariables
#   M2  GLMM binomial:           M1 + intercepto aleatorio de complejo   (las diferencias entre complejos no son efectos de las covariables)
#   M3  M2 + efecto espacial BYM2 (en modelo_inla.R): absorbe la autocorrelación que M2 deja en los residuos.
# Diagnóstico: sobredispersión (chi2 de Pearson / gl) y Moran de los residuos de Pearson por complejo y periodo.
#
# Uso:
#   source("E:/Análisis_geoespacial/1.MODELO_FINAL/preparar_final.R", encoding = "UTF-8")
#   source("E:/Análisis_geoespacial/1.MODELO_FINAL/modelo_final.R",   encoding = "UTF-8")
#   r  <- crear_r_final()
#   m  <- ajustar_modelos(r)          # M1 y M2 por periodo; minutos
#   tabla_coeficientes(m, r)          # razones de momios con IC 95% -> tablas/T_coeficientes.csv
#   dg <- diagnostico_modelos(m, r)   # sobredispersión y Moran de residuos
# Requiere: glmmTMB, spdep
# =====================================================================================================
stopifnot("Instala glmmTMB y spdep" = requireNamespace("glmmTMB", quietly = TRUE) && requireNamespace("spdep", quietly = TRUE))

COVARIABLES <- c("d_mosaico", "elev_media", "pend_media", "norte_media", "este_media", "frac_natural")
.zc <- function(v) paste0(v, "_z")

.tablas_dir <- function(r) { f <- file.path(dirname(r$out_dir), "tablas"); dir.create(f, showWarnings = FALSE, recursive = TRUE); f }

.formula_fija <- function(covs = COVARIABLES) paste("cbind(quemas, fallos) ~", paste(.zc(covs), collapse = " + "))

# ---- ajuste ----------------------------------------------------------------------------------------------------------
ajustar_modelos <- function(r, covs = COVARIABLES, periodos = NULL) {
  d <- r$d; d$periodo <- as.character(d$periodo); d$complejo <- droplevels(factor(d$complejo))
  falt <- setdiff(.zc(covs), names(d)); if (length(falt)) stop("Faltan columnas estandarizadas: ", paste(falt, collapse = ", "))
  if (is.null(periodos)) periodos <- sort(unique(d$periodo))
  out <- list(); t0 <- Sys.time()
  for (p in periodos) {
    s <- d[d$periodo == p, ]; s$complejo <- droplevels(s$complejo)
    f1 <- as.formula(.formula_fija(covs)); f2 <- update(f1, . ~ . + (1 | complejo))
    cat(sprintf("[%s] %d celdas, %d complejos\n", p, nrow(s), nlevels(s$complejo))); flush.console()
    m1 <- glm(f1, data = s, family = binomial)
    cat(sprintf("   M1 GLM listo (%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))); flush.console()
    m2 <- glmmTMB::glmmTMB(f2, data = s, family = binomial)
    cat(sprintf("   M2 GLMM listo (%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))); flush.console()
    out[[p]] <- list(datos = s, M1 = m1, M2 = m2)
  }
  invisible(out)
}

# ---- coeficientes: razón de momios por 1 DE, IC 95% de Wald; M1 y M2 lado a lado ------------------------------------------
tabla_coeficientes <- function(m, r, covs = COVARIABLES) {
  filas <- list()
  for (p in names(m)) for (md in c("M1", "M2")) {
    if (md == "M1") { cf <- summary(m[[p]]$M1)$coefficients; est <- cf[, 1]; ee <- cf[, 2] }
    else { cf <- summary(m[[p]]$M2)$coefficients$cond; est <- cf[, 1]; ee <- cf[, 2] }
    for (v in .zc(covs)) filas[[length(filas) + 1]] <- data.frame(periodo = p, modelo = md, variable = sub("_z$", "", v), beta = est[[v]], ee = ee[[v]],
        OR = exp(est[[v]]), OR_inf = exp(est[[v]] - 1.96 * ee[[v]]), OR_sup = exp(est[[v]] + 1.96 * ee[[v]]), row.names = NULL)
  }
  tb <- do.call(rbind, filas)
  write.csv(tb, file.path(.tablas_dir(r), "T_coeficientes.csv"), row.names = FALSE)
  w <- reshape(tb[, c("periodo", "modelo", "variable", "OR")], idvar = c("variable", "modelo"), timevar = "periodo", direction = "wide")
  cat("\nRazón de momios por 1 DE (M2 = con intercepto aleatorio de complejo). Un OR > 1 = más años quemados:\n"); print(format(w[order(w$modelo, match(w$variable, covs)), ], digits = 3), row.names = FALSE)
  invisible(tb)
}

# ---- diagnóstico ---------------------------------------------------------------------------------------------------------
.lw_knn_f <- function(xy, k) spdep::nb2listw(suppressWarnings(spdep::knn2nb(spdep::knearneigh(xy, k = min(k, nrow(xy) - 1)))), style = "W", zero.policy = TRUE)

diagnostico_modelos <- function(m, r, k = 8, min_quemadas = 20) {
  filas <- list(); sobre <- list()
  for (p in names(m)) {
    s <- m[[p]]$datos
    for (md in c("M1", "M2")) {
      res <- as.numeric(residuals(m[[p]][[md]], type = "pearson"))
      gl <- if (md == "M1") df.residual(m[[p]]$M1) else nrow(s) - length(glmmTMB::fixef(m[[p]]$M2)$cond) - 2
      sobre[[length(sobre) + 1]] <- data.frame(periodo = p, modelo = md, chi2_pearson_por_gl = sum(res^2) / gl, row.names = NULL)
      for (cc in levels(s$complejo)) {
        ix <- which(s$complejo == cc); if (length(ix) < 30 || sum(s$quemas[ix] > 0) < min_quemadas) next
        lw <- .lw_knn_f(cbind(s$x[ix], s$y[ix]), k)
        I <- unname(spdep::moran(res[ix], lw, n = length(ix), S0 = spdep::Szero(lw), zero.policy = TRUE)$I)
        filas[[length(filas) + 1]] <- data.frame(periodo = p, modelo = md, complejo = cc, n = length(ix), I_residuos = I, row.names = NULL)
      }
    }
  }
  mo <- do.call(rbind, filas); so <- do.call(rbind, sobre)
  write.csv(mo, file.path(.tablas_dir(r), "T_moran_residuos_por_complejo.csv"), row.names = FALSE)
  write.csv(so, file.path(.tablas_dir(r), "T_sobredispersion.csv"), row.names = FALSE)
  res <- do.call(rbind, lapply(split(mo, list(mo$periodo, mo$modelo)), function(s) data.frame(periodo = s$periodo[1], modelo = s$modelo[1], complejos = nrow(s),
          I_mediano = median(s$I_residuos), I_max = max(s$I_residuos), pct_I_mayor_0.1 = 100 * mean(s$I_residuos > 0.1), row.names = NULL)))
  cat("\nSobredispersión (chi2 de Pearson / gl; ~1 = binomial adecuado, >1 = sobredispersión):\n"); print(format(so, digits = 3), row.names = FALSE)
  cat("\nMoran de los residuos de Pearson por complejo (8 vecinos). Cercano a 0 = el modelo explica la estructura espacial:\n"); print(format(res, digits = 3), row.names = FALSE)
  cat("\nICC latente de complejo (M2): ")
  for (p in names(m)) { v <- as.numeric(glmmTMB::VarCorr(m[[p]]$M2)$cond$complejo); cat(sprintf("%s = %.2f  ", p, v / (v + pi^2 / 3))) }
  cat("\n"); invisible(list(moran = mo, resumen_moran = res, sobredispersion = so))
}

# ---- Pendientes aleatorias por complejo (M2b): el efecto medio y CUÁNTO VARÍA entre complejos ------------------------------------
# M1 y M2 suponen la misma pendiente en todos los complejos. Aquí la distancia al mosaico, la elevación y la pendiente pueden variar por complejo
# (efectos aleatorios independientes). Devuelve el efecto medio (OR por 1 DE), la desviación típica del efecto entre complejos (en logit) y el rango
# en que cae el 95 % de los complejos: exp(beta ± 1.96 sd). Es la lectura correcta si los efectos difieren entre complejos.
ajustar_pendientes <- function(r, periodo, aleatorias = c("d_mosaico", "elev_media", "pend_media"), covs = COVARIABLES) {
  d <- r$d; d$periodo <- as.character(d$periodo); s <- d[d$periodo == periodo, ]; s$complejo <- droplevels(factor(s$complejo))
  fa <- paste(sapply(aleatorias, function(v) paste0("(0 + ", .zc(v), " | complejo)")), collapse = " + ")
  f <- as.formula(paste(.formula_fija(covs), "+ (1 | complejo) +", fa))
  t0 <- Sys.time(); cat(sprintf("[%s] pendientes aleatorias en: %s ... ", periodo, paste(aleatorias, collapse = ", "))); flush.console()
  m <- glmmTMB::glmmTMB(f, data = s, family = binomial)
  cat(sprintf("listo (%.1f min)\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cf <- summary(m)$coefficients$cond; vc <- glmmTMB::VarCorr(m)$cond
  sd_de <- function(v) { for (k in names(vc)) { M <- vc[[k]]; if (.zc(v) %in% rownames(M)) return(sqrt(M[.zc(v), .zc(v)])) }; NA_real_ }   # cada término (0 + x | complejo) es un elemento
  sds <- sapply(aleatorias, sd_de)
  tb <- do.call(rbind, lapply(.zc(covs), function(v) { b <- cf[v, 1]; e <- cf[v, 2]; v0 <- sub("_z$", "", v); sd <- if (v0 %in% aleatorias) sds[[v0]] else NA_real_
    data.frame(periodo = periodo, variable = v0, OR_medio = exp(b), IC_inf = exp(b - 1.96 * e), IC_sup = exp(b + 1.96 * e),
               sd_entre_complejos_logit = sd, rango95_complejos_inf = if (is.na(sd)) NA else exp(b - 1.96 * sd), rango95_complejos_sup = if (is.na(sd)) NA else exp(b + 1.96 * sd), row.names = NULL) }))
  cat("\nEfecto medio (OR por 1 DE) con IC 95%, y rango en que cae el 95% de los complejos:\n"); print(format(tb, digits = 3), row.names = FALSE)
  write.csv(tb, file.path(.tablas_dir(r), paste0("T_pendientes_aleatorias_", periodo, ".csv")), row.names = FALSE)
  invisible(list(modelo = m, tabla = tb, datos = s))
}

# ---- Efecto por complejo (de ajustar_pendientes): tabla y figura tipo "forest" --------------------------------------------------
# OR de cada complejo = exp(efecto medio + desviación del complejo). Son estimaciones encogidas hacia la media (más estables en complejos pequeños).
efectos_por_complejo <- function(pa, r, aleatorias = c("d_mosaico", "elev_media", "pend_media"), figura = TRUE) {
  m <- pa$modelo; s <- pa$datos; per <- s$periodo[1]; re <- glmmTMB::ranef(m)$cond; fx <- glmmTMB::fixef(m)$cond
  U <- NULL; for (k in names(re)) { dfk <- re[[k]]; U <- if (is.null(U)) dfk else cbind(U, dfk[rownames(U), , drop = FALSE]) }
  tb <- data.frame(complejo = rownames(U), stringsAsFactors = FALSE)
  for (v in aleatorias) tb[[paste0("OR_", v)]] <- exp(fx[[.zc(v)]] + U[[.zc(v)]])
  tb$celdas <- as.integer(table(s$complejo)[tb$complejo]); tb$celdas_con_quema <- as.integer(tapply(s$quemas > 0, s$complejo, sum)[tb$complejo])
  tb <- tb[order(-tb$celdas_con_quema), ]; rownames(tb) <- NULL
  write.csv(tb, file.path(.tablas_dir(r), paste0("T_efectos_por_complejo_", per, ".csv")), row.names = FALSE)
  cat(sprintf("\n[%s] Complejos con efecto > 1 (la variable AUMENTA la recurrencia):\n", per))
  for (v in aleatorias) cat(sprintf("  %-11s %d de %d complejos | mediana del OR = %.2f\n", v, sum(tb[[paste0("OR_", v)]] > 1), nrow(tb), median(tb[[paste0("OR_", v)]])))
  if (figura) {
    f <- file.path(.tablas_dir(r), paste0("F_efectos_por_complejo_", per, ".png")); png(f, width = 2400, height = 1000 + 28 * nrow(tb), res = 200)
    op <- par(mfrow = c(1, length(aleatorias)), mar = c(4, 12, 3, 1)); on.exit(par(op), add = TRUE)
    o <- order(tb$celdas_con_quema)
    for (v in aleatorias) { x <- tb[[paste0("OR_", v)]][o]; plot(x, seq_along(x), log = "x", pch = 19, cex = .5 + 1.2 * sqrt(tb$celdas_con_quema[o] / max(tb$celdas_con_quema)),
        yaxt = "n", ylab = "", xlab = "OR por 1 DE (escala log)", main = paste0(v, " | ", per), font.main = 1, cex.main = .9, xlim = range(c(x, 1)))
      axis(2, seq_along(x), tb$complejo[o], las = 1, cex.axis = .55); abline(v = 1, lty = 2); abline(v = exp(fx[[.zc(v)]]), col = "#B2182B", lwd = 2) }
    dev.off(); cat("Figura:", f, "(tamaño del punto = celdas con quema; línea roja = efecto medio)\n")
  }
  invisible(tb)
}

# ---- ¿Qué forma tiene la relación? lineal vs logarítmica vs spline (M2: intercepto aleatorio de complejo) ----------------------------------
# Compara por AIC (menor = mejor) el término de UNA variable manteniendo las demás lineales; dibuja la curva de la spline frente a la recta.
# Para la distancia al mosaico la versión logarítmica es log(d + 30 m), con 30 m = tamaño del píxel (la distancia puede ser 0).
comparar_formas <- function(r, periodo, var = "d_mosaico", df = 4, covs = COVARIABLES, figura = TRUE) {
  d <- r$d; d$periodo <- as.character(d$periodo); s <- d[d$periodo == periodo, ]; s$complejo <- droplevels(factor(s$complejo))
  otros <- paste(.zc(setdiff(covs, var)), collapse = " + "); zv <- .zc(var); f0 <- function(t) as.formula(paste("cbind(quemas, fallos) ~", otros, "+", t, "+ (1 | complejo)"))
  s$.zlog <- as.numeric(scale(log(s[[var]] + 30)))
  v <- list(lineal = zv, logaritmica = ".zlog", spline = paste0("splines::ns(", zv, ", df = ", df, ")"))
  if (any(s[[var]] < 0, na.rm = TRUE)) v$logaritmica <- NULL
  ms <- lapply(v, function(t) { cat("   ajustando", t, "... "); flush.console(); t0 <- Sys.time(); m <- glmmTMB::glmmTMB(f0(t), data = s, family = binomial); cat(sprintf("%.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))); m })
  tb <- data.frame(periodo = periodo, variable = var, forma = names(ms), AIC = sapply(ms, AIC), row.names = NULL); tb$delta_AIC <- tb$AIC - min(tb$AIC)
  cat(sprintf("\n[%s] %s: AIC por forma funcional (delta = diferencia con la mejor):\n", periodo, var)); print(format(tb, digits = 6), row.names = FALSE)
  write.csv(tb, file.path(.tablas_dir(r), paste0("T_formas_", var, "_", periodo, ".csv")), row.names = FALSE)
  res <- list(tabla = tb, modelos = ms)
  if (figura) dibujar_forma(res, r, periodo, var, df)
  invisible(res)
}

# Dibuja la spline frente a la recta SIN reajustar (sirve con el objeto que devolvió comparar_formas).
# CORRECCIÓN (v2): ambas curvas se centran en el MISMO punto (la media global de la variable, z = 0). En la v1 la recta estaba centrada en otro punto y la
# brecha entre recta y spline salía exagerada. La escala original se recupera de la estandarización global (x = mu + sd * z), no de la submuestra del periodo.
dibujar_forma <- function(cf, r, periodo, var = "d_mosaico", df = 4) {
  d <- r$d; d$periodo <- as.character(d$periodo); s <- d[d$periodo == periodo, ]; zv <- .zc(var); ms <- cf$modelos
  ab <- coef(lm(s[[var]] ~ s[[zv]])); mu <- unname(ab[1]); sdg <- unname(ab[2])
  b <- splines::ns(s[[zv]], df = df); g <- seq(quantile(s[[zv]], .01), quantile(s[[zv]], .99), length.out = 100)
  cs <- glmmTMB::fixef(ms$spline)$cond; ix <- grep("splines::ns", names(cs), fixed = TRUE)
  y <- as.numeric(predict(b, g) %*% cs[ix]) - sum(as.numeric(predict(b, 0)) * cs[ix])      # efecto relativo a z = 0 (distancia media)
  yl <- glmmTMB::fixef(ms$lineal)$cond[[zv]] * g                                          # recta, también relativa a z = 0
  xr <- g * sdg + mu
  f <- file.path(.tablas_dir(r), paste0("F_forma_", var, "_", periodo, ".png")); png(f, width = 1400, height = 1000, res = 200)
  plot(xr, y, type = "l", lwd = 3, col = "#B2182B", ylim = range(c(y, yl)), xlab = paste(var, "(unidades originales)"),
       ylab = "efecto sobre el logit de quemarse (relativo a la media)", main = paste(var, "|", periodo), font.main = 1)
  lines(xr, yl, lty = 2); abline(h = 0, col = "grey80"); abline(v = mu, col = "grey80", lty = 3)
  rug(quantile(s[[var]], seq(.05, .95, .05)), col = "grey40")                             # marcas = percentiles 5, 10, ..., 95 de los datos
  legend("topright", legend = c("spline", "recta"), lwd = c(3, 1), lty = c(1, 2), col = c("#B2182B", "black"), bty = "n"); dev.off()
  cat("Figura:", f, "\n"); invisible(f)
}
