# =====================================================================================================
# modelo_inla.R   (ETAPA 8, M3: modelo binomial con efecto espacial BYM2, INLA)
#
# ESTADO: NO PROBADO CON INLA (el entorno donde se escribió no puede instalar INLA). La construcción del grafo y los resúmenes sí se
# probaron con datos sintéticos. Corre PRIMERO el piloto con un solo complejo (piloto_inla) y envía la salida antes de la corrida completa.
#
# Modelo (cada periodo por separado, igual que M1 y M2):
#   quemas_i ~ Binomial(T, p_i);   logit(p_i) = b0 + X_i b + u_complejo(i) + s_i
#   s_i = efecto espacial BYM2 (Riebler et al. 2016): sd * ( sqrt(phi) * estructurado_escalado + sqrt(1 - phi) * independiente )
#   u_complejo = intercepto aleatorio iid (solo si se ajustan varios complejos)
# Grafo: celdas vecinas por distancia <= 1,5 celdas (reina) DENTRO de cada complejo; los complejos son componentes desconectados, por eso
# scale.model = TRUE y adjust.for.con.comp = TRUE (Freni-Sterrantino et al. 2018). Priors PC (Simpson et al. 2017) con los valores de Riebler 2016:
# P(phi < 0,5) = 2/3 y P(sd > 1) = 0,01.
#
# Uso:
#   source(".../preparar_final.R"); source(".../modelo_final.R"); source(".../modelo_inla.R")
#   r  <- crear_r_final()
#   pi1 <- piloto_inla(r, complejo = "Chingaza", periodo = "2000-2011")      # prueba de tiempo y de funcionamiento
#   m3  <- ajustar_bym2(r, periodo = "2000-2011", aleatorias = c("d_mosaico", "elev_media", "pend_media"))   # periodo completo, con pendientes aleatorias por complejo
#   resumen_bym2(m3, r)
# Requiere: INLA (install.packages("INLA", repos = c(getOption("repos"), INLA = "https://inla.r-inla-download.org/R/stable"), dep = TRUE)), spdep, Matrix
# =====================================================================================================
stopifnot("Instala spdep y Matrix" = requireNamespace("spdep", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE))
if (!exists("COVARIABLES")) stop("Carga primero modelo_final.R")

# Matriz de adyacencia dispersa: reina por distancia dentro de cada complejo (filas en el orden de s)
grafo_celdas <- function(s, factor = 1.5) {
  s$complejo <- droplevels(factor(s$complejo)); N <- nrow(s); I <- integer(0); J <- integer(0)
  for (cc in levels(s$complejo)) {
    ix <- which(s$complejo == cc); if (length(ix) < 2) next
    xy <- cbind(s$x[ix], s$y[ix])
    cs <- median(unlist(spdep::nbdists(suppressWarnings(spdep::knn2nb(spdep::knearneigh(xy, k = 1))), xy)))
    nb <- suppressWarnings(spdep::dnearneigh(xy, 0, factor * cs))
    for (a in seq_along(nb)) { v <- nb[[a]]; v <- v[v > 0]; if (length(v)) { I <- c(I, rep(ix[a], length(v))); J <- c(J, ix[v]) } }
  }
  A <- Matrix::sparseMatrix(i = I, j = J, x = 1, dims = c(N, N)); A <- ((A + Matrix::t(A)) > 0) * 1
  Matrix::diag(A) <- 0; methods::as(A, "generalMatrix")
}

ajustar_bym2 <- function(r, periodo, complejos = NULL, covs = COVARIABLES, hilos = NULL, verbose = TRUE, guardar = NULL, aleatorias = NULL) {
  stopifnot("Instala INLA (ver cabecera)" = requireNamespace("INLA", quietly = TRUE))
  d <- r$d; d$periodo <- as.character(d$periodo); s <- d[d$periodo == periodo, ]
  if (!is.null(complejos)) s <- s[as.character(s$complejo) %in% complejos, ]
  s$complejo <- droplevels(factor(s$complejo)); s <- s[order(s$complejo), ]; s$id <- seq_len(nrow(s)); s$comp_id <- as.integer(s$complejo)
  A <- grafo_celdas(s); g <- INLA::inla.read.graph(A)
  cat(sprintf("[%s] %d celdas, %d complejos, %d aristas (media %.1f vecinos)\n", periodo, nrow(s), nlevels(s$complejo), sum(A) / 2, sum(A) / nrow(s))); flush.console()
  efectos <- paste0("f(id, model = 'bym2', graph = g, scale.model = TRUE, constr = TRUE, adjust.for.con.comp = TRUE, ",
                    "hyper = list(phi = list(prior = 'pc', param = c(0.5, 2/3)), prec = list(prior = 'pc.prec', param = c(1, 0.01))))")
  if (nlevels(s$complejo) > 1) efectos <- paste(efectos, "+ f(comp_id, model = 'iid', hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))")
  if (!is.null(aleatorias) && nlevels(s$complejo) > 1) {          # pendientes aleatorias por complejo (efectos iid independientes, un índice propio por término)
    for (v in aleatorias) { s[[paste0("cs_", v)]] <- s$comp_id
      efectos <- paste0(efectos, " + f(cs_", v, ", ", .zc(v), ", model = 'iid', hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01))))") }
  }
  fm <- as.formula(paste("quemas ~", paste(.zc(covs), collapse = " + "), "+", efectos))
  t0 <- Sys.time()
  m <- INLA::inla(fm, family = "binomial", Ntrials = s$Tper, data = s, num.threads = hilos,
                  control.compute = list(waic = TRUE, cpo = TRUE, config = FALSE), control.predictor = list(compute = TRUE, link = 1), verbose = verbose)
  cat(sprintf("   INLA listo en %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins")))); flush.console()
  if (!is.null(guardar)) {                      # resumen ligero (el objeto completo de INLA pesa cientos de MB)
    saveRDS(list(summary.fixed = m$summary.fixed, summary.hyperpar = m$summary.hyperpar, waic = m$waic, cpo = m$cpo$cpo, cpo_failure = m$cpo$failure,
                 fitted = m$summary.fitted.values$mean, datos = s[, c("complejo", "x", "y", "quemas", "Tper", "id")], periodo = periodo, covs = covs), guardar)
    cat("   Resumen guardado en", guardar, "\n")
  }
  invisible(list(m = m, datos = s, periodo = periodo, covs = covs))
}

piloto_inla <- function(r, complejo = "Chingaza", periodo = "2000-2011", ...) {
  f <- ajustar_bym2(r, periodo, complejos = complejo, verbose = FALSE, ...)
  cat("\nEfectos fijos (OR por 1 DE):\n"); print(round(cbind(OR = exp(f$m$summary.fixed$mean), inf = exp(f$m$summary.fixed$`0.025quant`),
        sup = exp(f$m$summary.fixed$`0.975quant`)), 3) |> `rownames<-`(rownames(f$m$summary.fixed)))
  cat("\nHiperparámetros:\n"); print(round(f$m$summary.hyperpar[, c("mean", "0.025quant", "0.975quant")], 3))
  cat(sprintf("\nWAIC = %.1f | p.eff = %.1f\n", f$m$waic$waic, f$m$waic$p.eff))
  invisible(f)
}

# Resumen: OR con IC 95% creíble, hiperparámetros (sd espacial, phi, sd de complejo), WAIC y el CPO fallido
resumen_bym2 <- function(f, r) {
  m <- f$m; fx <- m$summary.fixed; v <- sub("_z$", "", rownames(fx))
  tb <- data.frame(periodo = f$periodo, modelo = "M3", variable = v, beta = fx$mean, OR = exp(fx$mean), OR_inf = exp(fx$`0.025quant`), OR_sup = exp(fx$`0.975quant`), row.names = NULL)
  tb <- tb[tb$variable != "(Intercept)", ]
  hp <- m$summary.hyperpar; hp$parametro <- rownames(hp)
  write.csv(tb, file.path(.tablas_dir(r), paste0("T_coeficientes_M3_", f$periodo, ".csv")), row.names = FALSE)
  write.csv(hp, file.path(.tablas_dir(r), paste0("T_hiperparametros_M3_", f$periodo, ".csv")), row.names = FALSE)
  cat("\nM3 (BYM2): razón de momios por 1 DE con IC 95% creíble\n"); print(format(tb[, c("variable", "OR", "OR_inf", "OR_sup")], digits = 3), row.names = FALSE)
  pa <- grep("^Precision for cs_", rownames(hp), value = TRUE)
  if (length(pa)) {                                              # desviación típica de la pendiente entre complejos (media posterior de 1/sqrt(precisión))
    sdp <- sapply(pa, function(h) tryCatch(INLA::inla.emarginal(function(x) 1 / sqrt(x), m$marginals.hyperpar[[h]]), error = function(e) NA_real_))
    names(sdp) <- sub("^Precision for cs_", "", pa); tp <- data.frame(variable = sub("_z$", "", names(sdp)), sd_entre_complejos_logit = unname(sdp), row.names = NULL)
    b <- setNames(fx$mean, v); tp$OR_medio <- exp(b[tp$variable]); tp$rango95_inf <- exp(b[tp$variable] - 1.96 * tp$sd_entre_complejos_logit); tp$rango95_sup <- exp(b[tp$variable] + 1.96 * tp$sd_entre_complejos_logit)
    write.csv(tp, file.path(.tablas_dir(r), paste0("T_heterogeneidad_M3_", f$periodo, ".csv")), row.names = FALSE)
    cat("\nVariación del efecto ENTRE complejos (sd en logit y rango en que cae el 95% de los complejos):\n"); print(format(tp, digits = 3), row.names = FALSE)
  }
  cat("\nHiperparámetros (precisión = 1/sd^2; phi = peso de la parte espacial):\n"); print(format(hp[, c("parametro", "mean", "0.025quant", "0.975quant")], digits = 3), row.names = FALSE)
  cat(sprintf("\nWAIC = %.1f | CPO fallidos (fiabilidad > 0): %d\n", m$waic$waic, sum(m$cpo$failure > 0, na.rm = TRUE)))
  invisible(list(coef = tb, hiper = hp))
}

# ---- BYM2 complejo por complejo + meta-análisis de efectos aleatorios -----------------------------------------------------------
# Cada complejo elegible (>= min_celdas celdas y >= min_quemadas celdas con quema en el periodo) se ajusta por separado con su propio efecto
# espacial BYM2 y sus propios coeficientes. Después meta_complejos() combina los coeficientes (DerSimonian-Laird) por variable: efecto medio,
# variación REAL entre complejos (tau, I2) e intervalo de predicción para un complejo nuevo. Más rápido y robusto que un solo modelo con pendientes
# aleatorias, y se guarda tras cada complejo (se puede interrumpir).
bym2_por_complejo <- function(r, periodo, min_quemadas = 20, min_celdas = 30, covs = COVARIABLES, hilos = NULL, guardar = NULL) {
  d <- r$d; d$periodo <- as.character(d$periodo); s <- d[d$periodo == periodo, ]; s$complejo <- droplevels(factor(s$complejo))
  ok <- vapply(split(s, s$complejo), function(x) nrow(x) >= min_celdas && sum(x$quemas > 0) >= min_quemadas, logical(1))
  comps <- names(ok)[ok]; filas <- list(); hip <- list(); t0 <- Sys.time()
  cat(sprintf("[%s] %d complejos elegibles (>= %d celdas y >= %d con quema)\n", periodo, length(comps), min_celdas, min_quemadas)); flush.console()
  for (i in seq_along(comps)) {
    f <- tryCatch(ajustar_bym2(r, periodo, complejos = comps[i], covs = covs, hilos = hilos, verbose = FALSE),
                  error = function(e) { cat("   *** ERROR en", comps[i], ":", conditionMessage(e), "\n"); NULL })
    if (is.null(f)) next
    fx <- f$m$summary.fixed; v <- rownames(fx); hp <- f$m$summary.hyperpar
    filas[[length(filas) + 1]] <- data.frame(periodo = periodo, complejo = comps[i], variable = sub("_z$", "", v), beta = fx$mean, sd = fx$sd,
                                             celdas = nrow(f$datos), celdas_con_quema = sum(f$datos$quemas > 0), row.names = NULL)
    hip[[length(hip) + 1]] <- data.frame(periodo = periodo, complejo = comps[i], parametro = rownames(hp), media = hp$mean, row.names = NULL)
    cat(sprintf("   [%d/%d] %s listo (%.1f min en total)\n", i, length(comps), comps[i], as.numeric(difftime(Sys.time(), t0, units = "mins")))); flush.console()
    if (!is.null(guardar)) saveRDS(list(coef = do.call(rbind, filas), hiper = do.call(rbind, hip)), guardar)
  }
  tb <- do.call(rbind, filas); tb <- tb[tb$variable != "(Intercept)", ]
  write.csv(tb, file.path(.tablas_dir(r), paste0("T_M3_por_complejo_", periodo, ".csv")), row.names = FALSE)
  write.csv(do.call(rbind, hip), file.path(.tablas_dir(r), paste0("T_M3_hiperparametros_por_complejo_", periodo, ".csv")), row.names = FALSE)
  invisible(tb)
}

meta_complejos <- function(tb, r = NULL, figura = TRUE) {
  tb <- tb[tb$variable != "(Intercept)" & is.finite(tb$sd) & tb$sd > 0, ]; per <- tb$periodo[1]; res <- list()
  for (v in unique(tb$variable)) {
    s <- tb[tb$variable == v, ]; k <- nrow(s); w <- 1 / s$sd^2
    mu_fe <- sum(w * s$beta) / sum(w); Q <- sum(w * (s$beta - mu_fe)^2); C <- sum(w) - sum(w^2) / sum(w)
    tau2 <- max(0, (Q - (k - 1)) / C); wr <- 1 / (s$sd^2 + tau2); mu <- sum(wr * s$beta) / sum(wr); se <- sqrt(1 / sum(wr))
    I2 <- if (Q > 0) max(0, (Q - (k - 1)) / Q) * 100 else 0
    pi_ <- if (k > 2) mu + c(-1, 1) * qt(0.975, k - 2) * sqrt(tau2 + se^2) else c(NA, NA)
    res[[v]] <- data.frame(periodo = per, variable = v, complejos = k, OR_medio = exp(mu), IC_inf = exp(mu - 1.96 * se), IC_sup = exp(mu + 1.96 * se),
                           tau = sqrt(tau2), I2_pct = I2, PI_inf = exp(pi_[1]), PI_sup = exp(pi_[2]), complejos_OR_mayor_1 = sum(s$beta > 0), row.names = NULL)
  }
  out <- do.call(rbind, res); rownames(out) <- NULL
  cat(sprintf("\n[%s] Meta-análisis de efectos aleatorios sobre los coeficientes por complejo (OR por 1 DE; PI = intervalo de predicción de un complejo nuevo):\n", per))
  print(format(out, digits = 3), row.names = FALSE)
  if (!is.null(r)) write.csv(out, file.path(.tablas_dir(r), paste0("T_meta_M3_", per, ".csv")), row.names = FALSE)
  if (figura && !is.null(r)) {
    vs <- c("d_mosaico", "elev_media", "pend_media"); vs <- vs[vs %in% tb$variable]
    f <- file.path(.tablas_dir(r), paste0("F_forest_M3_", per, ".png")); n <- length(unique(tb$complejo)); png(f, width = 600 * length(vs) + 400, height = 700 + 34 * n, res = 200)
    op <- par(mfrow = c(1, length(vs)), mar = c(4, 12, 3, 1)); on.exit(par(op), add = TRUE)
    for (v in vs) { s <- tb[tb$variable == v, ]; s <- s[order(s$beta), ]; lo <- exp(s$beta - 1.96 * s$sd); hi <- exp(s$beta + 1.96 * s$sd)
      plot(exp(s$beta), seq_len(nrow(s)), log = "x", pch = 19, yaxt = "n", ylab = "", xlab = "OR por 1 DE (escala log)", xlim = range(c(lo, hi, 1)),
           main = paste0(v, " | ", per), font.main = 1, cex.main = .9); segments(lo, seq_len(nrow(s)), hi, seq_len(nrow(s)))
      axis(2, seq_len(nrow(s)), s$complejo, las = 1, cex.axis = .55); abline(v = 1, lty = 2); abline(v = out$OR_medio[out$variable == v], col = "#B2182B", lwd = 2) }
    dev.off(); cat("Figura:", f, "(línea roja = efecto medio del meta-análisis)\n")
  }
  invisible(out)
}
