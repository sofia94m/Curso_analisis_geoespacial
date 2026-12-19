# =====================================================================================================
# 07_car_inla.R   -  Diapositivas 328-345 (CAR: ICAR, Leroux, BYM) | Libro: cap. 11 (CAR) y cap. 12_CARJerarquicos
#
# ESTADO: NO PROBADO (el entorno donde se escribió no tiene R ni INLA). Reutiliza TUS funciones ya probadas (preparar_final.R, modelo_final.R, modelo_inla.R):
# mismos datos, mismo grafo (grafo_celdas) y misma respuesta binomial (quemas de Tper años) que tu M3. Si algo falla, pega el mensaje completo.
#
# Qué hace (complejo piloto, UN periodo cada vez), siguiendo el orden del cap. 11 ("Gaussiano base -> iid -> besag -> bym -> generic1"), pero con TU familia binomial:
#   base   : solo efectos fijos (sin efecto espacial)
#   iid    : f(id, model = "iid")                         efecto aleatorio no estructurado
#   ICAR   : f(id, model = "besag", ...)                  diap. 342   (cap. 11: model = "besag")
#   BYM    : f(id, model = "bym", ...)                    diap. 344   (ICAR + iid)
#   Leroux : f(id, model = "generic1", Cmatrix = I-(D-W)) diap. 343   (cap. 11: "generic1"; rho de Leroux = "Beta for id")
#   BYM2   : tu M3 (ajustar_bym2) como referencia (en el cap. 11 BYM2 solo se menciona; tu modelo va más allá)
# Compara con WAIC, DIC y la I de Moran de los residuos de Pearson (criterios del cap. 11: dWAIC > 5 y dDIC > 10 = diferencia relevante).
#
# Uso (en RStudio, con la ruta de tu carpeta):
#   source("E:/Análisis_geoespacial/1.MODELO_FINAL/preparar_final.R", encoding = "UTF-8")
#   source("E:/Análisis_geoespacial/1.MODELO_FINAL/modelo_final.R",   encoding = "UTF-8")
#   source("E:/Análisis_geoespacial/1.MODELO_FINAL/modelo_inla.R",    encoding = "UTF-8")
#   source("E:/Análisis_geoespacial/1.MODELO_FINAL/07_car_inla.R",    encoding = "UTF-8")
#   r  <- crear_r_final()
#   c1 <- comparar_car(r, complejo = "Cruz Verde - Sumapaz", periodo = "2000-2011")      # anota el tiempo de cada modelo
#   c2 <- comparar_car(r, complejo = "Cruz Verde - Sumapaz", periodo = "2012-2022")
# Para correr solo algunos modelos (por tiempo):  comparar_car(r, ..., modelos = c("base", "iid", "icar"))
# =====================================================================================================
stopifnot(exists("grafo_celdas"), exists("COVARIABLES"), exists("ajustar_bym2"))
SALIDA_CAR <- file.path(CARPETA_FINAL, "salida_curso", "07_car_inla"); dir.create(SALIDA_CAR, showWarnings = FALSE, recursive = TRUE)

# Residuos de Pearson de un modelo binomial: (y - T p) / sqrt(T p (1 - p))
.res_pearson <- function(m, s) {
  p <- pmin(pmax(m$summary.fitted.values$mean[seq_len(nrow(s))], 1e-6), 1 - 1e-6)
  (s$quemas - s$Tper * p) / sqrt(s$Tper * p * (1 - p))
}

comparar_car <- function(r, complejo = "Cruz Verde - Sumapaz", periodo = "2000-2011", covs = COVARIABLES,
                         modelos = c("base", "iid", "icar", "bym", "leroux", "bym2"), nsim_moran = 199, hilos = NULL) {
  stopifnot(requireNamespace("INLA", quietly = TRUE), requireNamespace("spdep", quietly = TRUE))
  d <- r$d; d$periodo <- as.character(d$periodo); s <- d[d$periodo == periodo & as.character(d$complejo) == complejo, ]
  s$complejo <- droplevels(factor(s$complejo)); s <- s[order(s$complejo), ]; s$id <- seq_len(nrow(s))
  A <- grafo_celdas(s); g <- INLA::inla.read.graph(A)
  cat(sprintf("[%s | %s] %d celdas, %d aristas (%.1f vecinos en promedio)\n", complejo, periodo, nrow(s), sum(A) / 2, sum(A) / nrow(s))); flush.console()
  lw <- spdep::mat2listw(as.matrix(A), style = "W", zero.policy = TRUE)
  fijos <- paste(.zc(covs), collapse = " + ")
  # Matriz C de Leroux para generic1: C = I - (D - W)  (cap. 11); lambda_max(C) = 1 porque (D - W) es semidefinida positiva con un valor propio 0
  D <- Matrix::Diagonal(x = Matrix::rowSums(A)); Cmat <- methods::as(Matrix::Diagonal(nrow(A)) - (D - A), "generalMatrix")
  hy_pc <- "hyper = list(prec = list(prior = 'pc.prec', param = c(1, 0.01)))"      # mismo prior PC que tu M3 para la desviación del efecto espacial
  formulas <- list(
    base   = paste("quemas ~", fijos),
    iid    = paste("quemas ~", fijos, "+ f(id, model = 'iid',", hy_pc, ")"),
    icar   = paste("quemas ~", fijos, "+ f(id, model = 'besag', graph = g, scale.model = TRUE, constr = TRUE, adjust.for.con.comp = TRUE,", hy_pc, ")"),
    bym    = paste("quemas ~", fijos, "+ f(id, model = 'bym', graph = g, scale.model = TRUE, constr = TRUE, adjust.for.con.comp = TRUE)"),
    leroux = paste("quemas ~", fijos, "+ f(id, model = 'generic1', Cmatrix = Cmat)"))
  res <- list(); ajustes <- list()
  for (nm in modelos) {
    cat(sprintf("   ajustando %s ... ", nm)); flush.console(); t0 <- Sys.time()
    m <- try({
      if (nm == "bym2") ajustar_bym2(r, periodo, complejos = complejo, covs = covs, hilos = hilos, verbose = FALSE)$m
      else INLA::inla(as.formula(formulas[[nm]]), family = "binomial", Ntrials = s$Tper, data = s, num.threads = hilos,
                      control.compute = list(waic = TRUE, dic = TRUE, cpo = FALSE), control.predictor = list(compute = TRUE, link = 1))
    }, silent = TRUE)
    mins <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
    if (inherits(m, "try-error")) { cat(sprintf("FALLÓ (%.1f min): %s\n", mins, conditionMessage(attr(m, "condition")))); next }
    dic_m <- if (is.null(m$dic$dic)) NA_real_ else m$dic$dic        # tu ajustar_bym2 calcula WAIC y CPO pero no DIC: queda NA
    waic_m <- m$waic$waic; peff_m <- m$waic$p.eff
    rp <- .res_pearson(m, s); mo <- spdep::moran.mc(rp, lw, nsim = nsim_moran, zero.policy = TRUE)
    hp <- m$summary.hyperpar; rho_leroux <- if (nm == "leroux") hp[grep("Beta", rownames(hp)), "mean"][1] else NA
    cat(sprintf("listo en %.1f min | WAIC %.1f | DIC %.1f | Moran residual %.3f\n", mins, waic_m, dic_m, unname(mo$statistic))); flush.console()
    res[[nm]] <- data.frame(complejo = complejo, periodo = periodo, modelo = nm, WAIC = waic_m, p_eff_WAIC = peff_m, DIC = dic_m, Moran_I_residuos = unname(mo$statistic),
                            Moran_p = mo$p.value, rho_Leroux = rho_leroux, minutos = round(mins, 2))
    ajustes[[nm]] <- m
    fx <- m$summary.fixed; fx <- fx[rownames(fx) != "(Intercept)", ]
    write.csv(data.frame(modelo = nm, variable = sub("_z$", "", rownames(fx)), OR = exp(fx$mean), OR_inf = exp(fx$`0.025quant`), OR_sup = exp(fx$`0.975quant`)),
              file.path(SALIDA_CAR, sprintf("OR_%s_%s_%s.csv", gsub("[^A-Za-z0-9]+", "_", complejo), periodo, nm)), row.names = FALSE)
  }
  tb <- do.call(rbind, res); rownames(tb) <- NULL
  if (!is.null(tb) && "base" %in% tb$modelo) { tb$dWAIC_vs_base <- tb$WAIC - tb$WAIC[tb$modelo == "base"]; tb$dDIC_vs_base <- tb$DIC - tb$DIC[tb$modelo == "base"] }
  write.csv(tb, file.path(SALIDA_CAR, sprintf("comparacion_CAR_%s_%s.csv", gsub("[^A-Za-z0-9]+", "_", complejo), periodo)), row.names = FALSE)
  cat("\nComparación (libro: dWAIC > 5 y dDIC > 10 = diferencia relevante; negativo = mejor que el modelo base):\n"); print(tb, digits = 4, row.names = FALSE)
  invisible(list(tabla = tb, ajustes = ajustes, datos = s))
}
