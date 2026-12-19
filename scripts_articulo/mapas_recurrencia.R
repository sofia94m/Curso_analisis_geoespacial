# mapas_recurrencia.R
# Tres figuras del artículo, hechas con las celdas del modelo (r$d, EPSG:9377 en metros) y los polígonos de ventanas/:
#   F_mapa_area_estudio.png              los 33 complejos, coloreados por cordillera y numerados
#   F_mapa_recurrencia_2periodos.png     recurrencia de cada celda (años quemados) en 2000-2011 y 2012-2022
#   F_mapa_recurrencia_detalle.png       cuatro complejos en detalle, los dos periodos
# Uso (con r ya creado):  D <- "E:/Análisis_geoespacial/1.MODELO_FINAL"; source(file.path(D, "mapas_recurrencia.R"))
#   mapas_recurrencia(r)                                       # las tres
#   mapas_recurrencia(r, detalle = c("Chingaza", "Las Hermosas", "Tamá", "Sotará"))
# El mapa del área de estudio lleva mapa base (Natural Earth: países, mar), cuadrícula de coordenadas geográficas, barra de escala y norte.
# Necesita el paquete rnaturalearth + rnaturalearthdata (install.packages(c("rnaturalearth", "rnaturalearthdata"))); si no están, intenta bajar el GeoJSON de Natural Earth.
# También puedes darle tu propia capa:  mapas_recurrencia(r, base = "ruta/paises.gpkg")  (o un objeto sf con países).
if (!exists("D") || is.function(D)) D <- "E:/Análisis_geoespacial/1.MODELO_FINAL"
CLASES <- c("0 años", "1 año", "2 años", "3-4 años", "5 o más años")
COLS   <- c("grey88", "#FDD49E", "#FC8D59", "#D7301F", "#7F0000")
clase_rec <- function(q) cut(q, c(-Inf, 0, 1, 2, 4, Inf), labels = FALSE)

leer_ventanas <- function(carpeta = D) {
  idx <- read.csv(file.path(carpeta, "ventanas", "indice.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
  g <- lapply(idx$archivo, function(f) sf::st_as_sfc(readLines(file.path(carpeta, "ventanas", f), warn = FALSE, encoding = "UTF-8"), crs = 9377))
  sf::st_sf(complejo = idx$complejo, geometry = do.call(c, g))
}

cargar_base <- function(base = NULL) {
  if (inherits(base, "sf")) return(base)
  if (is.character(base)) return(sf::st_read(base, quiet = TRUE))
  if (requireNamespace("rnaturalearth", quietly = TRUE) && requireNamespace("rnaturalearthdata", quietly = TRUE))
    return(rnaturalearth::ne_countries(scale = 50, returnclass = "sf"))
  url <- "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master/geojson/ne_50m_admin_0_countries.geojson"
  tryCatch(sf::st_read(url, quiet = TRUE), error = function(e) { warning("No pude cargar un mapa base (instala rnaturalearth y rnaturalearthdata); el mapa saldrá sin él."); NULL })
}
etq_grados <- function(x, eje, dec = 0) paste0(formatC(abs(x), format = "f", digits = dec), "°", if (eje == "x") ifelse(x < 0, "O", "E") else ifelse(x < 0, "S", "N"))

# cuadrícula punteada + ejes con coordenadas geográficas en los cuatro bordes (el mapa se dibuja en lon/lat)
cuadricula <- function(xl, yl, paso, dec = 0, cex = 0.7, etiq = TRUE) {
  gx <- seq(ceiling(xl[1] / paso) * paso, xl[2], by = paso); gy <- seq(ceiling(yl[1] / paso) * paso, yl[2], by = paso)
  abline(v = gx, h = gy, col = adjustcolor("grey40", 0.35), lty = 3, lwd = 0.6)
  axis(1, at = gx, labels = if (etiq) etq_grados(gx, "x", dec) else FALSE, cex.axis = cex, mgp = c(2, 0.5, 0), tcl = -0.3)
  axis(2, at = gy, labels = if (etiq) etq_grados(gy, "y", dec) else FALSE, las = 1, cex.axis = cex, mgp = c(2, 0.6, 0), tcl = -0.3)
  axis(3, at = gx, labels = FALSE, tcl = -0.3); axis(4, at = gy, labels = FALSE, tcl = -0.3)
}

# flecha del norte: aguja mitad negra y mitad blanca con la N encima; (x, y) es la base y h la altura
flecha_norte <- function(x, y, h) {
  w <- h * 0.28
  polygon(c(x, x - w, x), c(y + h, y, y + 0.32 * h), col = "black", border = "black", lwd = 1)
  polygon(c(x, x + w, x), c(y + h, y, y + 0.32 * h), col = "white", border = "black", lwd = 1)
  text(x, y + h + 0.28 * h, "N", font = 2, cex = 1)
}

mapa_area_estudio <- function(v, base, archivo, paso = 1) {
  v4 <- sf::st_transform(v, 4326); bb <- sf::st_bbox(v4)
  xl <- c(floor(bb["xmin"]) - 1, ceiling(bb["xmax"]) + 1); yl <- c(floor(bb["ymin"]) - 1, ceiling(bb["ymax"]) + 1)
  ce <- sf::st_coordinates(suppressWarnings(sf::st_centroid(sf::st_geometry(v4))))
  png(archivo, width = 2600, height = 2100, res = 220); layout(matrix(1:2, 1), widths = c(1.7, 1))
  par(mar = c(3.2, 3.8, 2, 0.5)); plot(NA, xlim = xl, ylim = yl, asp = 1, xlab = "", ylab = "", axes = FALSE, main = "Complejos de páramo analizados", font.main = 1)
  rect(xl[1] - 5, yl[1] - 5, xl[2] + 5, yl[2] + 5, col = "#DCE9F4", border = NA)               # mar
  if (!is.null(base)) {
    base <- sf::st_transform(sf::st_make_valid(base), 4326); nm <- names(base)[tolower(names(base)) %in% c("admin", "name")][1]
    esCol <- base[[nm]] == "Colombia"
    plot(sf::st_geometry(base[!esCol, ]), add = TRUE, col = "grey93", border = "grey65", lwd = 0.5)
    plot(sf::st_geometry(base[esCol, ]), add = TRUE, col = "#F6F3EA", border = "grey40", lwd = 0.8)
  }
  abline(v = seq(ceiling(xl[1] / paso) * paso, xl[2], by = paso), h = seq(ceiling(yl[1] / paso) * paso, yl[2], by = paso), col = adjustcolor("grey40", 0.35), lty = 3, lwd = 0.6)
  plot(sf::st_geometry(v4), add = TRUE, col = v4$col, border = "grey25", lwd = 0.5)
  text(ce[, 1], ce[, 2], v4$num, cex = 0.55, font = 2)
  box(); cuadricula(xl, yl, paso, 0, 0.7)
  # barra de escala (200 km a la latitud media) y flecha del norte (arriba a la izquierda)
  lat0 <- mean(yl); dx <- 200 / (111.32 * cos(lat0 * pi / 180)); x0 <- xl[1] + 0.6; y0 <- yl[1] + 0.7
  segments(x0, y0, x0 + dx, y0, lwd = 3); segments(c(x0, x0 + dx), y0 - 0.12, c(x0, x0 + dx), y0 + 0.12, lwd = 1.5); text(x0 + dx / 2, y0 + 0.35, "200 km", cex = 0.7)
  flecha_norte(xl[1] + 0.9, yl[2] - 2.3, 1.3)
  par(mar = c(3.2, 0, 2, 0)); plot.new()
  legend("topleft", legend = sprintf("%d. %s", v$num, v$complejo), bty = "n", cex = 0.66, y.intersp = 1.12, title = "Complejo")
  cc <- c(Oriental = "#8DA0CB", Central = "#66C2A5", Occidental = "#FC8D62")
  legend("bottomleft", legend = names(cc), fill = cc, bty = "n", cex = 0.85, title = "Cordillera"); dev.off()
}

mapas_recurrencia <- function(r, carpeta = D, detalle = c("Cruz Verde - Sumapaz", "Chingaza", "Sierra Nevada del Cocuy", "Nevado del Huila - Moras"),
                              salida = file.path(carpeta, "figuras_modelo_final", "figuras"), base = NULL) {
  dir.create(salida, showWarnings = FALSE, recursive = TRUE)
  d <- r$d; d$complejo <- as.character(d$complejo); d$periodo <- as.character(d$periodo); per <- sort(unique(d$periodo))
  v <- leer_ventanas(carpeta); v <- v[v$complejo %in% unique(d$complejo), ]
  tb <- file.path(carpeta, "tablas", "T_desc_complejo_periodo.csv")
  cord <- if (file.exists(tb)) unique(read.csv(tb, encoding = "UTF-8")[, c("complejo", "cordillera")]) else data.frame(complejo = v$complejo, cordillera = "")
  v$cordillera <- cord$cordillera[match(v$complejo, cord$complejo)]
  cc <- c(Oriental = "#8DA0CB", Central = "#66C2A5", Occidental = "#FC8D62"); v$col <- ifelse(v$cordillera %in% names(cc), cc[v$cordillera], "grey80")
  cs <- { u <- sort(unique(round(d$x))); m <- median(diff(u)); if (is.finite(m) && m > 100 && m < 2000) m else 510 }
  ll <- sf::st_coordinates(sf::st_transform(sf::st_as_sf(d[, c("x", "y")], coords = c("x", "y"), crs = 9377), 4326)); d$lon <- ll[, 1]; d$lat <- ll[, 2]
  v4 <- sf::st_transform(v, 4326)
  xr <- range(d$lon) + c(-0.5, 0.5); yr <- range(d$lat) + c(-0.5, 0.5)
  hx <- cs / 2 / (111320 * cos(mean(d$lat) * pi / 180)); hy <- cs / 2 / 110574          # semilado de una celda en grados

  # ---- 1. área de estudio (con mapa base y coordenadas) ----
  v$num <- seq_len(nrow(v)); ord <- order(sf::st_coordinates(sf::st_centroid(sf::st_geometry(v)))[, 2], decreasing = TRUE); v <- v[ord, ]; v$num <- seq_len(nrow(v))
  mapa_area_estudio(v, cargar_base(base), file.path(salida, "F_mapa_area_estudio.png"))

  # ---- 2. recurrencia, todos los complejos (con coordenadas) ----
  png(file.path(salida, "F_mapa_recurrencia_2periodos.png"), width = 2600, height = 1800, res = 220); layout(matrix(1:2, 1)); par(mar = c(3, 3.6, 2.2, 0.8))
  for (p in per) { z <- d[d$periodo == p, ]; z <- z[order(z$quemas), ]
    plot(NA, xlim = xr, ylim = yr, asp = 1, axes = FALSE, xlab = "", ylab = "", main = sprintf("%s (T = %d años)", p, z$Tper[1]), font.main = 1)
    plot(sf::st_geometry(v4), add = TRUE, border = "grey55", lwd = 0.4)
    points(z$lon, z$lat, pch = 15, cex = 0.22, col = COLS[clase_rec(z$quemas)]); box(); cuadricula(xr, yr, 1, 0, 0.65) }
  legend("bottomright", legend = CLASES, fill = COLS, bty = "o", bg = "white", cex = 0.8, title = "Años con quema"); dev.off()

  # ---- 3. detalle de complejos (con coordenadas) ----
  dt <- detalle[detalle %in% unique(d$complejo)]
  if (length(dt)) {
    png(file.path(salida, "F_mapa_recurrencia_detalle.png"), width = 650 * length(dt) + 250, height = 1600, res = 200)
    layout(matrix(1:(2 * length(dt)), 2, byrow = TRUE)); par(mar = c(2.6, 3.4, 2.2, 0.6))
    for (p in per) for (k in dt) { z <- d[d$complejo == k & d$periodo == p, ]; z <- z[order(z$quemas), ]
      xl <- range(z$lon) + c(-1, 1) * 2 * hx; yl <- range(z$lat) + c(-1, 1) * 2 * hy
      plot(NA, xlim = xl, ylim = yl, asp = 1, axes = FALSE, xlab = "", ylab = "", main = sprintf("%s\n%s", k, p), font.main = 1, cex.main = 0.85)
      rect(z$lon - hx, z$lat - hy, z$lon + hx, z$lat + hy, col = COLS[clase_rec(z$quemas)], border = NA); box()
      pas <- if (diff(xl) > 0.9) 0.25 else 0.1; cuadricula(xl, yl, pas, 2, 0.6)
      if (p == per[1] && k == dt[min(2, length(dt))]) legend("bottomright", legend = CLASES, fill = COLS, bty = "o", bg = "white", cex = 0.7, title = "Años con quema") }
    dev.off() }
  cat("Mapas en:", salida, "\n"); invisible(NULL)
}
if (exists("r")) mapas_recurrencia(r)
