library(Cardinal)
library(ggplot2)
library(viridis)
library(scales)
library(cowplot)
library(dplyr)


# Importar

rutas <- c("C:/Users/Workstation/Desktop/Cardinal_MSI-test/E3_T16993_bas/2026.03.31_E3_T16993_G1_0hrs_bas_2.0/2026.03.31_E3_T16993_G1_0hrs_bas_2.0.imzML",
           "C:/Users/Workstation/Desktop/Cardinal_MSI-test/E3_T16993_bas/2026.03.31_E3_T16993_G1_4hrs_bas_2.0/2026.03.31_E3_T16993_G1_4hrs_bas_2.0.imzML",
           "C:/Users/Workstation/Desktop/Cardinal_MSI-test/E3_T16993_bas/2026.03.31_E3_T16993_G1_8hrs_bas_2.0/2026.03.31_E3_T16993_G1_8hrs_bas_2.0.imzML",
           "C:/Users/Workstation/Desktop/Cardinal_MSI-test/E3_T16993_bas/2026.03.31_E3_T16993_G1_12hrs_bas_2.0/2026.03.31_E3_T16993_G1_12hrs_bas_2.0.imzML",
           "C:/Users/Workstation/Desktop/Cardinal_MSI-test/E3_T16993_bas/2026.03.31_E3_T16993_G1_24hrs_bas_2.0/2026.03.31_E3_T16993_G1_24hrs_bas_2.0.imzML",
           "C:/Users/Workstation/Desktop/Cardinal_MSI-test/E3_T16993_bas/2026.03.31_E3_T16993_G1_48hrs_bas_2.0/2026.03.31_E3_T16993_G1_48hrs_bas_2.0.imzML",
           "C:/Users/Workstation/Desktop/Cardinal_MSI-test/E3_T16993_bas/2026.03.31_E3_T16993_G1_72hrs_bas_2.0/2026.03.31_E3_T16993_G1_72hrs_bas_2.0.imzML")

etiquetas <- c("0 hrs", "4 hrs", "8 hrs", "12 hrs", "24 hrs", "48 hrs", "72 hrs")
# Ajusta las etiquetas según tus condiciones experimentales

mse_lista <- lapply(seq_along(rutas), function(i) {
  message("  Leyendo [", i, "/7]: ", basename(rutas[i]))
  mse <- readMSIData(rutas[i])
  pixelData(mse)$section   <- factor(i)
  pixelData(mse)$condicion <- etiquetas[i]
  mse
}) #si funciona 

## ── FIX: unir de a pares en cascada ───────── ESTO SI FUNCIONO

## Primero verificar que los m/z son idénticos
mz_ref <- round(mz(mse_lista[[1]]), 6)
for (i in seq_along(mse_lista)) {
  mz(mse_lista[[i]]) <- mz_ref
}

## Verificar
ok <- all(sapply(2:7, function(i) identical(mz(mse_lista[[1]]), mz(mse_lista[[i]]))))
message("m/z idénticos en los 7: ", ok)  # debe ser TRUE

## Unir de a pares — evita el bug de do.call con múltiples objetos
message("Uniendo en cascada...")
msi_all <- mse_lista[[1]]
for (i in 2:length(mse_lista)) {
  message("  Uniendo sección ", i, "/", length(mse_lista),
          " (", ncol(mse_lista[[i]]), " pixels)...")
  msi_all <- cbind(msi_all, mse_lista[[i]])
}

message("✓ Unión exitosa: ", nrow(msi_all), " features × ", ncol(msi_all), " pixels")
print(table(pixelData(msi_all)$section))  # verificar pixels por sección
# ya se hizo el cbind

## mzAlign post-cbind: corrige drift residual entre adquisiciones
## tolerance en Da — ajusta según tu instrumento:
##   TOF:      0.1 – 0.3 Da
##   Orbitrap: 0.01 – 0.05 Da
message("Aplicando mzAlign (tolerancia 0.1 Da)...")#AQUI HAY QUE CAMBIAR LA FUNCION POR RECALIBRATE
msi_aligned <- mzAlign(
  msi_all,
  tolerance = 0.1,
  units     = "mz"       
)

## ── 3.BASELINE CORRECTION — Cardinal v3 sintaxis correcta ───────

## La función es reduceBaseline(), NO baselineReduction()
## Métodos disponibles en Cardinal v3:
##   "locmin" → mínimos locales (más agresivo, mejor para DHB)
##   "median" → mediana por bloques (más suave)


## Opción A: locmin (recomendado para MALDI-DHB)
msi_bc <- msi_aligned |>
  reduceBaseline(method = "locmin") |>
  process()

## ── NORMALIZACIÓN TIC — sintaxis correcta v3 ──────────────────
#msi_norm <- msi_bc |>
#  normalize(method = "tic") |>
#  process()

## ── 4. NORMALIZACIÓN TIC ──────────────────────────────────────
message("Normalizando (TIC)...")
msi_norm <- process(
  normalize(msi_bc, method = "tic")
)

message("✓ Preprocesamiento completo: ",
        nrow(msi_norm), " features × ", ncol(msi_norm), " pixels")


##PRE PROCESAMIENTO COMPLETO HASTA AQUI, solo queda graficar 


library(Cardinal)
library(ggplot2)
library(viridis)
library(scales)
library(cowplot)
library(dplyr)


# ============================================================
#  FUNCIÓN PRINCIPAL
# ============================================================
plot_ion_v3 <- function(msi_obj, target_mz, tol_ppm = 10,
                        colormap = "plasma", q_low = 0.01, q_high = 0.99,
                        titulo = NULL,
                        xlim = NULL, ylim = NULL,
                        rotar   = 0,
                        voltear = NULL,
                        mostrar_promedio = FALSE) {  # <-- nuevo
  
  idx       <- which.min(abs(mz(msi_obj) - target_mz))
  mz_real   <- mz(msi_obj)[idx]
  error_ppm <- (mz_real - target_mz) / target_mz * 1e6
  error_da  <- mz_real - target_mz
  
  intensidades <- spectra(msi_obj)[idx, ]
  
  # Intensidad promedio de todos los píxeles de la sección
  int_promedio <- mean(as.numeric(intensidades), na.rm = TRUE)
  
  df <- data.frame(
    x   = coord(msi_obj)$x,
    y   = coord(msi_obj)$y,
    int = as.numeric(intensidades)
  )
  
  # Recentrar coordenadas a (0,0)
  df$x <- df$x - min(df$x)
  df$y <- df$y - min(df$y)
  
  # Voltear ANTES de rotar
  if (!is.null(voltear)) {
    if (voltear == "h") df$x <- max(df$x) - df$x
    if (voltear == "v") df$y <- max(df$y) - df$y
  }
  
  # Rotar (90, 180, 270)
  rotar <- rotar %% 360
  if (rotar == 90) {
    tmp  <- df$x
    df$x <- max(df$y) - df$y
    df$y <- tmp
  } else if (rotar == 180) {
    df$x <- max(df$x) - df$x
    df$y <- max(df$y) - df$y
  } else if (rotar == 270) {
    tmp  <- df$x
    df$x <- df$y
    df$y <- max(tmp) - tmp
  }
  
  # Recentrar de nuevo tras transformación
  df$x <- df$x - min(df$x)
  df$y <- df$y - min(df$y)
  
  # Contrast stretching
  qlims    <- quantile(df$int[df$int > 0], c(q_low, q_high), na.rm = TRUE)
  df$int_c <- pmax(pmin(df$int, qlims[2]), qlims[1])
  rng      <- diff(qlims); if (rng == 0) rng <- 1
  df$int_n <- (df$int_c - qlims[1]) / rng
  
  pal <- switch(colormap,
                "plasma"  = viridis::plasma,
                "viridis" = viridis::viridis,
                "turbo"   = viridis::turbo,
                "magma"   = viridis::magma,
                viridis::plasma
  )
  
  etiqueta <- if (is.null(titulo)) sprintf("m/z %.4f", target_mz) else titulo
  
  # Subtítulo: con o sin promedio según el parámetro
  sub_label <- if (mostrar_promedio) {
    sprintf("ion %.4f m/z\n\u00b1 %.4f Da\nInt. media: %.4f", 
            mz_real, abs(error_da), int_promedio)
  } else {
    sprintf("ion %.4f m/z\n\u00b1 %.4f Da", mz_real, abs(error_da))
  }
  
  x_range <- if (!is.null(xlim)) xlim else range(df$x)
  y_range <- if (!is.null(ylim)) ylim else range(df$y)
  
  px_per_mm <- 1000 / 25
  bar_x0    <- x_range[1] + 6
  bar_x1    <- bar_x0 + px_per_mm
  bar_y     <- y_range[2] + 10
  tick_h    <- 1.5
  
  ggplot(df, aes(x = x, y = y, fill = int_n)) +
    geom_tile(width = 1, height = 1) +
    scale_fill_gradientn(
      colours = pal(256),
      limits  = c(0, 1),
      labels  = scales::percent,   # <-- convierte 0-1 a 0%-100%
      name    = "Int.\n(norm.)"
    ) +
    coord_fixed(xlim = x_range + c(-10, 10),
                ylim = y_range + c(-10, 10)) +
    scale_y_reverse() +
    
    annotate("text",
             x = (bar_x0 + bar_x1) / 2,
             y = bar_y + tick_h + 6,
             label = "1 mm", colour = "white",
             size = 3.5, fontface = "bold", hjust = 0.5) +
    annotate("segment",
             x = bar_x0, xend = bar_x1,
             y = bar_y,  yend = bar_y,
             colour = "white", linewidth = 1.2) +
    annotate("segment",
             x = bar_x0, xend = bar_x0,
             y = bar_y - tick_h, yend = bar_y + tick_h,
             colour = "white", linewidth = 0.8) +
    annotate("segment",
             x = bar_x1, xend = bar_x1,
             y = bar_y - tick_h, yend = bar_y + tick_h,
             colour = "white", linewidth = 0.8) +
    
    labs(title = etiqueta, subtitle = sub_label, x = NULL, y = NULL) +
    theme_void() +
    theme(
      plot.margin      = margin(t = 10, r = 2, b = 2, l = 2),
      plot.title       = element_text(size = 14, face = "bold", hjust = 0.5,
                                      color = "white", margin = margin(b = 2)),
      plot.subtitle    = element_text(size = 10, face = "bold", hjust = 0.5,
                                      color = "white", margin = margin(b = 4)),
      legend.title     = element_text(size = 8, color = "white"),
      legend.text      = element_text(size = 7, color = "white"),
      plot.background  = element_rect(fill = "black", color = NA),
      panel.background = element_rect(fill = "black", color = NA),
      legend.position  = "right"
    )
}

# ============================================================
#  PANEL: tiempos seleccionables + guardado automático
# ============================================================
comparar_secciones <- function(msi_obj, target_mz, tol_ppm = 10,
                               colormap  = "viridis",
                               q_low     = 0.01, q_high = 0.99,
                               tiempos   = c("1","2","3","4","5","6","7"),
                               guardar   = FALSE,
                               carpeta   = ".",
                               prefijo   = "panel",
                               width     = 14, height = 5, dpi = 600,
                               rotaciones = list(),
                               volteos    = list()) {
  
  labels <- c("1" = "0 hrs",  "2" = "4 hrs",  "3" = "8 hrs",
              "4" = "12 hrs", "5" = "24 hrs", "6" = "48 hrs", "7" = "72 hrs")
  
  secciones <- intersect(levels(pixelData(msi_obj)$section), tiempos)
  
  if (length(secciones) == 0)
    stop("Ninguna de las secciones indicadas en 'tiempos' existe en el objeto.")
  
  dims <- lapply(secciones, function(s) {
    sub  <- msi_obj[, pixelData(msi_obj)$section == s]
    x_c  <- coord(sub)$x - min(coord(sub)$x)
    y_c  <- coord(sub)$y - min(coord(sub)$y)
    rot  <- if (!is.null(rotaciones[[s]])) rotaciones[[s]] else 0
    if (rot %% 180 == 90) c(max_x = max(y_c), max_y = max(x_c))
    else                  c(max_x = max(x_c), max_y = max(y_c))
  })
  
  global_xlim <- c(0, max(sapply(dims, `[[`, "max_x")))
  global_ylim <- c(0, max(sapply(dims, `[[`, "max_y")))
  
  plots <- lapply(secciones, function(s) {
    sub  <- msi_obj[, pixelData(msi_obj)$section == s]
    rot  <- if (!is.null(rotaciones[[s]])) rotaciones[[s]] else 0
    volt <- if (!is.null(volteos[[s]]))    volteos[[s]]    else NULL
    plot_ion_v3(sub, target_mz, tol_ppm, colormap,
                q_low    = q_low,  q_high   = q_high,
                titulo   = labels[s],
                xlim     = global_xlim,
                ylim     = global_ylim,
                rotar    = rot,
                voltear  = volt,
                mostrar_promedio = TRUE )   # sin promedio en el panel
  })
  
  panel <- cowplot::plot_grid(plotlist = plots, nrow = 1)
  
  if (guardar) {
    tiempos_str <- paste(gsub(" ", "", labels[secciones]), collapse = "-")
    nombre <- file.path(carpeta,
                        sprintf("%s_mz%.4f_%s.png", prefijo, target_mz, tiempos_str))
    ggplot2::ggsave(nombre, panel, width = width, height = height,
                    dpi = dpi, bg = "black")
    message("Guardado: ", nombre)
  }
  
  panel
}

# ============================================================
#  IMÁGENES INDIVIDUALES: una por sección — CON intensidad promedio
# ============================================================
guardar_secciones <- function(msi_obj, target_mz, tol_ppm = 10,
                              colormap  = "viridis",
                              q_low     = 0.01, q_high = 0.99,
                              tiempos   = c("1","2","3","4","5","6","7"),
                              carpeta   = ".",
                              prefijo   = "ion",
                              width     = 4, height = 8, dpi = 600,
                              rotaciones = list(),
                              volteos    = list()) {
  
  labels <- c("1" = "0hrs",  "2" = "4hrs",  "3" = "8hrs",
              "4" = "12hrs", "5" = "24hrs", "6" = "48hrs", "7" = "72hrs")
  
  secciones <- intersect(levels(pixelData(msi_obj)$section), tiempos)
  
  for (s in secciones) {
    sub  <- msi_obj[, pixelData(msi_obj)$section == s]
    rot  <- if (!is.null(rotaciones[[s]])) rotaciones[[s]] else 0
    volt <- if (!is.null(volteos[[s]]))    volteos[[s]]    else NULL
    p    <- plot_ion_v3(sub, target_mz, tol_ppm, colormap,
                        q_low    = q_low, q_high   = q_high,
                        titulo   = labels[s],
                        rotar    = rot,
                        voltear  = volt,
                        mostrar_promedio = TRUE)   # <-- promedio activado
    
    nombre <- file.path(carpeta,
                        sprintf("%s_mz%.4f_%s.png", prefijo, target_mz, labels[s]))
    ggplot2::ggsave(nombre, p, width = width, height = height,
                    dpi = dpi, bg = "black")
    message("Guardado: ", nombre)
  }
}

# ============================================================
#  USO
# ============================================================

# Ver orientación inicial
panel_tiempo <- comparar_secciones(msi_norm, target_mz = 387)
print(panel_tiempo)

# Definir correcciones de orientación
mis_rotaciones <- list("2" = 90, "5" = 90)
mis_volteos    <- list("3" = "v", "6" = "v", "7" = "v")

# Panel completo
panel <- comparar_secciones(msi_norm, target_mz = 387.1,
                            rotaciones = mis_rotaciones,
                            volteos    = mis_volteos,
                            prefijo    = "E3_T16_G1_bas_",
                            guardar    = TRUE)
print(panel)

# Solo algunos tiempos
panel2 <- comparar_secciones(msi_norm, target_mz = 387,
                             tiempos    = c("1", "3", "5", "7"),
                             rotaciones = mis_rotaciones,
                             volteos    = mis_volteos)
print(panel2)

# Imágenes individuales con intensidad promedio
guardar_secciones(msi_norm, target_mz = 387,
                  rotaciones = mis_rotaciones,
                  volteos    = mis_volteos)



