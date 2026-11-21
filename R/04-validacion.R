# R/04-validacion.R
# Validacion del pronostico: origen movil, metricas por horizonte, cobertura
# empirica, prueba de Diebold y Mariano y analisis de sensibilidad.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(ggplot2)
  library(tsibble)
  library(fabletools)
  library(fable)
})

MODELOS <- c("sarima", "holt_winters", "naive_estacional")


origenes_validacion <- function(n, n_inicio = 115, h_max = 3) {
  if (n_inicio + h_max > n) {
    stop("No hay datos suficientes: n_inicio + h_max supera el largo de la serie.")
  }
  seq(n_inicio, n - h_max)
}

escalador_mase <- function(y, m = 12) {
  mean(abs(diff(y, lag = m)))
}


estimar_lambda <- function(y, lambda = "guerrero", m = 12) {
  if (is.numeric(lambda)) {
    return(lambda)
  }
  forecast::BoxCox.lambda(stats::ts(y, frequency = m), method = "guerrero")
}


formula_sarima <- function(orden, lambda, constante = FALSE) {
  o <- as.integer(orden[c("p", "d", "q", "P", "D", "Q")])
  if (anyNA(o)) {
    stop("`orden` debe tener los nombres p, d, q, P, D y Q.")
  }
  stats::as.formula(sprintf(
    "box_cox(y, %s) ~ %d + pdq(%d, %d, %d) + PDQ(%d, %d, %d, period = 12)",
    format(lambda, digits = 15), as.integer(constante),
    o[1], o[2], o[3], o[4], o[5], o[6]
  ))
}


resumir_pronostico <- function(fc, tipo) {
  dist <- fc[["y"]]
  tibble(
    modelo = fc[[".model"]],
    tipo   = tipo,
    fecha  = fc[[index_var(fc)]],
    media  = fc[[".mean"]],
    l80    = quantile(dist, 0.100),
    u80    = quantile(dist, 0.900),
    l95    = quantile(dist, 0.025),
    u95    = quantile(dist, 0.975)
  ) |>
    group_by(modelo, tipo) |>
    mutate(h = row_number()) |>
    ungroup()
}


pronostico_bootstrap <- function(ajustes, h_max, B) {
  solo_sarima <- select(ajustes, sarima)
  if (exists("bootstrap_iid", envir = asNamespace("fabletools"))) {
    solo_sarima |>
      mutate(sarima = fabletools::bootstrap_iid(sarima, times = B)) |>
      forecast(h = h_max)
  } else {
    forecast(solo_sarima, h = h_max, bootstrap = TRUE, times = B)
  }
}


pronosticar_desde_origen <- function(entrenamiento, h_max, orden,
                                     lambda = "guerrero", constante = FALSE,
                                     B = 1000, semilla = 1, escala = NULL) {
  if (is.null(escala)) {
    escala <- escalador_mase(entrenamiento$y)
  }
  lam <- estimar_lambda(entrenamiento$y, lambda)
  f_sarima <- formula_sarima(orden, lam, constante)
  
  ajustes <- entrenamiento |>
    model(
      sarima           = ARIMA(!!f_sarima),
      holt_winters     = ETS(y ~ error("M") + trend("A") + season("M")),
      naive_estacional = SNAIVE(y ~ lag("year"))
    )
  
  fallidos <- names(ajustes)[map_lgl(ajustes, ~ inherits(.x[[1]]$fit, "null_mdl"))]
  if (length(fallidos) > 0) {
    warning("No se pudo estimar: ", paste(fallidos, collapse = ", "),
            " en el origen que termina en ", format(max(entrenamiento$mes)))
  }
  
  salida <- resumir_pronostico(forecast(ajustes, h = h_max), "parametrico")
  
  if (B > 0) {
    set.seed(semilla)
    fc_boot <- pronostico_bootstrap(ajustes, h_max, B)
    salida <- bind_rows(salida, resumir_pronostico(fc_boot, "bootstrap"))
  }
  
  salida |>
    mutate(
      lambda = lam,
      escala = escala
    )
}


validacion_origen_movil <- function(serie, orden, n_inicio = 115, h_max = 3,
                                    ventana = c("creciente", "deslizante"),
                                    largo_ventana = 72, lambda = "guerrero",
                                    constante = FALSE, B = 1000,
                                    semilla = 20261120) {
  ventana <- match.arg(ventana)
  serie <- arrange(serie, mes)
  origenes <- origenes_validacion(nrow(serie), n_inicio, h_max)
  if (ventana == "deslizante" && largo_ventana > min(origenes)) {
    stop("largo_ventana no puede superar el primer origen (", min(origenes), ").")
  }
  
  message(sprintf("Origen movil: %d origenes, ventana %s, h = 1..%d",
                  length(origenes), ventana, h_max))
  
  pronos <- map_dfr(origenes, function(o) {
    inicio <- if (ventana == "creciente") 1 else o - largo_ventana + 1
    entrenamiento <- serie |> slice(inicio:o)
    pronosticar_desde_origen(entrenamiento, h_max, orden, lambda, constante,
                             B, semilla + o,
                             escala = escalador_mase(serie$y[1:o])) |>
      mutate(origen = o, fecha_origen = serie$mes[o], .before = 1)
  })
  
  observados <- as_tibble(serie) |> select(fecha = mes, y_obs = y)
  
  pronos |>
    left_join(observados, by = "fecha") |>
    mutate(
      error = y_obs - media,
      error_escalado = error / escala,
      ventana = ventana
    )
}


metricas_por_horizonte <- function(pronos, excluir_fechas = NULL) {
  base <- filter(pronos, tipo == "parametrico")
  if (!is.null(excluir_fechas)) {
    base <- filter(base, !(fecha %in% excluir_fechas))
  }
  base |>
    group_by(modelo, h) |>
    summarise(
      MASE = mean(abs(error_escalado)),
      RMSE = sqrt(mean(error^2)),
      n_origenes = n(),
      .groups = "drop"
    ) |>
    mutate(modelo = factor(modelo, levels = MODELOS)) |>
    arrange(h, modelo)
}


graficar_curva_error <- function(metricas) {
  etiquetas <- c(sarima = "SARIMA", holt_winters = "Holt-Winters multiplicativo",
                 naive_estacional = "Naive estacional")
  ggplot(metricas, aes(x = h, y = MASE, colour = modelo, shape = modelo)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55") +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    scale_x_continuous(breaks = sort(unique(metricas$h))) +
    scale_colour_brewer(palette = "Dark2", labels = etiquetas) +
    scale_shape_discrete(labels = etiquetas) +
    labs(
      title = "Curva de error de la validacion de origen movil",
      subtitle = sprintf("MASE promedio sobre %d origenes comunes",
                         max(metricas$n_origenes)),
      x = "Horizonte (meses)",
      y = "MASE (escalador del entrenamiento)",
      colour = NULL, shape = NULL,
      caption = "La linea punteada (MASE = 1) es el error del naive estacional dentro del entrenamiento."
    ) +
    theme_minimal(base_size = 11) +
    theme(legend.position = "bottom")
}


cobertura_por_horizonte <- function(pronos) {
  pronos |>
    transmute(
      modelo, tipo, h, y_obs,
      bilateral_80 = y_obs >= l80 & y_obs <= u80,
      bilateral_95 = y_obs >= l95 & y_obs <= u95,
      superior_80  = y_obs <= u80,
      superior_95  = y_obs <= u95
    ) |>
    pivot_longer(c(starts_with("bilateral"), starts_with("superior")),
                 names_to = c("clase", "nivel"), names_sep = "_",
                 values_to = "cubre") |>
    mutate(
      nivel = as.integer(nivel),
      nominal = if_else(clase == "bilateral", nivel / 100,
                        1 - (1 - nivel / 100) / 2)
    ) |>
    group_by(modelo, tipo, clase, nivel, h, nominal) |>
    summarise(cobertura = mean(cubre), n_origenes = n(), .groups = "drop") |>
    mutate(
      banda = 1.96 * sqrt(nominal * (1 - nominal) / n_origenes),
      diferencia = cobertura - nominal,
      compatible = abs(diferencia) <= banda,
      modelo = factor(modelo, levels = MODELOS)
    ) |>
    arrange(clase, nivel, h, modelo, tipo)
}


prueba_dm <- function(pronos, referente, h, potencia = 1,
                      alternativa = "less") {
  hh <- h
  errores <- pronos |>
    filter(tipo == "parametrico", h == hh,
           modelo %in% c("sarima", referente)) |>
    select(origen, modelo, error_escalado) |>
    pivot_wider(names_from = modelo, values_from = error_escalado) |>
    arrange(origen) |>
    drop_na()
  
  e_sarima <- errores[["sarima"]]
  e_ref <- errores[[referente]]
  perdida <- abs(e_sarima)^potencia - abs(e_ref)^potencia
  
  prueba <- tryCatch(
    forecast::dm.test(e_sarima, e_ref, alternative = alternativa,
                      h = hh, power = potencia),
    error = function(err) NULL
  )
  
  tibble(
    referente = referente,
    h = hh,
    n_origenes = length(e_sarima),
    diferencia_media_perdida = mean(perdida),
    estadistico = if (is.null(prueba)) NA_real_ else unname(prueba$statistic),
    p_valor = if (is.null(prueba)) NA_real_ else prueba$p.value,
    alternativa = alternativa,
    potencia = potencia
  )
}


tabla_dm <- function(pronos, nivel_significancia = 0.05, ...) {
  horizontes <- sort(unique(pronos$h))
  referentes <- c("naive_estacional", "holt_winters")
  tidyr::expand_grid(referente = referentes, h = horizontes) |>
    pmap_dfr(function(referente, h) prueba_dm(pronos, referente, h, ...)) |>
    mutate(
      conclusion = case_when(
        is.na(p_valor) ~ "No se pudo calcular",
        p_valor < nivel_significancia ~ "SARIMA mejor, distinguible del ruido",
        TRUE ~ "Diferencia no distinguible del ruido muestral"
      )
    )
}


detectar_atipicos <- function(serie) {
  serie <- arrange(serie, mes)
  idx <- forecast::tsoutliers(stats::ts(serie$y, frequency = 12))$index
  serie$mes[idx]
}


analisis_sensibilidad <- function(serie, pronos_base, especificacion,
                                  largo_ventana = 72, atipicos = NULL, ...) {
  if (is.null(atipicos)) {
    atipicos <- detectar_atipicos(serie)
  }
  
  pronos_desl <- validacion_origen_movil(serie, especificacion, ventana = "deslizante",
                                         largo_ventana = largo_ventana,
                                         B = 0, ...)
  
  etiqueta_atip <- if (length(atipicos) == 0) {
    "Sin atipicos (no se detectaron)"
  } else {
    paste0("Sin atipicos (", paste(format(atipicos), collapse = ", "), ")")
  }
  
  tabla <- bind_rows(
    metricas_por_horizonte(pronos_base) |>
      mutate(configuracion = "Base: ventana creciente"),
    metricas_por_horizonte(pronos_desl) |>
      mutate(configuracion = sprintf("Ventana deslizante de %d meses", largo_ventana)),
    metricas_por_horizonte(pronos_base, excluir_fechas = atipicos) |>
      mutate(configuracion = etiqueta_atip)
  ) |>
    select(configuracion, h, modelo, MASE, n_origenes) |>
    pivot_wider(names_from = modelo, values_from = MASE) |>
    mutate(
      razon_vs_naive = sarima / naive_estacional,
      razon_vs_hw = sarima / holt_winters,
      sarima_gana_a_ambos = sarima < naive_estacional & sarima < holt_winters
    )
  
  list(tabla = tabla, atipicos = atipicos, pronos_deslizante = pronos_desl)
}


ejecutar_validacion <- function(serie, especificacion, dir_salidas = "salidas",
                                n_inicio = 115, h_max = 3,
                                B = 1000, semilla = 20261120,
                                largo_ventana = 72, atipicos = NULL) {
  dir.create(dir_salidas, showWarnings = FALSE, recursive = TRUE)
  
  pronos <- validacion_origen_movil(serie, especificacion, n_inicio, h_max,
                                    ventana = "creciente", B = B,
                                    semilla = semilla)
  metricas <- metricas_por_horizonte(pronos)
  cobertura <- cobertura_por_horizonte(pronos)
  dm <- tabla_dm(pronos)
  sens <- analisis_sensibilidad(serie, pronos, especificacion,
                                largo_ventana = largo_ventana,
                                atipicos = atipicos, n_inicio = n_inicio,
                                h_max = h_max, semilla = semilla)
  figura <- graficar_curva_error(metricas)
  
  saveRDS(pronos, file.path(dir_salidas, "validacion-pronosticos.rds"))
  readr::write_csv(metricas, file.path(dir_salidas, "tabla-metricas.csv"))
  readr::write_csv(cobertura, file.path(dir_salidas, "tabla-cobertura.csv"))
  readr::write_csv(dm, file.path(dir_salidas, "tabla-diebold-mariano.csv"))
  readr::write_csv(sens$tabla, file.path(dir_salidas, "tabla-sensibilidad.csv"))
  ggsave(file.path(dir_salidas, "figura-curva-error.png"), figura,
         width = 7, height = 4.5, dpi = 300)
  
  message("Validacion terminada. Resultados en ", normalizePath(dir_salidas))
  
  invisible(list(
    pronos = pronos, metricas = metricas, cobertura = cobertura,
    diebold_mariano = dm, sensibilidad = sens$tabla,
    atipicos = sens$atipicos, figura = figura
  ))
}
