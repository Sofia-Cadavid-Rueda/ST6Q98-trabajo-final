# R/04-validacion.R
# Validacion del pronostico (OE3 y OE4): origen movil, metricas por horizonte,
# cobertura empirica, prueba de Diebold y Mariano y analisis de sensibilidad.
#
# Requiere R/03-modelos.R, del cual usa: estimar_lambda(), modelo_sarima(),
# describir_especificacion(), resumir_pronostico() y pronostico_bootstrap().
# Asi el modelo que se valida es exactamente el que eligio el OE2 (con su
# tendencia deterministica, su constante y su lambda), sin duplicar codigo.

if (!exists("modelo_sarima", mode = "function")) {
  source(here::here("R", "03-modelos.R"))
}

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

ETIQUETAS_MODELOS <- c(sarima = "SARIMA",
                       holt_winters = "Holt-Winters multiplicativo",
                       naive_estacional = "Naive estacional")


# ---------------------------------------------------------------------------
# Origenes y escalador
# ---------------------------------------------------------------------------

#' origenes_validacion()
#' Calcula los orígenes de la validación: o = n_inicio, ..., n - h_max.
#' Con n = 144, n_inicio = 115 y h_max = 3 son 27 orígenes (julio de 2023 a septiembre de 2025).
#' @param n Largo de la serie.
#' @param n_inicio Primer origen (largo del primer entrenamiento).
#' @param h_max Horizonte máximo.
#' @return Vector de enteros con los orígenes.
origenes_validacion <- function(n, n_inicio = 115, h_max = 3) {
  if (n_inicio + h_max > n) {
    stop("No hay datos suficientes: n_inicio + h_max supera el largo de la serie.")
  }
  seq(n_inicio, n - h_max)
}

#' escalador_mase()
#' Escalador del MASE: error absoluto medio del naive estacional, calculado solo con los datos
#' disponibles hasta el origen (q_o del marco teórico).
#' @param y Vector con la serie hasta el origen.
#' @param m Período estacional.
#' @return Número.
escalador_mase <- function(y, m = 12) {
  mean(abs(diff(y, lag = m)))
}


# ---------------------------------------------------------------------------
# Pronostico desde un origen
# ---------------------------------------------------------------------------

#' pronosticar_desde_origen()
#' Estima los tres métodos (SARIMA del OE2, Holt-Winters multiplicativo y naive estacional)
#' con el tramo dado y pronostica h_max pasos; para el SARIMA agrega la banda por bootstrap.
#' El lambda se toma de la especificación, de modo que no depende de los datos de prueba.
#' @param entrenamiento tsibble con los datos hasta el origen.
#' @param h_max Horizonte máximo.
#' @param esp Especificación del OE2 (objeto especificacion_sarima).
#' @param B Número de trayectorias bootstrap (0 para omitirlo).
#' @param semilla Semilla del bootstrap.
#' @param escala Escalador del MASE para este origen.
#' @return tibble con los pronósticos e intervalos de los tres métodos, lambda y escala.
pronosticar_desde_origen <- function(entrenamiento, h_max, esp, B = 1000,
                                     semilla = 1, escala = NULL) {
  if (!inherits(esp, "especificacion_sarima")) {
    stop("`esp` debe ser la especificacion del OE2 (mod$especificacion).")
  }
  if (is.null(escala)) {
    escala <- escalador_mase(entrenamiento$y)
  }
  lam <- estimar_lambda(entrenamiento$y, esp$lambda)
  
  ajustes <- suppressWarnings(
    entrenamiento |>
      model(
        sarima           = modelo_sarima(esp, lam),
        holt_winters     = ETS(y ~ error("M") + trend("A") + season("M")),
        naive_estacional = SNAIVE(y ~ lag("year"))
      )
  )
  
  fallidos <- names(ajustes)[map_lgl(ajustes, ~ inherits(.x[[1]]$fit, "null_mdl"))]
  if (length(fallidos) > 0) {
    warning("No se pudo estimar: ", paste(fallidos, collapse = ", "),
            " en el origen que termina en ", format(max(entrenamiento$mes)))
  }
  
  salida <- resumir_pronostico(forecast(ajustes, h = h_max), "parametrico")
  
  # Banda por bootstrap de residuos, solo para el SARIMA (OE4)
  if (B > 0) {
    set.seed(semilla)
    fc_boot <- pronostico_bootstrap(ajustes, h_max, B)
    salida <- bind_rows(salida, resumir_pronostico(fc_boot, "bootstrap"))
  }
  
  mutate(salida, lambda = lam, escala = escala)
}


# ---------------------------------------------------------------------------
# Validacion de origen movil
# ---------------------------------------------------------------------------

#' validacion_origen_movil()
#' Validación de origen móvil: en cada origen estima, pronostica a 1..h_max y guarda el error.
#' Con ventana creciente usa y_1..y_o; con ventana deslizante, y_(o-L+1)..y_o. El escalador usa siempre
#' y_1..y_o para que el MASE de ambas configuraciones sea comparable.
#' @param serie tsibble con la serie completa.
#' @param esp Especificación del OE2.
#' @param n_inicio Primer origen.
#' @param h_max Horizonte máximo.
#' @param ventana "creciente" o "deslizante".
#' @param largo_ventana Largo L de la ventana deslizante.
#' @param B Número de trayectorias bootstrap.
#' @param semilla Semilla base (en cada origen se usa semilla + o).
#' @return tibble con un pronóstico por origen, método, tipo y horizonte, con el valor observado y los errores.
validacion_origen_movil <- function(serie, esp, n_inicio = 115, h_max = 3,
                                    ventana = c("creciente", "deslizante"),
                                    largo_ventana = 72, B = 1000,
                                    semilla = 20261120) {
  ventana <- match.arg(ventana)
  serie <- arrange(serie, mes)
  origenes <- origenes_validacion(nrow(serie), n_inicio, h_max)
  if (ventana == "deslizante" && largo_ventana > min(origenes)) {
    stop("largo_ventana no puede superar el primer origen (", min(origenes), ").")
  }
  
  message(sprintf("Origen movil: %d origenes (%s a %s), ventana %s, h = 1..%d, modelo %s",
                  length(origenes), format(serie$mes[min(origenes)]),
                  format(serie$mes[max(origenes)]), ventana, h_max,
                  describir_especificacion(esp)))
  
  pronos <- map_dfr(origenes, function(o) {
    inicio <- if (ventana == "creciente") 1 else o - largo_ventana + 1
    entrenamiento <- slice(serie, inicio:o)
    pronosticar_desde_origen(entrenamiento, h_max, esp, B = B,
                             semilla = semilla + o,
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


# ---------------------------------------------------------------------------
# OE3: metricas por horizonte y curva de error
# ---------------------------------------------------------------------------

#' metricas_por_horizonte()
#' Calcula MASE y RMSE por método y horizonte con los pronósticos paramétricos.
#' @param pronos Salida de validacion_origen_movil().
#' @param excluir_fechas Meses pronosticados que se excluyen (análisis de sensibilidad).
#' @return tibble con modelo, h, MASE, RMSE y número de orígenes.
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


#' graficar_curva_error()
#' Grafica la curva de error: MASE por horizonte de cada método.
#' @param metricas Salida de metricas_por_horizonte().
#' @return Figura de ggplot.
graficar_curva_error <- function(metricas) {
  ggplot(metricas, aes(x = h, y = MASE, colour = modelo, shape = modelo)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55") +
    geom_line(linewidth = 0.8) +
    geom_point(size = 2.5) +
    scale_x_continuous(breaks = sort(unique(metricas$h))) +
    scale_colour_brewer(palette = "Dark2", labels = ETIQUETAS_MODELOS) +
    scale_shape_discrete(labels = ETIQUETAS_MODELOS) +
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


# ---------------------------------------------------------------------------
# OE4: cobertura empirica
# ---------------------------------------------------------------------------

#' cobertura_por_horizonte()
#' Cobertura empírica por método, tipo de intervalo y horizonte: bilateral (nominal 0,80 y 0,95)
#' y del límite superior (nominal 0,90 y 0,975). Compara con la banda de aceptación
#' 1,96 * sqrt(c0 (1 - c0) / N) del marco teórico.
#' @param pronos Salida de validacion_origen_movil().
#' @return tibble con la cobertura, el nominal, la banda, la diferencia y si es compatible.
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
      lectura = case_when(
        compatible ~ "Compatible con el nominal",
        diferencia < 0 ~ "Subcobertura: intervalo demasiado estrecho",
        TRUE ~ "Sobrecobertura: intervalo demasiado ancho"
      ),
      modelo = factor(modelo, levels = MODELOS)
    ) |>
    arrange(clase, nivel, h, modelo, tipo)
}


# ---------------------------------------------------------------------------
# OE3: prueba de Diebold y Mariano
# ---------------------------------------------------------------------------

#' prueba_dm()
#' Prueba de Diebold y Mariano del SARIMA frente a un referente en un horizonte.
#' La pérdida es el error absoluto escalado, así que la diferencia media es la diferencia de MASE.
#' Usa el argumento h (pronósticos solapados) y la corrección de Harvey, Leybourne y Newbold.
#' @param pronos Salida de validacion_origen_movil().
#' @param referente "naive_estacional" o "holt_winters".
#' @param h Horizonte.
#' @param potencia Potencia de la pérdida (1 = error absoluto).
#' @param alternativa Hipótesis alternativa; "less" = el SARIMA tiene menor pérdida.
#' @return tibble de una fila con la diferencia media, el estadístico y el valor p.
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
    menor_perdida = if_else(mean(perdida) < 0, "SARIMA", referente),
    estadistico = if (is.null(prueba)) NA_real_ else unname(prueba$statistic),
    p_valor = if (is.null(prueba)) NA_real_ else prueba$p.value,
    alternativa = alternativa,
    potencia = potencia
  )
}


#' tabla_dm()
#' Aplica la prueba de Diebold y Mariano a los dos referentes y a todos los horizontes.
#' @param pronos Salida de validacion_origen_movil().
#' @param nivel_significancia Nivel para la conclusión.
#' @param ... Argumentos adicionales para prueba_dm().
#' @return tibble con una fila por referente y horizonte, con su conclusión.
tabla_dm <- function(pronos, nivel_significancia = 0.05, ...) {
  horizontes <- sort(unique(pronos$h))
  referentes <- c("naive_estacional", "holt_winters")
  tidyr::expand_grid(referente = referentes, h = horizontes) |>
    pmap_dfr(function(referente, h) prueba_dm(pronos, referente, h, ...)) |>
    mutate(
      conclusion = case_when(
        is.na(p_valor) ~ "No se pudo calcular",
        p_valor < nivel_significancia ~ "SARIMA mejor, diferencia distinguible del ruido",
        menor_perdida == "SARIMA" ~ "SARIMA con menor error, pero no distinguible del ruido",
        TRUE ~ "El referente tiene menor error: el SARIMA no mejora"
      )
    )
}


# ---------------------------------------------------------------------------
# Sensibilidad
# ---------------------------------------------------------------------------

#' detectar_atipicos()
#' Detecta atípicos con tsoutliers sobre el logaritmo de la serie completa. Se usa solo en la
#' evaluación (sensibilidad), no en el modelo, por lo que no hay fuga de información.
#' @param serie tsibble con la serie completa.
#' @param pronos Si se da, solo devuelve los atípicos que caen en meses pronosticados.
#' @return Vector de meses (yearmonth).
detectar_atipicos <- function(serie, pronos = NULL) {
  serie <- arrange(serie, mes)
  idx <- forecast::tsoutliers(stats::ts(log(serie$y), frequency = 12))$index
  fechas <- serie$mes[idx]
  if (!is.null(pronos)) {
    fechas <- fechas[fechas %in% unique(pronos$fecha)]
  }
  fechas
}


#' analisis_sensibilidad()
#' Repite la evaluación con ventana deslizante y excluyendo atípicos, y compara el MASE con el caso base.
#' @param serie tsibble con la serie completa.
#' @param pronos_base Pronósticos del caso base (ventana creciente).
#' @param esp Especificación del OE2.
#' @param largo_ventana Largo de la ventana deslizante.
#' @param atipicos Meses a excluir; si es NULL se detectan con detectar_atipicos().
#' @param ... Argumentos adicionales para validacion_origen_movil().
#' @return Lista con la tabla de sensibilidad, los atípicos y los pronósticos con ventana deslizante.
analisis_sensibilidad <- function(serie, pronos_base, esp,
                                  largo_ventana = 72, atipicos = NULL, ...) {
  if (is.null(atipicos)) {
    atipicos <- detectar_atipicos(serie, pronos_base)
  }
  
  pronos_desl <- validacion_origen_movil(serie, esp, ventana = "deslizante",
                                         largo_ventana = largo_ventana,
                                         B = 0, ...)
  
  etiqueta_atip <- if (length(atipicos) == 0) {
    "Sin atipicos (no se detectaron en el periodo de prueba)"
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


# ---------------------------------------------------------------------------
# Todo junto
# ---------------------------------------------------------------------------

#' ejecutar_validacion()
#' Ejecuta el OE3 y el OE4 de principio a fin: origen móvil, métricas, cobertura, Diebold y Mariano
#' y sensibilidad; guarda tablas en salidas/tablas/ y la curva de error en salidas/figuras/.
#' @param serie tsibble con la serie completa.
#' @param esp Especificación del OE2 (mod$especificacion).
#' @param dir_salidas Carpeta raíz de las salidas.
#' @param n_inicio Primer origen.
#' @param h_max Horizonte máximo.
#' @param B Número de trayectorias bootstrap.
#' @param semilla Semilla del generador aleatorio.
#' @param largo_ventana Largo de la ventana deslizante.
#' @param atipicos Meses a excluir en la sensibilidad (NULL = detectarlos).
#' @return Lista (invisible) con pronósticos, métricas, cobertura, Diebold y Mariano, sensibilidad y figura.
ejecutar_validacion <- function(serie, esp, dir_salidas = "salidas",
                                n_inicio = 115, h_max = 3,
                                B = 1000, semilla = 20261120,
                                largo_ventana = 72, atipicos = NULL) {
  dir.create(dir_salidas, showWarnings = FALSE, recursive = TRUE)
  
  pronos <- validacion_origen_movil(serie, esp, n_inicio, h_max,
                                    ventana = "creciente", B = B,
                                    semilla = semilla)
  metricas <- metricas_por_horizonte(pronos)
  cobertura <- cobertura_por_horizonte(pronos)
  dm <- tabla_dm(pronos)
  sens <- analisis_sensibilidad(serie, pronos, esp,
                                largo_ventana = largo_ventana,
                                atipicos = atipicos, n_inicio = n_inicio,
                                h_max = h_max, semilla = semilla)
  figura <- graficar_curva_error(metricas)
  
  dir_tablas  <- file.path(dir_salidas, "tablas")
  dir_figuras <- file.path(dir_salidas, "figuras")
  dir.create(dir_tablas,  showWarnings = FALSE, recursive = TRUE)
  dir.create(dir_figuras, showWarnings = FALSE, recursive = TRUE)
  
  saveRDS(pronos, file.path(dir_tablas, "validacion-pronosticos.rds"))
  readr::write_csv(metricas, file.path(dir_tablas, "tabla-metricas.csv"))
  readr::write_csv(cobertura, file.path(dir_tablas, "tabla-cobertura.csv"))
  readr::write_csv(dm, file.path(dir_tablas, "tabla-diebold-mariano.csv"))
  readr::write_csv(sens$tabla, file.path(dir_tablas, "tabla-sensibilidad.csv"))
  ggsave(file.path(dir_figuras, "figura-curva-error.png"), figura,
         width = 7, height = 4.5, dpi = 300)
  
  message("Validacion terminada. Resultados en ", normalizePath(dir_salidas))
  
  invisible(list(
    modelo = describir_especificacion(esp),
    pronos = pronos, metricas = metricas, cobertura = cobertura,
    diebold_mariano = dm, sensibilidad = sens$tabla,
    atipicos = sens$atipicos, figura = figura
  ))
}