# R/02-limpieza.R
# Particion de la serie: tramo de entrenamiento para las decisiones de OE1 y OE2

# El primer origen de la validacion es julio de 2023: lo que se conoce en ese
# momento (enero de 2014 a julio de 2023) es el unico tramo que se mira para decidir.


#' @return La tabla guardada (fecha, viajes_miles, log_viajes, tramo), de forma invisible.
guardar_serie_procesada <- function(serie, fin = FIN_ENTRENAMIENTO,
                                    ruta = here::here("datos", "procesados",
                                                      "serie-procesada.csv")) {
  validar_serie(serie)
  dir.create(dirname(ruta), showWarnings = FALSE, recursive = TRUE)
  
  tabla <- tibble::as_tibble(serie) |>
    dplyr::transmute(
      fecha        = as.Date(mes),
      viajes_miles = y,
      log_viajes   = log(y),
      tramo        = dplyr::if_else(mes <= fin, "entrenamiento", "prueba")
    )
  
  readr::write_csv(tabla, ruta)
  message("Serie procesada guardada en ", ruta, " (", nrow(tabla), " meses)")
  invisible(tabla)
} 