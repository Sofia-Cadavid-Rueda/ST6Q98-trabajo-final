# R/02-limpieza.R
# Particion de la serie: tramo de entrenamiento para las decisiones de OE1 y OE2

# El primer origen de la validacion es julio de 2023: lo que se conoce en ese
# momento (enero de 2014 a julio de 2023) es el unico tramo que se mira para decidir.


validar_serie <- function(serie, n_minimo = 120) {
  problemas <- character(0)
  
  if (tsibble::has_gaps(serie)$.gaps) {
    huecos <- tsibble::count_gaps(serie)
    problemas <- c(problemas, sprintf(
      "faltan meses en el indice (%d tramo(s); el primero empieza en %s)",
      nrow(huecos), format(huecos$.from[1])))
  }
  if (tsibble::is_duplicated(tibble::as_tibble(serie), index = mes)) {
    problemas <- c(problemas, "hay meses repetidos")
  }
  if (anyNA(serie$y)) {
    problemas <- c(problemas, sprintf(
      "hay %d valores ausentes", sum(is.na(serie$y))))
  }
  if (any(serie$y <= 0, na.rm = TRUE)) {
    problemas <- c(problemas, "hay valores menores o iguales a cero")
  }
  if (nrow(serie) < n_minimo) {
    problemas <- c(problemas, sprintf(
      "la serie tiene %d observaciones y se exigen al menos %d",
      nrow(serie), n_minimo))
  }
  
  if (length(problemas) > 0) {
    stop("La serie no pasa la verificacion:\n- ",
         paste(problemas, collapse = "\n- "), call. = FALSE)
  }
  
  invisible(serie)
}

tramo_entrenamiento <- function(serie, fin = FIN_ENTRENAMIENTO) {
  dplyr::filter(serie, mes <= fin)
}

n_entrenamiento <- function(serie, fin = FIN_ENTRENAMIENTO) {
  nrow(tramo_entrenamiento(serie, fin))
} 


verificar_particion <- function(serie, fin = FIN_ENTRENAMIENTO, h_max = 3,
                                min_origenes = 25, estricto = TRUE) {
  n_ent <- n_entrenamiento(serie, fin)
  if (n_ent == 0) {
    stop("El tramo de entrenamiento esta vacio: ", format(fin),
         " es anterior al inicio de la serie.", call. = FALSE)
  }
  n_origenes <- nrow(serie) - h_max - n_ent + 1
  if (n_origenes < min_origenes) {
    avisar <- if (estricto) stop else warning
    avisar(sprintf(paste0(
      "Con entrenamiento hasta %s y h = %d quedan %d origenes; ",
      "se exigen al menos %d. Adelante el fin del entrenamiento o ",
      "use una fecha de corte posterior."),
      format(fin), h_max, n_origenes, min_origenes), call. = FALSE)
  }
  invisible(n_origenes)
}

# guardar_serie_procesada()
# Valida la serie y la guarda en datos/procesados/ con la transformación
# adoptada en el OE1 (logaritmo) y el tramo al que pertenece cada mes.
# Recibe: serie (tsibble con columnas mes e y), fin del tramo de entrenamiento
#         y ruta del archivo de salida.
# Devuelve: la tabla guardada (de forma invisible).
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
