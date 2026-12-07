# R/01-descarga.R
# Carga de la serie 3 (viajes mensuales, miles) desde datos/crudos/.
# Devuelve un tsibble con indice `mes` y valor `y`.

#' cargar_serie()
#' Lee la serie de viajes mensuales desde datos/crudos/ y la convierte en tsibble.
#' @param ruta Ruta del CSV con columnas fecha y valor.
#' @param hasta Fecha de corte opcional ("2024-12" o similar); si se da, se descartan los meses posteriores.
#' @return tsibble mensual con índice mes y valor y (miles de viajes).
cargar_serie <- function(ruta = here::here("datos", "crudos", "ST6Q98-serie-3.csv"),
                         hasta = NULL) {
  if (!file.exists(ruta)) {
    stop("No se encontro el archivo de datos: ", ruta,
         "\nDebe estar en datos/crudos/ST6Q98-serie-3.csv.", call. = FALSE)
  }
  
  crudo <- readr::read_csv(ruta, show_col_types = FALSE)
  
  faltantes <- setdiff(c("fecha", "valor"), names(crudo))
  if (length(faltantes) > 0) {
    stop("Al archivo le faltan las columnas: ",
         paste(faltantes, collapse = ", "), call. = FALSE)
  }
  
  serie <- crudo |>
    dplyr::transmute(mes = tsibble::yearmonth(fecha), y = as.numeric(valor)) |>
    tsibble::as_tsibble(index = mes)
  
  if (!is.null(hasta)) {
    corte <- tsibble::yearmonth(hasta)
    if (is.na(corte)) {
      stop("No se pudo leer la fecha de corte: ", hasta, call. = FALSE)
    }
    if (corte < min(serie$mes)) {
      stop("La fecha de corte es anterior al inicio de la serie (",
           format(min(serie$mes)), ").", call. = FALSE)
    }
    serie <- dplyr::filter(serie, mes <= corte)
  }
  
  serie
}
