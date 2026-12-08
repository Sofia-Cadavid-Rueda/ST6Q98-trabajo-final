# Aplicación de pronóstico (capa 3)

Aplicación Shiny para consultar el pronóstico de los viajes completados al mes en Puerto Alondra (miles de viajes). Usa el mismo modelo y las mismas funciones del informe: `MODELO_ELEGIDO`, `modelo_sarima()` y `resumir_pronostico()` de `R/03-modelos.R`, y `cargar_serie()` de `R/01-descarga.R`.

## Cómo correrla

1. Abrir el proyecto `ST6Q98-trabajo-final.Rproj` en RStudio.
2. Instalar los paquetes del proyecto (solo la primera vez):
   ```r
   renv::restore()
   ```
3. Correr en la consola:
   ```r
   shiny::runApp("app")
   ```

## Qué se puede escoger

| Control | Qué hace |
|---|---|
| **Datos hasta** | Fecha de corte: el modelo se reestima solo con los datos hasta ese mes (de diciembre de 2019 a diciembre de 2025). |
| **Horizonte** | Número de meses a pronosticar (1 a 12). En el trabajo se validó hasta 3 meses; más allá, la app muestra un aviso. |
| **Nivel del intervalo** | 80 % o 95 % (intervalo gaussiano). |

## Qué muestra

- El pronóstico del último mes del horizonte.
- El límite superior del intervalo, que es la cifra para decidir cuántos conductores capacitar. Con el intervalo al 80 % la demanda lo supera en cerca de 1 de cada 10 meses; con el de 95 %, en cerca de 1 de cada 40.
- El crecimiento anual que implica la tendencia estimada.
- La gráfica de los últimos 36 meses con el pronóstico y su banda, la tabla del pronóstico y una lectura en palabras para la gerencia de operaciones.

## Modelo

SARIMA(0,0,0)(0,0,1)[12] con tendencia lineal, sobre el logaritmo de la serie. La especificación es fija (la elegida en el trabajo); al cambiar la fecha de corte solo se reestiman sus coeficientes. Con datos hasta diciembre de 2025 y horizonte 1, la app da 458,5 mil viajes para enero de 2026, igual que el informe.

![Aplicación](captura-app.png)

![Tabla y lectura para la gerencia](captura-app-2.png)

## Cómo cerrarla

Hacer clic en el botón rojo **Stop** de la consola de RStudio, o presionar **Esc** en la consola.

## Problemas frecuentes

- **La gráfica no aparece o sale el aviso "invalid 'width' or 'height'":** la ventana es muy
  pequeña. Abrir la app en el navegador ("Open in Browser") o maximizar la ventana.
- **Error al instalar `bslib` o `shiny` en Windows:** reiniciar R (Session → Restart R),
  borrar las carpetas `00LOCK` de la librería de R y volver a instalar.
- **La consola muestra "Listening on http://127.0.0.1:...":** no es un error; la app está
  corriendo. Si no se abre sola, copiar esa dirección en el navegador.