# ST6Q98: pronóstico de viajes mensuales en la plataforma de movilidad de Puerto Alondra

Trabajo final de Series de Tiempo (Pregrado en Estadística, UNAL Medellín).
Equipo: Mariana Castaño Celis, Sarah Catalina Criollo García y Sofía Cadavid Rueda.

Repositorio: <https://github.com/Sofia-Cadavid-Rueda/ST6Q98-trabajo-final>

## Qué hace este proyecto

La gerencia de operaciones de la plataforma necesita decidir cada mes cuántos conductores
nuevos entran al proceso de capacitación, que dura tres meses; por eso requiere un pronóstico
de la demanda a uno, dos y tres meses, con un límite superior confiable.

Se utiliza la serie de viajes mensuales completados (miles de viajes, enero de 2014 a
diciembre de 2025) y se pronostica con un modelo SARIMA(0,0,0)(0,0,1)₁₂ con tendencia lineal
sobre el logaritmo de la serie. El modelo se compara con el naive estacional (la práctica
actual de la gerencia) y con Holt-Winters multiplicativo mediante validación de origen móvil
con 27 orígenes (julio de 2023 a septiembre de 2025), usando el MASE, la prueba de Diebold y
Mariano y la cobertura empírica de los intervalos de pronóstico.

## Requisitos

- **R** 4.3 o posterior (el proyecto se ejecutó con R 4.6.2).
- **RStudio** (recomendado).
- **Quarto**, para renderizar el informe. Viene incluido con RStudio; también se puede
  descargar de <https://quarto.org>.
- **Opcional:** LaTeX (TinyTeX), solo si se quiere generar el informe en PDF.

## Instalación

1. Clonar o descargar el repositorio:

   ```
   git clone https://github.com/Sofia-Cadavid-Rueda/ST6Q98-trabajo-final.git
   ```

2. Abrir `ST6Q98-trabajo-final.Rproj` en RStudio. Abrir el proyecto (y no solo un archivo
   suelto) es necesario: las rutas son relativas a la raíz del proyecto (paquete `here`) y
   el archivo `.Rprofile` activa el entorno de paquetes.

3. Instalar los paquetes con las versiones exactas del proyecto (solo la primera vez):

   ```r
   renv::restore()
   ```

## Cómo reproducir el trabajo

Con el proyecto abierto, correr en la consola:

```r
source("ejecutar-todo.R")
```

El script lee y valida la serie, guarda la serie procesada y renderiza el informe. Al
renderizarse, el informe hace todo el análisis (transformación de la serie, selección y
diagnóstico del modelo, pronóstico y validación) y guarda todas las tablas y figuras. También se puede correr
desde una terminal ubicada en la raíz del proyecto con `Rscript ejecutar-todo.R`.

**Tiempo:** la primera ejecución tarda entre 5 y 6 minutos, porque la validación de origen
móvil simula 1000 trayectorias bootstrap en cada uno de los 27 orígenes. Las siguientes
tardan alrededor de un minuto, porque el informe reutiliza la caché.

**Qué produce:**

| Archivo o carpeta | Contenido |
|---|---|
| `datos/procesados/serie-procesada.csv` | Serie validada, en logaritmo y con el tramo (entrenamiento o prueba) de cada mes |
| `salidas/tablas/` | Tablas de resultados (CSV): pruebas sobre la serie, modelos candidatos, coeficientes, diagnóstico, pronóstico y validación; además, los pronósticos de la validación (RDS) y el protocolo de selección del modelo |
| `salidas/figuras/` | Figuras de resultados (PNG): serie, autocorrelación, residuos, pronóstico y curva de error |
| `informe/trabajo_final.html` | Informe renderizado |

**Reproducibilidad:** el bootstrap usa una semilla fija (`20261120`, en `ejecutar-todo.R`,
`R/03-modelos.R` y `R/04-validacion.R`), de modo que cada ejecución produce exactamente los
mismos números que aparecen en el informe.

Para generar también el PDF (requiere LaTeX):

```r
quarto::quarto_render("informe/trabajo_final.qmd", output_format = "pdf")
```

## Cambiar la fecha de corte

(Se completa con el informe parametrizado.)

## Aplicación de consulta

Ver [`app/README.md`](app/README.md).

## Estructura del repositorio

```
ST6Q98-trabajo-final/
├── R/                      Funciones del análisis, documentadas
│   ├── 01-descarga.R       Lectura de la serie
│   ├── 02-limpieza.R       Validación, tramo de entrenamiento y serie procesada
│   ├── 03-modelos.R        Transformación de la serie, selección, diagnóstico y pronóstico del SARIMA
│   └── 04-validacion.R     Validación: comparación con los referentes, error de pronóstico y cobertura
├── datos/
│   ├── crudos/             Serie original (ST6Q98-serie-3.csv), no se modifica
│   └── procesados/         Serie validada, en log y con su tramo (la genera el código)
├── informe/
│   ├── trabajo_final.qmd   Informe en Quarto (fuente)
│   └── trabajo_final.html  Informe renderizado
├── salidas/
│   ├── figuras/            Figuras generadas por el código (PNG)
│   └── tablas/             Tablas (CSV), pronósticos de la validación (RDS) y protocolo
├── app/                    Aplicación de consulta (Shiny)
├── ejecutar-todo.R         Script maestro: reproduce todo el trabajo
├── renv.lock               Versiones de los paquetes
├── .Rprofile               Activa el entorno de renv al abrir el proyecto
└── ST6Q98-trabajo-final.Rproj
```