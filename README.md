# Causal inference en series de tiempo: Transmisión de shocks internacionales en una economía pequeña y abierta evidencia empírica para Perú (2010-2025)

Este repositorio contiene un *pipeline* analítico *end-to-end* en R para estimar un modelo de vectores autorregresivos estructurales (SVAR). El objetivo es cuantificar el impacto causal de variables globales (precio del cobre, tasa de la reserva federal) sobre indicadores domésticos (tipo de cambio, inflación y tasa del BCRP) en una economía pequeña y abierta como la peruana (2010-2024).

## Stack técnico y habilidades demostradas
* **Lenguaje:** R (>= 4.2.0)
* **Data engineering:** Limpieza defensiva de datos, *parsing* robusto de fechas multiformato, interpolación lineal de valores atípicos/faltantes (`zoo`), y validación de integridad temporal.
* **Time series modeling:** VAR, SVAR (identificación por descomposición de Cholesky), causalidad de Granger, funciones impulso-respuesta (IRF) y descomposición de varianza (FEVD).
* **Diagnósticos y robustez:** Tests de raíz unitaria (ADF, PP, KPSS), cointegración (Johansen), y detección de quiebres estructurales (CUSUM). Aislamiento de *outliers* extremos (Pandemia 2020) mediante variables exógenas (*dummies*).

## Hallazgos principales (explicabilidad del modelo)
El modelo permite aislar el impacto estructural de cada shock y ofrece conclusiones con gran valor para la política económica:
1. **Pass-through cambiario:** La Descomposición de varianza a 12 meses revela que el tipo de cambio explica **~20.7%** de la volatilidad de la inflación local, confirmando su rol como principal canal de transmisión.
2. **Reacción de política monetaria:** Las funciones impulso-respuesta (IRF), validadas con intervalos de confianza vía *bootstrap*, demuestran una reacción inmediata y significativa del Banco Central ante shocks contractivos de la FED, mitigando fugas de capitales.
3. **Atribución histórica:** La descomposición histórica demuestra que el pico inflacionario de 2021-2023 fue una "tormenta perfecta" de shocks importados (tasa FED, devaluación) y presiones locales, correctamente aislados del ruido del COVID-19 gracias al tratamiento estructural.

## Reproducibilidad (cómo usar este código)
El script principal está diseñado para ejecución modular y a prueba de errores:
1. Al correr el script en RStudio, este instalará automáticamente las dependencias faltantes (ecosistema `tidyverse`, `vars`, `urca`, etc.).
2. El entorno abrirá una ventana emergente. Selecciona el archivo `datos_fn.xlsx` (incluido en la carpeta `datos/` de este repositorio).
3. El código exportará automáticamente las métricas analíticas a la carpeta `/resultados` (.csv, .rds) y las visualizaciones con estándar de publicación a `/graficos` (.png).
4. El análisis completo y narrado se encuentra disponible en el archivo interactivo `Paper_SVAR.html`.

---
*Desarrollado por Jairo Roberto Sequeiros Gallegos | Proyecto de portafolio en data science y macroeconomía*