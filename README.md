# Simulación y modelización de análisis de comunidades microbianas para optimizar el filtrado de ASVs y mejorar la detección de taxones raros

Este repositorio contiene el código con las funciones necesarias para ejecutar el simulador y el análisis de métricas mediante el algoritmo add-one modificado

## Contenido

* **01_brownfield_16S_ASVtable_filtered.Rdata**
Archivo con la matriz de abundancia proveniente del estudio Soil Microbial Community Composition and Tolerance to Contaminants in an Urban Brownfield Site de Mejia et al. 2022

* **01_brownfield_16S_metadata_formatted.Rdata**
Archivo con los metadatos relacionada con la matriz de abundancia anterior

* **Estudio comportamiento métricas_clean.Rmd**
Código necesario para la reproducción de los resultados incluidos en la memoria del TFM

* **Merged_functions_clean.R**
Código con las funciones necesaria para la ejecución de los resultados. Incluye las funciones de filtrado e implementación del algoritmo add-one, el cálculo de métricas, los plots necesarios y el simulador de matrices de abundancia.
