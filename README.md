# Grafos estructurales de quipus (Open Khipu Repository)

Análisis reproducible a escala de corpus de los **619 quipus** del [Open Khipu Repository (OKR)](https://doi.org/10.5281/zenodo.18025748) modelados como grafos dirigidos tipados (`NetworkX`), desde la auditoría rigurosa de integridad relacional hasta pruebas de hipótesis con modelos nulos intra-quipu.

## Qué contiene este repositorio

- `notebooks/khipu-exp.ipynb`: notebook completo y ejecutado (39 celdas) que cubre:
  1. **Auditoría de esquema e integridad relacional** (619 quipus, 54,403 cuerdas, 110,151 nudos válidos + 526 huérfanos, resolución de `PENDANT_FROM`, invariantes de DAG/árbol y análisis de sensibilidad estricto vs. imputado).
  2. **Auditoría de `primary_cord` (633 filas vs. 619 quipus):** relación 1:1 exacta en `PCORD_ID`; las 14 filas extra provienen de 7 quipus con múltiples `ATTACHED_TO_ID` y 1 duplicado exacto (`KH0480` / `UR244`).
  3. **Grafo estructural enriquecido (`graphs_enriched`):** separa *top cords* (`CORD_LEVEL <= 0`) de colgantes (`CORD_LEVEL > 0`), marca fronteras intra/inter-cluster en `next_to`, e integra color limpio (`FULL_COLOR` + bandas) y resumen de nudos (`S`/`L`/`E`, dirección `S`/`Z`).
  4. **Hipótesis 1 — Homofilia estructural y fronteras de cluster:**
     - El color exhibe **+13.6 pp** de homofilia intra-cluster (`p = 0.0002`, 525 quipus) y cae **−19.3 pp** al cruzar fronteras de cluster hasta quedar **por debajo del azar (−4.9 pp, anti-homofilia)**.
     - La presencia de nudos está fuertemente acoplada entre cuerda madre y subsidiaria (**+20.7 pp** sobre el azar en `suspends_from`, `p = 0.0002`).
  5. **Hipótesis 2 — Plano jerárquico, fijación binaria y nudos:**
     - Paradoja de Simpson en `has_knots`: la diferencia aparente entre L1 y subsidiarias desaparece al parear intra-quipu (`p = 0.71`), pero la magnitud sí cae con fuerza (*top cords* `3.79` > L1 `3.35` > subsidiarias `2.16` nudos, `p ≤ 0.0008`).
     - No hay regla binaria universal fija `R↔S / V↔Z` ni `torsión↔dirección de nudo` al estratificar intra-quipu.
     - Las colgantes L1 que ramifican (con subsidiarias) llevan **+14.5 pp** más probabilidad de tener nudos que las hojas del mismo quipu (`p = 0.0002`).
  6. **Hipótesis 3 — Morfología topológica por región y sitio:**
     - La topología pura por sí sola clasifica macro-regiones (`43.4%` vs. `25%` azar, 5-fold CV, `p = 0.0033`) y sitios arqueológicos (`36.6%` → `47.2%` con codificación vs. `20%` azar, `p = 0.0033`).
     - `mean_cluster_size` (~5–6 cuerdas) se mantiene invariante entre regiones (`p = 0.39`) y sitios (`p = 0.77`).
     - Incluye control explícito de sesgo de catalogación (`CREATED_BY` sobre cobertura de `R`/`V`).
  7. **Clasificador automático de gramáticas cromáticas sobre `next_to`:**
     - Clasifica 467 quipus elegibles en **Bloques monocromos (35.5%)**, **Seriado A-B-C (31.5%)**, **Híbrido (9.2%)** y **Sin patrón fuerte (23.8%)**.
     - Los quipus seriados (dominantes en Puruchuco 55.6% y Pachacamac 47.8%) tienen **4× menos subsidiarias** (`4.6%` vs `19.9%`) y casi cero *top cords* (`1.4%` vs `9.6%`).
  8. **Auditoría forense de los 41 enlaces inter-quipu (`primary_cord.ATTACHED_TO_ID`):**
     - Separa sin ambigüedad **28 enlaces físicos confirmados** (38 quipus en 13 conjuntos enlazados) de **13 enlaces falsos por arrastre consecutivo en la base** (`1000112`–`1000115` y `1000137`).
- `src/`: scripts modulares en Python para reproducir cada módulo desde línea de comandos.
- `results/`: todas las tablas CSV generadas por las auditorías y pruebas de hipótesis.

## Cómo reproducir localmente

1. Descarga la base pública `khipu.db` del [Open Khipu Repository](https://github.com/khipulab/open-khipu-repository) (DOI: [10.5281/zenodo.18025748](https://doi.org/10.5281/zenodo.18025748)) y colócala en `data/khipu.db`:
   ```bash
   mkdir -p data
   curl -L "https://raw.githubusercontent.com/khipulab/open-khipu-repository/master/data/khipu.db" -o data/khipu.db
   ```
2. Instala las dependencias (`Python >= 3.10`):
   ```bash
   pip install pandas networkx numpy matplotlib
   ```
3. Ejecuta los scripts de análisis desde la raíz del repositorio:
   ```bash
   python src/run_h1.py
   python src/run_h2.py
   python src/run_h3.py
   python src/run_chromatic.py
   python src/run_interkhipu.py
   ```

## Fuente y atribución de datos

Los datos analizados provienen exclusivamente de la distribución pública `khipu.db` del **Open Khipu Repository (OKR)**:

> Medrano, M., & Urton, G. / Open Khipu Repository. *Open Khipu Repository (`khipu.db`)*. Zenodo. https://doi.org/10.5281/zenodo.18025748
