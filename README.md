# Structural Graphs of Andean Khipus (Open Khipu Repository)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](https://www.python.org/)
[![Data: OKR](https://img.shields.io/badge/Data-Open%20Khipu%20Repository-0F766E.svg)](https://doi.org/10.5281/zenodo.18025748)

Reproducible corpus-scale graph modeling, relational data audit, and statistical hypothesis testing across all **619 khipus** in the public [Open Khipu Repository (OKR)](https://doi.org/10.5281/zenodo.18025748).

Each khipu is represented as a typed directed graph (`NetworkX`) separating primary cords, pendant cords, subsidiary trees, top cords (`CORD_LEVEL <= 0`), sequential sibling order (`next_to` tagged by cluster boundary), color bands, and knot profiles — paired with strict within-khipu permutation null models to prevent giant-khipu dominance and cataloger confounding.

---

## Key Findings

### 1. Relational Schema & Data Integrity Audit
- **Corpus scope:** **619 khipus**, **54,403 cords**, **110,151 valid knots** (+ 526 orphan knots excluded), and **52,875 cords with valid non-empty color** (97.2%, including 1,924 multi-band cords; ~330 orphan color entries filtered).
- **Parent resolution & tree invariants:** **99.44%** of cords resolve cleanly (`38,717` to `primary_cord`, `15,379` to parent `cord`, `0` ID collisions, `0` cycles, `0` multi-parent nodes). Sensitivity analysis comparing strict vs. level-1 imputed trees shows corpus mean depth shifts by only `0.007` (`2.945` → `2.952`).
- **`primary_cord` multiplicity (633 rows vs. 619 khipus):** Every khipu has a strict **1:1 `PCORD_ID`**. The **14 extra rows** occur in 8 khipus: 7 khipus duplicated per inter-khipu `ATTACHED_TO_ID` link (12 rows) and 1 pure duplicate (`KH0480` / `UR244`, 2 identical rows).
- **Empty legacy columns caught:** `knot_cluster.TOTAL_VALUE` is `0` or `NaN` across all `60,169` rows, `khipu_main.COMPLETE` is unused, and `khipu_main.REGION` is empty in `484/619` khipus (requiring `PROVENANCE` → `regions_dc` and `archive_dc`).

---

### 2. Hypothesis 1 — Structural Homophily & Cluster Boundaries

![Structural Homophily and Cluster Boundary Drops](figures/fig1_homophily_clusters.png)

- **Color actively marks cluster boundaries:** Adjacent pendants within the same cluster share primary color **+13.6 pp** above the within-khipu permutation null (`45.5%` vs. `31.9%`, `p = 0.0002`, `n = 525` khipus). Crossing a cluster boundary drops color matching by **−19.3 pp** (paired, `n = 471`, `p = 0.0002`) to **−4.9 pp below chance** (statistically significant anti-homophily).
- **Attachment (`R`/`V`) runs span multi-cluster blocks:** Recto/Verso homophily stays **+14.5 pp** above null intra-cluster (`p = 0.0002`) and remains **+5.7 pp** above null across cluster boundaries (`p = 0.0092`), while still dropping −8.6 pp at boundaries.
- **Vertical coupling (`suspends_from`, parent → subsidiary):** Knotting status is strongly coupled vertically (**+20.7 pp** above null, `65.8%` vs. `45.1%`, `p = 0.0002`, `n = 172`), whereas primary color inheritance is modest (**+4.6 pp**, `p = 0.0002`), reflecting contrasting subsidiary color coding.

---

### 3. Hypothesis 2 — Graph Hierarchy, Binary Signals & Knot Patterns

![Knot Composition and Paired Within-Khipu Effects](figures/fig2_knots_hierarchy.png)

- **Simpson's paradox in knotting probability:** Pooled counts suggest subsidiaries are knotted more often than level-1 pendants (`72.1%` vs. `66.6%`), but **paired within-khipu analysis (`n = 403`) shows zero difference** (`75.0%` vs. `75.6%`, `p = 0.71`).
- **Sharp magnitude gradient across planes:** Conditional on having knots, paired within-khipu knot counts drop steeply down the hierarchy — **top cords (`3.79`) > level-1 pendants (`3.35`) > subsidiaries (`2.16`)** (`p ≤ 0.0008`). Top cords are **85.4% single knots (`S`)** (higher decimal orders), while subsidiaries nearly triple the share of **figure-eight knots (`E`)** (`14.6%` vs. `5.7%` in L1, `1.2%` in top cords).
- **No corpus-wide fixed binary mapping (`R`/`V` or twist `S`/`Z` ↔ knot direction `S`/`Z`):** Spin/ply twist vs. knot direction is completely null (`MH-OR = 1.02`, `p = 1.00`). Attachment `R`/`V` vs. knot direction reverses sign between pooled (`OR = 1.10`) and Mantel-Haenszel (`MH-OR = 0.78`, `p = 0.012`), with a macro paired mean near zero (`+0.8 pp`, `p = 0.68`, `n = 132`).
- **Branching pendants are information hubs:** Level-1 pendants carrying subsidiaries are **+14.5 pp more likely to be knotted** than leaf pendants in the same khipu (`84.3%` vs. `69.9%`, `n = 376`, `p = 0.0002`). Multi-band colored cords are also knotted more frequently (`+7.3 pp`, `p = 0.0032`), while the first cord of a cluster is slightly less knotted (`−2.8 pp`, `p = 0.0048`).

---

### 4. Hypothesis 3 & Chromatic Grammars Across Archaeological Sites

![Chromatic Grammars and Structural Coupling by Site](figures/fig3_sites_chromatic.png)

- **Pure graph topology predicts geography above chance (5-fold CV vs. 300 label permutations):**
  - **4 official macro-regions (`regions_dc`, `n = 300`, chance `25%`):** pure topology alone reaches **43.4%** balanced accuracy (`p = 0.0033`).
  - **5 major sites (`archive_dc` + Incahuasi, `n = 173`, chance `20%`):** pure topology reaches **36.6%** (`p = 0.0033`), rising to **47.2%** with coding features (`p = 0.0033`).
- **Pan-Andean invariant:** Median cluster size (`mean_cluster_size ≈ 5.0–5.9` cords) does **not** vary across macro-regions (`p = 0.39`) or sites (`p = 0.77`).
- **Automatic chromatic grammar classifier (`n = 467` eligible khipus):** Over **76%** follow one of three statistically significant grammars (`p < 0.05` against intra-khipu permutation nulls):
  - **Color-banded (`A-A-A | B-B-B`):** `35.5%` (`n = 166`) — median `19.9%` subsidiaries, `9.6%` with top cords.
  - **Seriated (`A-B-C | A-B-C`):** `31.5%` (`n = 147`) — **4× fewer subsidiaries** (`4.6%`) and almost no top cords (`1.4%`), dominant at **Puruchuco (`55.6%`)**, **Pachacamac (`47.8%`)**, and **Ica/Circum-Ica (`41.5%`)**.
  - **Hybrid (`A-A-B-B | A-A-B-B`):** `9.2%` (`n = 43`) — the largest accounting devices in the corpus (median **171 cords**, `21.4%` subsidiaries), concentrated at **Leymebamba (`30.0%`)**.
- **Cataloger confounding audit (`CREATED_BY`):** Apparent site differences in `recto_frac` are heavily confounded by recorder coverage (Pachacamac `3.4%` and Ica `13.7%` R/V coverage vs. `94–100%` at Puruchuco, Leymebamba, and Incahuasi). Pure topology, knots, and chromatic excess remain `95–100%` covered across all sites.

---

### 5. Forensic Audit of Inter-Khipu Attachments (`primary_cord.ATTACHED_TO_ID`)

![Forensic Audit of OKR Inter-Khipu Network](figures/fig4_interkhipu_network.png)

Cross-checking all **41 unique inter-khipu edges** against `primary_cord.NOTES`, `khipu_main.NOTES`, `MUSEUM_NUM`, and `PROVENANCE` cleanly separates:
- **28 confirmed physical attachments:** **38 khipus** forming **13 genuine physically linked assemblies** (including the 5-khipu Atarco chain, 5-khipu `UR1033` bundle, 4-khipu Leymebamba `LC1-257` group, and trios from Paracas, Pachacamac, and Lluta Valley).
- **13 false database drag-down artifacts:** `12` edges on `1000112`–`1000115` (Chuquitanta, Ica, Pachacamac, Nazca) mechanically copying `[1000106, 1000107, 1000110]` from `1000111`, plus `1` edge on `1000137` (`UR1163`, Pachacamac) copying `1000135` (`UR1162A`, Ica) from `1000136`.

---

## Repository Structure

```text
khipu-structural-graphs/
├── LICENSE                         # MIT License
├── README.md
├── pyproject.toml
├── figures/                        # High-DPI figures embedded above
│   ├── fig1_homophily_clusters.png
│   ├── fig2_knots_hierarchy.png
│   ├── fig3_sites_chromatic.png
│   └── fig4_interkhipu_network.png
├── notebooks/
│   └── khipu-exp.ipynb             # Full executed notebook (39 cells, English)
├── results/                        # Reproducible audit & hypothesis CSV tables
└── src/
    ├── run_h1.py                   # Enriched graph loader + Hypothesis 1
    ├── run_h2.py                   # Hypothesis 2 (hierarchy, R/V, twist, knots)
    ├── run_h3.py                   # Hypothesis 3 (region/site topology + 5-fold CV)
    ├── run_chromatic.py            # Chromatic grammar classifier (banded/seriated/hybrid)
    ├── run_interkhipu.py           # Forensic audit of 41 inter-khipu links
    └── generate_figures.py         # Reproduces all 4 README figures from results/
```

---

## Reproducing Locally

1. Download the public `khipu.db` from the [Open Khipu Repository](https://github.com/khipulab/open-khipu-repository) (Zenodo DOI: [10.5281/zenodo.18025748](https://doi.org/10.5281/zenodo.18025748)) into `data/khipu.db`:
   ```bash
   mkdir -p data
   curl -L "https://raw.githubusercontent.com/khipulab/open-khipu-repository/master/data/khipu.db" -o data/khipu.db
   ```
2. Install dependencies (`Python >= 3.10`):
   ```bash
   pip install -e .
   ```
3. Run the analysis pipeline and regenerate all figures:
   ```bash
   python src/run_h1.py
   python src/run_h2.py
   python src/run_h3.py
   python src/run_chromatic.py
   python src/run_interkhipu.py
   python src/generate_figures.py
   ```

## Data Attribution & License

- **Code & analysis:** Released under the [MIT License](LICENSE).
- **Source data:** Public `khipu.db` from the **Open Khipu Repository (OKR)**. Recommended repository citation: https://doi.org/10.5281/zenodo.18025748
