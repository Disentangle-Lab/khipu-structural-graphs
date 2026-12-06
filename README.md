# Structural Graphs of Andean Khipus (Open Khipu Repository)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24619732.svg)](https://doi.org/10.5281/zenodo.24619732)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)
[![CI](https://github.com/Disentangle-Lab/khipu-structural-graphs/actions/workflows/ci.yml/badge.svg)](https://github.com/Disentangle-Lab/khipu-structural-graphs/actions/workflows/ci.yml)
[![Interactive Explorer](https://img.shields.io/badge/Explorer-Live%20GitHub%20Pages-0F766E.svg)](https://disentangle-lab.github.io/khipu-structural-graphs/)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10%2B-3776AB.svg)](https://www.python.org/)
[![Data: OKR](https://img.shields.io/badge/Data-Open%20Khipu%20Repository-0F766E.svg)](https://doi.org/10.5281/zenodo.18025748)
[![Lab: Disentangle Lab](https://img.shields.io/badge/Lab-Disentangle%20Lab-7C3AED.svg)](#author--research-lab)

> **Research advanced by Maria Contreras at Disentangle Lab.**  
> 🧶 **Launch the [Interactive Khipu Structural Graph Explorer](https://disentangle-lab.github.io/khipu-structural-graphs/)** (all 619 khipus, true OKR Ascher textile RGB colors, anatomical & tree views, exact top-cord sum badges, and physical assembly jumps).  
> 📄 Read the full working paper in [docs/DISENTANGLE_LAB_RESEARCH_NOTE.md](docs/DISENTANGLE_LAB_RESEARCH_NOTE.md) and our OKR data-integrity audit report in [docs/OKR_DATA_QUALITY_ISSUE.md](docs/OKR_DATA_QUALITY_ISSUE.md).

Reproducible corpus-scale graph modeling, relational data audit, decimal knot decoding, preservation controls, and statistical hypothesis testing across all **619 khipus** in the public [Open Khipu Repository (OKR)](https://doi.org/10.5281/zenodo.18025748).

Each khipu is represented as a typed directed graph (`NetworkX`) separating primary cords, pendant cords, subsidiary trees, top cords (`CORD_LEVEL <= 0`), sequential sibling order (`next_to` tagged by cluster boundary), color bands, decoded decimal knot values, and physical preservation state — paired with strict within-khipu permutation null models to eliminate giant-khipu dominance, survivorship bias, and cataloger confounding.

---

## Key Findings

### 1. Relational Schema & Data Integrity Audit
- **Corpus scope:** **619 khipus**, **54,403 cords**, **110,151 valid knots** (+ 526 orphan knots excluded), and **52,875 cords with valid non-empty color** (97.2%, including 1,924 multi-band cords; ~330 orphan color entries filtered).
- **Parent resolution & tree invariants:** **99.44%** of cords resolve cleanly (`38,717` to `primary_cord`, `15,379` to parent `cord`, `0` ID collisions, `0` cycles, `0` multi-parent nodes). Sensitivity analysis comparing strict vs. level-1 imputed trees shows corpus mean depth shifts by only `0.007` (`2.945` → `2.952`).
- **`primary_cord` multiplicity (633 rows vs. 619 khipus):** Every khipu has a strict **1:1 `PCORD_ID`**. The **14 extra rows** occur in 8 khipus: 7 khipus duplicated per inter-khipu `ATTACHED_TO_ID` link (12 rows) and 1 pure duplicate (`KH0480` / `UR244`, 2 identical rows).
- **Schema quirks caught:** `knot_cluster.TOTAL_VALUE` is `0` or `NaN` across all `60,169` rows (whereas `knot.knot_value_type` holds curated decimal values for **99.74%** of knotted cords), `khipu_main.COMPLETE` is unused, and `khipu_main.REGION` is empty in `484/619` khipus (requiring `PROVENANCE` → `regions_dc` and `archive_dc`).

---

### 2. Hypothesis 1 — Structural Homophily & Cluster Boundaries

![Structural Homophily and Cluster Boundary Drops](figures/fig1_homophily_clusters.png)

- **Color actively marks cluster boundaries:** Adjacent pendants within the same cluster share primary color **+13.6 pp** above the within-khipu permutation null (`45.5%` vs. `31.9%`, `p = 0.0002`, `n = 525` khipus). Crossing a cluster boundary drops color matching by **−19.3 pp** (paired, `n = 471`, `p = 0.0002`) to **−4.9 pp below chance** (statistically significant anti-homophily).
- **Attachment (`R`/`V`) runs span multi-cluster blocks:** Recto/Verso homophily stays **+14.5 pp** above null intra-cluster (`p = 0.0002`) and remains **+5.7 pp** above null across cluster boundaries (`p = 0.0092`), while still dropping −8.6 pp at boundaries.
- **Vertical coupling (`suspends_from`, parent → subsidiary):** Knotting status is strongly coupled vertically (**+20.7 pp** above null, `65.8%` vs. `45.1%`, `p = 0.0002`, `n = 172`), whereas primary color inheritance is modest (**+4.6 pp**, `p = 0.0002`), reflecting contrasting subsidiary color coding.

---

### 3. Hypothesis 2 — Graph Hierarchy, Binary Signals & Knot Patterns

![Knot Composition and Paired Within-Khipu Effects](figures/fig2_knots_hierarchy.png)

- **Simpson's paradox in knotting probability:** Pooled counts suggest subsidiaries are knotted more often than level-1 pendants (`72.1%` vs. `66.6%`), while paired within-khipu analysis on all cords (`n = 403`) shows no difference (`75.0%` vs. `75.6%`, `p = 0.71`) — and restricting to **intact cords** reveals subsidiaries are actually knotted **+5.2 pp more often** (`86.6%` vs. `81.4%`, `p = 0.0002`).
- **Sharp magnitude gradient across planes:** Conditional on having knots, paired within-khipu knot counts drop steeply down the hierarchy — **top cords (`3.79`) > level-1 pendants (`3.35`) > subsidiaries (`2.16`)** (`p ≤ 0.0008`). Top cords are **85.4% single knots (`S`)**, while subsidiaries nearly triple the share of **figure-eight knots (`E`)** (`14.6%` vs. `5.7%` in L1, `1.2%` in top cords).
- **No corpus-wide fixed binary mapping (`R`/`V` or twist `S`/`Z` ↔ knot direction `S`/`Z`):** Spin/ply twist vs. knot direction is completely null (`MH-OR = 1.02`, `p = 1.00`). Attachment `R`/`V` vs. knot direction reverses sign between pooled (`OR = 1.10`) and Mantel-Haenszel (`MH-OR = 0.78`, `p = 0.012`), with a macro paired mean near zero (`+0.8 pp`, `p = 0.68`, `n = 132`).
- **Branching pendants are information hubs:** Even among strictly intact cords, level-1 pendants carrying subsidiaries are **+11.8 pp more likely to be knotted** than leaf pendants in the same khipu (`88.6%` vs. `76.8%`, `n = 360`, `p = 0.0002`), while the first cord of a cluster is slightly less knotted (`−3.7 pp`, `p = 0.0006`).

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
- **Cataloger confounding audit (`CREATED_BY`):** Apparent site differences in `recto_frac` are heavily confounded by recorder coverage (Pachacamac `3.4%` and Ica `13.7%` R/V coverage vs. `94–100%` at Puruchuco, Leymebamba, and Incahuasi).

---

### 5. Decimal Decoding, Exact Graph Sums & Physical Preservation Controls

![Decimal Top-Cord Sums and Preservation Control](figures/fig5_decimals_preservation.png)

- **Curated decimal decoding (`knot.knot_value_type`):** **36,987 / 37,082 knotted cords (99.74%)** decode directly to positive decimal integers, exposing a steep magnitude hierarchy: **top cords (median `50`) > level-1 pendants (median `14`) > subsidiaries (median `4`)**.
- **Exact top-cord summation (>5× above chance):** **37 of 105 non-zero top cords (35.2%)** match the **exact decimal sum** of the immediately adjacent pendant cluster vs. **7.17** expected under within-khipu cluster-sum permutation (`p = 0.0010`), including multi-hundred consecutive sequences on `KH0217` (`AS199`: `50, 513, 463, 196, 489, 587, 127`) and `KH0358` (`UR118`, Paracas: `369, 458, 395, 581, 530, 392`).
- **Parent vs. subsidiaries arithmetic (`5,993` pairs):** In `62.6%` of cases `parent > sum(subs)` (median ratio `0.500`, partial sub-allocations), alongside a statistically genuine minority of exact partitions `parent == sum(subs)` on multi-subsidiary parents (`103` obs. vs. `72.3` null, `p = 0.0010`).
- **Preservation control (`TERMINATION == 'B'/'R'`, `21.3%` damaged corpus-wide):**
  - Broken cords lose **−35.7 pp** in knotting probability (`82.6%` intact vs. `46.9%` broken, `n = 459`, `p = 0.0002`).
  - **Incahuasi has 48.8% broken/ravelled cords** (vs. `2.8%` in Ica); restricting to intact cords lifts Incahuasi knotting from `70.9%` to **`85.6%`** (khipu median `92.1%`).
  - **Survivorship bias caught:** The apparent `+7.3 pp` knotting excess of color-banded cords **disappears completely on intact cords (`+1.3 pp, p = 0.58`)** — multi-band color annotations require intact cord length to survive. All major structural effects (`Branching L1 > Leaf`, `Top > L1 > Sub`, `First in cluster < Rest`) hold robustly on intact cords.

---

### 6. Forensic Inter-Khipu Network, Linked-Pair Similarity & Information Architecture

![Forensic Audit of OKR Inter-Khipu Network](figures/fig4_interkhipu_network.png)

![Linked-Khipu Similarity and Orthogonal Information Architectures](figures/fig6_linked_information.png)

- **Forensic inter-khipu audit (`primary_cord.ATTACHED_TO_ID`):** Cross-checking all **41 unique links** against notes, museum numbers, and provenance cleanly separates **28 confirmed physical attachments** (**38 khipus** in **13 genuine linked assemblies**) from **13 false database drag-down artifacts** (`1000112`–`1000115` and `1000137`).
- **Physically linked khipus share workshop/accounting fingerprints (vs. same-site random pairs):**
  - Color palette Jaccard nearly doubles (**`0.488` vs. `0.253`** within strict same-site pools, `p = 0.0005`).
  - Standardized topological distance drops sharply (**`1.68` vs. `2.65`**, `p = 0.0005`), log cord-count difference halves (`0.65` vs. `1.29`, `p = 0.0005`), and shared chromatic grammar doubles (`50.0%` vs. `26.8%`, `p = 0.026`).
  - None of the 13 assemblies contain duplicate grand totals (`0/13`): tied khipus are complementary records at matched scales, not grand-total copies.
- **Subtree motifs & two orthogonal information architectures (`next_to`):**
  - Canonical rooted subtree hashing (AHU) across branching L1 cords confirms pan-corpus concentration in `(())` (`64.2%`, `367` khipus), `(()())` (`13.9%`, `200` khipus), `(()()())` (`4.0%`, `107` khipus), and `((()))` (`2.7%`, `78` khipus) — while our concentration audit catches that **90.5% of the apparent 8-leaf star spike (`126` cords)** comes from just **2 single khipus** (`UR093` = 90, `HP038` = 24), preventing outlier overinterpretation.
  - Finite-sample-corrected excess Normalized Mutual Information (NMI) is highly positive across all three channels (`p = 0.0002`): sequential color transitions (`+0.261`), cluster position → color (`+0.099`), and color → knotting status (`+0.063`).
  - **Seriated (`A-B-C`) khipus** act as *fixed-schema relational tables* (**57.1%** exact cluster-template repetition, **`+0.273`** position→color NMI), whereas **Color-banded** khipus act as *Markov / run-length sequences* (`20.0%` template repetition, `−0.029` position→color NMI, **`+0.345`** sequential color NMI).

---

### 7. Multivariate Within-Khipu Fixed-Effects Models & Top-Cord Regimes

![Multivariate Within-Khipu Models and Top-Cord Functional Regimes](figures/fig7_multivariate_topcords.png)

- **Joint within-khipu FE-Logit on `P(has_knots)` (`N = 50,876` cords, `G = 491` khipus, khipu-clustered SEs):**
  - **Intact cord:** `OR = 6.08` `[4.95, 7.47]`, `+27.7 pp` AME (`p < 10⁻⁶`).
  - **Carries subsidiaries:** `OR = 2.16` `[1.52, 3.06]`, `+11.8 pp` (`p = 1.5×10⁻⁵`).
  - **Subsidiary (`level ≥ 2`):** `OR = 1.99` `[1.38, 2.88]`, `+10.6 pp` (`p = 0.00026`).
  - **Multi-band color (`p = 0.52`)** and **Recto vs. Verso (`p = 0.072`)** are non-significant under joint control.
- **Joint within-khipu FE-OLS on `log10(cord_val)` (`N = 36,984` knotted cords, `G = 588` khipus, VIF ≤ 1.43):**
  - **Top cord (`4.04×`, `p < 10⁻⁶`)**, **Carries subsidiaries (`1.37×`, `p = 2×10⁻⁶`)**, and **First cord in cluster (`1.22×`, `p = 0.0028`; `1.37×` in R/V subset)** carry systematically larger decimal magnitudes.
  - **Subsidiaries (`0.36×`, `p < 10⁻⁶`)** and **multi-band cords (`0.75×`, `p = 0.00057`)** carry smaller values; **intactness (`1.01×`, `p = 0.81`)** and **Recto vs. Verso (`1.06×`, `p = 0.51`)** do not shift conditional magnitude.
- **Two distinct top-cord regimes (`110` non-zero level `-1` top cords across `20` khipus):**
  - **8 summing khipus (`73` top cords):** `50.7%` (`37/73`) match the exact adjacent cluster sum and another `15.1%` (`11/73`) are near-sums whose adjacent cluster contains damaged cords (`top_val > adj_sum` in `82.4%` of damaged non-exact clusters, `70.6%` within 25% of the sum vs. `39.2%` when intact).
  - **12 non-summing khipus (`37` top cords):** `0/37` exact adjacent sums, including multi-top-cord bundles (`KH0240 / UR004`, `AS212`). Multi-cluster sums (`2..6` clusters) do not exceed permutation chance (`p = 0.17`).

---

## Repository Structure

```text
khipu-structural-graphs/
├── .github/workflows/ci.yml        # GitHub Actions CI (unit & artifact invariants + figure build)
├── CITATION.cff                    # Machine-readable citation metadata
├── LICENSE                         # Apache License 2.0 (Maria Contreras — Disentangle Lab)
├── README.md
├── pyproject.toml
├── docs/
│   ├── DISENTANGLE_LAB_RESEARCH_NOTE.md  # Working paper / short research note
│   └── OKR_DATA_QUALITY_ISSUE.md         # Reproducible OKR data-quality report
├── figures/                        # High-DPI (300 DPI) figures embedded above
│   ├── fig1_homophily_clusters.png
│   ├── fig2_knots_hierarchy.png
│   ├── fig3_sites_chromatic.png
│   ├── fig4_interkhipu_network.png
│   ├── fig5_decimals_preservation.png
│   ├── fig6_linked_information.png
│   └── fig7_multivariate_topcords.png
├── notebooks/
│   └── khipu-exp.ipynb             # Complete executed notebook (48 cells, English)
├── results/                        # English-header audit, hypothesis & deep-dive CSVs
├── src/
│   ├── run_all.py                  # One-command pipeline runner (--download-db)
│   ├── run_h1.py                   # Enriched graph loader + Hypothesis 1
│   ├── run_h2.py                   # Hypothesis 2 (hierarchy, R/V, twist, knots)
│   ├── run_h3.py                   # Hypothesis 3 (region/site topology + 5-fold CV)
│   ├── run_chromatic.py            # Chromatic grammar classifier (banded/seriated/hybrid)
│   ├── run_interkhipu.py           # Forensic audit of 41 inter-khipu links
│   ├── run_f1_1_decimals_sums.py   # Decimal decoding & top-cord / parent-sub sums
│   ├── run_f1_2_preservation.py    # Broken vs. intact preservation controls
│   ├── run_f1_3_linked_similarity.py # Linked khipus vs. same-site random pairs
│   ├── run_f1_4_motifs_info.py     # AHU subtree isomorphism & NMI channels
│   ├── run_b1_topcord_deepdive.py  # Top-cord regimes & broken-cord deficit audit
│   ├── run_b2_star8_audit.py       # Forensic concentration audit of AHU motifs
│   ├── run_b3_multivariate_models.py # Within-khipu FE-Logit & FE-OLS (clustered SEs)
│   └── generate_figures.py         # Reproduces all 7 README figures from results/
└── tests/
    └── test_invariants.py          # Unit, artifact, and full OKR graph invariant tests
```

---

## Reproducing Locally

1. Install dependencies (`Python >= 3.10`):
   ```bash
   pip install -e .
   ```
2. Run the entire pipeline (automatically downloads `khipu.db` from OKR if absent) and verify all invariants:
   ```bash
   python src/run_all.py --download-db
   python -m unittest discover -s tests -v
   ```

---

## Author & Research Lab

- **Lead Researcher:** Maria Contreras (ORCID: [0009-0003-0749-4971](https://orcid.org/0009-0003-0749-4971))
- **Lab:** **Disentangle Lab**
- **License:** Code and analysis released under the [Apache License 2.0](LICENSE) (see also [NOTICE](NOTICE)).
- **Source Data:** Public `khipu.db` from the **Open Khipu Repository (OKR)**. Recommended citation: https://doi.org/10.5281/zenodo.18025748
