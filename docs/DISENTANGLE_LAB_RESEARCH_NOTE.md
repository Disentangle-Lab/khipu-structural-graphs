# Structural Graphs of Andean Khipus: Chromatic Grammars, Decimal Summation, and Preservation Controls Across the Open Khipu Repository

**Author:** Maria Contreras  
**Affiliation:** Disentangle Lab  
**Repository:** https://github.com/Disentangle-Lab/khipu-structural-graphs  
**Date:** November 2026  

---

## Abstract

Andean khipus are knotted-cord recording devices whose information architecture combines hierarchical cord suspension, linear ordering, physical clustering, color coding, attachment polarity, and decimal knotting. Using the public Open Khipu Repository (`khipu.db`, 619 khipus, 54,403 cords, 110,151 valid knots), we formulate each khipu as a typed directed graph separating hierarchical suspension (`suspends_from`), top-cord attachment (`top_cord_of`), and cluster-annotated sibling adjacency (`next_to`), paired with within-khipu permutation null models and physical preservation controls.

We establish six reproducible corpus-scale findings:
1. **Relational integrity:** Every khipu maps 1:1 to a unique `PCORD_ID` (the 14 extra `primary_cord` rows represent 12 inter-khipu attachment duplicates and 2 exact duplicates), while forensic cross-checking separates 28 genuine physical inter-khipu links (13 linked assemblies) from 13 consecutive database drag-down artifacts.
2. **Cluster-boundary homophily:** Adjacent pendants within the same cluster share primary color **+13.6 pp** above the within-khipu null (`p = 0.0002`, `n = 525`), dropping **−19.3 pp** across cluster boundaries to **−4.9 pp below chance** (statistically significant anti-homophily). Knotting status is strongly coupled vertically between parent and subsidiary cords (**+20.7 pp**, `p = 0.0002`).
3. **Two orthogonal information architectures:** Over 76% of eligible khipus (`n = 467`) fall into three statistically significant chromatic grammars. **Seriated (`A-B-C`) khipus** (`31.5%`, dominant at Puruchuco `55.6%` and Pachacamac `47.8%`) exhibit **4× lower subsidiary branching** (`4.6%` vs. `19.9%`), **57.1%** exact AHU cluster-template repetition, and high position→color excess NMI (`+0.273`), functioning as fixed-schema relational tables; **Color-banded khipus** (`35.5%`) exhibit high Markovian color-transition NMI (`+0.345`), zero position→color NMI (`−0.029`), and heavy vertical branching.
4. **Decimal summation:** Decoding `36,987 / 37,082` knotted cords (`99.74%`) via `knot.knot_value_type` shows that **35.2% (`37/105`) of non-zero top cords** equal the exact decimal sum of the immediately adjacent pendant cluster (**>5×** above the within-khipu cluster-sum null of `7.17`, `p = 0.0010`), alongside a steep magnitude gradient (top cords median `50` > L1 pendants `14` > subsidiaries `4`).
5. **Preservation & survivorship controls:** Broken/ravelled cords (`21.3%` corpus-wide; `48.8%` at Incahuasi) lose **−35.7 pp** in knotting probability (`p = 0.0002`). Controlling for intact cords eliminates an apparent `+7.3 pp` knotting excess on multi-band cords (`+1.3 pp, p = 0.58`, exposing survivorship bias) while confirming all core structural effects (`Branching L1 > Leaf +11.8 pp`, `First-in-cluster < Rest −3.7 pp`, and intact Incahuasi knotting `85.6%`).
6. **Linked-khipu workshop coherence:** Confirmed physically linked khipus nearly double color-palette Jaccard similarity (`0.488` vs. `0.253`, `p = 0.0005`) and cut topological distance (`1.68` vs. `2.64`, `p = 0.0005`) relative to random pairs from the *same* archaeological site.

---

## 1. Introduction

Quantitative study of Inka and colonial-era khipus has historically relied either on close manual analysis of individual archives (e.g., Ascher & Ascher 1981; Urton & Brezine 2005) or on flat tabular aggregations across cords. Treating each khipu explicitly as a **typed directed graph** enables corpus-scale statistical tests of structural hypotheses while respecting two critical methodological constraints of archaeological repositories:

1. **Extreme size skew:** Khipus in the Open Khipu Repository range from `0` to `1,831` cords (`mean = 87.9`, `median = 42`). Pooled edge-level statistics can therefore be dominated by a handful of giant specimens. Throughout this study we pair corpus-level summaries with **within-khipu macro averages and within-khipu permutation null models**, weighting each qualifying khipu equally.
2. **Database, preservation, and cataloger artifacts:** Heterogeneous museum curation introduces orphan foreign keys, broken cords (`TERMINATION = 'B'`), and uneven recorder coverage (`CREATED_BY`). Auditing these confounders explicitly before hypothesis testing is essential to separate genuine Andean recording structure from archive artifacts.

---

## 2. Corpus Audit & Graph Formulation

### 2.1 Relational Integrity Audit
From `khipu.db` (DOI `10.5281/zenodo.18025748`), we verified:
- **619 khipus**, **54,403 cords** (globally unique `CORD_ID`), **110,151 valid knots** (+ 526 orphan knots excluded), and **52,875 cords with non-empty `FULL_COLOR`** (97.2%; ~330 orphan color IDs and 106 empty color strings excluded; 1,924 cords carry 2–5 longitudinal color bands).
- **Parent resolution (`PENDANT_FROM`):** `54,096 / 54,403` cords (`99.44%`) resolve cleanly (`38,717` to `primary_cord`, `15,379` to parent `cord`, `0` ambiguous collisions, `0` cycles, `0` multi-parent nodes). Unresolved cords (`307`, `0.56%`) decompose into `270` level-1 `null_parent` rows on 2 single-primary-cord khipus (`1000564`, `1000588`), `19` level-1 `cross_khipu` rows storing their own `KHIPU_ID` instead of `PCORD_ID`, and `18` `missing_target` pointers. Strict vs. level-1 imputed sensitivity analysis shifts corpus mean depth by only `0.007` (`2.945` → `2.952`).
- **`primary_cord` deduplication:** All 619 khipus have a strict 1:1 `PCORD_ID`. The 14 extra rows (`633 - 619`) split into 12 rows encoding multiple `ATTACHED_TO_ID` links on 7 khipus (`1000010`, `1000110`–`1000115`) and 2 exact duplicate rows on `1000555` (`KH0480` / `UR244`).

### 2.2 Typed Directed Graph Model
For each khipu $k \in \{1, \dots, 619\}$, we construct $G_k = (V_k, E_k)$ with:
- **Nodes:** root `khipu`, deduplicated `primary_cord`, and `cord` nodes annotated with `level_flag`, `plane` (`pendant` for `CORD_LEVEL > 0`, `top` for `CORD_LEVEL <= 0`), `cluster_id`, `cluster_ordinal`, `attachment_type` (`R`, `V`, `U`, `NA`), `twist` (`S`, `Z`, `U`, `NA`), `primary_color`, `color_bands`, `is_banded`, `has_knots`, `n_knots`, `n_S`, `n_L`, `n_E`, `dominant_knot_dir`, decoded decimal value (`knot.knot_value_type`), and `TERMINATION`.
- **Edges:** `has_primary_cord` (`khipu → primary_cord`), `suspends_from` (parent → hanging cord), `top_cord_of` (`primary_cord → top cord`), `unresolved_parent` (excluded from tree depth), and `next_to` (sibling ordering stratified strictly by `(parent, plane)` with `0` top/pendant mixing, tagged `intra` vs. `inter` cluster boundary).

---

## 3. Results

### 3.1 Structural Homophily & Cluster Boundaries (Hypothesis 1)
For any sequence of $N$ valid level-1 pendants in khipu $k$ with attribute counts $\{n_c\}$, the exact expected match rate under a uniform random permutation of attribute labels along the sequence is $p_{\text{null}, k} = \frac{\sum_c n_c (n_c - 1)}{N(N - 1)}$. For vertical `suspends_from` edges, the exact level-stratified null matches parent marginals against subsidiary marginals: $p_{\text{vert}, k} = \sum_c P_{\text{parent}}(c)\,P_{\text{child}}(c)$.

![Structural Homophily and Cluster Boundary Drops](../figures/fig1_homophily_clusters.png)

- **Color (`primary_color`):** Intra-cluster `next_to` edges show **+13.6 pp** excess homophily (`45.5%` vs. `31.9%`, `p = 0.0002`, `n = 525`). Inter-cluster boundary edges drop to **26.9%**, significantly *below* the within-khipu null (**−4.9 pp**, `p = 0.0002`, `n = 476`), yielding a paired boundary drop of **−19.3 pp** (`n = 471`, `p = 0.0002`).
- **Attachment (`R`/`V`):** Strong intra-cluster homophily (**+14.5 pp**, `p = 0.0002`, `n = 143`) persists at reduced strength across cluster boundaries (**+5.7 pp**, `p = 0.0092`, `n = 138`), indicating multi-cluster attachment runs.
- **Vertical coupling (`suspends_from`):** Knotting status couples strongly from parent to subsidiary (**+20.7 pp**, `65.8%` vs. `45.1%`, `p = 0.0002`, `n = 172`), while primary color shows mild vertical inheritance (**+4.6 pp**, `p = 0.0002`, `n = 285`).

### 3.2 Hierarchical Plane, Binary Coding & Knotting (Hypothesis 2)

![Knot Composition and Paired Within-Khipu Effects](../figures/fig2_knots_hierarchy.png)

- **Hierarchical magnitude gradient:** Paired within-khipu knot counts (conditional on knotting) follow **top cords (`3.79`) > L1 pendants (`3.35`) > subsidiaries (`2.16`)** (`p ≤ 0.0008`), accompanied by a compositional shift from `85.4%` single knots (`S`) on top cords to `14.6%` figure-eight knots (`E`) on subsidiaries (`5.7%` on L1, `1.2%` on top cords).
- **Binary signals (`R`/`V` and twist `S`/`Z` vs. knot direction `S`/`Z`):** Twist vs. knot direction is null (`MH-OR = 1.02`, `p = 1.00`). Attachment `R`/`V` vs. knot direction shows no consistent corpus-wide polarity: pooled `OR = 1.10`, Mantel-Haenszel `MH-OR = 0.78` (`p = 0.012`), macro within-khipu mean `+0.8 pp` (`95% CI [-2.9, +4.3] pp`, `p = 0.68`, `n = 132`).
- **Branching pendants & cluster openers:** Level-1 pendants carrying subsidiaries are markedly more likely to carry knots than leaves in the same khipu (`+14.5 pp` all cords; `+11.8 pp` intact-only, `p = 0.0002`), whereas the first cord of a cluster is slightly less knotted (`−2.8 pp` all; `−3.7 pp` intact-only, `p = 0.0006`).

### 3.3 Regional Morphology & Chromatic Grammars (Hypothesis 3)

![Chromatic Grammars and Structural Coupling by Site](../figures/fig3_sites_chromatic.png)

- **Predictive separability (5-fold stratified CV vs. 300 label permutations):** Pure graph topology (`n_cords`, `max_depth`, `subsidiary_frac`, `branching_rate`, `mean_cluster_size`, `has_top_cords`) predicts the 4 official `regions_dc` macro-regions at **43.4%** balanced accuracy (chance `25%`, `p = 0.0033`, `n = 300`) and the 5 major sites at **36.6%** (chance `20%`, `p = 0.0033`, `n = 173`; **47.2%** with coding features).
- **Pan-Andean cluster-size invariant:** `mean_cluster_size` (`median 5.0–5.9` cords) shows no significant difference across macro-regions (`p = 0.39`) or archaeological sites (`p = 0.77`).
- **Automatic chromatic grammar classification (`n = 467`):** Combining intra-cluster excess, within-cluster-permuted cross-cluster positional alignment, and lag-$L \in [2..12]$ autocorrelation classifies `35.5%` as **Color-banded**, `31.5%` as **Seriated (`A-B-C`)**, `9.2%` as **Hybrid (`A-A-B-B`)**, and `23.8%` as **Unstructured**. Seriated khipus concentrate on the Central/South-Central coast (**Puruchuco `55.6%`**, **Pachacamac `47.8%`**, **Ica `41.5%`**) and exhibit **4× lower subsidiary share** (`4.6%` vs. `19.9%`) and minimal top cords (`1.4%` vs. `9.6%`).

### 3.4 Decimal Decoding, Exact Summation & Preservation Controls

![Decimal Top-Cord Sums and Preservation Control](../figures/fig5_decimals_preservation.png)

- **Decimal summation:** Summing positive `knot.knot_value_type` decodes **99.74%** (`36,987 / 37,082`) of knotted cords, revealing medians of **50** (top cords), **14** (L1 pendants), and **4** (subsidiaries). Exactly **37 of 105 non-zero top cords (`35.2%`)** equal the exact decimal sum of the immediately adjacent pendant cluster vs. **7.17** expected under within-khipu permutation (`p = 0.0010`). Among `5,993` knotted parent–subsidiary pairs, `62.6%` satisfy `parent > sum(subs)` (median ratio `0.500`), while non-trivial multi-subsidiary exact partitions (`parent == sum(subs)`) significantly exceed chance (`103` vs. `72.3`, `p = 0.0010`).
- **Preservation controls (`TERMINATION`):** `21.3%` of cords are broken (`B`) or ravelled (`R`), reaching **48.8% at Incahuasi** vs. `2.8%` at Ica. Intact cords are **+35.7 pp** more likely to carry knots (`82.6%` vs. `46.9%`, `n = 459`, `p = 0.0002`). Filtering to intact cords exposes two key corrections:
  1. Incahuasi's knotting rate rises from `70.9%` to **`85.6%`** (khipu median `92.1%`), aligning with Pachacamac (`90.7%`) and Ica (`93.8%`).
  2. The apparent `+7.3 pp` knotting excess on multi-band colored cords **vanishes completely (`+1.3 pp, p = 0.58`)**, proving it was length/preservation survivorship bias.

### 3.5 Inter-Khipu Network, Linked-Pair Similarity & Information Architecture

![Forensic Audit of OKR Inter-Khipu Network](../figures/fig4_interkhipu_network.png)

![Linked-Khipu Similarity and Orthogonal Information Architectures](../figures/fig6_linked_information.png)

- **Inter-khipu assemblies:** Forensic cross-checking splits the 41 `primary_cord.ATTACHED_TO_ID` links into **28 confirmed physical attachments** (38 khipus in 13 assemblies) and **13 false consecutive DB drag-down links** (`1000112`–`1000115`, `1000137`).
- **Workshop coherence:** Confirmed linked khipus exhibit nearly double the color-palette Jaccard overlap (`0.488` vs. `0.253`, `p = 0.0005`) and markedly smaller topological distance (`1.68` vs. `2.64`, `p = 0.0005`) than random pairs drawn from the *same provenance*, without duplicating grand totals (`0/13` identical totals).
- **Subtree motifs & orthogonal information channels:** Canonical AHU rooted-tree hashing across branching L1 pendants confirms pan-corpus motifs `(())` (`64.2%`, `367` khipus), `(()())` (`13.9%`, `200` khipus), `(()()())` (`4.0%`, `107` khipus), and `((()))` (`2.7%`, `78` khipus). A forensic concentration audit reveals that **90.5% of the apparent 8-leaf star spike (`126` cords)** originates from just **two individual khipus** (`1000321 / UR093` = 90 cords, `1000567 / HP038` = 24 cords), ruling out a pan-Andean 8-subsidiary convention. All three finite-sample-corrected NMI channels are highly positive (`p = 0.0002`), sharply separating **Seriated** khipus (`57.1%` cluster-template repetition, `+0.273` position→color NMI) from **Color-banded** khipus (`20.0%` template repetition, `−0.029` position→color NMI, `+0.345` sequential color-transition NMI).

### 3.6 Multivariate Within-Khipu Fixed-Effects Models & Top-Cord Regimes

![Multivariate Within-Khipu Models and Top-Cord Regimes](../figures/fig7_multivariate_topcords.png)

To verify that bivariate structural associations are not artifacts of correlated covariates, we fit two joint within-khipu fixed-effects models with Liang–Zeger khipu-clustered standard errors (all VIFs ≤ 1.43):

- **Model 1A (Within-Khipu FE-Logit → `P(has_knots)`, `N = 50,876`, `G = 491` khipus):** Preservation dominates (`is_intact`: `OR = 6.08` `[4.95, 7.47]`, `+27.7 pp` AME, `p < 10⁻⁶`), followed by carrying subsidiaries (`OR = 2.16`, `+11.8 pp`, `p = 1.5×10⁻⁵`) and being a subsidiary (`OR = 1.99`, `+10.6 pp`, `p = 0.00026`). Multi-band color (`OR = 1.22, p = 0.52`) and Recto/Verso (`OR = 1.27, p = 0.072` in Model 1B, `N = 26,233`) are non-significant under joint control.
- **Model 2A (Within-Khipu FE-OLS → `log10(cord_val)`, `N = 36,984`, `G = 588` khipus, within $R^2 = 0.099$):** Decimal magnitude is `4.04×` higher on top cords (`p < 10⁻⁶`), `1.37×` higher on branching cords (`p = 2×10⁻⁶`), `1.22×` higher on the first cord of a cluster (`p = 0.0028`; `1.37×` in Model 2B, exposing a dual header role: slightly less often knotted, yet significantly larger when knotted), `0.75×` lower on multi-band cords (`p = 0.00057`), and `0.36×` lower on subsidiaries (`p < 10⁻⁶`). Neither intactness (`1.01×, p = 0.81`) nor Recto/Verso (`1.06×, p = 0.51`) shifts conditional decimal magnitude.
- **Two top-cord regimes (`110` non-zero level `-1` top cords across `20` khipus):** Top-cord summation splits cleanly at the *khipu* level into **8 summing khipus (`73` top cords)** — where `50.7%` (`37/73`) match exact adjacent cluster sums and `15.1%` (`11/73`) are near-sums whose adjacent cluster contains damaged cords (`top_val > adj_sum` in `82.4%` of damaged non-exact clusters, `70.6%` within 25% of the sum vs. `39.2%` when intact) — and **12 non-summing khipus (`37` top cords, `0/37` exact adjacent sums)**, including multi-top-cord bundles. Multi-cluster spans (`2..6` clusters) do not exceed permutation chance (`p = 0.17`).

---

## 4. Limitations & Reproducibility

- **Cataloger confounding:** As documented in our `CREATED_BY` audit, `ATTACHMENT_TYPE` (`R`/`V`) coverage varies from `3.4%` at Pachacamac to `100%` at Puruchuco and Leymebamba; cross-site inferences must therefore rely on high-coverage structural, chromatic, and intact-cord knot features.
- **Reproducibility:** All analyses, unit/invariant tests, and figures are fully reproducible from the public OKR `khipu.db` using `python src/run_all.py --download-db` and `python -m unittest discover -s tests -v`.

---

## References

- Ascher, M., & Ascher, R. (1981). *Code of the Quipu: A Study in Media, Mathematics, and Culture*. University of Michigan Press.
- Open Khipu Repository (OKR). *Public SQLite Database (`khipu.db`)*. Zenodo. https://doi.org/10.5281/zenodo.18025748
- Urton, G. (2003). *Signs of the Inka Khipu: Binary Coding in the Andean Knotted-String Records*. University of Texas Press.
- Urton, G., & Brezine, C. J. (2005). Khipu accounting in ancient Peru. *Science*, 309(5737), 1065–1067.
