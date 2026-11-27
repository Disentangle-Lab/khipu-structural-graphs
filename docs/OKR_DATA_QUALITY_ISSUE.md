# Draft Technical Issue for `khipulab/open-khipu-repository`

> **Status:** Ready-to-post constructive data-quality report prepared by **Maria Contreras (Disentangle Lab)** during a corpus-scale relational graph audit of `data/khipu.db` (OKR release DOI: `10.5281/zenodo.18025748`).

---

**Suggested Title:** `Data integrity audit of khipu.db: duplicate primary_cord rows, consecutive ATTACHED_TO_ID drag-downs, and orphan knot/color foreign keys`

**Body:**

Hello OKR maintainers — first, thank you for making the Open Khipu Repository publicly available in SQLite format! While building a reproducible graph-theoretic analysis across all 619 khipus in `data/khipu.db`, we ran a full relational integrity audit and found four specific database anomalies that may affect downstream computational analyses. Sharing them here with minimal SQL queries to reproduce each case.

### 1. Duplicate rows in `primary_cord` (633 rows vs. 619 unique khipus/PCORD_IDs)
Every khipu in `khipu_main` (`N = 619`) maps 1:1 to a unique `PCORD_ID` (`N = 619`), yet `primary_cord` has **633 rows** (+14 extra rows across 8 khipus):
- **2 exact duplicate rows** on `KHIPU_ID = 1000555` (`KH0480` / `UR244`, `PCORD_ID = 1000539`): 3 rows identical across every column (`ATTACHED_TO_ID = 1000548`).
- **12 multi-row entries** on `1000010` (`UR015`) and `1000110`–`1000115`, where the *only* differing column is `ATTACHED_TO_ID`. Storing inter-khipu attachments in a separate `primary_cord_attachment(KHIPU_ID, ATTACHED_TO_ID)` junction table would preserve the 1:1 primary key on `primary_cord`.

```sql
SELECT KHIPU_ID, PCORD_ID, COUNT(*) AS n_rows, COUNT(DISTINCT ATTACHED_TO_ID) AS n_targets
FROM primary_cord
GROUP BY KHIPU_ID, PCORD_ID
HAVING COUNT(*) > 1;
```

### 2. Consecutive `ATTACHED_TO_ID` drag-down artifacts (13 of 41 unique inter-khipu links)
Cross-checking all 41 unique `(KHIPU_ID, ATTACHED_TO_ID)` pairs against `primary_cord.NOTES`, `khipu_main.NOTES`, `MUSEUM_NUM`, and `PROVENANCE` shows 28 confirmed physical attachments and **13 likely drag-down/import artifacts** where consecutive `KHIPU_ID`s repeat the preceding khipu's exact `ATTACHED_TO_ID` set across unrelated provenances and museum collections:
- `1000112` (`AS137`, Chuquitanta), `1000113` (`UR1138`, Ica), `1000114` (`AS139`, Pachacamac), and `1000115` (`UR1140`, Nazca) all carry `[1000106, 1000107, 1000110]` (`UR1033B`, `UR1033C`, `UR1033F`), identical to `1000111` (`UR1033G`) immediately before them (12 edges).
- `1000137` (`UR1163`, `VA42587`, Pachacamac) carries `ATTACHED_TO_ID = 1000135` (`UR1162A`, `VA47106B`, Ica), identical to `1000136` (`UR1162B`, Ica) immediately before it (1 edge).

```sql
SELECT p.KHIPU_ID, k.INVESTIGATOR_NUM, k.MUSEUM_NUM, k.PROVENANCE, p.ATTACHED_TO_ID
FROM primary_cord p
JOIN khipu_main k ON p.KHIPU_ID = k.KHIPU_ID
WHERE p.KHIPU_ID IN (1000111, 1000112, 1000113, 1000114, 1000115, 1000136, 1000137)
ORDER BY p.KHIPU_ID, p.ATTACHED_TO_ID;
```

### 3. Orphan foreign keys in `knot` and `ascher_cord_color`
- **`knot`:** 526 of 110,677 rows reference a `CORD_ID` not present in `cord`.
- **`ascher_cord_color`:** ~330 distinct `CORD_ID`s with `PCORD_FLAG = 0` are absent from `cord`, and 106 rows have empty `FULL_COLOR = ''`.

```sql
SELECT COUNT(*) AS orphan_knots
FROM knot k LEFT JOIN cord c ON k.CORD_ID = c.CORD_ID
WHERE c.CORD_ID IS NULL;
```

### 4. Unresolved level-1 `PENDANT_FROM` pointers (307 cords, 0.56%)
- **19 level-1 cords** on `1000413`, `1000491`, `1000501`, and `1000504` store their own `KHIPU_ID` in `PENDANT_FROM` instead of their `PCORD_ID` (`1000398`, `1000474`, `1000485`, `1000488`). Because those numeric IDs happen to exist as `PCORD_ID`s of *other* khipus (`1000428`, `1000507`, `1000517`, `1000520`), naive joins on `PENDANT_FROM = PCORD_ID` without scoping by `KHIPU_ID` silently create cross-khipu edges.
- **270 level-1 cords** across 2 single-primary-cord khipus (`1000564` and `1000588`) have `PENDANT_FROM = 0` or `NULL`.

Happy to provide the full audit CSVs (`auditoria_primary_cord.csv`, `c2_enlaces_interquipu.csv`) or open a documentation PR if helpful!
