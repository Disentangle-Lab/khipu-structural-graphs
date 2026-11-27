"""Frente 1.2 — Preservation control (cord.TERMINATION == 'B' broken vs. intact cords)."""

import sqlite3
from pathlib import Path
import numpy as np
import pandas as pd
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs, perm_test_mean_gt_zero
from run_h2 import extract_cord_table, paired_khipu_compare
from run_h3 import build_khipu_profiles, kruskal_wallis_perm


def main():
    rng = np.random.default_rng(42)
    graphs, khipu, _, regions_dc, archive_dc = load_enriched_graphs(DB_PATH)
    df_c = extract_cord_table(graphs)

    with sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True) as con:
        term = pd.read_sql("SELECT CORD_ID, TERMINATION FROM cord", con)
    term["TERM"] = term["TERMINATION"].fillna("").astype(str).str.strip().replace("", "NA")
    term["is_broken"] = term["TERM"].isin(["B", "R"])  # Broken or ravelled
    term["is_strictly_broken"] = term["TERM"] == "B"

    df = df_c.merge(term[["CORD_ID", "TERM", "is_broken", "is_strictly_broken"]], left_on="cord_id", right_on="CORD_ID", how="left")
    prof = build_khipu_profiles(graphs, khipu, regions_dc, archive_dc)
    df = df.merge(prof[["KHIPU_ID", "region", "site_group"]], left_on="khipu_id", right_on="KHIPU_ID", how="left")

    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)

    print("=== FRENTE 1.2: PRESERVATION CONTROL (BROKEN vs. INTACT CORDS) ===\n")
    print(f"Total cords: {len(df):,} | Strictly broken ('B'): {int(df['is_strictly_broken'].sum()):,} "
          f"({100 * df['is_strictly_broken'].mean():.1f}%) | Broken or ravelled ('B'/'R'): "
          f"{int(df['is_broken'].sum()):,} ({100 * df['is_broken'].mean():.1f}%)")

    # 1. Broken rates by archaeological site & hierarchy plane
    major_sites = ["Puruchuco", "Pachacamac", "Ica/Circum-Ica", "Incahuasi", "Leymebamba"]
    site_pres = df[df["site_group"].isin(major_sites)].groupby("site_group").agg(
        cords=("cord_id", "size"),
        pct_broken_B=("is_strictly_broken", lambda s: round(100 * s.mean(), 1)),
        pct_broken_BR=("is_broken", lambda s: round(100 * s.mean(), 1)),
        knot_all=("has_knots", lambda s: round(100 * s.mean(), 1)),
        knot_intact_only=("has_knots", lambda s: round(100 * s[~df.loc[s.index, "is_broken"]].mean(), 1)),
    ).loc[major_sites]
    print("\n--- Broken cord rates and knotting (all vs. intact-only) by site ---")
    print(site_pres.to_string())

    # 2. Within-khipu impact of being broken on knotting
    intact_vs_broken = pd.DataFrame([
        {"comparison": "Intact vs. Broken('B') -> has_knots", **paired_khipu_compare(df, ~df["is_strictly_broken"], df["is_strictly_broken"], "has_knots", rng)},
        {"comparison": "Intact vs. Broken('B') -> n_knots | knotted", **paired_khipu_compare(df[df["has_knots"]], ~df[df["has_knots"]]["is_strictly_broken"], df[df["has_knots"]]["is_strictly_broken"], "n_knots", rng)},
    ])
    print("\n--- Direct preservation effect (paired within-khipu) ---")
    print(intact_vs_broken.to_string(index=False))

    # 3. Re-run core H2 tests on INTACT-ONLY cords (TERMINATION not in {'B', 'R'})
    intact = df[~df["is_broken"]].copy()
    l1_i = intact[intact["lvl_grp"] == "pendant_L1"].copy()
    l1_i["is_first"] = l1_i["cluster_ordinal"] == 1

    h2_robust = pd.DataFrame([
        {"test_intact_only": lbl, **paired_khipu_compare(sdf, ma, mb, col, rng)}
        for lbl, sdf, ma, mb, col in [
            ("L1 vs. Subsidiary -> has_knots", intact, intact["lvl_grp"] == "pendant_L1", intact["lvl_grp"] == "subsidiary_L2plus", "has_knots"),
            ("L1 vs. Subsidiary -> n_knots | knotted", intact[intact["has_knots"]], intact[intact["has_knots"]]["lvl_grp"] == "pendant_L1", intact[intact["has_knots"]]["lvl_grp"] == "subsidiary_L2plus", "n_knots"),
            ("Top vs. L1 -> n_knots | knotted", intact[intact["has_knots"]], intact[intact["has_knots"]]["lvl_grp"] == "top_le0", intact[intact["has_knots"]]["lvl_grp"] == "pendant_L1", "n_knots"),
            ("Branching L1 vs. Leaf -> has_knots", l1_i, l1_i["has_subs"], ~l1_i["has_subs"], "has_knots"),
            ("Branching L1 vs. Leaf -> n_knots | knotted", l1_i[l1_i["has_knots"]], l1_i[l1_i["has_knots"]]["has_subs"], ~l1_i[l1_i["has_knots"]]["has_subs"], "n_knots"),
            ("Banded vs. Monochrome -> has_knots", intact[intact["primary_color"].notna()], intact[intact["primary_color"].notna()]["is_banded"], ~intact[intact["primary_color"].notna()]["is_banded"], "has_knots"),
            ("First in cluster vs. Rest -> has_knots (L1)", l1_i[l1_i["cluster_id"].notna()], l1_i[l1_i["cluster_id"].notna()]["is_first"], ~l1_i[l1_i["cluster_id"].notna()]["is_first"], "has_knots"),
        ]
    ])
    print("\n--- H2 robustness check on INTACT cords only (excluding 'B' and 'R') ---")
    print(h2_robust.to_string(index=False))

    # 4. H3 site knotting Kruskal-Wallis on intact cords only (>=5 intact cords per khipu)
    per_k_intact = intact.groupby("khipu_id").agg(
        n_intact=("cord_id", "size"),
        knot_frac_intact=("has_knots", "mean"),
        mean_knots_intact=("n_knots", lambda s: s[s > 0].mean() if (s > 0).any() else np.nan),
    ).reset_index().merge(prof[["KHIPU_ID", "site_group"]], left_on="khipu_id", right_on="KHIPU_ID")

    sub_s = per_k_intact[per_k_intact["site_group"].isin(major_sites) & (per_k_intact["n_intact"] >= 5)]
    h3_pres_rows = []
    for col in ["knot_frac_intact", "mean_knots_intact"]:
        s = sub_s.dropna(subset=[col])
        grps = [s.loc[s["site_group"] == st, col].values for st in major_sites]
        H, eps2, pval = kruskal_wallis_perm(grps, n_perm=5000, rng=rng)
        h3_pres_rows.append({
            "metric_intact_only": col, "N": len(s),
            **{st: round(float(np.median(g)), 3) for st, g in zip(major_sites, grps)},
            "H": round(H, 2), "eps2": round(eps2, 4), "p_perm": round(pval, 5),
        })
    df_h3_pres = pd.DataFrame(h3_pres_rows)
    print("\n--- H3 site knotting differences on INTACT cords only ---")
    print(df_h3_pres.to_string(index=False))

    site_pres.reset_index().to_csv(OUT_DIR / "f1_2_preservation_by_site.csv", index=False)
    h2_robust.to_csv(OUT_DIR / "f1_2_h2_intact_robustness.csv", index=False)
    df_h3_pres.to_csv(OUT_DIR / "f1_2_h3_intact_sites.csv", index=False)


if __name__ == "__main__":
    main()
