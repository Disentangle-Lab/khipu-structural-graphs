"""Ruta B1 — Deep-dive on all 110 non-zero top cords (exact sums, broken-cord deficits, color-filtered sums, multi-cluster spans)."""

import sqlite3
from pathlib import Path
import numpy as np
import pandas as pd
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs
from run_f1_1_decimals_sums import load_decimal_values


def main():
    rng = np.random.default_rng(42)
    graphs, khipu, _, _, _ = load_enriched_graphs(DB_PATH)
    df = load_decimal_values(DB_PATH)
    km_map = khipu.set_index("KHIPU_ID")[["OKR_NUM", "INVESTIGATOR_NUM", "PROVENANCE"]].to_dict("index")

    # Attach primary_color from enriched graphs
    col_map = {}
    for kid, g in graphs.items():
        for _, d in g.nodes(data=True):
            if d.get("kind") == "cord":
                col_map[d["cord_id"]] = d.get("primary_color")
    df["primary_color"] = df["CORD_ID"].map(col_map)
    df["is_damaged"] = ~df["is_intact"]

    all_tops_l1 = df[df["CORD_LEVEL"] == -1]
    nz_tops = all_tops_l1[all_tops_l1["cord_val"] > 0]
    print("=== RUTA B1: DEEP-DIVE ON TOP CORDS (CORD_LEVEL = -1) ===\n")
    print(f"Total level -1 top cords: {len(all_tops_l1)} across {all_tops_l1['KHIPU_ID'].nunique()} khipus "
          f"| Non-zero: {len(nz_tops)} across {nz_tops['KHIPU_ID'].nunique()} khipus "
          f"| Zero/unknotted: {len(all_tops_l1) - len(nz_tops)}\n")

    records = []
    # Data for permutation nulls on color-filtered & multi-cluster rules
    perm_color_data = []
    perm_multi_data = []

    for kid, grp in df[df["KHIPU_ID"].isin(nz_tops["KHIPU_ID"].unique())].groupby("KHIPU_ID"):
        l1 = grp[grp["CORD_LEVEL"] == 1].sort_values("CORD_ORDINAL")
        tops = grp[(grp["CORD_LEVEL"] == -1) & (grp["cord_val"] > 0)].sort_values("CORD_ORDINAL")
        sub_by_parent = grp[grp["CORD_LEVEL"] >= 2].groupby("PENDANT_FROM")["cord_val"].sum().to_dict()
        l1 = l1.assign(tot_val=l1["cord_val"] + l1["CORD_ID"].map(sub_by_parent).fillna(0).astype(int))

        # Build ordered pendant clusters
        cl_df = l1[l1["cc_ord"].notna()].groupby("cc_ord").agg(
            l1_sum=("cord_val", "sum"),
            tot_sum=("tot_val", "sum"),
            n_cords=("CORD_ID", "size"),
            n_damaged=("is_damaged", "sum"),
        ).sort_index()
        pend_ords = cl_df.index.tolist()
        ord_to_pos = {o: i for i, o in enumerate(pend_ords)}

        # Color sums per cluster and khipu-wide
        cl_col_sums = l1[l1["cc_ord"].notna() & l1["primary_color"].notna()].groupby(["cc_ord", "primary_color"])["cord_val"].sum().to_dict()
        k_col_sums = l1[l1["primary_color"].notna()].groupby("primary_color")["cord_val"].sum().to_dict()

        # Check top-cord groups (multiple top cords sharing the same cc_ord!)
        top_cluster_sizes = tops.groupby("cc_ord").size().to_dict()

        meta = km_map.get(kid, {})
        for _, t in tops.iterrows():
            tv = int(t["cord_val"])
            t_ord = t["cc_ord"]
            t_col = t["primary_color"]
            t_cl_sz = int(top_cluster_sizes.get(t_ord, 1)) if pd.notna(t_ord) else 1

            prev_ord = max([o for o in pend_ords if o < t_ord], default=None) if pd.notna(t_ord) else None
            next_ord = min([o for o in pend_ords if o > t_ord], default=None) if pd.notna(t_ord) else None

            # 1. Exact adjacent cluster match
            adj_cands = []
            for o in (prev_ord, next_ord):
                if o is not None:
                    adj_cands.append((o, int(cl_df.loc[o, "l1_sum"]), int(cl_df.loc[o, "tot_sum"]), int(cl_df.loc[o, "n_damaged"]), int(cl_df.loc[o, "n_cords"])))
            exact_adj = any(tv in (s1, s2) and tv > 0 for _, s1, s2, _, _ in adj_cands)

            # Closest adjacent cluster for deficit / preservation analysis
            if adj_cands:
                best_adj = min(adj_cands, key=lambda x: abs(tv - x[1]))
                adj_sum, adj_dmg, adj_nc = best_adj[1], best_adj[3], best_adj[4]
                rel_err = abs(tv - adj_sum) / tv if tv > 0 else np.nan
                deficit = tv - adj_sum  # positive means top_val > cluster sum (consistent with lost knots on broken cords!)
            else:
                adj_sum, adj_dmg, adj_nc, rel_err, deficit = np.nan, 0, 0, np.nan, np.nan

            # 2. Same-color subset sum (adjacent cluster OR whole khipu)
            color_adj_hit = False
            color_khipu_hit = False
            if pd.notna(t_col) and t_col != "":
                for o in (prev_ord, next_ord):
                    if o is not None and cl_col_sums.get((o, t_col), -1) == tv:
                        color_adj_hit = True
                if k_col_sums.get(t_col, -1) == tv:
                    color_khipu_hit = True
                perm_color_data.append((tv, t_col, prev_ord, next_ord, cl_col_sums, k_col_sums, list(k_col_sums.keys())))

            # 3. Multi-cluster consecutive sum (2..6 consecutive clusters before or after) + grand total
            multi_hit = False
            multi_k = None
            for anchor, direction in [(prev_ord, -1), (next_ord, 1)]:
                if anchor is None:
                    continue
                pos = ord_to_pos[anchor]
                running = 0
                for step in range(6):
                    idx = pos + direction * step
                    if idx < 0 or idx >= len(pend_ords):
                        break
                    running += int(cl_df.iloc[idx]["l1_sum"])
                    if step >= 1 and running == tv:
                        multi_hit = True
                        multi_k = step + 1
                        break
            grand_hit = (int(l1["cord_val"].sum()) == tv) or (int(l1["tot_val"].sum()) == tv)
            if len(pend_ords) >= 3:
                perm_multi_data.append((tv, prev_ord, next_ord, ord_to_pos, cl_df["l1_sum"].values))

            # 4. Hierarchical classification (mutually exclusive priority)
            if exact_adj:
                category = "1_Exact_adjacent_cluster"
            elif grand_hit:
                category = "2_Exact_grand_total"
            elif color_adj_hit or color_khipu_hit:
                category = "3_Exact_same_color_subset"
            elif multi_hit:
                category = "4_Exact_multi_cluster_2to6"
            elif (not np.isnan(deficit)) and (deficit > 0) and (adj_dmg > 0) and (rel_err <= 0.35):
                category = "5_Near_sum_with_broken_cords"
            elif t_cl_sz >= 3:
                category = "6_Multi_topcord_bundle"
            else:
                category = "7_Unexplained_or_non_summing"

            records.append({
                "KHIPU_ID": int(kid),
                "OKR_NUM": meta.get("OKR_NUM", ""),
                "INV": meta.get("INVESTIGATOR_NUM", ""),
                "PROVENANCE": str(meta.get("PROVENANCE") or "")[:18],
                "CORD_ID": int(t["CORD_ID"]),
                "top_val": tv,
                "top_color": t_col,
                "top_cluster_size": t_cl_sz,
                "closest_adj_sum": adj_sum,
                "deficit_top_minus_adj": deficit,
                "rel_err": round(rel_err, 3) if pd.notna(rel_err) else np.nan,
                "adj_n_damaged": adj_dmg,
                "adj_has_damaged": int(adj_dmg > 0),
                "exact_adj": int(exact_adj),
                "color_hit": int(color_adj_hit or color_khipu_hit),
                "multi_hit": int(multi_hit),
                "multi_k": multi_k,
                "category": category,
            })

    res = pd.DataFrame(records)
    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)

    print(f"--- B1a. Exhaustive taxonomy of all {len(res)} non-zero top cords ---")
    vc = res["category"].value_counts().sort_index()
    for cat, n in vc.items():
        print(f"  {cat:<32}: {n:>3} ({100 * n / len(res):5.1f}%)")

    # Test preservation hypothesis on non-exact-adjacent top cords with L1 clusters (68 of 73)
    n_non_exact_all = int((res["exact_adj"] == 0).sum())
    non_exact = res[res["exact_adj"] == 0].dropna(subset=["deficit_top_minus_adj"])
    dmg_grp = non_exact[non_exact["adj_has_damaged"] == 1]
    int_grp = non_exact[non_exact["adj_has_damaged"] == 0]
    print(f"\n--- B1b. Preservation deficit test on the {len(non_exact)} non-exact top cords with L1 clusters (of {n_non_exact_all} non-exact) ---")
    print(f"Adjacent cluster HAS damaged cords (n={len(dmg_grp)}): "
          f"top_val > adj_sum in {100 * (dmg_grp['deficit_top_minus_adj'] > 0).mean():.1f}% | "
          f"within 25% of sum: {100 * (dmg_grp['rel_err'] <= 0.25).mean():.1f}%")
    print(f"Adjacent cluster 100% INTACT       (n={len(int_grp)}): "
          f"top_val > adj_sum in {100 * (int_grp['deficit_top_minus_adj'] > 0).mean():.1f}% | "
          f"within 25% of sum: {100 * (int_grp['rel_err'] <= 0.25).mean():.1f}%")

    # Permutation null for multi-cluster (2..6) hits among non-exact top cords
    obs_multi_nonexact = int(res[(res["exact_adj"] == 0) & (res["multi_hit"] == 1)].shape[0])
    obs_multi_all = int(res["multi_hit"].sum())
    null_multi = []
    for _ in range(1000):
        hits = 0
        for tv, po, no, o2p, vals in perm_multi_data:
            pv = rng.permutation(vals)
            hit = False
            for anchor, direction in [(po, -1), (no, 1)]:
                if anchor is None:
                    continue
                pos = o2p[anchor]
                run = 0
                for step in range(6):
                    idx = pos + direction * step
                    if idx < 0 or idx >= len(pv):
                        break
                    run += int(pv[idx])
                    if step >= 1 and run == tv:
                        hit = True
                        break
            hits += int(hit)
        null_multi.append(hits)
    p_multi = (np.sum(np.array(null_multi) >= obs_multi_all) + 1) / 1001
    print(f"\n--- B1c. Multi-cluster (2..6 clusters) & color-filtered sum checks ---")
    print(f"Multi-cluster exact matches (all): {obs_multi_all} (among non-exact-adj: {obs_multi_nonexact}) "
          f"| Permutation null mean: {np.mean(null_multi):.2f} | p_perm = {p_multi:.4f}")
    print(f"Exact same-color subset matches (all): {int(res['color_hit'].sum())} "
          f"(among non-exact-adj: {int(res[(res['exact_adj'] == 0) & (res['color_hit'] == 1)].shape[0])})")

    # Per-khipu breakdown of all 20 khipus with non-zero top cords
    per_k = res.groupby(["KHIPU_ID", "OKR_NUM", "INV", "PROVENANCE"]).agg(
        n_tops=("CORD_ID", "size"),
        exact_adj=("exact_adj", "sum"),
        color_hit=("color_hit", "sum"),
        multi_hit=("multi_hit", "sum"),
        max_top_cluster_sz=("top_cluster_size", "max"),
        pct_adj_damaged=("adj_has_damaged", lambda s: round(100 * s.mean(), 0)),
    ).reset_index().sort_values(["exact_adj", "n_tops"], ascending=[False, False])
    print("\n--- B1d. Per-khipu summary of all 20 khipus with non-zero top cords ---")
    print(per_k.to_string(index=False))

    res.to_csv(OUT_DIR / "b1_topcords_taxonomy.csv", index=False)
    per_k.to_csv(OUT_DIR / "b1_topcords_by_khipu.csv", index=False)


if __name__ == "__main__":
    main()
