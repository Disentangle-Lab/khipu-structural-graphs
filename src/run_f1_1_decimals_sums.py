"""Frente 1.1 — Decimal cord decoding from OKR knot.knot_value_type and graph-based sum testing."""

import sqlite3
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs, perm_test_mean_gt_zero


def load_decimal_values(db_path: Path) -> pd.DataFrame:
    with sqlite3.connect(f"file:{db_path}?mode=ro", uri=True) as con:
        knot = pd.read_sql(
            "SELECT CORD_ID, CLUSTER_ID, TYPE_CODE, knot_value_type, NUM_TURNS FROM knot", con
        )
        cord = pd.read_sql(
            """SELECT c.KHIPU_ID, c.CORD_ID, c.CORD_LEVEL, c.CORD_ORDINAL, c.PENDANT_FROM,
                      c.CLUSTER_ID, c.CLUSTER_ORDINAL, c.TERMINATION,
                      cc.ORDINAL AS cc_ord
               FROM cord c
               LEFT JOIN cord_cluster cc ON c.CLUSTER_ID = cc.CLUSTER_ID""",
            con,
        )

    valid_cords = set(cord["CORD_ID"])
    knot = knot[knot["CORD_ID"].isin(valid_cords)].copy()
    knot["val"] = pd.to_numeric(knot["knot_value_type"], errors="coerce").fillna(0).astype(int)
    # Standard decimal knot value: positive knot_value_type summed per cord
    # Also flag cords where any knot has knot_value_type == 0 or non-standard value (e.g., > 0 but unusual)
    k_agg = knot.groupby("CORD_ID").agg(
        cord_val=("val", lambda s: int(s[s > 0].sum())),
        n_knots_raw=("val", "size"),
        n_zero_val=("val", lambda s: int((s <= 0).sum())),
        max_knot_val=("val", "max"),
    ).reset_index()

    df = cord.merge(k_agg, on="CORD_ID", how="left")
    df["cord_val"] = df["cord_val"].fillna(0).astype(int)
    df["n_knots_raw"] = df["n_knots_raw"].fillna(0).astype(int)
    df["has_knots"] = df["n_knots_raw"] > 0
    df["is_intact"] = ~df["TERMINATION"].fillna("").str.strip().isin(["B", "R"])
    return df


def main():
    rng = np.random.default_rng(42)
    graphs, khipu, _, _, _ = load_enriched_graphs(DB_PATH)
    df = load_decimal_values(DB_PATH)
    km_map = khipu.set_index("KHIPU_ID")[["OKR_NUM", "INVESTIGATOR_NUM", "PROVENANCE"]].to_dict("index")

    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)

    print("=== FRENTE 1.1: DECIMAL DECODING & ARITHMETIC SUMS ON THE KHIPU GRAPH ===\n")
    knotted = df[df["has_knots"]]
    print(f"Total cords: {len(df):,} | Knotted cords: {len(knotted):,} | "
          f"Decoded value > 0: {int((df['cord_val'] > 0).sum()):,} ({100 * (df['cord_val'] > 0).sum() / len(knotted):.2f}% of knotted)")

    # 1. Decimal magnitude distribution across hierarchy planes (paired within-khipu on log10(val))
    lvl_summary = []
    for lbl, mask in [
        ("Top cords (level <= 0)", df["CORD_LEVEL"] <= 0),
        ("Level-1 pendants (level = 1)", df["CORD_LEVEL"] == 1),
        ("Subsidiaries (level >= 2)", df["CORD_LEVEL"] >= 2),
    ]:
        s = df[mask & (df["cord_val"] > 0)]["cord_val"]
        lvl_summary.append({
            "plane": lbl,
            "n_nonzero": len(s),
            "median_val": round(float(s.median()), 1),
            "p75_val": round(float(s.quantile(0.75)), 1),
            "p90_val": round(float(s.quantile(0.90)), 1),
            "mean_val": round(float(s.mean()), 1),
            "max_val": int(s.max()),
        })
    df_lvl = pd.DataFrame(lvl_summary)
    print("\n--- 1A. Decoded decimal values by hierarchical plane (cords with value > 0) ---")
    print(df_lvl.to_string(index=False))

    # 2. Top-cord sum testing (CORD_LEVEL == -1 with cord_val > 0)
    # For every top cord cluster at cc_ord, test exact equality against:
    #   (a) preceding pendant cluster (cc_ord - 1)
    #   (b) following pendant cluster (cc_ord + 1)
    #   (c) ALL pendants in the span since previous top cord / until next top cord
    #   (d) ALL L1 pendants in the khipu (grand total)
    # Compare hit rate against 1,000 within-khipu permutations of L1 pendant cluster sums / cord values!
    top_khipus = sorted(df.loc[(df["CORD_LEVEL"] == -1) & (df["cord_val"] > 0), "KHIPU_ID"].unique())
    top_hits = []
    obs_exact_adj = 0
    obs_exact_any = 0
    n_top_tested = 0
    n_khipus_tested = 0
    per_k_top_perm_data = []

    for kid in top_khipus:
        sub = df[df["KHIPU_ID"] == kid]
        l1 = sub[sub["CORD_LEVEL"] == 1]
        tops = sub[(sub["CORD_LEVEL"] == -1) & (sub["cord_val"] > 0)].sort_values("CORD_ORDINAL")
        if len(l1) == 0 or len(tops) == 0:
            continue
        n_khipus_tested += 1

        # Pendant cluster sums indexed by cc_ord (only clusters with L1 pendants)
        cl_sums = l1[l1["cc_ord"].notna()].groupby("cc_ord")["cord_val"].sum().to_dict()
        # Also include subsidiaries under each cluster's L1 pendants
        sub_by_parent = sub[sub["CORD_LEVEL"] >= 2].groupby("PENDANT_FROM")["cord_val"].sum().to_dict()
        l1_with_subs = l1.assign(tot_val=l1["cord_val"] + l1["CORD_ID"].map(sub_by_parent).fillna(0).astype(int))
        cl_sums_with_subs = l1_with_subs[l1_with_subs["cc_ord"].notna()].groupby("cc_ord")["tot_val"].sum().to_dict()

        grand_l1 = int(l1["cord_val"].sum())
        grand_all = int(l1_with_subs["tot_val"].sum())

        # Ordered non-empty pendant cluster ordinals
        pend_ords = sorted(cl_sums.keys())

        # Group top cords at the same cc_ord (sum of top-cord cluster vs individual top cords)
        k_tops_vals = []
        k_adj_targets = []

        for _, t in tops.iterrows():
            tv = int(t["cord_val"])
            t_ord = t["cc_ord"]
            prev_ord = max([o for o in pend_ords if o < t_ord], default=None) if pd.notna(t_ord) else None
            next_ord = min([o for o in pend_ords if o > t_ord], default=None) if pd.notna(t_ord) else None

            cands = {}
            if prev_ord is not None:
                cands["prev_cluster_L1"] = int(cl_sums[prev_ord])
                cands["prev_cluster_L1+sub"] = int(cl_sums_with_subs[prev_ord])
            if next_ord is not None:
                cands["next_cluster_L1"] = int(cl_sums[next_ord])
                cands["next_cluster_L1+sub"] = int(cl_sums_with_subs[next_ord])

            # Check also sum of all L1 pendants whose CORD_ORDINAL < t.CORD_ORDINAL since previous top cord
            prev_top_ords = tops.loc[tops["CORD_ORDINAL"] < t["CORD_ORDINAL"], "CORD_ORDINAL"]
            lo_ord = int(prev_top_ords.max()) if len(prev_top_ords) else -1
            span_l1 = int(l1[(l1["CORD_ORDINAL"] > lo_ord) & (l1["CORD_ORDINAL"] < t["CORD_ORDINAL"])]["cord_val"].sum())
            if span_l1 > 0:
                cands["span_since_prev_top"] = span_l1
            cands["grand_total_L1"] = grand_l1
            cands["grand_total_all"] = grand_all

            matched = [k for k, v in cands.items() if v == tv and v > 0]
            adj_hit = any(k.startswith(("prev_cluster", "next_cluster")) for k in matched)
            any_hit = len(matched) > 0

            n_top_tested += 1
            obs_exact_adj += int(adj_hit)
            obs_exact_any += int(any_hit)
            k_tops_vals.append(tv)
            adj_set = {cands[k] for k in cands if k.startswith(("prev_cluster", "next_cluster"))}
            k_adj_targets.append((prev_ord, next_ord))

            if any_hit:
                meta = km_map.get(kid, {})
                top_hits.append({
                    "KHIPU_ID": int(kid),
                    "OKR_NUM": meta.get("OKR_NUM", ""),
                    "INV": meta.get("INVESTIGATOR_NUM", ""),
                    "PROVENANCE": str(meta.get("PROVENANCE") or "")[:18],
                    "top_cord_id": int(t["CORD_ID"]),
                    "top_val": tv,
                    "matched_rule": ", ".join(matched),
                })

        if cl_sums and k_tops_vals:
            per_k_top_perm_data.append((k_tops_vals, k_adj_targets, cl_sums, cl_sums_with_subs, l1["cord_val"].values))

    # Permutation null for adjacent-cluster exact sum hits: permute cluster sums across clusters within each khipu
    n_perm = 1000
    null_adj_hits = []
    for _ in range(n_perm):
        hits = 0
        for tv_list, targets, cs, cs_sub, _ in per_k_top_perm_data:
            ords = list(cs.keys())
            if len(ords) < 2:
                continue
            perm_ords = rng.permutation(ords)
            map_o = dict(zip(ords, perm_ords))
            for tv, (po, no) in zip(tv_list, targets):
                cset = set()
                if po is not None:
                    mo = map_o[po]
                    cset.add(cs[mo]); cset.add(cs_sub[mo])
                if no is not None:
                    mo = map_o[no]
                    cset.add(cs[mo]); cset.add(cs_sub[mo])
                if tv in cset:
                    hits += 1
        null_adj_hits.append(hits)
    p_top_adj = (np.sum(np.array(null_adj_hits) >= obs_exact_adj) + 1) / (n_perm + 1)

    print(f"\n--- 1B. Top cords (CORD_LEVEL = -1, val > 0): {n_top_tested} top cords across {n_khipus_tested} khipus ---")
    print(f"Exact match to adjacent pendant cluster: {obs_exact_adj}/{n_top_tested} ({100 * obs_exact_adj / max(n_top_tested, 1):.1f}%) "
          f"| Within-khipu null mean: {np.mean(null_adj_hits):.2f} | p_perm = {p_top_adj:.5f}")
    print(f"Exact match to ANY tested rule (adjacent cluster / span / grand total): {obs_exact_any}/{n_top_tested} ({100 * obs_exact_any / max(n_top_tested, 1):.1f}%)")
    df_top_hits = pd.DataFrame(top_hits)
    if len(df_top_hits):
        print("\nSample confirmed exact top-cord sum matches:")
        print(df_top_hits.head(20).to_string(index=False))

    # 3. Parent cord vs. direct subsidiaries sum test (when parent has >= 2 knotted subsidiaries and val > 0)
    # Test: (a) how often parent_val == sum(direct_subs_val) vs. permutation null (shuffling values across parents)
    #       (b) median ratio sum(direct_subs_val) / parent_val
    parent_sub_rows = []
    per_k_ps = defaultdict(list)
    for kid, g in graphs.items():
        val_map = df[df["KHIPU_ID"] == kid].set_index("CORD_ID")["cord_val"].to_dict()
        for n, d in g.nodes(data=True):
            if d.get("kind") != "cord":
                continue
            children = [v for _, v, ed in g.out_edges(n, data=True) if ed["relation"] == "suspends_from"]
            if not children:
                continue
            pv = val_map.get(d["cord_id"], 0)
            cv_list = [val_map.get(g.nodes[ch]["cord_id"], 0) for ch in children]
            csum = sum(cv_list)
            if pv > 0 and csum > 0:
                per_k_ps[kid].append((pv, csum, len(children), sum(x > 0 for x in cv_list)))
                parent_sub_rows.append({
                    "KHIPU_ID": kid, "parent_id": d["cord_id"], "parent_val": pv,
                    "n_subs": len(children), "subs_sum": csum,
                    "exact_equal": int(pv == csum),
                    "parent_gt_subs": int(pv > csum),
                    "ratio_subs_over_parent": csum / pv,
                })
    df_ps = pd.DataFrame(parent_sub_rows)
    # Exact-equality test for >=2 knotted subsidiaries (non-trivial sums)
    df_ps2 = df_ps[df_ps["n_subs"] >= 2]
    obs_ps_eq = int(df_ps2["exact_equal"].sum())
    null_ps_eq = []
    for _ in range(1000):
        eq = 0
        for kid, grp in df_ps2.groupby("KHIPU_ID"):
            if len(grp) < 2:
                continue
            p_perm = rng.permutation(grp["parent_val"].values)
            eq += int(np.sum(p_perm == grp["subs_sum"].values))
        null_ps_eq.append(eq)
    # Only evaluate on khipus with >=2 multi-sub parents for fair permutation null
    multi_k = df_ps2.groupby("KHIPU_ID").filter(lambda x: len(x) >= 2)
    obs_ps_eq_fair = int(multi_k["exact_equal"].sum())
    p_ps_eq = (np.sum(np.array(null_ps_eq) >= obs_ps_eq_fair) + 1) / 1001

    print(f"\n--- 1C. Parent cord vs. direct subsidiaries arithmetic ({len(df_ps):,} knotted parent-sub pairs) ---")
    print(f"Parent > sum(subs): {100 * df_ps['parent_gt_subs'].mean():.1f}% | "
          f"Median ratio sum(subs)/parent: {df_ps['ratio_subs_over_parent'].median():.3f} | "
          f"Exact parent == sum(subs) (all): {df_ps['exact_equal'].sum()}/{len(df_ps)} ({100 * df_ps['exact_equal'].mean():.2f}%)")
    print(f"Non-trivial (>=2 subs, khipus with >=2 such parents, N={len(multi_k)}): "
          f"obs exact = {obs_ps_eq_fair} ({100 * obs_ps_eq_fair / max(len(multi_k), 1):.2f}%) | "
          f"null mean = {np.mean(null_ps_eq):.2f} | p_perm = {p_ps_eq:.5f}")

    # 4. Cross-khipu totals inside the 13 confirmed physical assemblies
    ik = pd.read_csv(OUT_DIR / "c2_enlaces_interquipu.csv")
    real_ik = ik[ik["estado"].isin(["Confirmado_fisico", "Confirmed_physical"])]
    import networkx as nx
    G_real = nx.Graph([(int(r["src_KHIPU"]), int(r["dst_KHIPU"])) for _, r in real_ik.iterrows()])
    k_totals = df.groupby("KHIPU_ID").agg(
        l1_sum=("cord_val", lambda s: int(s[df.loc[s.index, "CORD_LEVEL"] == 1].sum())),
        all_sum=("cord_val", "sum"),
        n_cords=("CORD_ID", "size"),
    ).to_dict("index")

    print("\n--- 1D. Decoded numeric totals across the 13 confirmed physically linked assemblies ---")
    asm_rows = []
    for i, comp in enumerate(sorted(nx.connected_components(G_real), key=len, reverse=True), 1):
        items = sorted(comp)
        vals = [(k, km_map[k]["INVESTIGATOR_NUM"], k_totals[k]["l1_sum"], k_totals[k]["all_sum"]) for k in items]
        # Check if any single khipu equals the sum of the rest (L1 or all)
        l1_vals = [x[2] for x in vals]
        sum_match = any(v > 0 and v == sum(l1_vals) - v for v in l1_vals) and len(vals) >= 2
        dup_match = len([v for v in l1_vals if v > 0]) >= 2 and len({v for v in l1_vals if v > 0}) < len([v for v in l1_vals if v > 0])
        desc = ", ".join(f"{inv}:L1={l1s}" for _, inv, l1s, _ in vals)
        print(f"  Assembly {i:2d} (n={len(vals)}): {desc}"
              + ("  [EXACT TOTAL MATCH!]" if sum_match else "")
              + ("  [IDENTICAL TOTALS!]" if dup_match else ""))
        for k, inv, l1s, alls in vals:
            asm_rows.append({"assembly_id": i, "KHIPU_ID": k, "INVESTIGATOR_NUM": inv,
                             "l1_sum": l1s, "all_sum": alls, "n_cords": k_totals[k]["n_cords"]})

    df_lvl.to_csv(OUT_DIR / "f1_1_decimal_planes.csv", index=False)
    df_top_hits.to_csv(OUT_DIR / "f1_1_topcord_exact_sums.csv", index=False)
    pd.DataFrame(asm_rows).to_csv(OUT_DIR / "f1_1_linked_assembly_totals.csv", index=False)


if __name__ == "__main__":
    main()
