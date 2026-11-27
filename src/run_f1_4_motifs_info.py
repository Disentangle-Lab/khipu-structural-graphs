"""Frente 1.4 — Subtree isomorphism templates & normalized mutual information along next_to."""

from collections import Counter
from pathlib import Path
import numpy as np
import pandas as pd
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs, perm_test_mean_gt_zero
from run_h3 import build_khipu_profiles, kruskal_wallis_perm


def canonical_subtree_hash(g, node) -> str:
    """Canonical unlabeled rooted tree signature (AHU encoding) for a cord's subsidiary subtree."""
    children = [v for _, v, ed in g.out_edges(node, data=True) if ed["relation"] == "suspends_from"]
    if not children:
        return "()"
    child_sigs = sorted(canonical_subtree_hash(g, ch) for ch in children)
    return "(" + "".join(child_sigs) + ")"


def mutual_info_and_nmi(x: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Compute MI(X; Y) in bits and symmetric NMI = 2*MI / (H(X) + H(Y))."""
    n = len(x)
    if n < 2:
        return np.nan, np.nan
    _, xi = np.unique(x, return_inverse=True)
    _, yi = np.unique(y, return_inverse=True)
    nx_u, ny_u = xi.max() + 1, yi.max() + 1
    if nx_u < 2 or ny_u < 2:
        return np.nan, np.nan

    joint = np.zeros((nx_u, ny_u), dtype=float)
    np.add.at(joint, (xi, yi), 1.0)
    joint /= n
    px = joint.sum(axis=1)
    py = joint.sum(axis=0)
    hx = float(-np.sum(px[px > 0] * np.log2(px[px > 0])))
    hy = float(-np.sum(py[py > 0] * np.log2(py[py > 0])))
    nz = joint > 0
    mi = float(np.sum(joint[nz] * np.log2(joint[nz] / (px[:, None] * py[None, :])[nz])))
    nmi = (2.0 * mi / (hx + hy)) if (hx + hy) > 0 else np.nan
    return mi, nmi


def main():
    rng = np.random.default_rng(42)
    graphs, khipu, _, regions_dc, archive_dc = load_enriched_graphs(DB_PATH)
    prof = build_khipu_profiles(graphs, khipu, regions_dc, archive_dc)
    chrom = pd.read_csv(OUT_DIR / "c1_patrones_cromaticos.csv")[["KHIPU_ID", "regimen"]]

    rows = []
    all_subtree_sigs = Counter()

    for kid, g in graphs.items():
        pc_nodes = [n for n, d in g.nodes(data=True) if d.get("kind") == "primary_cord"]
        if not pc_nodes:
            continue
        pc = pc_nodes[0]
        pendants = [
            n for n in g.successors(pc)
            if g.nodes[n].get("kind") == "cord" and g.nodes[n].get("plane") == "pendant"
        ]
        pendants.sort(key=lambda x: (
            g.nodes[x]["ordinal"] if pd.notna(g.nodes[x]["ordinal"]) else float("inf"),
            g.nodes[x]["position"] if pd.notna(g.nodes[x]["position"]) else float("inf"),
            g.nodes[x]["cord_id"],
        ))
        if len(pendants) < 5:
            continue

        # 1. Subtree isomorphism on L1 pendants & cluster structural templates
        p_sigs = [canonical_subtree_hash(g, n) for n in pendants]
        for s in p_sigs:
            if s != "()":
                all_subtree_sigs[s] += 1

        # Group L1 pendants by cluster_id (contiguous runs) -> cluster structural template
        cl_templates = []
        cl_size_only = []
        i = 0
        while i < len(pendants):
            cid = g.nodes[pendants[i]]["cluster_id"]
            if cid is None:
                i += 1
                continue
            j = i
            while j < len(pendants) and g.nodes[pendants[j]]["cluster_id"] == cid:
                j += 1
            cl_templates.append(tuple(p_sigs[i:j]))
            cl_size_only.append(j - i)
            i = j

        n_cl = len(cl_templates)
        if n_cl >= 2:
            # Template repetition rate: 1 - (unique templates / total clusters)
            cl_template_repeat = 1.0 - len(set(cl_templates)) / n_cl
            cl_size_repeat = 1.0 - len(set(cl_size_only)) / n_cl
            # Consecutive identical cluster templates
            consec_template_match = float(np.mean([a == b for a, b in zip(cl_templates, cl_templates[1:])]))
            # Non-trivial branched clusters only (at least 1 subsidiary in cluster)
            br_templates = [t for t in cl_templates if any(s != "()" for s in t)]
            br_repeat = (1.0 - len(set(br_templates)) / len(br_templates)) if len(br_templates) >= 2 else np.nan
        else:
            cl_template_repeat = cl_size_repeat = consec_template_match = br_repeat = np.nan

        # 2. Information-theoretic measures along next_to (vs. 100 within-khipu permutations for finite-sample bias correction!)
        cols = np.array([g.nodes[n]["primary_color"] for n in pendants], dtype=object)
        valid_c = np.array([c not in (None, "") for c in cols])
        knots = np.array([int(g.nodes[n]["has_knots"]) for n in pendants], dtype=int)
        cpos = np.array([g.nodes[n]["cluster_ordinal"] if g.nodes[n]["cluster_ordinal"] is not None else -1 for n in pendants], dtype=int)

        # 2a. Sequential color NMI: I(color_i ; color_{i+1}) corrected for finite-sample null
        c_seq = cols[valid_c]
        if len(c_seq) >= 10 and len(set(c_seq)) >= 2:
            mi_seq, nmi_seq = mutual_info_and_nmi(c_seq[:-1], c_seq[1:])
            null_nmi_seq = []
            for _ in range(100):
                p = rng.permutation(c_seq)
                _, nm = mutual_info_and_nmi(p[:-1], p[1:])
                null_nmi_seq.append(nm)
            nmi_seq_exc = nmi_seq - float(np.nanmean(null_nmi_seq))
        else:
            mi_seq = nmi_seq = nmi_seq_exc = np.nan

        # 2b. Color -> Knotting NMI: I(color ; has_knots)
        if valid_c.sum() >= 10 and len(set(cols[valid_c])) >= 2 and len(set(knots[valid_c])) >= 2:
            mi_ck, nmi_ck = mutual_info_and_nmi(cols[valid_c], knots[valid_c])
            null_nmi_ck = []
            cv_arr, kv_arr = cols[valid_c], knots[valid_c]
            for _ in range(100):
                _, nm = mutual_info_and_nmi(cv_arr, rng.permutation(kv_arr))
                null_nmi_ck.append(nm)
            nmi_ck_exc = nmi_ck - float(np.nanmean(null_nmi_ck))
        else:
            mi_ck = nmi_ck = nmi_ck_exc = np.nan

        # 2c. Cluster position -> Color NMI: I(cluster_ordinal ; color)
        valid_cp = valid_c & (cpos > 0)
        if valid_cp.sum() >= 10 and len(set(cols[valid_cp])) >= 2 and len(set(cpos[valid_cp])) >= 2:
            mi_pc, nmi_pc = mutual_info_and_nmi(cpos[valid_cp], cols[valid_cp])
            null_nmi_pc = []
            pv_arr, cv_arr2 = cpos[valid_cp], cols[valid_cp]
            for _ in range(100):
                _, nm = mutual_info_and_nmi(pv_arr, rng.permutation(cv_arr2))
                null_nmi_pc.append(nm)
            nmi_pc_exc = nmi_pc - float(np.nanmean(null_nmi_pc))
        else:
            mi_pc = nmi_pc = nmi_pc_exc = np.nan

        rows.append({
            "KHIPU_ID": kid,
            "n_L1": len(pendants),
            "n_clusters": n_cl,
            "n_unique_subtrees": len(set(p_sigs)),
            "cl_size_repeat": cl_size_repeat,
            "cl_template_repeat": cl_template_repeat,
            "consec_template_match": consec_template_match,
            "branched_cl_repeat": br_repeat,
            "nmi_color_seq": nmi_seq,
            "nmi_color_seq_excess": nmi_seq_exc,
            "nmi_color_knot": nmi_ck,
            "nmi_color_knot_excess": nmi_ck_exc,
            "nmi_pos_color": nmi_pc,
            "nmi_pos_color_excess": nmi_pc_exc,
        })

    df = pd.DataFrame(rows).merge(prof[["KHIPU_ID", "site_group", "region", "subsidiary_frac"]], on="KHIPU_ID", how="left")
    df = df.merge(chrom, on="KHIPU_ID", how="left")

    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)

    print("=== FRENTE 1.4: SUBTREE ISOMORPHISM & INFORMATION THEORY ON `next_to` ===\n")

    print("--- 4A. Top 10 non-trivial subsidiary subtree motifs across the corpus (AHU canonical trees) ---")
    tot_br = sum(all_subtree_sigs.values())
    for sig, cnt in all_subtree_sigs.most_common(10):
        print(f"  {sig:<24} : {cnt:>6,} ({100 * cnt / tot_br:5.2f}%)")

    print("\n--- 4B. Finite-sample-corrected Excess Normalized Mutual Information (corpus-wide) ---")
    mi_rows = []
    for lbl, col in [
        ("Sequential color transition: I(color_i ; color_{i+1})", "nmi_color_seq_excess"),
        ("Cluster position -> Color:   I(cluster_pos ; color)", "nmi_pos_color_excess"),
        ("Color -> Knotting status:    I(color ; has_knots)", "nmi_color_knot_excess"),
    ]:
        vals = df[col].dropna().values
        obs, lo, hi, pval = perm_test_mean_gt_zero(vals, rng=rng)
        mi_rows.append({
            "channel": lbl, "n_khipus": len(vals),
            "excess_NMI": round(obs, 4), "ci95": f"[{lo:+.4f}, {hi:+.4f}]",
            "pct_pos": round(100 * (vals > 0).mean(), 1), "p_perm": round(pval, 5),
        })
    df_mi = pd.DataFrame(mi_rows)
    print(df_mi.to_string(index=False))

    print("\n--- 4C. Structural compressibility & information channels by chromatic grammar ---")
    by_reg = df.dropna(subset=["regimen"]).groupby("regimen").agg(
        N=("KHIPU_ID", "size"),
        cl_size_repeat=("cl_size_repeat", "median"),
        cl_template_repeat=("cl_template_repeat", "median"),
        consec_template_match=("consec_template_match", "median"),
        nmi_seq_exc=("nmi_color_seq_excess", "median"),
        nmi_pos_col_exc=("nmi_pos_color_excess", "median"),
        nmi_col_knot_exc=("nmi_color_knot_excess", "median"),
    ).round(4)
    print(by_reg.to_string())

    print("\n--- 4D. Structural compressibility & NMI across major archaeological sites ---")
    major_sites = ["Puruchuco", "Pachacamac", "Ica/Circum-Ica", "Incahuasi", "Leymebamba"]
    sub_s = df[df["site_group"].isin(major_sites)]
    site_rows = []
    for col in ["cl_template_repeat", "nmi_color_seq_excess", "nmi_pos_color_excess", "nmi_color_knot_excess"]:
        s = sub_s.dropna(subset=[col])
        grps = [s.loc[s["site_group"] == st, col].values for st in major_sites]
        H, eps2, pval = kruskal_wallis_perm(grps, n_perm=5000, rng=rng)
        site_rows.append({
            "metric": col, "N": len(s),
            **{st: round(float(np.median(g)), 3) for st, g in zip(major_sites, grps)},
            "H": round(H, 2), "eps2": round(eps2, 4), "p_perm": round(pval, 5),
        })
    df_site_mi = pd.DataFrame(site_rows)
    print(df_site_mi.to_string(index=False))

    df.to_csv(OUT_DIR / "f1_4_motifs_nmi_per_khipu.csv", index=False)
    df_mi.to_csv(OUT_DIR / "f1_4_nmi_summary.csv", index=False)
    df_site_mi.to_csv(OUT_DIR / "f1_4_sites_compressibility.csv", index=False)


if __name__ == "__main__":
    main()
