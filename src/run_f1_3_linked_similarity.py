"""Frente 1.3 — Structural and chromatic similarity of confirmed physically linked khipus vs. same-site random pairs."""

from pathlib import Path
import numpy as np
import pandas as pd
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs
from run_h3 import build_khipu_profiles


def main():
    rng = np.random.default_rng(42)
    graphs, khipu, _, regions_dc, archive_dc = load_enriched_graphs(DB_PATH)
    prof = build_khipu_profiles(graphs, khipu, regions_dc, archive_dc)
    chrom = pd.read_csv(OUT_DIR / "c1_patrones_cromaticos.csv")[["KHIPU_ID", "regimen", "intra_exc", "ser_exc"]]
    ik = pd.read_csv(OUT_DIR / "c2_enlaces_interquipu.csv")

    prof = prof.merge(chrom, on="KHIPU_ID", how="left")
    prof["prov_norm"] = prof["PROVENANCE"].fillna("").str.strip().str.lower()

    # Color palette set per khipu
    palettes = {}
    for kid, g in graphs.items():
        cols = {
            d["primary_color"] for _, d in g.nodes(data=True)
            if d.get("kind") == "cord" and d.get("primary_color") not in (None, "")
        }
        palettes[kid] = cols

    # Standardized topological feature vector across corpus
    topo_cols = ["n_cords", "max_depth", "subsidiary_frac", "branching_rate", "mean_cluster_size", "knot_cord_frac"]
    X = prof[topo_cols].copy().astype(float)
    X["n_cords"] = np.log1p(X["n_cords"])
    X = X.fillna(X.median())
    Z = (X - X.mean()) / X.std()
    z_map = {int(k): Z.iloc[i].values for i, k in enumerate(prof["KHIPU_ID"])}
    prof_idx = prof.set_index("KHIPU_ID").to_dict("index")

    # Confirmed physical edges (undirected unique pairs)
    real_ik = ik[ik["estado"].isin(["Confirmado_fisico", "Confirmed_physical"])].copy()
    real_pairs = sorted({(min(int(r["src_KHIPU"]), int(r["dst_KHIPU"])), max(int(r["src_KHIPU"]), int(r["dst_KHIPU"])))
                         for _, r in real_ik.iterrows()})

    # Candidate pools by provenance (and fallback corpus pool for khipus with unknown provenance)
    prov_pools = {}
    for prov, grp in prof.groupby("prov_norm"):
        if prov and prov != "unknown":
            prov_pools[prov] = grp["KHIPU_ID"].astype(int).tolist()
    all_khipus = prof["KHIPU_ID"].astype(int).tolist()

    def pair_metrics(u, v):
        pu, pv = palettes.get(u, set()), palettes.get(v, set())
        jac = len(pu & pv) / len(pu | pv) if (pu or pv) else np.nan
        dist = float(np.linalg.norm(z_map[u] - z_map[v]))
        ru, rv = prof_idx[u].get("regimen"), prof_idx[v].get("regimen")
        same_reg = float(ru == rv) if (pd.notna(ru) and pd.notna(rv)) else np.nan
        diff_sz = abs(np.log1p(prof_idx[u]["n_cords"]) - np.log1p(prof_idx[v]["n_cords"]))
        return jac, dist, same_reg, diff_sz

    obs_rows = []
    for u, v in real_pairs:
        jac, dist, sr, dsz = pair_metrics(u, v)
        pu = prof_idx[u]["prov_norm"]
        pv = prof_idx[v]["prov_norm"]
        same_prov = (pu != "") and (pu == pv) and (pu != "unknown")
        obs_rows.append({
            "u": u, "v": v, "prov": pu if same_prov else "(unknown/mixed)",
            "same_prov_pool": same_prov and len(prov_pools.get(pu, [])) >= 4,
            "palette_jaccard": jac, "topo_dist": dist, "same_grammar": sr, "log_size_diff": dsz,
        })
    df_obs = pd.DataFrame(obs_rows)

    # Precompute valid non-linked candidates per pair (never infinite-loop!)
    real_set = set(real_pairs)
    cand_pools_all = []
    cand_pools_ss = []
    for _, row in df_obs.iterrows():
        u, prov = int(row["u"]), row["prov"]
        same_cands = [c for c in prov_pools.get(prov, []) if c != u and (min(u, c), max(u, c)) not in real_set]
        if row["same_prov_pool"] and len(same_cands) >= 2:
            cand_pools_all.append((u, same_cands))
            cand_pools_ss.append((u, same_cands))
        else:
            fallback = [c for c in all_khipus if c != u and (min(u, c), max(u, c)) not in real_set]
            cand_pools_all.append((u, fallback))

    df_obs["has_valid_same_site"] = [
        row["same_prov_pool"] and len([c for c in prov_pools.get(row["prov"], []) if c != int(row["u"]) and (min(int(row["u"]), c), max(int(row["u"]), c)) not in real_set]) >= 2
        for _, row in df_obs.iterrows()
    ]

    n_perm = 2000
    null_jac, null_dist, null_reg, null_sz = [], [], [], []
    null_jac_ss, null_dist_ss, null_reg_ss = [], [], []

    for _ in range(n_perm):
        j_all, d_all, r_all, s_all = [], [], [], []
        for u, pool in cand_pools_all:
            cand = pool[int(rng.integers(0, len(pool)))]
            jac, dist, sr, dsz = pair_metrics(u, cand)
            j_all.append(jac); d_all.append(dist); r_all.append(sr); s_all.append(dsz)
        null_jac.append(np.nanmean(j_all))
        null_dist.append(np.nanmean(d_all))
        null_reg.append(np.nanmean(r_all))
        null_sz.append(np.nanmean(s_all))

        j_s, d_s, r_s = [], [], []
        for u, pool in cand_pools_ss:
            cand = pool[int(rng.integers(0, len(pool)))]
            jac, dist, sr, _ = pair_metrics(u, cand)
            j_s.append(jac); d_s.append(dist); r_s.append(sr)
        null_jac_ss.append(np.nanmean(j_s))
        null_dist_ss.append(np.nanmean(d_s))
        null_reg_ss.append(np.nanmean(r_s))

    def summarize(scope, obs_arr, null_arr, higher_is_more_similar=True):
        obs_m = float(np.nanmean(obs_arr))
        null_m = float(np.mean(null_arr))
        null_arr = np.asarray(null_arr)
        if higher_is_more_similar:
            p = (np.sum(null_arr >= obs_m) + 1) / (len(null_arr) + 1)
        else:
            p = (np.sum(null_arr <= obs_m) + 1) / (len(null_arr) + 1)
        return {
            "scope": scope, "n_pairs": int(np.sum(~np.isnan(obs_arr))),
            "linked_obs": round(obs_m, 4), "null_same_site": round(null_m, 4),
            "diff": round(obs_m - null_m, 4), "p_perm": round(p, 5),
        }

    ss_df = df_obs[df_obs["has_valid_same_site"]]
    summary = pd.DataFrame([
        {"metric": "Color palette Jaccard", **summarize("All 28 confirmed links", df_obs["palette_jaccard"], null_jac, True)},
        {"metric": "Topological distance (lower=closer)", **summarize("All 28 confirmed links", df_obs["topo_dist"], null_dist, False)},
        {"metric": "Same chromatic grammar", **summarize("All 28 confirmed links", df_obs["same_grammar"], null_reg, True)},
        {"metric": "Log cord-count diff (lower=closer)", **summarize("All 28 confirmed links", df_obs["log_size_diff"], null_sz, False)},
        {"metric": "Color palette Jaccard", **summarize("Strict same-site pool", ss_df["palette_jaccard"], null_jac_ss, True)},
        {"metric": "Topological distance (lower=closer)", **summarize("Strict same-site pool", ss_df["topo_dist"], null_dist_ss, False)},
        {"metric": "Same chromatic grammar", **summarize("Strict same-site pool", ss_df["same_grammar"], null_reg_ss, True)},
    ])

    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)
    print("=== FRENTE 1.3: SIMILARITY OF PHYSICALLY LINKED KHIPUS VS. SAME-SITE RANDOM PAIRS ===\n")
    print(summary.to_string(index=False))

    df_obs.to_csv(OUT_DIR / "f1_3_linked_pairs_detail.csv", index=False)
    summary.to_csv(OUT_DIR / "f1_3_linked_vs_null.csv", index=False)


if __name__ == "__main__":
    main()
