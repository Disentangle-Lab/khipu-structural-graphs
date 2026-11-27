from pathlib import Path
import numpy as np
import pandas as pd
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs, perm_test_mean_gt_zero


def odds_ratio_and_chi2(a, b, c, d):
    """2x2 table [[a, b], [c, d]]. Returns OR, logOR SE, Cramers V, chi2."""
    n = a + b + c + d
    if n == 0 or (a + b) == 0 or (c + d) == 0 or (a + c) == 0 or (b + d) == 0:
        return np.nan, np.nan, np.nan
    or_val = (a * d) / (b * c) if (b * c) > 0 else np.inf
    expected = np.array([
        [(a + b) * (a + c) / n, (a + b) * (b + d) / n],
        [(c + d) * (a + c) / n, (c + d) * (b + d) / n],
    ])
    obs = np.array([[a, b], [c, d]], dtype=float)
    chi2 = float(np.sum((obs - expected) ** 2 / expected))
    cramers_v = float(np.sqrt(chi2 / n))
    return or_val, cramers_v, chi2


def mantel_haenszel_or(df, group_col, x_col, x1, x0, y_col, y1, y0, n_perm=2000, rng=None):
    """Stratified Mantel-Haenszel OR + within-khipu permutation test + paired diff P(y1|x1)-P(y1|x0)."""
    num, den = 0.0, 0.0
    paired_diffs = []
    valid_groups = []

    sub = df[df[x_col].isin([x1, x0]) & df[y_col].isin([y1, y0])]
    for gid, grp in sub.groupby(group_col):
        a = int(((grp[x_col] == x1) & (grp[y_col] == y1)).sum())
        b = int(((grp[x_col] == x1) & (grp[y_col] == y0)).sum())
        c = int(((grp[x_col] == x0) & (grp[y_col] == y1)).sum())
        d = int(((grp[x_col] == x0) & (grp[y_col] == y0)).sum())
        n = a + b + c + d
        if (a + b) > 0 and (c + d) > 0:
            num += (a * d) / n
            den += (b * c) / n
            p1 = a / (a + b)
            p0 = c / (c + d)
            paired_diffs.append(p1 - p0)
            if (a + c) > 0 and (b + d) > 0:
                valid_groups.append((grp[x_col].values == x1, grp[y_col].values == y1))

    mh_or = num / den if den > 0 else np.nan

    # Exact-marginal within-khipu permutation test on total concordance sum(a)
    obs_a = sum(int(np.sum(x & y)) for x, y in valid_groups)
    perm_ge = 0
    if valid_groups and rng is not None:
        exp_a = sum(x.sum() * y.sum() / len(x) for x, y in valid_groups)
        obs_dev = abs(obs_a - exp_a)
        for _ in range(n_perm):
            pa = 0
            for x, y in valid_groups:
                yp = rng.permutation(y)
                pa += int(np.sum(x & yp))
            if abs(pa - exp_a) >= obs_dev - 1e-12:
                perm_ge += 1
        p_mh = (perm_ge + 1) / (n_perm + 1)
    else:
        p_mh = np.nan

    mean_diff, lo, hi, p_pair = perm_test_mean_gt_zero(np.array(paired_diffs), rng=rng)
    return {
        "n_quipus_con_ambos_x": len(paired_diffs),
        "n_quipus_informativos": len(valid_groups),
        "mh_or": round(mh_or, 3) if np.isfinite(mh_or) else np.nan,
        "p_perm_mh": round(p_mh, 5) if np.isfinite(p_mh) else np.nan,
        "diff_pareada_macro": round(mean_diff, 4) if np.isfinite(mean_diff) else np.nan,
        "ic95_diff": f"[{lo:+.4f}, {hi:+.4f}]" if np.isfinite(lo) else "NA",
        "p_perm_pareado": round(p_pair, 5) if np.isfinite(p_pair) else np.nan,
    }


def extract_cord_table(graphs: dict) -> pd.DataFrame:
    rows = []
    for kid, g in graphs.items():
        for n, d in g.nodes(data=True):
            if d.get("kind") != "cord":
                continue
            n_subs = sum(
                1 for _, v, ed in g.out_edges(n, data=True)
                if ed["relation"] == "suspends_from"
            )
            lvl = d["level_flag"]
            if lvl is None:
                lvl_grp = "other"
            elif lvl <= 0:
                lvl_grp = "top_le0"
            elif lvl == 1:
                lvl_grp = "pendant_L1"
            else:
                lvl_grp = "subsidiary_L2plus"

            rows.append({
                "khipu_id": kid,
                "cord_id": d["cord_id"],
                "level_flag": lvl,
                "lvl_grp": lvl_grp,
                "plane": d["plane"],
                "parent_kind": d["parent_kind"],
                "cluster_id": d["cluster_id"],
                "cluster_ordinal": d["cluster_ordinal"],
                "attachment_type": d["attachment_type"],
                "twist": d["twist"],
                "primary_color": d["primary_color"],
                "is_banded": d["is_banded"],
                "n_color_bands": d["n_color_bands"],
                "has_knots": d["has_knots"],
                "n_knots": d["n_knots"],
                "n_knot_clusters": d["n_knot_clusters"],
                "n_S": d["n_S"],
                "n_L": d["n_L"],
                "n_E": d["n_E"],
                "n_dir_S": d["n_dir_S"],
                "n_dir_Z": d["n_dir_Z"],
                "dominant_knot_dir": d["dominant_knot_dir"],
                "n_subs": n_subs,
                "has_subs": n_subs > 0,
            })
    return pd.DataFrame(rows)


def paired_khipu_compare(df, group_mask_a, group_mask_b, metric_col, rng):
    sub_a = df[group_mask_a].groupby("khipu_id")[metric_col].mean()
    sub_b = df[group_mask_b].groupby("khipu_id")[metric_col].mean()
    common = sub_a.index.intersection(sub_b.index)
    va = sub_a.loc[common].values
    vb = sub_b.loc[common].values
    diff = va - vb
    mean_d, lo, hi, pval = perm_test_mean_gt_zero(diff, rng=rng)
    return {
        "n_quipus": len(common),
        "media_A": round(float(va.mean()), 4),
        "media_B": round(float(vb.mean()), 4),
        "diff_A_menos_B": round(mean_d, 4),
        "ic95": f"[{lo:+.4f}, {hi:+.4f}]",
        "pct_A_gt_B": round(100 * float((diff > 0).mean()), 1),
        "p_perm": round(pval, 5),
    }


def run_h2(graphs: dict):
    rng = np.random.default_rng(42)
    df = extract_cord_table(graphs)
    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)

    print("=== HYPOTHESIS 2: GRAPH STRUCTURE & KNOT SIGNALS ===\n")

    # --- H2a: Nivel jerárquico vs nudos ---
    h2a_pool = []
    for grp_name in ["pendant_L1", "subsidiary_L2plus", "top_le0"]:
        s = df[df["lvl_grp"] == grp_name]
        kn = s[s["has_knots"]]
        tot_kn = s["n_knots"].sum()
        h2a_pool.append({
            "grupo": grp_name,
            "cuerdas": len(s),
            "pct_con_nudos": round(100 * s["has_knots"].mean(), 2),
            "nudos_media_si_tiene": round(kn["n_knots"].mean(), 2) if len(kn) else np.nan,
            "clusters_nudo_media": round(kn["n_knot_clusters"].mean(), 2) if len(kn) else np.nan,
            "pct_S": round(100 * s["n_S"].sum() / tot_kn, 1) if tot_kn else np.nan,
            "pct_L": round(100 * s["n_L"].sum() / tot_kn, 1) if tot_kn else np.nan,
            "pct_E": round(100 * s["n_E"].sum() / tot_kn, 1) if tot_kn else np.nan,
            "pct_dir_S_entre_SZ": round(100 * s["n_dir_S"].sum() / (s["n_dir_S"].sum() + s["n_dir_Z"].sum()), 1),
        })
    df_h2a_pool = pd.DataFrame(h2a_pool)
    print("--- H2a (agregado): Nudos según plano/nivel jerárquico ---")
    print(df_h2a_pool.to_string(index=False))

    h2a_paired = []
    for label, ma, mb, col in [
        ("L1 vs Sub (has_knots)", df["lvl_grp"] == "pendant_L1", df["lvl_grp"] == "subsidiary_L2plus", "has_knots"),
        ("L1 vs Sub (n_knots | tiene)", (df["lvl_grp"] == "pendant_L1") & df["has_knots"], (df["lvl_grp"] == "subsidiary_L2plus") & df["has_knots"], "n_knots"),
        ("Top vs L1 (has_knots)", df["lvl_grp"] == "top_le0", df["lvl_grp"] == "pendant_L1", "has_knots"),
        ("Top vs L1 (n_knots | tiene)", (df["lvl_grp"] == "top_le0") & df["has_knots"], (df["lvl_grp"] == "pendant_L1") & df["has_knots"], "n_knots"),
    ]:
        res = paired_khipu_compare(df, ma, mb, col, rng)
        h2a_paired.append({"comparacion": label, **res})
    df_h2a_paired = pd.DataFrame(h2a_paired)
    print("\n--- H2a (pareado intra-quipu): ---")
    print(df_h2a_paired.to_string(index=False))

    # --- H2b: Fijación (R/V) y Torsión (S/Z) vs Dirección de nudo (S/Z) y Presencia de nudos ---
    h2b_rows = []
    pairs_2x2 = [
        ("Fijación (R vs V) -> Dir nudo (S vs Z)", "attachment_type", "R", "V", "dominant_knot_dir", "S", "Z"),
        ("Torsión (S vs Z) -> Dir nudo (S vs Z)", "twist", "S", "Z", "dominant_knot_dir", "S", "Z"),
        ("Fijación (R vs V) -> Tiene nudos (Sí/No)", "attachment_type", "R", "V", "has_knots", True, False),
        ("Torsión (S vs Z) -> Tiene nudos (Sí/No)", "twist", "S", "Z", "has_knots", True, False),
    ]
    for label, xc, x1, x0, yc, y1, y0 in pairs_2x2:
        sub = df[df[xc].isin([x1, x0]) & df[yc].isin([y1, y0])]
        a = int(((sub[xc] == x1) & (sub[yc] == y1)).sum())
        b = int(((sub[xc] == x1) & (sub[yc] == y0)).sum())
        c = int(((sub[xc] == x0) & (sub[yc] == y1)).sum())
        d = int(((sub[xc] == x0) & (sub[yc] == y0)).sum())
        or_p, cv, chi2 = odds_ratio_and_chi2(a, b, c, d)
        mh = mantel_haenszel_or(df, "khipu_id", xc, x1, x0, yc, y1, y0, n_perm=2000, rng=rng)
        h2b_rows.append({
            "prueba": label,
            "n_cuerdas": a + b + c + d,
            "P(y1|x1)": round(a / (a + b), 4),
            "P(y1|x0)": round(c / (c + d), 4),
            "OR_global": round(or_p, 3),
            "Cramer_V": round(cv, 4),
            **mh,
        })
    df_h2b = pd.DataFrame(h2b_rows)
    print("\n--- H2b: Señal binaria (R/V y torsión S/Z vs. dirección S/Z y presencia de nudos: global vs. intra-quipu) ---")
    print(df_h2b.to_string(index=False))

    # --- H2c & H2d: Cuerdas con bandas y cuerdas con subsidiarias (pareado intra-quipu, nivel 1) ---
    l1 = df[df["lvl_grp"] == "pendant_L1"].copy()
    l1["is_first_in_cluster"] = l1["cluster_ordinal"] == 1
    h2cd_rows = []
    for label, sub_df, ma, mb, col in [
        ("Bandas vs Monocroma -> has_knots (todas)", df[df["primary_color"].notna()], df[df["primary_color"].notna()]["is_banded"], ~df[df["primary_color"].notna()]["is_banded"], "has_knots"),
        ("Bandas vs Monocroma -> n_knots | tiene", df[df["primary_color"].notna() & df["has_knots"]], df[df["primary_color"].notna() & df["has_knots"]]["is_banded"], ~df[df["primary_color"].notna() & df["has_knots"]]["is_banded"], "n_knots"),
        ("Bandas vs Monocroma -> tiene subsidiarias (L1)", l1[l1["primary_color"].notna()], l1[l1["primary_color"].notna()]["is_banded"], ~l1[l1["primary_color"].notna()]["is_banded"], "has_subs"),
        ("Bandas vs Monocroma -> 1ra del cluster (L1)", l1[l1["primary_color"].notna() & l1["cluster_id"].notna()], l1[l1["primary_color"].notna() & l1["cluster_id"].notna()]["is_banded"], ~l1[l1["primary_color"].notna() & l1["cluster_id"].notna()]["is_banded"], "is_first_in_cluster"),
        ("Con subsidiarias vs Hoja -> has_knots (L1)", l1, l1["has_subs"], ~l1["has_subs"], "has_knots"),
        ("Con subsidiarias vs Hoja -> n_knots | tiene (L1)", l1[l1["has_knots"]], l1[l1["has_knots"]]["has_subs"], ~l1[l1["has_knots"]]["has_subs"], "n_knots"),
        ("1ra del cluster vs Resto -> has_knots (L1)", l1[l1["cluster_id"].notna()], l1[l1["cluster_id"].notna()]["is_first_in_cluster"], ~l1[l1["cluster_id"].notna()]["is_first_in_cluster"], "has_knots"),
    ]:
        res = paired_khipu_compare(sub_df, ma, mb, col, rng)
        h2cd_rows.append({"comparacion": label, **res})
    df_h2cd = pd.DataFrame(h2cd_rows)
    print("\n--- H2c & H2d (pareado intra-quipu): Bandas de color, ramificación y posición en cluster ---")
    print(df_h2cd.to_string(index=False))

    df_h2a_pool.to_csv(OUT_DIR / "h2a_niveles_agregado.csv", index=False)
    df_h2a_paired.to_csv(OUT_DIR / "h2a_niveles_pareado.csv", index=False)
    df_h2b.to_csv(OUT_DIR / "h2b_binaria_nudos.csv", index=False)
    df_h2cd.to_csv(OUT_DIR / "h2cd_bandas_ramificacion.csv", index=False)


if __name__ == "__main__":
    graphs, _, _, _, _ = load_enriched_graphs(DB_PATH)
    run_h2(graphs)
