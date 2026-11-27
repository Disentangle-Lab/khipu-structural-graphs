import numpy as np
import pandas as pd
import networkx as nx
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs


def kruskal_wallis_perm(groups: list[np.ndarray], n_perm: int = 5000, rng=None):
    """Kruskal-Wallis H with tie correction, epsilon^2 effect size, and permutation p-value."""
    groups = [np.asarray(g, dtype=float) for g in groups if len(g) > 0]
    k = len(groups)
    if k < 2:
        return np.nan, np.nan, np.nan
    all_vals = np.concatenate(groups)
    N = len(all_vals)
    sizes = np.array([len(g) for g in groups])
    ranks = pd.Series(all_vals).rank(method="average").values

    # Tie correction
    _, counts = np.unique(all_vals, return_counts=True)
    tie_term = np.sum(counts ** 3 - counts)
    denom_corr = 1.0 - tie_term / (N ** 3 - N) if N > 1 else 1.0
    if denom_corr <= 0:
        return 0.0, 0.0, 1.0

    def compute_H(r):
        pos = 0
        ss = 0.0
        for s in sizes:
            r_sum = r[pos : pos + s].sum()
            ss += (r_sum ** 2) / s
            pos += s
        h = (12.0 / (N * (N + 1))) * ss - 3.0 * (N + 1)
        return h / denom_corr

    H_obs = float(compute_H(ranks))
    eps2 = max(0.0, (H_obs - k + 1) / (N - k)) if N > k else np.nan

    ge = 0
    for _ in range(n_perm):
        r_perm = rng.permutation(ranks)
        if compute_H(r_perm) >= H_obs - 1e-12:
            ge += 1
    p_val = (ge + 1) / (n_perm + 1)
    return H_obs, eps2, p_val


def stratified_cv_balanced_acc(X: np.ndarray, y: np.ndarray, n_splits: int = 5, k_nn: int = 5, rng=None):
    """5-fold stratified CV with standardized k-NN (inverse-distance) and nearest-centroid."""
    classes, y_idx = np.unique(y, return_inverse=True)
    n_classes = len(classes)
    folds = np.zeros(len(y), dtype=int)
    for c in range(n_classes):
        idx = np.where(y_idx == c)[0]
        idx = rng.permutation(idx)
        for i, pos in enumerate(idx):
            folds[pos] = i % n_splits

    preds_nc = np.zeros(len(y), dtype=int)
    preds_knn = np.zeros(len(y), dtype=int)

    for f in range(n_splits):
        tr = folds != f
        te = folds == f
        X_tr, y_tr = X[tr], y_idx[tr]
        X_te = X[te]

        # Impute missing with training median, standardize with training mean/std
        med = np.nanmedian(X_tr, axis=0)
        med = np.where(np.isnan(med), 0.0, med)
        X_tr_i = np.where(np.isnan(X_tr), med, X_tr)
        X_te_i = np.where(np.isnan(X_te), med, X_te)

        mu = X_tr_i.mean(axis=0)
        sd = X_tr_i.std(axis=0)
        sd = np.where(sd < 1e-9, 1.0, sd)
        Z_tr = (X_tr_i - mu) / sd
        Z_te = (X_te_i - mu) / sd

        # Nearest centroid
        centroids = np.array([Z_tr[y_tr == c].mean(axis=0) for c in range(n_classes)])
        dists_c = np.linalg.norm(Z_te[:, None, :] - centroids[None, :, :], axis=2)
        preds_nc[te] = np.argmin(dists_c, axis=1)

        # k-NN (weighted by inverse distance, class-balanced weights)
        dists = np.linalg.norm(Z_te[:, None, :] - Z_tr[None, :, :], axis=2)
        nn_idx = np.argsort(dists, axis=1)[:, :k_nn]
        nn_d = np.take_along_axis(dists, nn_idx, axis=1)
        w = 1.0 / (nn_d + 1e-6)
        class_counts = np.bincount(y_tr, minlength=n_classes).astype(float)
        inv_prior = 1.0 / np.maximum(class_counts, 1.0)
        scores = np.zeros((len(Z_te), n_classes))
        for i in range(len(Z_te)):
            for j in range(k_nn):
                cls = y_tr[nn_idx[i, j]]
                scores[i, cls] += w[i, j] * inv_prior[cls]
        preds_knn[te] = np.argmax(scores, axis=1)

    def bal_acc(y_true, y_pred):
        recalls = []
        for c in range(n_classes):
            m = y_true == c
            if m.sum() > 0:
                recalls.append((y_pred[m] == c).mean())
        return float(np.mean(recalls))

    return bal_acc(y_idx, preds_nc), bal_acc(y_idx, preds_knn)


def build_khipu_profiles(graphs: dict, khipu: pd.DataFrame, regions_dc: pd.DataFrame, archive_dc: pd.DataFrame) -> pd.DataFrame:
    PATH_RELS = {"has_primary_cord", "suspends_from", "top_cord_of"}
    rows = []

    for kid, g in graphs.items():
        root = f"K:{kid}"
        tree = nx.DiGraph()
        tree.add_node(root)
        tree.add_edges_from(
            (u, v) for u, v, d in g.edges(data=True) if d["relation"] in PATH_RELS
        )
        depths = nx.single_source_shortest_path_length(tree, root)
        max_depth = max(depths.values())

        cords = [(n, d) for n, d in g.nodes(data=True) if d.get("kind") == "cord"]
        n_cords = len(cords)
        l1 = [(n, d) for n, d in cords if d["level_flag"] == 1]
        subs = [(n, d) for n, d in cords if d["parent_kind"] == "cord"]
        tops = [(n, d) for n, d in cords if d["level_flag"] is not None and d["level_flag"] <= 0]

        n_l1_with_subs = sum(
            1 for n, _ in l1
            if any(ed["relation"] == "suspends_from" for _, _, ed in g.out_edges(n, data=True))
        )

        # Clusters among L1 pendants
        cl_ids = [d["cluster_id"] for _, d in l1 if d["cluster_id"] is not None]
        if cl_ids:
            cl_sizes = pd.Series(cl_ids).value_counts().values
            n_clusters = len(cl_sizes)
            mean_cluster_size = float(cl_sizes.mean())
        else:
            n_clusters = 0
            mean_cluster_size = np.nan

        # Color entropy
        cols = [d["primary_color"] for _, d in cords if d["primary_color"] is not None]
        if cols:
            p = pd.Series(cols).value_counts(normalize=True).values
            color_entropy = float(-np.sum(p * np.log2(p)))
            n_colors = len(p)
        else:
            color_entropy = np.nan
            n_colors = 0

        banded_frac = float(np.mean([d["is_banded"] for _, d in cords if d["primary_color"] is not None])) if cols else np.nan
        knot_frac = float(np.mean([d["has_knots"] for _, d in cords])) if n_cords else np.nan
        knotted = [d["n_knots"] for _, d in cords if d["has_knots"]]
        mean_knots_knotted = float(np.mean(knotted)) if knotted else np.nan

        rv = [d["attachment_type"] for _, d in cords if d["attachment_type"] in ("R", "V")]
        recto_frac = float(np.mean([x == "R" for x in rv])) if len(rv) >= 5 else np.nan

        # Intra-cluster color homophily excess (H1 feature)
        intra_m, intra_n = 0, 0
        l1_cols = [d["primary_color"] for _, d in l1 if d["primary_color"] is not None]
        if len(l1_cols) >= 2:
            vc = pd.Series(l1_cols).value_counts().values
            if len(vc) >= 2:
                p_null_col = float(np.sum(vc * (vc - 1)) / (len(l1_cols) * (len(l1_cols) - 1)))
                for u, v, ed in g.edges(data=True):
                    if ed["relation"] == "next_to" and ed["plane"] == "pendant" and g.nodes[u]["parent_kind"] == "pcord" and ed["cluster_rel"] == "intra":
                        cu, cv = g.nodes[u]["primary_color"], g.nodes[v]["primary_color"]
                        if cu is not None and cv is not None:
                            intra_m += int(cu == cv)
                            intra_n += 1
                intra_col_exc = (intra_m / intra_n - p_null_col) if intra_n >= 3 else np.nan
            else:
                intra_col_exc = np.nan
        else:
            intra_col_exc = np.nan

        rows.append({
            "KHIPU_ID": kid,
            "n_cords": n_cords,
            "max_depth": max_depth,
            "subsidiary_frac": len(subs) / n_cords if n_cords else np.nan,
            "branching_rate": n_l1_with_subs / len(l1) if len(l1) else np.nan,
            "n_clusters": n_clusters,
            "mean_cluster_size": mean_cluster_size,
            "has_top_cords": int(len(tops) > 0),
            "top_cord_frac": len(tops) / n_cords if n_cords else np.nan,
            "knot_cord_frac": knot_frac,
            "mean_knots_knotted": mean_knots_knotted,
            "color_entropy": color_entropy,
            "n_distinct_colors": n_colors,
            "banded_frac": banded_frac,
            "recto_frac": recto_frac,
            "intra_color_excess": intra_col_exc,
        })

    prof = pd.DataFrame(rows)
    km = khipu[["KHIPU_ID", "OKR_NUM", "PROVENANCE", "REGION", "ARCHIVE_NUM", "CREATED_BY"]].copy()
    km["prov_clean"] = km["PROVENANCE"].fillna("").str.strip().str.lower()
    rd = regions_dc.copy()
    rd["prov_clean"] = rd["provenance"].fillna("").str.strip().str.lower()
    km = km.merge(rd.drop_duplicates("prov_clean")[["prov_clean", "region", "north_south"]], on="prov_clean", how="left")
    km = km.merge(archive_dc[["ARCHIVE_NUM", "ARCHIVE_NAME"]], on="ARCHIVE_NUM", how="left")

    # Define clean site label for H3b (official archives + Incahuasi literal provenance)
    def site_label(r):
        if pd.notna(r["ARCHIVE_NAME"]):
            return "Ica/Circum-Ica" if r["ARCHIVE_NAME"] in ("Ica", "Circum-Ica") else r["ARCHIVE_NAME"]
        if r["prov_clean"] == "incahuasi":
            return "Incahuasi"
        return None

    km["site_group"] = km.apply(site_label, axis=1)
    return prof.merge(km, on="KHIPU_ID", how="left")


def run_h3(graphs, khipu, regions_dc, archive_dc):
    rng = np.random.default_rng(42)
    df = build_khipu_profiles(graphs, khipu, regions_dc, archive_dc)
    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)

    print("=== HYPOTHESIS 3: TOPOLOGICAL SIGNATURE BY REGION & SITE ===\n")

    topo_feats = [
        "n_cords", "max_depth", "subsidiary_frac", "branching_rate",
        "mean_cluster_size", "has_top_cords",
    ]
    coding_feats = [
        "knot_cord_frac", "mean_knots_knotted", "color_entropy",
        "banded_frac", "recto_frac", "intra_color_excess",
    ]
    all_feats = topo_feats + coding_feats

    # --- H3a: Macro-regiones oficiales de regions_dc (n >= 15, quipus con >= 5 cuerdas) ---
    major_regions = ["North", "Central", "SouthCentral", "South"]
    sub_reg = df[df["region"].isin(major_regions) & (df["n_cords"] >= 5)].copy()
    print(f"--- H3a: Macro-regiones oficiales (regions_dc, n_cords >= 5): N = {len(sub_reg)} quipus ---")
    print("Conteos por región:", sub_reg["region"].value_counts().to_dict())

    kw_reg = []
    for feat in all_feats:
        s = sub_reg.dropna(subset=[feat])
        grps = [s.loc[s["region"] == r, feat].values for r in major_regions]
        meds = {r: round(float(np.median(g)), 3) if len(g) else np.nan for r, g in zip(major_regions, grps)}
        H, eps2, pval = kruskal_wallis_perm(grps, n_perm=5000, rng=rng)
        kw_reg.append({
            "variable": feat,
            "bloque": "topología" if feat in topo_feats else "codificación",
            "N": len(s),
            **meds,
            "H": round(H, 2),
            "eps2": round(eps2, 4),
            "p_perm": round(pval, 5),
        })
    df_kw_reg = pd.DataFrame(kw_reg)
    print("\nKruskal-Wallis (medianas por macro-región):")
    print(df_kw_reg.to_string(index=False))

    # --- H3b: Sitios / archivos principales (n_cords >= 5) ---
    major_sites = ["Leymebamba", "Puruchuco", "Pachacamac", "Incahuasi", "Ica/Circum-Ica"]
    sub_site = df[df["site_group"].isin(major_sites) & (df["n_cords"] >= 5)].copy()
    print(f"\n--- H3b: Sitios principales (archive_dc + Incahuasi, n_cords >= 5): N = {len(sub_site)} quipus ---")
    print("Conteos por sitio:", sub_site["site_group"].value_counts().to_dict())

    kw_site = []
    for feat in all_feats:
        s = sub_site.dropna(subset=[feat])
        grps = [s.loc[s["site_group"] == st, feat].values for st in major_sites]
        meds = {st: round(float(np.median(g)), 3) if len(g) else np.nan for st, g in zip(major_sites, grps)}
        H, eps2, pval = kruskal_wallis_perm(grps, n_perm=5000, rng=rng)
        kw_site.append({
            "variable": feat,
            "bloque": "topología" if feat in topo_feats else "codificación",
            "N": len(s),
            **meds,
            "H": round(H, 2),
            "eps2": round(eps2, 4),
            "p_perm": round(pval, 5),
        })
    df_kw_site = pd.DataFrame(kw_site)
    print("\nKruskal-Wallis (medianas por sitio):")
    print(df_kw_site.to_string(index=False))

    # --- H3c: Predicción out-of-fold (5-fold CV) vs modelo nulo de permutación ---
    print("\n--- H3c: Separabilidad predictiva (5-fold CV balanced accuracy vs. azar) ---")
    cv_rows = []
    for target_name, sub_df, y_col in [
        ("Macro-region (4 classes)", sub_reg, "region"),
        ("Archaeological site (5 classes)", sub_site, "site_group"),
    ]:
        y = sub_df[y_col].values
        chance = 1.0 / len(np.unique(y))
        for feat_name, cols in [
            ("Pure topology only", topo_feats),
            ("Topology + coding", all_feats),
        ]:
            X = sub_df[cols].values.astype(float)
            # Log-transform skewed size variables
            X_t = X.copy()
            X_t[:, 0] = np.log1p(X_t[:, 0])  # log1p(n_cords)
            nc_obs, knn_obs = stratified_cv_balanced_acc(X_t, y, n_splits=5, k_nn=5, rng=rng)

            nc_null, knn_null = [], []
            for _ in range(300):
                yp = rng.permutation(y)
                a, b = stratified_cv_balanced_acc(X_t, yp, n_splits=5, k_nn=5, rng=rng)
                nc_null.append(a)
                knn_null.append(b)
            p_nc = (np.sum(np.array(nc_null) >= nc_obs) + 1) / (len(nc_null) + 1)
            p_knn = (np.sum(np.array(knn_null) >= knn_obs) + 1) / (len(knn_null) + 1)
            cv_rows.append({
                "objetivo": target_name,
                "features": feat_name,
                "N": len(y),
                "azar": round(chance, 3),
                "bal_acc_centroid": round(nc_obs, 3),
                "p_centroid": round(p_nc, 4),
                "bal_acc_5NN": round(knn_obs, 3),
                "p_5NN": round(p_knn, 4),
            })
    df_cv = pd.DataFrame(cv_rows)
    print(df_cv.to_string(index=False))

    # --- H3d: Auditoría de confusión por catalogador (CREATED_BY vs sitio) ---
    print("\n--- H3d: Control de sesgo de registro (CREATED_BY por sitio y cobertura de R/V) ---")
    conf = sub_site.groupby("site_group").agg(
        n=("KHIPU_ID", "size"),
        pct_con_RV=("recto_frac", lambda s: round(100 * s.notna().mean(), 1)),
        top_creators=("CREATED_BY", lambda s: dict(s.fillna("NA").value_counts().head(2))),
    )
    print(conf.to_string())

    df.to_csv(OUT_DIR / "h3_perfiles_quipus.csv", index=False)
    df_kw_reg.to_csv(OUT_DIR / "h3a_kruskal_regiones.csv", index=False)
    df_kw_site.to_csv(OUT_DIR / "h3b_kruskal_sitios.csv", index=False)
    df_cv.to_csv(OUT_DIR / "h3c_separabilidad_cv.csv", index=False)


if __name__ == "__main__":
    graphs, khipu, _, regions_dc, archive_dc = load_enriched_graphs(DB_PATH)
    run_h3(graphs, khipu, regions_dc, archive_dc)
