"""Ruta B3 — Joint multivariate within-khipu fixed-effects models (FE-Logit for has_knots, FE-OLS for log10(cord_val)) with khipu-clustered robust SEs."""

import math
import sqlite3
from pathlib import Path
import numpy as np
import pandas as pd
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs
from run_h2 import extract_cord_table
from run_f1_1_decimals_sums import load_decimal_values


def normal_two_sided_p(z: float) -> float:
    return math.erfc(abs(z) / math.sqrt(2.0))


def fit_fe_ols_clustered(df: pd.DataFrame, y_col: str, x_cols: list[str], group_col: str = "khipu_id"):
    """Exact within-khipu fixed-effects OLS with Liang-Zeger / Arellano khipu-clustered SEs + VIF."""
    sub = df[[group_col, y_col] + x_cols].dropna().copy()
    # Keep groups with >=2 observations
    sub = sub.groupby(group_col).filter(lambda g: len(g) >= 2).reset_index(drop=True)
    G = sub[group_col].nunique()
    N = len(sub)
    p = len(x_cols)

    # Demean within khipu
    grp_means_y = sub.groupby(group_col)[y_col].transform("mean").values
    y_dm = sub[y_col].values.astype(float) - grp_means_y
    X_dm = np.column_stack([
        sub[c].values.astype(float) - sub.groupby(group_col)[c].transform("mean").values
        for c in x_cols
    ])

    XtX_inv = np.linalg.inv(X_dm.T @ X_dm)
    beta = XtX_inv @ (X_dm.T @ y_dm)
    resid = y_dm - X_dm @ beta

    # Within-R^2
    ss_res = float(np.sum(resid ** 2))
    ss_tot = float(np.sum(y_dm ** 2))
    r2_within = 1.0 - ss_res / ss_tot if ss_tot > 0 else np.nan

    # Cluster-robust sandwich covariance (CR1 small-sample correction)
    meat = np.zeros((p, p), dtype=float)
    g_codes = sub[group_col].values
    # Group score sums X_g^T e_g
    scores = X_dm * resid[:, None]
    score_df = pd.DataFrame(scores).groupby(g_codes).sum().values
    meat = score_df.T @ score_df
    dof_corr = (G / (G - 1.0)) * ((N - 1.0) / (N - G - p))
    vcov = dof_corr * (XtX_inv @ meat @ XtX_inv)
    se = np.sqrt(np.diag(vcov))

    # VIF on demeaned design matrix
    vifs = []
    for j in range(p):
        other = [k for k in range(p) if k != j]
        xj = X_dm[:, j]
        Xo = X_dm[:, other]
        b_o = np.linalg.lstsq(Xo, xj, rcond=None)[0]
        r2_j = 1.0 - np.sum((xj - Xo @ b_o) ** 2) / max(np.sum(xj ** 2), 1e-12)
        vifs.append(1.0 / max(1.0 - r2_j, 1e-6))

    rows = []
    for j, c in enumerate(x_cols):
        z = float(beta[j] / se[j])
        pval = normal_two_sided_p(z)
        lo = beta[j] - 1.96 * se[j]
        hi = beta[j] + 1.96 * se[j]
        rows.append({
            "predictor": c,
            "beta": round(float(beta[j]), 4),
            "se_cluster": round(float(se[j]), 4),
            "ci95": f"[{lo:+.4f}, {hi:+.4f}]",
            "fold_10beta": round(10.0 ** float(beta[j]), 3) if y_col == "log10_val" else np.nan,
            "z": round(z, 2),
            "p_value": round(pval, 6),
            "VIF": round(float(vifs[j]), 2),
        })
    return pd.DataFrame(rows), {"N": N, "G": G, "r2_within": round(r2_within, 4)}


def fit_fe_logit_clustered(df: pd.DataFrame, y_col: str, x_cols: list[str], group_col: str = "khipu_id", max_iter: int = 30):
    """
    Exact Fixed-Effects Logistic Regression via block-Schur Newton-Raphson IRLS
    with Liang-Zeger khipu-clustered sandwich standard errors.
    Only keeps khipus with non-degenerate y (both 0 and 1 observed).
    """
    sub = df[[group_col, y_col] + x_cols].dropna().copy()
    sub = sub.groupby(group_col).filter(lambda g: g[y_col].nunique() == 2).reset_index(drop=True)
    y = sub[y_col].values.astype(float)
    X = sub[x_cols].values.astype(float)
    g_ids, g_idx = np.unique(sub[group_col].values, return_inverse=True)
    N, p = X.shape
    G = len(g_ids)

    beta = np.zeros(p, dtype=float)
    # Initialize group intercepts from group log-odds
    p_g = np.bincount(g_idx, weights=y, minlength=G) / np.bincount(g_idx, minlength=G)
    p_g = np.clip(p_g, 0.05, 0.95)
    alpha = np.log(p_g / (1.0 - p_g))

    for it in range(max_iter):
        eta = alpha[g_idx] + X @ beta
        eta = np.clip(eta, -20.0, 20.0)
        mu = 1.0 / (1.0 + np.exp(-eta))
        w = np.maximum(mu * (1.0 - mu), 1e-8)
        r = y - mu

        # Gradient
        g_alpha = np.bincount(g_idx, weights=r, minlength=G)
        g_beta = X.T @ r

        # Hessian blocks (negative of second derivative -> positive definite)
        # H_aa = diag(d_g), H_ab = (G x p), H_bb = X^T W X
        d_g = np.bincount(g_idx, weights=w, minlength=G)
        d_inv = 1.0 / d_g
        wX = X * w[:, None]
        # H_ab[g, j] = sum_{i in g} w_i X_{ij}
        H_ab = np.zeros((G, p), dtype=float)
        for j in range(p):
            H_ab[:, j] = np.bincount(g_idx, weights=wX[:, j], minlength=G)
        H_bb = X.T @ wX

        # Schur complement: S = H_bb - H_ab^T D^{-1} H_ab
        S = H_bb - H_ab.T @ (H_ab * d_inv[:, None])
        rhs_beta = g_beta - H_ab.T @ (g_alpha * d_inv)
        step_beta = np.linalg.solve(S, rhs_beta)
        step_alpha = (g_alpha - H_ab @ step_beta) * d_inv

        beta += step_beta
        alpha += step_alpha
        if np.max(np.abs(step_beta)) < 1e-7 and np.max(np.abs(step_alpha)) < 1e-6:
            break

    # Final predicted probabilities and cluster-robust sandwich variance for beta
    eta = np.clip(alpha[g_idx] + X @ beta, -20.0, 20.0)
    mu = 1.0 / (1.0 + np.exp(-eta))
    w = np.maximum(mu * (1.0 - mu), 1e-8)
    r = y - mu
    d_g = np.bincount(g_idx, weights=w, minlength=G)
    d_inv = 1.0 / d_g
    wX = X * w[:, None]
    H_ab = np.column_stack([np.bincount(g_idx, weights=wX[:, j], minlength=G) for j in range(p)])
    H_bb = X.T @ wX
    S = H_bb - H_ab.T @ (H_ab * d_inv[:, None])
    S_inv = np.linalg.inv(S)

    # Effective demeaned score per cluster: u_g = sum_{i in g} r_i (X_i - \bar{X}_{w, g})
    X_wbar = H_ab * d_inv[:, None]
    X_tilde = X - X_wbar[g_idx]
    scores_i = X_tilde * r[:, None]
    scores_g = np.column_stack([np.bincount(g_idx, weights=scores_i[:, j], minlength=G) for j in range(p)])
    meat = scores_g.T @ scores_g
    vcov = (G / (G - 1.0)) * (S_inv @ meat @ S_inv)
    se = np.sqrt(np.diag(vcov))

    # McFadden within-null pseudo-R^2 (comparing against intercept-only per-khipu model)
    ll_full = float(np.sum(y * np.log(np.clip(mu, 1e-12, 1 - 1e-12)) + (1 - y) * np.log(np.clip(1 - mu, 1e-12, 1 - 1e-12))))
    p0_g = np.bincount(g_idx, weights=y, minlength=G) / np.bincount(g_idx, minlength=G)
    mu0 = p0_g[g_idx]
    ll_null = float(np.sum(y * np.log(np.clip(mu0, 1e-12, 1 - 1e-12)) + (1 - y) * np.log(np.clip(1 - mu0, 1e-12, 1 - 1e-12))))
    pseudo_r2 = 1.0 - ll_full / ll_null

    # Average marginal effect (AME) on P(has_knots)
    mean_slope = float(np.mean(mu * (1.0 - mu)))

    rows = []
    for j, c in enumerate(x_cols):
        z = float(beta[j] / se[j])
        pval = normal_two_sided_p(z)
        lo = beta[j] - 1.96 * se[j]
        hi = beta[j] + 1.96 * se[j]
        rows.append({
            "predictor": c,
            "log_odds": round(float(beta[j]), 4),
            "se_cluster": round(float(se[j]), 4),
            "OR": round(math.exp(float(beta[j])), 3),
            "OR_ci95": f"[{math.exp(lo):.3f}, {math.exp(hi):.3f}]",
            "AME_pp": round(100.0 * mean_slope * float(beta[j]), 2),
            "z": round(z, 2),
            "p_value": round(pval, 6),
        })
    return pd.DataFrame(rows), {"N": N, "G": G, "pseudo_r2_within": round(pseudo_r2, 4)}


def main():
    graphs, _, _, _, _ = load_enriched_graphs(DB_PATH)
    df_c = extract_cord_table(graphs)
    df_val = load_decimal_values(DB_PATH)[["CORD_ID", "cord_val", "is_intact"]]

    df = df_c.merge(df_val, left_on="cord_id", right_on="CORD_ID", how="left")
    df["y_knots"] = df["has_knots"].astype(int)
    df["is_intact"] = df["is_intact"].astype(int)
    df["is_subsidiary"] = (df["lvl_grp"] == "subsidiary_L2plus").astype(int)
    df["is_top_cord"] = (df["lvl_grp"] == "top_le0").astype(int)
    df["has_subs_num"] = df["has_subs"].astype(int)
    df["is_first_in_cluster"] = (df["cluster_ordinal"] == 1).astype(int)
    df["is_banded_num"] = df["is_banded"].astype(int)
    df["is_recto"] = np.where(df["attachment_type"] == "R", 1.0, np.where(df["attachment_type"] == "V", 0.0, np.nan))
    df["log10_val"] = np.where(df["cord_val"] > 0, np.log10(df["cord_val"].clip(lower=1)), np.nan)

    core_x = [
        "is_intact",
        "is_subsidiary",
        "is_top_cord",
        "has_subs_num",
        "is_first_in_cluster",
        "is_banded_num",
    ]
    rv_x = core_x + ["is_recto"]

    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)

    print("=== RUTA B3: JOINT MULTIVARIATE WITHIN-KHIPU FIXED-EFFECTS MODELS ===\n")

    # Model 1A: FE-Logit on has_knots (full corpus)
    m1a_df, m1a_info = fit_fe_logit_clustered(df, "y_knots", core_x)
    print(f"--- Model 1A: Within-Khipu FE-Logit -> P(has_knots) [N={m1a_info['N']:,} cords, G={m1a_info['G']} khipus, within pseudo-R2={m1a_info['pseudo_r2_within']}] ---")
    print(m1a_df.to_string(index=False))

    # Model 1B: FE-Logit on has_knots (+ is_recto on R/V-recorded subset)
    m1b_df, m1b_info = fit_fe_logit_clustered(df, "y_knots", rv_x)
    print(f"\n--- Model 1B: Within-Khipu FE-Logit -> P(has_knots) + Recto/Verso [N={m1b_info['N']:,} cords, G={m1b_info['G']} khipus, within pseudo-R2={m1b_info['pseudo_r2_within']}] ---")
    print(m1b_df.to_string(index=False))

    # Model 2A: FE-OLS on log10(cord_val) (knotted cords with val > 0)
    m2a_df, m2a_info = fit_fe_ols_clustered(df, "log10_val", core_x)
    print(f"\n--- Model 2A: Within-Khipu FE-OLS -> log10(cord_val) [N={m2a_info['N']:,} cords, G={m2a_info['G']} khipus, within R2={m2a_info['r2_within']}] ---")
    print(m2a_df.to_string(index=False))

    # Model 2B: FE-OLS on log10(cord_val) (+ is_recto on R/V-recorded subset)
    m2b_df, m2b_info = fit_fe_ols_clustered(df, "log10_val", rv_x)
    print(f"\n--- Model 2B: Within-Khipu FE-OLS -> log10(cord_val) + Recto/Verso [N={m2b_info['N']:,} cords, G={m2b_info['G']} khipus, within R2={m2b_info['r2_within']}] ---")
    print(m2b_df.to_string(index=False))

    m1a_df.to_csv(OUT_DIR / "b3_fe_logit_knots_full.csv", index=False)
    m1b_df.to_csv(OUT_DIR / "b3_fe_logit_knots_rv.csv", index=False)
    m2a_df.to_csv(OUT_DIR / "b3_fe_ols_logval_full.csv", index=False)
    m2b_df.to_csv(OUT_DIR / "b3_fe_ols_logval_rv.csv", index=False)


if __name__ == "__main__":
    main()
