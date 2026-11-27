import numpy as np
import pandas as pd
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs
from run_h3 import build_khipu_profiles


def analyze_khipu_chromatic(g, n_perm: int = 400, rng=None) -> dict | None:
    """
    Analiza la secuencia cromática de cuerdas colgantes (nivel 1, parent_kind == 'pcord')
    de un quipu usando la cadena `next_to` y los `cluster_id`.
    """
    # Encontrar nodos de cordón principal
    pc_nodes = [n for n, d in g.nodes(data=True) if d.get("kind") == "primary_cord"]
    if not pc_nodes:
        return None
    pc = pc_nodes[0]

    # Cuerdas colgantes directas del cordón principal en orden `next_to`
    pendants = [
        n for n in g.successors(pc)
        if g.nodes[n].get("kind") == "cord" and g.nodes[n].get("plane") == "pendant"
    ]
    pendants.sort(key=lambda x: (
        g.nodes[x]["ordinal"] if pd.notna(g.nodes[x]["ordinal"]) else float("inf"),
        g.nodes[x]["position"] if pd.notna(g.nodes[x]["position"]) else float("inf"),
        g.nodes[x]["cord_id"],
    ))

    # Filtrar a cuerdas con color válido
    seq = [
        (g.nodes[n]["primary_color"], g.nodes[n]["cluster_id"], g.nodes[n]["cluster_ordinal"])
        for n in pendants
        if g.nodes[n]["primary_color"] not in (None, "")
    ]
    if len(seq) < 10:
        return None

    colors = np.array([s[0] for s in seq], dtype=object)
    clusters = [s[1] for s in seq]
    uniq, counts = np.unique(colors, return_counts=True)
    if len(uniq) < 2:
        return None

    # Codificar colores como enteros para permutaciones ultrarrápidas
    col_map = {c: i for i, c in enumerate(uniq)}
    col_int = np.array([col_map[c] for c in colors], dtype=np.int32)
    N = len(col_int)
    p_null = float(np.sum(counts * (counts - 1)) / (N * (N - 1)))

    # 1. Lag-1 general y lag-1 intra-cluster
    adj_same = col_int[:-1] == col_int[1:]
    lag1_obs = float(adj_same.mean())
    lag1_exc = lag1_obs - p_null

    intra_mask = np.array([
        (clusters[i] is not None) and (clusters[i] == clusters[i + 1])
        for i in range(N - 1)
    ])
    n_intra = int(intra_mask.sum())
    intra_obs = float(adj_same[intra_mask].mean()) if n_intra >= 3 else np.nan
    intra_exc = (intra_obs - p_null) if n_intra >= 3 else np.nan

    # 2. Alineamiento posicional entre clusters consecutivos (seriado por cluster)
    # Construir lista ordenada de clusters contiguos con >= 2 cuerdas
    cl_seqs = []
    cur_cl, cur_vals = None, []
    for c_id, col_v in zip(clusters, col_int):
        if c_id is None:
            if cur_cl is not None:
                cl_seqs.append(cur_vals)
                cur_cl, cur_vals = None, []
            continue
        if c_id != cur_cl:
            if cur_cl is not None:
                cl_seqs.append(cur_vals)
            cur_cl, cur_vals = c_id, [col_v]
        else:
            cur_vals.append(col_v)
    if cur_cl is not None:
        cl_seqs.append(cur_vals)

    # Pares de índices (i, j) en `col_int` correspondientes a la misma posición dentro de clusters consecutivos
    # Guardamos índices planos para poder re-evaluar bajo permutación de `col_int`
    cl_spans = []
    pos_cursor = 0
    # Reconstruir spans reales sobre col_int
    idx_spans = []
    i = 0
    while i < N:
        if clusters[i] is None:
            i += 1
            continue
        j = i
        while j < N and clusters[j] == clusters[i]:
            j += 1
        idx_spans.append((i, j))
        i = j

    ser_idx_a, ser_idx_b = [], []
    for (a0, a1), (b0, b1) in zip(idx_spans, idx_spans[1:]):
        L = min(a1 - a0, b1 - b0)
        if L >= 2:
            for k in range(L):
                ser_idx_a.append(a0 + k)
                ser_idx_b.append(b0 + k)

    n_ser_pairs = len(ser_idx_a)
    if n_ser_pairs >= 4:
        ser_a = np.array(ser_idx_a, dtype=np.int32)
        ser_b = np.array(ser_idx_b, dtype=np.int32)
        ser_obs = float((col_int[ser_a] == col_int[ser_b]).mean())
        ser_exc = ser_obs - p_null
    else:
        ser_a = ser_b = None
        ser_obs = ser_exc = np.nan

    # 3. Periodicidad por autocorrelación de lag L in [2..min(12, N//2)] sobre next_to
    max_lag = min(12, N // 2)
    lag_excs = {}
    for L in range(2, max_lag + 1):
        lag_excs[L] = float((col_int[:-L] == col_int[L:]).mean()) - p_null
    if lag_excs:
        best_lag = max(lag_excs, key=lag_excs.get)
        best_lag_exc = lag_excs[best_lag]
    else:
        best_lag, best_lag_exc = None, np.nan

    # 4. Pruebas de permutación intra-quipu (n_perm permutaciones de col_int)
    p_intra = np.nan
    p_ser_global = np.nan
    p_ser_within_cl = np.nan
    p_lag = np.nan

    if rng is not None:
        ge_intra = 0
        ge_ser = 0
        ge_ser_wc = 0
        ge_lag = 0

        for _ in range(n_perm):
            perm = rng.permutation(col_int)
            if n_intra >= 3:
                pi = float((perm[:-1] == perm[1:])[intra_mask].mean()) - p_null
                if pi >= intra_exc - 1e-12:
                    ge_intra += 1
            if ser_a is not None:
                ps = float((perm[ser_a] == perm[ser_b]).mean()) - p_null
                if ps >= ser_exc - 1e-12:
                    ge_ser += 1
            if lag_excs:
                # Corrección por máximo sobre todos los lags probados (controla comparaciones múltiples!)
                max_pl = max(float((perm[:-L] == perm[L:]).mean()) - p_null for L in lag_excs)
                if max_pl >= best_lag_exc - 1e-12:
                    ge_lag += 1

        # Prueba aún más estricta para seriado: permutar el orden DENTRO de cada cluster
        # (mantiene intacta la composición cromática de cada cluster, solo rompe el orden posicional!)
        if ser_a is not None:
            for _ in range(n_perm):
                perm_wc = col_int.copy()
                for a0, a1 in idx_spans:
                    if a1 - a0 > 1:
                        perm_wc[a0:a1] = rng.permutation(perm_wc[a0:a1])
                ps_wc = float((perm_wc[ser_a] == perm_wc[ser_b]).mean()) - p_null
                if ps_wc >= ser_exc - 1e-12:
                    ge_ser_wc += 1
            p_ser_within_cl = (ge_ser_wc + 1) / (n_perm + 1)

        if n_intra >= 3:
            p_intra = (ge_intra + 1) / (n_perm + 1)
        if ser_a is not None:
            p_ser_global = (ge_ser + 1) / (n_perm + 1)
        if lag_excs:
            p_lag = (ge_lag + 1) / (n_perm + 1)

    # 5. Clasificación limpia en regímenes cromáticos (alpha = 0.05)
    is_banded_sig = (not np.isnan(p_intra)) and (p_intra < 0.05) and (intra_exc > 0.05)
    # Seriado: significativo tanto por alineamiento entre clusters (contra permutación intra-cluster o global)
    # O por lag >= 2 corregido por múltiples lags
    is_seriated_cl = (not np.isnan(p_ser_within_cl)) and (p_ser_within_cl < 0.05) and (ser_exc > 0.05)
    is_seriated_lag = (not np.isnan(p_lag)) and (p_lag < 0.05) and (best_lag_exc > 0.05) and (best_lag_exc > lag1_exc + 0.05)
    is_seriated_sig = is_seriated_cl or is_seriated_lag

    if is_banded_sig and is_seriated_sig:
        regime = "Hybrid (banded+seriated)"
    elif is_seriated_sig:
        regime = "Seriated (A-B-C)"
    elif is_banded_sig:
        regime = "Color-banded"
    else:
        regime = "Unstructured"

    # Ejemplo compacto de los primeros 3 clusters para inspección cualitativa
    sample_str = " | ".join("-".join(colors[a0:a1][:8]) for a0, a1 in idx_spans[:3])

    return {
        "KHIPU_ID": g.graph["khipu_id"],
        "n_L1_colored": N,
        "n_colors": len(uniq),
        "n_clusters_L1": len(idx_spans),
        "p_null": round(p_null, 4),
        "intra_obs": round(intra_obs, 4) if not np.isnan(intra_obs) else np.nan,
        "intra_exc": round(intra_exc, 4) if not np.isnan(intra_exc) else np.nan,
        "p_intra": round(p_intra, 4) if not np.isnan(p_intra) else np.nan,
        "ser_obs": round(ser_obs, 4) if not np.isnan(ser_obs) else np.nan,
        "ser_exc": round(ser_exc, 4) if not np.isnan(ser_exc) else np.nan,
        "p_ser_global": round(p_ser_global, 4) if not np.isnan(p_ser_global) else np.nan,
        "p_ser_within_cl": round(p_ser_within_cl, 4) if not np.isnan(p_ser_within_cl) else np.nan,
        "best_lag": best_lag,
        "best_lag_exc": round(best_lag_exc, 4) if not np.isnan(best_lag_exc) else np.nan,
        "p_lag": round(p_lag, 4) if not np.isnan(p_lag) else np.nan,
        "regimen": regime,
        "muestra_clusters": sample_str,
    }


def main():
    rng = np.random.default_rng(42)
    graphs, khipu, _, regions_dc, archive_dc = load_enriched_graphs(DB_PATH)
    profiles = build_khipu_profiles(graphs, khipu, regions_dc, archive_dc)

    rows = []
    for kid, g in graphs.items():
        res = analyze_khipu_chromatic(g, n_perm=400, rng=rng)
        if res is not None:
            rows.append(res)

    df = pd.DataFrame(rows).merge(
        profiles[[
            "KHIPU_ID", "OKR_NUM", "PROVENANCE", "region", "site_group",
            "n_cords", "max_depth", "subsidiary_frac", "branching_rate",
            "has_top_cords", "knot_cord_frac", "color_entropy",
        ]],
        on="KHIPU_ID",
        how="left",
    )
    df = df.merge(khipu[["KHIPU_ID", "INVESTIGATOR_NUM"]], on="KHIPU_ID", how="left")

    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 240)
    pd.set_option("display.max_colwidth", 75)

    print("=== CHROMATIC GRAMMAR CLASSIFIER ON `next_to` ===")
    print(f"Quipus elegibles (>=10 colgantes L1 con color y >=2 colores): {len(df)} de {len(graphs)}\n")
    vc = df["regimen"].value_counts()
    for reg, cnt in vc.items():
        print(f"  {reg:<28}: {cnt:>4} ({100 * cnt / len(df):5.1f}%)")

    print("\n--- Distribución por sitio arqueológico (%) ---")
    major_sites = ["Puruchuco", "Leymebamba", "Incahuasi", "Pachacamac", "Ica/Circum-Ica"]
    sub_s = df[df["site_group"].isin(major_sites)]
    ct_cnt = pd.crosstab(sub_s["site_group"], sub_s["regimen"])
    ct_pct = (100 * ct_cnt.div(ct_cnt.sum(axis=1), axis=0)).round(1)
    ct_pct["N"] = ct_cnt.sum(axis=1)
    print(ct_pct.loc[major_sites].to_string())

    print("\n--- Distribución por macro-región (regions_dc, %) ---")
    major_regs = ["North", "Central", "SouthCentral", "South"]
    sub_r = df[df["region"].isin(major_regs)]
    ctr_cnt = pd.crosstab(sub_r["region"], sub_r["regimen"])
    ctr_pct = (100 * ctr_cnt.div(ctr_cnt.sum(axis=1), axis=0)).round(1)
    ctr_pct["N"] = ctr_cnt.sum(axis=1)
    print(ctr_pct.loc[major_regs].to_string())

    print("\n--- Median Topological Profile by Grammar cromático ---")
    topo_sum = df.groupby("regimen").agg(
        N=("KHIPU_ID", "size"),
        n_cords=("n_cords", "median"),
        max_depth=("max_depth", "median"),
        subsidiary_frac=("subsidiary_frac", "median"),
        has_top_pct=("has_top_cords", lambda s: round(100 * s.mean(), 1)),
        knot_frac=("knot_cord_frac", "median"),
        color_entropy=("color_entropy", "median"),
        intra_exc=("intra_exc", "median"),
        ser_exc=("ser_exc", "median"),
    ).round(3)
    print(topo_sum.to_string())

    print("\n--- Top 10 quipus Seriados (A-B-C) más puros ---")
    ser_top = df[df["regimen"] == "Seriated (A-B-C)"].sort_values("ser_exc", ascending=False).head(10)
    print(ser_top[[
        "KHIPU_ID", "OKR_NUM", "INVESTIGATOR_NUM", "PROVENANCE",
        "intra_exc", "ser_exc", "p_ser_within_cl", "best_lag", "muestra_clusters"
    ]].to_string(index=False))

    print("\n--- Top 5 quipus Híbridos (bloques seriados) ---")
    hyb_top = df[df["regimen"] == "Hybrid (banded+seriated)"].sort_values("ser_exc", ascending=False).head(5)
    print(hyb_top[[
        "KHIPU_ID", "OKR_NUM", "INVESTIGATOR_NUM", "PROVENANCE",
        "intra_exc", "ser_exc", "p_ser_within_cl", "best_lag", "muestra_clusters"
    ]].to_string(index=False))

    df.to_csv(OUT_DIR / "c1_patrones_cromaticos.csv", index=False)


if __name__ == "__main__":
    main()
