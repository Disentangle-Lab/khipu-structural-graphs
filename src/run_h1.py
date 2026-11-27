import sqlite3
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
import networkx as nx

PROJ_DIR = Path(__file__).resolve().parent.parent
DB_PATH = PROJ_DIR / "data" / "khipu.db"
OUT_DIR = PROJ_DIR / "results"
OUT_DIR.mkdir(exist_ok=True)


def load_enriched_graphs(db_path: Path):
    with sqlite3.connect(f"file:{db_path}?mode=ro", uri=True) as con:
        khipu = pd.read_sql("SELECT * FROM khipu_main", con)
        pcord_raw = pd.read_sql("SELECT * FROM primary_cord", con)
        cord = pd.read_sql(
            """SELECT KHIPU_ID, CORD_ID, CORD_LEVEL, CORD_ORDINAL, ATTACH_POS,
                      ATTACHMENT_TYPE, PENDANT_FROM, ATTACHED_TO, CORD_LENGTH,
                      TWIST, FIBER, CLUSTER_ID, CLUSTER_ORDINAL
               FROM cord""",
            con,
        )
        color_full = pd.read_sql(
            """SELECT KHIPU_ID, CORD_ID, FULL_COLOR, COLOR_RANGE, RANGE_BEG, RANGE_END
               FROM ascher_cord_color
               WHERE PCORD_FLAG = 0 AND CORD_ID IS NOT NULL""",
            con,
        )
        knot_detail = pd.read_sql(
            """SELECT CORD_ID, CLUSTER_ID, TYPE_CODE, DIRECTION, NUM_TURNS
               FROM knot""",
            con,
        )
        knot_clusters = pd.read_sql(
            """SELECT CORD_ID, CLUSTER_ID, START_POS, TOTAL_VALUE, ORDINAL, NUM_KNOTS
               FROM knot_cluster""",
            con,
        )
        regions_dc = pd.read_sql("SELECT * FROM regions_dc", con)
        archive_dc = pd.read_sql("SELECT * FROM archive_dc", con)

    pcord_clean = pcord_raw.drop_duplicates(subset=["KHIPU_ID", "PCORD_ID"]).reset_index(drop=True)

    cord["ATTACHMENT_TYPE"] = (
        cord["ATTACHMENT_TYPE"].fillna("").astype(str).str.strip().replace("", "NA")
    )
    cord["TWIST"] = cord["TWIST"].fillna("").astype(str).str.strip().replace("", "NA")
    cord["FIBER"] = cord["FIBER"].fillna("").astype(str).str.strip().replace("", "NA")

    cord_set = set(zip(cord["KHIPU_ID"], cord["CORD_ID"]))
    pc_set = set(zip(pcord_clean["KHIPU_ID"], pcord_clean["PCORD_ID"]))
    kinds = []
    for k, p in zip(cord["KHIPU_ID"], cord["PENDANT_FROM"]):
        in_c = (k, p) in cord_set
        in_p = (k, p) in pc_set
        if in_c and in_p:
            kinds.append("ambiguous")
        elif in_c:
            kinds.append("cord")
        elif in_p:
            kinds.append("pcord")
        else:
            kinds.append("none")
    cord["parent_kind"] = kinds
    cord["resolved"] = cord["parent_kind"].isin(["cord", "pcord"])

    color_full["FULL_COLOR"] = color_full["FULL_COLOR"].fillna("").astype(str).str.strip()
    color_valid = color_full[color_full["FULL_COLOR"] != ""].sort_values(
        ["KHIPU_ID", "CORD_ID", "COLOR_RANGE", "RANGE_BEG"]
    )
    color_by_cord = {}
    for cid, grp in color_valid.groupby("CORD_ID"):
        bands = tuple(grp["FULL_COLOR"].tolist())
        color_by_cord[int(cid)] = {
            "primary_color": bands[0],
            "color_bands": bands,
            "n_color_bands": len(bands),
            "is_banded": len(bands) > 1,
        }

    valid_cord_ids = set(cord["CORD_ID"])
    knot_valid = knot_detail[knot_detail["CORD_ID"].isin(valid_cord_ids)].copy()
    knot_valid["TYPE_CODE"] = knot_valid["TYPE_CODE"].fillna("").astype(str).str.strip()
    knot_valid["DIRECTION"] = knot_valid["DIRECTION"].fillna("").astype(str).str.strip()

    kc_valid = knot_clusters[knot_clusters["CORD_ID"].isin(valid_cord_ids)]
    kc_counts = kc_valid.groupby("CORD_ID").size().to_dict()

    knot_by_cord = {}
    for cid, grp in knot_valid.groupby("CORD_ID"):
        tc = grp["TYPE_CODE"].value_counts()
        dirs = grp.loc[grp["DIRECTION"].isin(["S", "Z"]), "DIRECTION"].value_counts()
        n_dir_s = int(dirs.get("S", 0))
        n_dir_z = int(dirs.get("Z", 0))
        dom_dir = "S" if n_dir_s > n_dir_z else ("Z" if n_dir_z > n_dir_s else None)
        knot_by_cord[int(cid)] = {
            "n_knots": int(len(grp)),
            "n_knot_clusters": int(kc_counts.get(cid, 0)),
            "n_S": int(tc.get("S", 0)),
            "n_L": int(tc.get("L", 0)),
            "n_E": int(tc.get("E", 0)),
            "n_dir_S": n_dir_s,
            "n_dir_Z": n_dir_z,
            "dominant_knot_dir": dom_dir,
        }

    pcord_by_k = {k: grp for k, grp in pcord_clean.groupby("KHIPU_ID")}
    cord_by_k = {k: grp for k, grp in cord.groupby("KHIPU_ID")}

    graphs = {}
    for _, row in khipu.iterrows():
        kid = int(row["KHIPU_ID"])
        g = nx.DiGraph(khipu_id=kid)
        root = f"K:{kid}"
        g.add_node(root, kind="khipu", **row.to_dict())

        pc_nodes = {}
        if kid in pcord_by_k:
            for _, p in pcord_by_k[kid].iterrows():
                n = f"P:{kid}:{p['PCORD_ID']}"
                pc_nodes[p["PCORD_ID"]] = n
                g.add_node(n, kind="primary_cord", length=p["PCORD_LENGTH"],
                           fiber=p["FIBER"], twist=p["TWIST"])
                g.add_edge(root, n, relation="has_primary_cord")

        siblings = defaultdict(list)
        if kid in cord_by_k:
            local = cord_by_k[kid]
            c_nodes = {int(c): f"C:{kid}:{int(c)}" for c in local["CORD_ID"]}
            for _, c in local.iterrows():
                cid = int(c["CORD_ID"])
                n = c_nodes[cid]
                col_info = color_by_cord.get(cid, {
                    "primary_color": None, "color_bands": (), "n_color_bands": 0, "is_banded": False
                })
                kn_info = knot_by_cord.get(cid, {
                    "n_knots": 0, "n_knot_clusters": 0, "n_S": 0, "n_L": 0, "n_E": 0,
                    "n_dir_S": 0, "n_dir_Z": 0, "dominant_knot_dir": None
                })
                plane = "top" if (pd.notna(c["CORD_LEVEL"]) and c["CORD_LEVEL"] <= 0) else "pendant"
                cluster_id = int(c["CLUSTER_ID"]) if pd.notna(c["CLUSTER_ID"]) and c["CLUSTER_ID"] > 0 else None

                g.add_node(
                    n, kind="cord", cord_id=cid,
                    level_flag=int(c["CORD_LEVEL"]) if pd.notna(c["CORD_LEVEL"]) else None,
                    plane=plane,
                    ordinal=c["CORD_ORDINAL"], position=c["ATTACH_POS"],
                    cluster_id=cluster_id,
                    cluster_ordinal=int(c["CLUSTER_ORDINAL"]) if pd.notna(c["CLUSTER_ORDINAL"]) else None,
                    attachment_type=c["ATTACHMENT_TYPE"],
                    length=c["CORD_LENGTH"], twist=c["TWIST"], fibre=c["FIBER"],
                    parent_kind=c["parent_kind"], resolved=bool(c["resolved"]),
                    has_knots=kn_info["n_knots"] > 0,
                    **col_info, **kn_info,
                )

                if c["parent_kind"] == "cord":
                    parent = c_nodes[int(c["PENDANT_FROM"])]
                elif c["parent_kind"] == "pcord":
                    parent = pc_nodes[int(c["PENDANT_FROM"])]
                else:
                    g.add_edge(root, n, relation="unresolved_parent")
                    continue

                rel = "top_cord_of" if (plane == "top" and c["parent_kind"] == "pcord") else "suspends_from"
                g.add_edge(parent, n, relation=rel)
                siblings[(parent, plane)].append(n)

            for (parent, plane), sibs in siblings.items():
                ordered = sorted(sibs, key=lambda x: (
                    g.nodes[x]["ordinal"] if pd.notna(g.nodes[x]["ordinal"]) else float("inf"),
                    g.nodes[x]["position"] if pd.notna(g.nodes[x]["position"]) else float("inf"),
                    g.nodes[x]["cord_id"],
                ))
                for a, b in zip(ordered, ordered[1:]):
                    ca, cb = g.nodes[a]["cluster_id"], g.nodes[b]["cluster_id"]
                    if ca is not None and cb is not None:
                        cl_rel = "intra" if ca == cb else "inter"
                    else:
                        cl_rel = "unclustered"
                    g.add_edge(a, b, relation="next_to", parent=parent, plane=plane,
                               same_cluster=(cl_rel == "intra"), cluster_rel=cl_rel)
        graphs[kid] = g

    return graphs, khipu, cord, regions_dc, archive_dc


def perm_test_mean_gt_zero(vals: np.ndarray, n_perm: int = 5000, rng=None):
    """Two-sided sign-flip permutation test for paired differences around 0, plus bootstrap 95% CI."""
    vals = np.asarray(vals, dtype=float)
    n = len(vals)
    if n == 0:
        return np.nan, np.nan, np.nan, np.nan
    obs = vals.mean()
    signs = rng.choice([-1.0, 1.0], size=(n_perm, n))
    perm_means = (signs * vals).mean(axis=1)
    p_val = (np.sum(np.abs(perm_means) >= abs(obs)) + 1) / (n_perm + 1)
    idx = rng.integers(0, n, size=(2000, n))
    boot = vals[idx].mean(axis=1)
    ci_lo, ci_hi = np.percentile(boot, [2.5, 97.5])
    return obs, ci_lo, ci_hi, p_val


def run_h1(graphs: dict, n_perm_seq: int = 200):
    rng = np.random.default_rng(42)

    # Valid value extractors (None = exclude from test to avoid missingness artifacts)
    extractors = {
        "primary_color": lambda d: d["primary_color"] if d["primary_color"] not in (None, "") else None,
        "attachment_RV": lambda d: d["attachment_type"] if d["attachment_type"] in ("R", "V") else None,
        "twist_SZ": lambda d: d["twist"] if d["twist"] in ("S", "Z") else None,
        "has_knots": lambda d: bool(d["has_knots"]),
    }

    print("=== HYPOTHESIS 1: STRUCTURAL HOMOPHILY & CLUSTER BOUNDARIES ===\n")

    # 1A. Horizontal: next_to (intra-cluster vs inter-cluster, solo cuerdas colgantes del cordón principal)
    # Null model: permute labels among all valid sibling nodes in the same (khipu, parent, plane)
    # Analytical expected match under random permutation of N labeled nodes in the same sequence:
    # E[match] = sum(c_i * (c_i - 1)) / (N * (N - 1))
    horiz_rows = []
    boundary_rows = []

    for attr, fn in extractors.items():
        per_khipu_intra = []
        per_khipu_inter = []
        per_khipu_paired = []

        # Micro accumulators
        micro = {
            "intra": [0, 0, 0.0],  # match, total, sum_expected
            "inter": [0, 0, 0.0],
        }

        for kid, g in graphs.items():
            # Group level-1 pendant next_to edges by parent (primary_cord)
            seq_edges = defaultdict(list)
            for u, v, ed in g.edges(data=True):
                if ed["relation"] == "next_to" and ed["plane"] == "pendant" and g.nodes[u]["parent_kind"] == "pcord":
                    if ed["cluster_rel"] in ("intra", "inter"):
                        vu, vv = fn(g.nodes[u]), fn(g.nodes[v])
                        if vu is not None and vv is not None:
                            seq_edges[ed["parent"]].append((u, v, vu, vv, ed["cluster_rel"]))

            k_intra_m, k_intra_n, k_intra_exp = 0, 0, 0.0
            k_inter_m, k_inter_n, k_inter_exp = 0, 0, 0.0

            for parent, edges in seq_edges.items():
                # Collect ALL valid pendant siblings under this parent for exact permutation null
                sib_vals = [
                    fn(g.nodes[n])
                    for n in g.successors(parent)
                    if g.nodes[n].get("kind") == "cord"
                    and g.nodes[n].get("plane") == "pendant"
                    and fn(g.nodes[n]) is not None
                ]
                N = len(sib_vals)
                if N < 2:
                    continue
                vc = pd.Series(sib_vals).value_counts().values
                # Require non-constant attribute within sequence so homophily is well-defined
                if len(vc) < 2:
                    continue
                p_null = float(np.sum(vc * (vc - 1)) / (N * (N - 1)))

                for _, _, vu, vv, crel in edges:
                    m = int(vu == vv)
                    if crel == "intra":
                        k_intra_m += m
                        k_intra_n += 1
                        k_intra_exp += p_null
                    else:
                        k_inter_m += m
                        k_inter_n += 1
                        k_inter_exp += p_null

            if k_intra_n > 0:
                obs_i = k_intra_m / k_intra_n
                exp_i = k_intra_exp / k_intra_n
                per_khipu_intra.append((kid, obs_i, exp_i, obs_i - exp_i, k_intra_n))
                micro["intra"][0] += k_intra_m
                micro["intra"][1] += k_intra_n
                micro["intra"][2] += k_intra_exp

            if k_inter_n > 0:
                obs_e = k_inter_m / k_inter_n
                exp_e = k_inter_exp / k_inter_n
                per_khipu_inter.append((kid, obs_e, exp_e, obs_e - exp_e, k_inter_n))
                micro["inter"][0] += k_inter_m
                micro["inter"][1] += k_inter_n
                micro["inter"][2] += k_inter_exp

            if k_intra_n > 0 and k_inter_n > 0:
                obs_i = k_intra_m / k_intra_n
                obs_e = k_inter_m / k_inter_n
                per_khipu_paired.append((kid, obs_i, obs_e, obs_i - obs_e))

        for crel, arr in [("intra_cluster", per_khipu_intra), ("inter_cluster", per_khipu_inter)]:
            df_k = pd.DataFrame(arr, columns=["khipu_id", "obs", "exp", "delta", "n_edges"])
            mean_d, lo, hi, pval = perm_test_mean_gt_zero(df_k["delta"].values, rng=rng)
            key = "intra" if crel == "intra_cluster" else "inter"
            m_obs = micro[key][0] / micro[key][1] if micro[key][1] else np.nan
            m_exp = micro[key][2] / micro[key][1] if micro[key][1] else np.nan
            horiz_rows.append({
                "atributo": attr,
                "arista": f"next_to ({crel})",
                "n_quipus": len(df_k),
                "n_aristas": int(micro[key][1]),
                "obs_macro": round(df_k["obs"].mean(), 4),
                "nulo_macro": round(df_k["exp"].mean(), 4),
                "exceso_macro": round(mean_d, 4),
                "ic95": f"[{lo:+.4f}, {hi:+.4f}]",
                "pct_quipus_pos": round(100 * (df_k["delta"] > 0).mean(), 1),
                "obs_micro": round(m_obs, 4),
                "nulo_micro": round(m_exp, 4),
                "p_perm": round(pval, 5),
            })

        df_p = pd.DataFrame(per_khipu_paired, columns=["khipu_id", "obs_intra", "obs_inter", "drop"])
        mean_drop, lo_d, hi_d, p_d = perm_test_mean_gt_zero(df_p["drop"].values, rng=rng)
        boundary_rows.append({
            "atributo": attr,
            "n_quipus_pareados": len(df_p),
            "intra_media": round(df_p["obs_intra"].mean(), 4),
            "inter_media": round(df_p["obs_inter"].mean(), 4),
            "caida_frontera": round(mean_drop, 4),
            "ic95": f"[{lo_d:+.4f}, {hi_d:+.4f}]",
            "pct_intra_gt_inter": round(100 * (df_p["drop"] > 0).mean(), 1),
            "p_perm": round(p_d, 5),
        })

    # 1B. Vertical: suspends_from (cord -> cord, herencia padre -> subsidiaria)
    # Null model (estricto por nivel): para cada quipu, para cada transición (nivel padre -> nivel hijo),
    # empareja al azar valores observados en padres vs valores observados en hijos del mismo quipu:
    # E[match] = sum_v P_padres(v) * P_hijos(v) (exacto bajo permutación de enlaces padre-hijo!)
    vert_rows = []
    for attr, fn in extractors.items():
        per_k = []
        micro_m, micro_n, micro_exp = 0, 0, 0.0

        for kid, g in graphs.items():
            pairs = []
            for u, v, ed in g.edges(data=True):
                if ed["relation"] == "suspends_from" and g.nodes[u]["kind"] == "cord" and g.nodes[v]["kind"] == "cord":
                    vu, vv = fn(g.nodes[u]), fn(g.nodes[v])
                    if vu is not None and vv is not None:
                        pairs.append((vu, vv))
            if len(pairs) < 2:
                continue
            p_vals = [x[0] for x in pairs]
            c_vals = [x[1] for x in pairs]
            # Need variation in at least one side (in fact both sides to make link permutation non-degenerate)
            if len(set(p_vals)) < 2 or len(set(c_vals)) < 2:
                continue
            p_dist = pd.Series(p_vals).value_counts(normalize=True)
            c_dist = pd.Series(c_vals).value_counts(normalize=True)
            common = p_dist.index.intersection(c_dist.index)
            e_null = float((p_dist.loc[common] * c_dist.loc[common]).sum())
            obs = float(np.mean([a == b for a, b in pairs]))
            per_k.append((kid, obs, e_null, obs - e_null, len(pairs)))
            micro_m += sum(a == b for a, b in pairs)
            micro_n += len(pairs)
            micro_exp += e_null * len(pairs)

        df_v = pd.DataFrame(per_k, columns=["khipu_id", "obs", "exp", "delta", "n_edges"])
        mean_d, lo, hi, pval = perm_test_mean_gt_zero(df_v["delta"].values, rng=rng)
        vert_rows.append({
            "atributo": attr,
            "arista": "suspends_from (padre->hija)",
            "n_quipus": len(df_v),
            "n_aristas": int(micro_n),
            "obs_macro": round(df_v["obs"].mean(), 4),
            "nulo_macro": round(df_v["exp"].mean(), 4),
            "exceso_macro": round(mean_d, 4),
            "ic95": f"[{lo:+.4f}, {hi:+.4f}]",
            "pct_quipus_pos": round(100 * (df_v["delta"] > 0).mean(), 1),
            "obs_micro": round(micro_m / micro_n, 4) if micro_n else np.nan,
            "nulo_micro": round(micro_exp / micro_n, 4) if micro_n else np.nan,
            "p_perm": round(pval, 5),
        })

    df_h1_all = pd.DataFrame(horiz_rows + vert_rows)
    df_h1_bound = pd.DataFrame(boundary_rows)
    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)
    print("--- 1A & 1B: Exceso de homofilia vs. modelo nulo intra-quipu ---")
    print(df_h1_all.to_string(index=False))
    print("\n--- 1C: Caída de homofilia justo en la frontera de cluster (intra vs. inter, pareado por quipu) ---")
    print(df_h1_bound.to_string(index=False))

    df_h1_all.to_csv(OUT_DIR / "h1_homofilia.csv", index=False)
    df_h1_bound.to_csv(OUT_DIR / "h1_frontera_cluster.csv", index=False)


if __name__ == "__main__":
    graphs, khipu, cord, regions_dc, archive_dc = load_enriched_graphs(DB_PATH)
    run_h1(graphs)
    print("\n=== AUDITORÍA RÁPIDA PARA H2 Y H3 ===")
    print("TWIST en cord:", cord["TWIST"].value_counts().to_dict())
    print("REGION en khipu_main:\n", khipu["REGION"].fillna("(null)").replace("", "(vacío)").value_counts().head(15))
    print("\nPROVENANCE top 15:\n", khipu["PROVENANCE"].fillna("(null)").replace("", "(vacío)").value_counts().head(15))
    print("\nregions_dc shape:", regions_dc.shape)
    print(regions_dc["region"].value_counts().head(15))
    print("\nARCHIVE_NUM en khipu_main:\n", khipu["ARCHIVE_NUM"].value_counts(dropna=False).head(10))
    print("\nCOMPLETE en khipu_main:\n", khipu["COMPLETE"].value_counts(dropna=False).head(10))
