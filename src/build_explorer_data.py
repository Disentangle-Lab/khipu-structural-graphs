"""Build compact sharded JSON assets for the Disentangle Lab Interactive Khipu Explorer (GitHub Pages)."""

import json
import sqlite3
from pathlib import Path
import networkx as nx
import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve().parent
PROJ_DIR = _HERE.parent if _HERE.name in ("src", "src_en") else _HERE
DB_PATH = PROJ_DIR / "data" / "khipu.db"
RES_DIR = PROJ_DIR / "results_en" if (PROJ_DIR / "results_en").exists() else PROJ_DIR / "results"
DOCS_DATA = PROJ_DIR / "docs" / "data"
SHARDS_DIR = DOCS_DATA / "shards"
SHARDS_DIR.mkdir(parents=True, exist_ok=True)


def rgb_to_hex(r, g, b) -> str:
    if pd.isna(r) or pd.isna(g) or pd.isna(b):
        return "#8B7355"
    ri = max(0, min(255, int(round(float(r) * 255))))
    gi = max(0, min(255, int(round(float(g) * 255))))
    bi = max(0, min(255, int(round(float(b) * 255))))
    return f"#{ri:02X}{gi:02X}{bi:02X}"


def main():
    with sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True) as con:
        khipu = pd.read_sql("SELECT KHIPU_ID, OKR_NUM, INVESTIGATOR_NUM, MUSEUM_NUM, MUSEUM_NAME, PROVENANCE, ARCHIVE_NUM FROM khipu_main", con)
        pcord = pd.read_sql("SELECT KHIPU_ID, PCORD_ID, PCORD_LENGTH, FIBER, TWIST FROM primary_cord", con)
        cord = pd.read_sql(
            """SELECT c.KHIPU_ID, c.CORD_ID, c.CORD_LEVEL, c.CORD_ORDINAL, c.ATTACH_POS,
                      c.ATTACHMENT_TYPE, c.PENDANT_FROM, c.TERMINATION, c.CORD_LENGTH,
                      c.TWIST, c.FIBER, c.CLUSTER_ID, c.CLUSTER_ORDINAL,
                      cc.ORDINAL AS cc_ord
               FROM cord c
               LEFT JOIN cord_cluster cc ON c.CLUSTER_ID = cc.CLUSTER_ID""",
            con,
        )
        color_dc = pd.read_sql("SELECT AS_COLOR_CD, COLOR_DESCR, R_DEC, G_DEC, B_DEC FROM ascher_color_dc", con)
        cord_color = pd.read_sql(
            """SELECT KHIPU_ID, CORD_ID, PCORD_FLAG, COLOR_CD_1, COLOR_CD_2, FULL_COLOR, COLOR_RANGE, RANGE_BEG
               FROM ascher_cord_color
               WHERE CORD_ID IS NOT NULL""",
            con,
        )
        knot = pd.read_sql("SELECT CORD_ID, TYPE_CODE, DIRECTION, knot_value_type FROM knot", con)

    pcord_clean = pcord.drop_duplicates(subset=["KHIPU_ID", "PCORD_ID"]).reset_index(drop=True)
    pc_set = set(zip(pcord_clean["KHIPU_ID"], pcord_clean["PCORD_ID"]))
    cord_set = set(zip(cord["KHIPU_ID"], cord["CORD_ID"]))

    # Official Ascher ISCC-NBS RGB lookup
    hex_map = {
        str(r["AS_COLOR_CD"]).strip(): rgb_to_hex(r["R_DEC"], r["G_DEC"], r["B_DEC"])
        for _, r in color_dc.iterrows()
    }
    hex_map["W"] = "#EDE8DC"  # Warm archival cotton white (visible against parchment canvas)
    desc_map = {str(r["AS_COLOR_CD"]).strip(): str(r["COLOR_DESCR"]).strip() for _, r in color_dc.iterrows()}

    # Process cord colors (preserving bands + secondary hue for mottled/banded)
    cc_p = cord_color[cord_color["PCORD_FLAG"] == 0].copy()
    cc_p["FULL_COLOR"] = cc_p["FULL_COLOR"].fillna("").astype(str).str.strip()
    cc_p["COLOR_CD_1"] = cc_p["COLOR_CD_1"].fillna("").astype(str).str.strip()
    cc_p["COLOR_CD_2"] = cc_p["COLOR_CD_2"].fillna("").astype(str).str.strip()
    cc_p = cc_p[cc_p["FULL_COLOR"] != ""].sort_values(["KHIPU_ID", "CORD_ID", "COLOR_RANGE", "RANGE_BEG"])

    col_info = {}
    for cid, grp in cc_p.groupby("CORD_ID"):
        bands = grp["FULL_COLOR"].tolist()
        c1 = grp["COLOR_CD_1"].iloc[0]
        c2 = grp["COLOR_CD_2"].iloc[0]
        h1 = hex_map.get(c1, "#9A846B")
        # Secondary color: either 2nd band's COLOR_CD_1 or mottled COLOR_CD_2
        if len(grp) > 1 and grp["COLOR_CD_1"].iloc[1] in hex_map:
            h2 = hex_map[grp["COLOR_CD_1"].iloc[1]]
        elif c2 in hex_map:
            h2 = hex_map[c2]
        else:
            h2 = ""
        col_info[int(cid)] = (" / ".join(bands[:3]), h1, h2, int(len(bands) > 1))

    # Primary cord colors
    pc_col = cord_color[cord_color["PCORD_FLAG"] == 1].sort_values(["KHIPU_ID", "COLOR_RANGE"])
    pc_hex_map = {}
    for kid, grp in pc_col.groupby("KHIPU_ID"):
        c1 = str(grp["COLOR_CD_1"].iloc[0] or "").strip()
        pc_hex_map[int(kid)] = hex_map.get(c1, "#785A3A")

    # Knots aggregated per cord
    valid_cids = set(cord["CORD_ID"])
    kn = knot[knot["CORD_ID"].isin(valid_cids)].copy()
    kn["TYPE_CODE"] = kn["TYPE_CODE"].fillna("").astype(str).str.strip()
    kn["val"] = pd.to_numeric(kn["knot_value_type"], errors="coerce").fillna(0).astype(int)
    kn_agg = {}
    for cid, grp in kn.groupby("CORD_ID"):
        tc = grp["TYPE_CODE"].value_counts()
        kn_agg[int(cid)] = (
            int(grp.loc[grp["val"] > 0, "val"].sum()),
            int(len(grp)),
            int(tc.get("S", 0)),
            int(tc.get("L", 0)),
            int(tc.get("E", 0)),
        )

    # Load precomputed study results for rich badges/filters
    prof = pd.read_csv(RES_DIR / "h3_perfiles_quipus.csv").set_index("KHIPU_ID")
    chrom = pd.read_csv(RES_DIR / "c1_patrones_cromaticos.csv").set_index("KHIPU_ID")
    b1t = pd.read_csv(RES_DIR / "b1_topcords_taxonomy.csv")
    exact_top_cids = set(b1t.loc[b1t["exact_adj"] == 1, "CORD_ID"].astype(int))
    exact_top_by_k = b1t.groupby("KHIPU_ID")["exact_adj"].sum().to_dict()

    ik = pd.read_csv(RES_DIR / "c2_enlaces_interquipu.csv")
    st_col = "status" if "status" in ik.columns else "estado"
    real_ik = ik[ik[st_col].isin(["Confirmed_physical", "Confirmado_fisico"])]
    G_ik = nx.Graph([(int(r["src_KHIPU"]), int(r["dst_KHIPU"])) for _, r in real_ik.iterrows()])
    linked_map = {n: sorted(int(nb) for nb in G_ik.neighbors(n)) for n in G_ik.nodes()}

    pc_by_k = pcord_clean.set_index("KHIPU_ID").to_dict("index")
    cord_by_k = {int(k): grp for k, grp in cord.groupby("KHIPU_ID")}

    grammar_col = "grammar" if "grammar" in chrom.columns else "regimen"
    grammar_norm = {
        "Seriado (A-B-C)": "Seriated (A-B-C)",
        "Bloques monocromos": "Color-banded",
        "Híbrido (bloques seriados)": "Hybrid (banded+seriated)",
        "Sin patrón fuerte": "Unstructured",
    }

    N_SHARDS = 10
    shards = [{} for _ in range(N_SHARDS)]
    index_rows = []

    for _, kr in khipu.sort_values("KHIPU_ID").iterrows():
        kid = int(kr["KHIPU_ID"])
        shard_idx = kid % N_SHARDS
        local = cord_by_k.get(kid, pd.DataFrame())

        cords_packed = []
        tot_val = 0
        n_dmg = 0
        n_tops = 0
        n_knotted = 0

        if len(local) > 0:
            for _, c in local.iterrows():
                cid = int(c["CORD_ID"])
                pf = int(c["PENDANT_FROM"]) if pd.notna(c["PENDANT_FROM"]) else 0
                if (kid, pf) in cord_set:
                    parent = pf
                elif (kid, pf) in pc_set:
                    parent = 0
                else:
                    parent = -1

                lvl = int(c["CORD_LEVEL"]) if pd.notna(c["CORD_LEVEL"]) else 1
                if lvl <= 0:
                    n_tops += 1
                ord_v = int(c["CORD_ORDINAL"]) if pd.notna(c["CORD_ORDINAL"]) else 0
                cc_o = int(c["cc_ord"]) if pd.notna(c["cc_ord"]) else 0
                cl_o = int(c["CLUSTER_ORDINAL"]) if pd.notna(c["CLUSTER_ORDINAL"]) else 0
                att = str(c["ATTACHMENT_TYPE"] or "").strip() or "NA"
                term = str(c["TERMINATION"] or "").strip() or "NA"
                if term in ("B", "R"):
                    n_dmg += 1

                c_str, h1, h2, banded = col_info.get(cid, ("", "#A89F91", "", 0))
                val, nk, nS, nL, nE = kn_agg.get(cid, (0, 0, 0, 0, 0))
                if nk > 0:
                    n_knotted += 1
                tot_val += val
                is_exact_top = 1 if cid in exact_top_cids else 0

                # Compact array (18 fields)
                cords_packed.append([
                    cid, parent, lvl, ord_v, cc_o, cl_o,
                    att, term, c_str, h1, h2,
                    val, nk, nS, nL, nE, banded, is_exact_top,
                ])

        pc_r = pc_by_k.get(kid, {})
        shards[shard_idx][str(kid)] = {
            "pc_len": float(pc_r["PCORD_LENGTH"]) if pd.notna(pc_r.get("PCORD_LENGTH")) else None,
            "pc_fiber": str(pc_r.get("FIBER") or "").strip(),
            "pc_hex": pc_hex_map.get(kid, "#6B4F35"),
            "cords": cords_packed,
        }

        pr = prof.loc[kid] if kid in prof.index else None
        gram = "Not eligible (<10 L1)"
        if kid in chrom.index:
            raw_g = str(chrom.loc[kid, grammar_col])
            gram = grammar_norm.get(raw_g, raw_g)

        n_c = len(cords_packed)
        index_rows.append({
            "id": kid,
            "okr": str(kr["OKR_NUM"] or "").strip(),
            "inv": str(kr["INVESTIGATOR_NUM"] or "").strip(),
            "mus": str(kr["MUSEUM_NUM"] or "").strip(),
            "prov": str(kr["PROVENANCE"] or "").strip(),
            "region": str(pr["region"]) if (pr is not None and pd.notna(pr["region"])) else "",
            "site": str(pr["site_group"]) if (pr is not None and pd.notna(pr["site_group"])) else "",
            "grammar": gram,
            "n_cords": n_c,
            "max_depth": int(pr["max_depth"]) if (pr is not None and pd.notna(pr["max_depth"])) else 1,
            "sub_frac": round(float(pr["subsidiary_frac"]), 3) if (pr is not None and pd.notna(pr["subsidiary_frac"])) else 0.0,
            "n_clusters": int(pr["n_clusters"]) if (pr is not None and pd.notna(pr["n_clusters"])) else 0,
            "n_tops": n_tops,
            "top_exact": int(exact_top_by_k.get(kid, 0)),
            "pct_dmg": round(100.0 * n_dmg / n_c, 1) if n_c else 0.0,
            "knot_frac": round(100.0 * n_knotted / n_c, 1) if n_c else 0.0,
            "total_val": tot_val,
            "linked": linked_map.get(kid, []),
            "shard": shard_idx,
        })

    # Write compact minified JSONs
    (DOCS_DATA / "index.json").write_text(
        json.dumps({"khipus": index_rows, "color_desc": desc_map}, separators=(",", ":"), ensure_ascii=False),
        encoding="utf-8",
    )
    tot_bytes = (DOCS_DATA / "index.json").stat().st_size
    for i, sdata in enumerate(shards):
        sp = SHARDS_DIR / f"shard_{i}.json"
        sp.write_text(json.dumps(sdata, separators=(",", ":"), ensure_ascii=False), encoding="utf-8")
        tot_bytes += sp.stat().st_size

    print(f"Built explorer dataset: {len(index_rows)} khipus across {N_SHARDS} shards.")
    print(f"index.json: {(DOCS_DATA / 'index.json').stat().st_size / 1024:.1f} KB | Total JSON footprint: {tot_bytes / (1024*1024):.2f} MB")


if __name__ == "__main__":
    main()
