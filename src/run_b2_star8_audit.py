"""Ruta B2 — Forensic audit of AHU subtree motifs and the 8-subsidiary star outlier."""

from collections import Counter, defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
from run_h1 import DB_PATH, OUT_DIR, load_enriched_graphs
from run_f1_4_motifs_info import canonical_subtree_hash


def main():
    graphs, khipu, _, regions_dc, archive_dc = load_enriched_graphs(DB_PATH)
    km_map = khipu.set_index("KHIPU_ID")[["OKR_NUM", "INVESTIGATOR_NUM", "PROVENANCE"]].to_dict("index")

    motif_cords = Counter()
    motif_khipus = defaultdict(Counter)
    star_deg_cords = Counter()
    star_deg_khipus = defaultdict(Counter)

    for kid, g in graphs.items():
        for n, d in g.nodes(data=True):
            if d.get("kind") != "cord" or d.get("level_flag") != 1:
                continue
            sig = canonical_subtree_hash(g, n)
            if sig == "()":
                continue
            motif_cords[sig] += 1
            motif_khipus[sig][kid] += 1

            # Check if pure k-leaf star: "(" + "()"*k + ")"
            if sig.startswith("(") and sig.endswith(")"):
                inner = sig[1:-1]
                if inner and len(inner) % 2 == 0 and inner == "()" * (len(inner) // 2):
                    k = len(inner) // 2
                    star_deg_cords[k] += 1
                    star_deg_khipus[k][kid] += 1

    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 220)

    print("=== RUTA B2: FORENSIC AUDIT OF AHU SUBTREE MOTIFS & 8-LEAF STAR ===\n")

    # 1. Top 12 motifs with corpus spread vs. single-khipu concentration
    tot_br = sum(motif_cords.values())
    m_rows = []
    for sig, cnt in motif_cords.most_common(12):
        kc = motif_khipus[sig]
        top_kid, top_n = kc.most_common(1)[0]
        top_inv = km_map[top_kid]["INVESTIGATOR_NUM"]
        top_prov = str(km_map[top_kid]["PROVENANCE"] or "")[:16]
        m_rows.append({
            "motif_AHU": sig,
            "n_cords": cnt,
            "pct_branching": round(100 * cnt / tot_br, 2),
            "n_khipus": len(kc),
            "top1_khipu_share_pct": round(100 * top_n / cnt, 1),
            "top1_khipu": f"{top_kid} ({top_inv} | {top_prov})",
        })
    df_m = pd.DataFrame(m_rows)
    print("--- B2a. Top 12 AHU motifs: cord count vs. khipu spread & top-1 khipu concentration ---")
    print(df_m.to_string(index=False))

    # 2. Pure star degree k=1..12: cords vs. distinct khipus
    s_rows = []
    for k in range(1, 13):
        kc = star_deg_khipus[k]
        cnt = star_deg_cords[k]
        top_n = kc.most_common(1)[0][1] if kc else 0
        s_rows.append({
            "star_degree_k": k,
            "n_cords": cnt,
            "n_khipus": len(kc),
            "top1_khipu_cords": top_n,
            "top1_share_pct": round(100 * top_n / cnt, 1) if cnt else 0.0,
        })
    df_s = pd.DataFrame(s_rows)
    print("\n--- B2b. Pure k-leaf star distribution (k = 1..12): cords vs. distinct khipus ---")
    print(df_s.to_string(index=False))

    # 3. Exact breakdown of the 8-leaf star motif
    star8_sig = "(" + "()" * 8 + ")"
    s8_rows = []
    for kid, cnt in motif_khipus[star8_sig].most_common():
        meta = km_map[kid]
        s8_rows.append({
            "KHIPU_ID": kid,
            "OKR_NUM": meta["OKR_NUM"],
            "INV": meta["INVESTIGATOR_NUM"],
            "PROVENANCE": str(meta["PROVENANCE"] or ""),
            "n_star8_cords": cnt,
            "pct_of_all_star8": round(100 * cnt / motif_cords[star8_sig], 1),
        })
    df_s8 = pd.DataFrame(s8_rows)
    print(f"\n--- B2c. All khipus containing the 8-leaf star motif (total = {motif_cords[star8_sig]} cords) ---")
    print(df_s8.to_string(index=False))

    df_m.to_csv(OUT_DIR / "b2_motif_concentration.csv", index=False)
    df_s.to_csv(OUT_DIR / "b2_star_degree_distribution.csv", index=False)
    df_s8.to_csv(OUT_DIR / "b2_star8_breakdown.csv", index=False)


if __name__ == "__main__":
    main()
