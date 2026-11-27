import re
import sqlite3
from pathlib import Path
import networkx as nx
import pandas as pd

PROJ_DIR = Path(__file__).resolve().parent.parent
DB_PATH = PROJ_DIR / "data" / "khipu.db"
OUT_DIR = PROJ_DIR / "results"
OUT_DIR.mkdir(exist_ok=True)


def extract_inv_base(s: str) -> str:
    """Extrae la raíz del código del investigador (ej. 'UR1033F' -> 'UR1033', 'AS207B' -> 'AS207')."""
    if not s:
        return ""
    m = re.match(r"^\s*([A-Za-z]+0*\d+)", str(s))
    if not m:
        return str(s).strip().upper()
    prefix = re.match(r"^([A-Za-z]+)0*(\d+)$", m.group(1))
    return f"{prefix.group(1).upper()}{int(prefix.group(2))}" if prefix else m.group(1).upper()


def note_has_attachment_clue(text: str, partner_inv: str, partner_mus: str) -> tuple[bool, bool, str]:
    """Busca menciones de enlace físico y/o mención explícita del socio en las notas."""
    t = (text or "").strip()
    if not t:
        return False, False, ""
    tl = t.lower()
    kw_pat = r"(attach|tied|ti[e]d together|join|link|pass(?:es|ed)? through|wrap|connected|enlaz|two khipu|two quipu|part \d|stored with|associated)"
    has_kw = bool(re.search(kw_pat, tl))

    partner_mentioned = False
    if partner_inv:
        p_clean = re.sub(r"\s+", "", str(partner_inv)).upper()
        p_base = extract_inv_base(partner_inv)
        # Normalizar ceros a la izquierda (AS033F vs AS33F, UR243 vs UR 243)
        m_num = re.search(r"(\d+)", p_clean)
        if p_clean and p_clean.lower() in re.sub(r"\s+", "", tl):
            partner_mentioned = True
        elif p_base and len(p_base) >= 4:
            # Buscar p.ej. "UR 243" o "AS33" o "AS033"
            alpha = re.match(r"^([A-Z]+)(\d+)$", p_base)
            if alpha:
                pat = rf"\b{alpha.group(1)}\s*0*{alpha.group(2)}[a-z]?\b"
                if re.search(pat, t, flags=re.IGNORECASE):
                    partner_mentioned = True
                # Caso especial UR1033G <-> AS033G (Ascher vs Urton numbering: 1033 == AS033!)
                if alpha.group(1) == "UR" and len(alpha.group(2)) == 4 and alpha.group(2).startswith("1"):
                    as_num = int(alpha.group(2)[1:])
                    pat2 = rf"\bAS\s*0*{as_num}[a-z]?\b"
                    if re.search(pat2, t, flags=re.IGNORECASE):
                        partner_mentioned = True
    if partner_mus and len(str(partner_mus).strip()) >= 4:
        if str(partner_mus).strip().lower() in tl:
            partner_mentioned = True

    snippet = t.replace("\n", " ")[:140]
    return has_kw, partner_mentioned, snippet


def main():
    with sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True) as con:
        km = pd.read_sql(
            "SELECT KHIPU_ID, OKR_NUM, INVESTIGATOR_NUM, MUSEUM_NUM, PROVENANCE, ARCHIVE_NUM, NOTES FROM khipu_main",
            con,
        )
        pc = pd.read_sql(
            "SELECT KHIPU_ID, PCORD_ID, ATTACHED_TO_ID, NOTES AS PC_NOTES, plainnotes FROM primary_cord",
            con,
        )

    km_idx = km.set_index("KHIPU_ID").to_dict("index")
    pc_notes_map = (
        pc.groupby("KHIPU_ID")["PC_NOTES"]
        .apply(lambda s: " | ".join(sorted({str(x).strip() for x in s.dropna() if str(x).strip()})))
        .to_dict()
    )

    att = pc[pc["ATTACHED_TO_ID"].notna() & (pc["ATTACHED_TO_ID"] != 0)].copy()
    att["ATTACHED_TO_ID"] = att["ATTACHED_TO_ID"].astype(int)
    edges = att.drop_duplicates(["KHIPU_ID", "ATTACHED_TO_ID"]).sort_values(["KHIPU_ID", "ATTACHED_TO_ID"])

    G = nx.DiGraph()
    rows = []
    for _, r in edges.iterrows():
        u = int(r["KHIPU_ID"])
        v = int(r["ATTACHED_TO_ID"])
        G.add_edge(u, v)

        su = km_idx.get(u, {})
        sv = km_idx.get(v, {})
        inv_u, inv_v = str(su.get("INVESTIGATOR_NUM") or "").strip(), str(sv.get("INVESTIGATOR_NUM") or "").strip()
        mus_u, mus_v = str(su.get("MUSEUM_NUM") or "").strip(), str(sv.get("MUSEUM_NUM") or "").strip()
        prov_u, prov_v = str(su.get("PROVENANCE") or "").strip(), str(sv.get("PROVENANCE") or "").strip()

        same_inv_base = (extract_inv_base(inv_u) != "") and (extract_inv_base(inv_u) == extract_inv_base(inv_v))
        same_mus = (mus_u != "") and (mus_u == mus_v)
        same_prov = (prov_u != "") and (prov_u.lower() == prov_v.lower())

        txt_u = " ".join([pc_notes_map.get(u, ""), str(su.get("NOTES") or "")])
        txt_v = " ".join([pc_notes_map.get(v, ""), str(sv.get("NOTES") or "")])

        kw_u, pm_u, snip_u = note_has_attachment_clue(txt_u, inv_v, mus_v)
        kw_v, pm_v, snip_v = note_has_attachment_clue(txt_v, inv_u, mus_u)

        # Detectar si parece copia mecánica del bloque 1000111-1000115 -> {1000106,1000107,1000110}
        is_111_block = (u in {1000112, 1000113, 1000114, 1000115}) and (v in {1000106, 1000107, 1000110})

        if is_111_block and not (pm_u or pm_v or same_inv_base):
            status = "Sospechoso_arrastre_DB"
        elif (pm_u or pm_v) or (same_inv_base and (kw_u or kw_v or same_mus)):
            status = "Confirmado_notas_o_serie"
        elif same_inv_base or same_mus:
            status = "Plausible_misma_serie_museo"
        elif kw_u or kw_v:
            status = "Mencion_enlace_sin_ID"
        else:
            status = "Sin_evidencia_en_notas"

        rows.append({
            "src_KHIPU": u,
            "src_INV": inv_u,
            "dst_KHIPU": v,
            "dst_INV": inv_v,
            "src_PROV": prov_u[:20],
            "dst_PROV": prov_v[:20],
            "misma_serie": same_inv_base,
            "mismo_museo": same_mus,
            "misma_prov": same_prov,
            "nota_menciona_enlace": kw_u or kw_v,
            "nota_cita_socio": pm_u or pm_v,
            "clasificacion": status,
            "nota_pc_src": pc_notes_map.get(u, "")[:90],
        })

    df_edges = pd.DataFrame(rows)
    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 260)
    pd.set_option("display.max_colwidth", 90)

    print("=== AUDITORÍA DEL GRAFO DE ENLACES INTER-QUIPU (`primary_cord.ATTACHED_TO_ID`) ===")
    print(f"Enlaces únicos: {len(df_edges)} | Quipus involucrados: {G.number_of_nodes()} | "
          f"Componentes conexos (no dirigidos): {nx.number_weakly_connected_components(G)}\n")

    print("--- Resumen por clasificación ---")
    print(df_edges["clasificacion"].value_counts().to_string())

    print("\n--- Detalle completo de los 41 enlaces ---")
    print(df_edges[[
        "src_KHIPU", "src_INV", "dst_KHIPU", "dst_INV",
        "misma_serie", "mismo_museo", "misma_prov",
        "nota_menciona_enlace", "nota_cita_socio", "clasificacion"
    ]].to_string(index=False))

    print("\n--- Componentes conexos (no dirigidos) ---")
    for i, comp in enumerate(sorted(nx.weakly_connected_components(G), key=len, reverse=True), 1):
        nodes_info = [f"{k}({km_idx[k]['INVESTIGATOR_NUM']}|{str(km_idx[k]['PROVENANCE'] or '')[:14]})" for k in sorted(comp)]
        sub_e = df_edges[df_edges["src_KHIPU"].isin(comp) & df_edges["dst_KHIPU"].isin(comp)]
        cl_counts = sub_e["clasificacion"].value_counts().to_dict()
        print(f"  Comp {i:2d} (n={len(comp):2d}, e={len(sub_e):2d}): {', '.join(nodes_info)}")
        print(f"          estado enlaces: {cl_counts}")

    # Imprimir notas de los casos sospechosos o sin evidencia para inspección directa
    print("\n--- Notas de casos 'Sospechoso_arrastre_DB' y 'Sin_evidencia_en_notas' (muestra) ---")
    for _, r in df_edges[df_edges["clasificacion"].isin(["Sospechoso_arrastre_DB", "Sin_evidencia_en_notas"])].drop_duplicates("src_KHIPU").iterrows():
        u, v = r["src_KHIPU"], r["dst_KHIPU"]
        n_src = str(km_idx[u].get("NOTES") or "").replace("\n", " ")[:150]
        n_pc = pc_notes_map.get(u, "")[:150]
        print(f"  {u} ({r['src_INV']}) -> {v} ({r['dst_INV']}) [{r['clasificacion']}]:")
        print(f"    pc_notes: {n_pc or '(vacío)'}")
        print(f"    km_notes: {n_src or '(vacío)'}")

    df_edges.to_csv(OUT_DIR / "c2_enlaces_interquipu.csv", index=False)


if __name__ == "__main__":
    main()
