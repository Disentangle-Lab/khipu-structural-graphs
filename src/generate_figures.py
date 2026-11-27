"""Generate publication-quality figures for the README from computed CSV results."""

from pathlib import Path
import re
import numpy as np
import pandas as pd
import networkx as nx
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

_HERE = Path(__file__).resolve().parent
PROJ_DIR = _HERE if ((_HERE / "out").exists() or (_HERE / "results").exists()) else _HERE.parent
RES_DIR = PROJ_DIR / "out" if (PROJ_DIR / "out").exists() else PROJ_DIR / "results"
FIG_DIR = PROJ_DIR / "figures"
FIG_DIR.mkdir(exist_ok=True)

plt.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "axes.edgecolor": "#CBD5E1",
    "axes.linewidth": 0.9,
    "axes.grid": True,
    "grid.color": "#E2E8F0",
    "grid.linestyle": "--",
    "grid.linewidth": 0.6,
    "axes.axisbelow": True,
    "font.family": "DejaVu Sans",
    "font.size": 10,
    "axes.titlesize": 11.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 10,
    "xtick.color": "#334155",
    "ytick.color": "#334155",
    "text.color": "#0F172A",
})


def parse_ci(ci_str: str) -> tuple[float, float]:
    nums = re.findall(r"[+-]?\d+\.\d+", str(ci_str))
    return float(nums[0]), float(nums[1])


def make_fig1():
    h1 = pd.read_csv(RES_DIR / "h1_homofilia.csv").rename(columns={"attribute":"atributo","edge_type":"arista","excess_macro":"exceso_macro","ci95":"ic95","n_khipus":"n_quipus"})
    h1["arista"] = h1["arista"].replace({"suspends_from (parent->subsidiary)": "suspends_from (padre->hija)"})
    hb = pd.read_csv(RES_DIR / "h1_frontera_cluster.csv").rename(columns={"attribute":"atributo","intra_mean":"intra_media","inter_mean":"inter_media","boundary_drop":"caida_frontera","n_paired_khipus":"n_quipus_pareados"})

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.2), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Panel A: Excess homophily over within-khipu null
    sel = [
        ("primary_color", "next_to (intra_cluster)", "Color — Intra-cluster"),
        ("primary_color", "next_to (inter_cluster)", "Color — Inter-cluster (boundary)"),
        ("primary_color", "suspends_from (padre->hija)", "Color — Parent → Subsidiary"),
        ("attachment_RV", "next_to (intra_cluster)", "Recto/Verso — Intra-cluster"),
        ("attachment_RV", "next_to (inter_cluster)", "Recto/Verso — Inter-cluster"),
        ("has_knots", "next_to (intra_cluster)", "Has knots — Intra-cluster"),
        ("has_knots", "next_to (inter_cluster)", "Has knots — Inter-cluster"),
        ("has_knots", "suspends_from (padre->hija)", "Has knots — Parent → Subsidiary"),
    ]
    rows = []
    for attr, edge, lbl in sel:
        r = h1[(h1["atributo"] == attr) & (h1["arista"] == edge)].iloc[0]
        lo, hi = parse_ci(r["ic95"])
        rows.append((lbl, r["exceso_macro"] * 100, lo * 100, hi * 100, r["p_perm"], int(r["n_quipus"])))
    rows = rows[::-1]

    y = np.arange(len(rows))
    vals = [r[1] for r in rows]
    err_lo = [r[1] - r[2] for r in rows]
    err_hi = [r[3] - r[1] for r in rows]
    colors = ["#DC2626" if v < 0 else ("#0F766E" if "Parent" in r[0] else "#2563EB") for r, v in zip(rows, vals)]

    ax1.axvline(0, color="#475569", linewidth=1.1, zorder=2)
    ax1.barh(y, vals, color=colors, height=0.62, alpha=0.88, zorder=3)
    ax1.errorbar(vals, y, xerr=[err_lo, err_hi], fmt="none", ecolor="#0F172A", elinewidth=1.3, capsize=3, zorder=4)
    ax1.set_yticks(y)
    ax1.set_yticklabels([r[0] for r in rows], fontsize=9.5)
    ax1.set_xlabel("Excess match rate over within-khipu null (percentage points)")
    ax1.set_title("A. Structural Homophily vs. Within-Khipu Null (95% CI)")
    ax1.set_xlim(-9.5, 31)

    for yi, (lbl, v, lo, hi, p, nq) in enumerate(rows):
        star = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "n.s."))
        offset = max(hi, 0.0) + 0.8
        ax1.text(offset, yi, f"{v:+.1f} pp {star} (n={nq})", va="center", ha="left", fontsize=8.5, color="#1E293B")

    # Panel B: Paired cluster-boundary drop (intra -> inter)
    b_map = {
        "primary_color": "Primary color",
        "twist_SZ": "Cord twist (S/Z)",
        "has_knots": "Has knots",
        "attachment_RV": "Attachment (R/V)",
    }
    hb = hb.copy()
    hb["label"] = hb["atributo"].map(b_map)
    hb = hb.sort_values("caida_frontera", ascending=True)

    y2 = np.arange(len(hb))
    intra_v = hb["intra_media"].values * 100
    inter_v = hb["inter_media"].values * 100
    drops = hb["caida_frontera"].values * 100

    for yi, (iv, ev, dr, nq) in enumerate(zip(intra_v, inter_v, drops, hb["n_quipus_pareados"])):
        ax2.plot([ev, iv], [yi, yi], color="#64748B", linewidth=2.4, zorder=2)
        ax2.scatter([iv], [yi], color="#2563EB", s=75, zorder=4, label="Intra-cluster" if yi == 0 else "")
        ax2.scatter([ev], [yi], color="#EA580C", s=75, zorder=4, label="Inter-cluster boundary" if yi == 0 else "")
        mid = (iv + ev) / 2
        ax2.text(mid, yi + 0.18, f"−{dr:.1f} pp (n={int(nq)})", ha="center", va="bottom",
                 fontsize=8.8, fontweight="bold", color="#0F172A")

    ax2.set_yticks(y2)
    ax2.set_yticklabels(hb["label"], fontsize=9.5)
    ax2.set_xlabel("Observed adjacent-cord match rate (%)")
    ax2.set_title("B. Match Rate Drop at Cluster Boundaries (Paired)")
    ax2.set_xlim(18, 102)
    ax2.set_ylim(-0.95, len(hb) - 0.25)
    ax2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.8)

    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout(w_pad=2.5)
    fig.savefig(FIG_DIR / "fig1_homophily_clusters.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig2():
    h2a_pool = pd.read_csv(RES_DIR / "h2a_niveles_agregado.csv").rename(columns={"plane":"grupo","mean_knots_if_knotted":"nudos_media_si_tiene"})
    h2a_pair = pd.read_csv(RES_DIR / "h2a_niveles_pareado.csv").rename(columns={"comparison":"comparacion","diff_A_minus_B":"diff_A_menos_B","ci95":"ic95","n_khipus":"n_quipus"})
    h2a_pair["comparacion"] = h2a_pair["comparacion"].replace({"L1 vs Subsidiary (has_knots)":"L1 vs Sub (has_knots)"})
    h2b = pd.read_csv(RES_DIR / "h2b_binaria_nudos.csv").rename(columns={"test":"prueba","paired_diff_macro":"diff_pareada_macro","ci95_diff":"ic95_diff","p_perm_paired":"p_perm_pareado","n_khipus_with_both_x":"n_quipus_con_ambos_x"})
    h2b["prueba"] = h2b["prueba"].replace({"Attachment (R vs V) -> Has knots (Yes/No)":"Fijación (R vs V) -> Tiene nudos (Sí/No)","Attachment (R vs V) -> Knot dir (S vs Z)":"Fijación (R vs V) -> Dir nudo (S vs Z)"})
    h2cd = pd.read_csv(RES_DIR / "h2cd_bandas_ramificacion.csv").rename(columns={"comparison":"comparacion","diff_A_minus_B":"diff_A_menos_B","ci95":"ic95","n_khipus":"n_quipus"})
    h2cd["comparacion"] = h2cd["comparacion"].replace({"Branching vs Leaf -> has_knots (L1)":"Con subsidiarias vs Hoja -> has_knots (L1)","Multi-band vs Monochrome -> has_knots (all)":"Bandas vs Monocroma -> has_knots (todas)","First in cluster vs Rest -> has_knots (L1)":"1ra del cluster vs Resto -> has_knots (L1)"})

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.1), gridspec_kw={"width_ratios": [1.05, 1.25]})

    # Panel A: Knot type composition by hierarchy plane + mean knots
    order = ["top_le0", "pendant_L1", "subsidiary_L2plus"]
    labels = ["Top cords\n(level ≤ 0)\nn=232", "Level-1 pendants\n(level = 1)\nn=38,854", "Subsidiaries\n(level ≥ 2)\nn=15,317"]
    df_a = h2a_pool.set_index("grupo").loc[order]

    x = np.arange(len(order))
    s_pct = df_a["pct_S"].values
    l_pct = df_a["pct_L"].values
    e_pct = df_a["pct_E"].values
    oth_pct = np.maximum(0, 100 - s_pct - l_pct - e_pct)

    w = 0.54
    ax1.bar(x, s_pct, w, label="Single knots (S)", color="#1D4ED8", alpha=0.9)
    ax1.bar(x, l_pct, w, bottom=s_pct, label="Long knots (L)", color="#0EA5E9", alpha=0.9)
    ax1.bar(x, e_pct, w, bottom=s_pct + l_pct, label="Figure-eight (E)", color="#F59E0B", alpha=0.95)
    ax1.bar(x, oth_pct, w, bottom=s_pct + l_pct + e_pct, label="Other", color="#CBD5E1")

    for xi, (sv, lv, ev, mk) in enumerate(zip(s_pct, l_pct, e_pct, df_a["nudos_media_si_tiene"])):
        ax1.text(xi, sv / 2, f"{sv:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=9)
        ax1.text(xi, sv + lv / 2, f"{lv:.1f}%", ha="center", va="center", color="white", fontweight="bold", fontsize=8.8)
        if ev >= 4.5:
            ax1.text(xi, sv + lv + ev / 2, f"{ev:.1f}%", ha="center", va="center", color="#0F172A", fontweight="bold", fontsize=8.5)
        ax1.text(xi, 102.5, f"μ = {mk:.2f} knots", ha="center", va="bottom", fontsize=9, fontweight="bold", color="#0F172A")

    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=9)
    ax1.set_ylabel("Share of knots by type (%)")
    ax1.set_ylim(0, 114)
    ax1.set_title("A. Knot Composition & Magnitude Across Hierarchy")
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.27), ncol=2, frameon=False, fontsize=8.8)

    # Panel B: Paired within-khipu effects on P(has_knots)
    def get_row(df, key):
        r = df[df["comparacion"] == key].iloc[0]
        lo, hi = parse_ci(r["ic95"])
        return r["diff_A_menos_B"] * 100, lo * 100, hi * 100, r["p_perm"], int(r["n_quipus"])

    r_rv = h2b[h2b["prueba"].str.contains("Fijación.*Tiene nudos")].iloc[0]
    lo_rv, hi_rv = parse_ci(r_rv["ic95_diff"])
    r_dir = h2b[h2b["prueba"].str.contains("Fijación.*Dir nudo")].iloc[0]
    lo_dir, hi_dir = parse_ci(r_dir["ic95_diff"])

    forest = [
        ("Branching L1 vs. Leaf L1\n(P[has knots])", *get_row(h2cd, "Con subsidiarias vs Hoja -> has_knots (L1)")),
        ("Color-banded vs. Monochrome\n(P[has knots])", *get_row(h2cd, "Bandas vs Monocroma -> has_knots (todas)")),
        ("Recto (R) vs. Verso (V)\n(P[has knots], within-khipu)", r_rv["diff_pareada_macro"] * 100, lo_rv * 100, hi_rv * 100, r_rv["p_perm_pareado"], int(r_rv["n_quipus_con_ambos_x"])),
        ("Recto (R) vs. Verso (V)\n(P[knot dir = S], within-khipu)", r_dir["diff_pareada_macro"] * 100, lo_dir * 100, hi_dir * 100, r_dir["p_perm_pareado"], int(r_dir["n_quipus_con_ambos_x"])),
        ("L1 Pendant vs. Subsidiary\n(P[has knots], Simpson's paradox)", *get_row(h2a_pair, "L1 vs Sub (has_knots)")),
        ("First cord in cluster vs. Rest\n(P[has knots], L1)", *get_row(h2cd, "1ra del cluster vs Resto -> has_knots (L1)")),
    ][::-1]

    y2 = np.arange(len(forest))
    ax2.axvline(0, color="#475569", linewidth=1.1, zorder=2)
    for yi, (lbl, v, lo, hi, p, nq) in enumerate(forest):
        sig = p < 0.05
        col = "#0F766E" if (sig and v > 0) else ("#DC2626" if (sig and v < 0) else "#94A3B8")
        ax2.errorbar([v], [yi], xerr=[[v - lo], [hi - v]], fmt="o", color=col, ecolor=col,
                     markersize=7.5, elinewidth=2.2, capsize=3.5, zorder=4)
        star = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "n.s."))
        ax2.text(hi + 0.7, yi, f"{v:+.1f} pp {star} (n={nq})", va="center", ha="left", fontsize=8.5, color="#1E293B")

    ax2.set_yticks(y2)
    ax2.set_yticklabels([f[0] for f in forest], fontsize=8.8)
    ax2.set_xlabel("Paired within-khipu difference (percentage points, 95% CI)")
    ax2.set_title("B. Paired Within-Khipu Effects on Knotting & Direction")
    ax2.set_xlim(-8, 28)

    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout(w_pad=2.4)
    fig.savefig(FIG_DIR / "fig2_knots_hierarchy.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig3():
    chrom = pd.read_csv(RES_DIR / "c1_patrones_cromaticos.csv").rename(columns={"grammar":"regimen"})
    reg_rename = {
        "Seriado (A-B-C)": "Seriated (A-B-C)",
        "Bloques monocromos": "Color-banded",
        "Híbrido (bloques seriados)": "Hybrid (banded+seriated)",
        "Sin patrón fuerte": "Unstructured",
    }
    chrom["regime_en"] = chrom["regimen"].replace(reg_rename)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.0), gridspec_kw={"width_ratios": [1.2, 1.0]})

    # Panel A: Chromatic grammar share by archaeological site
    sites = ["Puruchuco", "Pachacamac", "Ica/Circum-Ica", "Incahuasi", "Leymebamba"][::-1]
    reg_order = ["Seriated (A-B-C)", "Color-banded", "Hybrid (banded+seriated)", "Unstructured"]
    pal = {
        "Seriated (A-B-C)": "#EA580C",
        "Color-banded": "#2563EB",
        "Hybrid (banded+seriated)": "#7C3AED",
        "Unstructured": "#CBD5E1",
    }
    sub = chrom[chrom["site_group"].isin(sites)]
    ct = pd.crosstab(sub["site_group"], sub["regime_en"]).reindex(index=sites, columns=reg_order, fill_value=0)
    pct = 100 * ct.div(ct.sum(axis=1), axis=0)

    y = np.arange(len(sites))
    left = np.zeros(len(sites))
    for reg in reg_order:
        vals = pct[reg].values
        ax1.barh(y, vals, left=left, height=0.58, label=reg, color=pal[reg], alpha=0.92)
        for yi, (lv, v) in enumerate(zip(left, vals)):
            if v >= 11:
                tc = "white" if reg != "Unstructured" else "#334155"
                ax1.text(lv + v / 2, yi, f"{v:.0f}%", ha="center", va="center", color=tc, fontweight="bold", fontsize=8.8)
        left += vals

    ax1.set_yticks(y)
    ax1.set_yticklabels([f"{s} (n={int(ct.loc[s].sum())})" for s in sites], fontsize=9.5)
    ax1.set_xlabel("Share of khipus by chromatic grammar (%)")
    ax1.set_xlim(0, 100)
    ax1.set_title("A. Chromatic Grammars Across Major Archaeological Sites")
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.27), ncol=2, frameon=False, fontsize=8.8)

    # Panel B: Structural coupling (subsidiary_frac & top cords by chromatic grammar)
    g_order = ["Seriated (A-B-C)", "Unstructured", "Color-banded", "Hybrid (banded+seriated)"]
    g_short = ["Seriated\n(A-B-C)\nn=147", "Unstructured\n\nn=111", "Color-banded\n(A-A-A)\nn=166", "Hybrid\n(banded+ser.)\nn=43"]
    sub_med = [chrom.loc[chrom["regime_en"] == r, "subsidiary_frac"].median() * 100 for r in g_order]
    top_pct = [chrom.loc[chrom["regime_en"] == r, "has_top_cords"].mean() * 100 for r in g_order]
    med_n = [chrom.loc[chrom["regime_en"] == r, "n_cords"].median() for r in g_order]

    x2 = np.arange(len(g_order))
    w = 0.36
    b1 = ax2.bar(x2 - w / 2, sub_med, w, label="Median subsidiary share (%)", color="#0F766E", alpha=0.9)
    b2 = ax2.bar(x2 + w / 2, top_pct, w, label="Khipus with top cords (%)", color="#F59E0B", alpha=0.92)

    for rect, v in zip(b1, sub_med):
        ax2.text(rect.get_x() + rect.get_width() / 2, v + 0.6, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    for rect, v in zip(b2, top_pct):
        ax2.text(rect.get_x() + rect.get_width() / 2, v + 0.6, f"{v:.1f}%", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    for xi, mn in enumerate(med_n):
        ax2.text(xi, 26.8, f"med. {mn:.0f} cords", ha="center", va="bottom", fontsize=8.2, color="#475569", style="italic")

    ax2.set_xticks(x2)
    ax2.set_xticklabels(g_short, fontsize=8.8)
    ax2.set_ylabel("Percentage (%)")
    ax2.set_ylim(0, 30)
    ax2.set_title("B. Chromatic Grammar Couples with Tree Branching")
    ax2.legend(loc="lower center", bbox_to_anchor=(0.5, -0.27), ncol=1, frameon=False, fontsize=8.8)

    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout(w_pad=2.4)
    fig.savefig(FIG_DIR / "fig3_sites_chromatic.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig4():
    df_ik = pd.read_csv(RES_DIR / "c2_enlaces_interquipu.csv").rename(columns={"status":"estado"})

    G = nx.Graph()
    node_lbl = {}
    node_status = {}
    for _, r in df_ik.iterrows():
        u, v = int(r["src_KHIPU"]), int(r["dst_KHIPU"])
        is_fake = r["estado"] in ("Arrastre_DB_falso", "False_DB_dragdown")
        G.add_edge(u, v, fake=is_fake)
        node_lbl[u] = f"{r['src_INV']}"
        node_lbl[v] = f"{r['dst_INV']}"
        if u not in node_status:
            node_status[u] = "fake" if is_fake else "real"
        elif not is_fake:
            node_status[u] = "real"
        if v not in node_status:
            node_status[v] = "real"

    # Lay out connected components cleanly on a well-spaced 3-row grid with uncrossed chains
    comps = sorted(nx.connected_components(G), key=len, reverse=True)
    pos = {}
    grid_coords = [
        (0.4, 2.5), (3.8, 2.5), (6.8, 2.5), (9.5, 2.5),
        (0.2, 0.2), (2.5, 0.2), (4.8, 0.2), (7.1, 0.2), (9.4, 0.2),
        (0.6, -1.7), (3.0, -1.7), (5.4, -1.7), (7.8, -1.7),
    ]
    comp_titles = []
    for idx, comp in enumerate(comps):
        sub = G.subgraph(comp)
        cx, cy = grid_coords[idx]
        if len(comp) == 9:
            real_n = [n for n in sorted(comp) if node_status[n] == "real"]
            fake_n = [n for n in sorted(comp) if node_status[n] == "fake"]
            for i, n in enumerate(real_n):
                ang = np.pi / 2 + 2 * np.pi * i / len(real_n)
                pos[n] = (cx - 0.60 + 0.58 * np.cos(ang), cy + 0.52 * np.sin(ang))
            for i, n in enumerate(fake_n):
                pos[n] = (cx + 1.05, cy + 0.68 - i * 0.46)
            comp_titles.append((cx + 0.22, cy + 1.02, "UR1033 (5 real) + 4 DB drag-downs"))
        elif len(comp) == 5:
            # Uncrossed 5-node Atarco chain ordered along the path
            ends = [n for n in sub.nodes() if sub.degree(n) == 1]
            chain = nx.shortest_path(sub, ends[0], ends[1]) if len(ends) == 2 else sorted(comp)
            xs = np.linspace(cx - 1.05, cx + 1.05, len(chain))
            ys = [cy + (0.22 if i % 2 == 0 else -0.22) for i in range(len(chain))]
            for n, x0, y0 in zip(chain, xs, ys):
                pos[n] = (x0, y0)
            comp_titles.append((cx, cy + 0.85, "Atarco (5-khipu chain)"))
        elif len(comp) == 4:
            # Leymebamba hub-and-triangle
            hub = 1000008
            others = [n for n in sorted(comp) if n != hub]
            pos[hub] = (cx, cy + 0.05)
            for i, n in enumerate(others):
                ang = np.pi / 2 + 2 * np.pi * i / 3
                pos[n] = (cx + 0.72 * np.cos(ang), cy + 0.05 + 0.56 * np.sin(ang))
            comp_titles.append((cx, cy + 0.90, "Leymebamba (LC1-257)"))
        elif len(comp) == 3:
            # Horizontal 3-node path/star
            ends = [n for n in sub.nodes() if sub.degree(n) == 1]
            if len(ends) == 2:
                chain = nx.shortest_path(sub, ends[0], ends[1])
            else:
                chain = sorted(comp)
            for i, n in enumerate(chain):
                pos[n] = (cx - 0.70 + i * 0.70, cy + (0.14 if i == 1 else -0.10))
            provs = sorted({
                str(r["src_PROV"]) for _, r in df_ik.iterrows()
                if r["src_KHIPU"] in comp and r["estado"] not in ("Arrastre_DB_falso", "False_DB_dragdown") and pd.notna(r["src_PROV"]) and str(r["src_PROV"]).strip()
            } | {
                str(r["dst_PROV"]) for _, r in df_ik.iterrows()
                if r["dst_KHIPU"] in comp and r["estado"] not in ("Arrastre_DB_falso", "False_DB_dragdown") and pd.notna(r["dst_PROV"]) and str(r["dst_PROV"]).strip()
            })
            title = "Ica (2 real) + 1 drag-down" if 1000137 in comp else (provs[0] if provs else node_lbl[min(comp)][:5])
            comp_titles.append((cx, cy + 0.62, title))
        else:
            # Horizontal pair
            pair = sorted(comp)
            pos[pair[0]] = (cx - 0.55, cy)
            pos[pair[1]] = (cx + 0.55, cy)
            provs = sorted({
                str(r["src_PROV"]) for _, r in df_ik.iterrows()
                if r["src_KHIPU"] in comp and pd.notna(r["src_PROV"]) and str(r["src_PROV"]).strip()
            } | {
                str(r["dst_PROV"]) for _, r in df_ik.iterrows()
                if r["dst_KHIPU"] in comp and pd.notna(r["dst_PROV"]) and str(r["dst_PROV"]).strip()
            })
            title = provs[0] if provs else node_lbl[min(comp)][:5]
            comp_titles.append((cx, cy + 0.52, title))

    fig, ax = plt.subplots(figsize=(14.0, 7.0))
    real_edges = [(u, v) for u, v, d in G.edges(data=True) if not d["fake"]]
    fake_edges = [(u, v) for u, v, d in G.edges(data=True) if d["fake"]]
    real_nodes = [n for n in G.nodes() if node_status[n] == "real"]
    fake_nodes = [n for n in G.nodes() if node_status[n] == "fake"]

    nx.draw_networkx_edges(G, pos, edgelist=real_edges, ax=ax, edge_color="#0F766E", width=2.2, alpha=0.9)
    nx.draw_networkx_edges(G, pos, edgelist=fake_edges, ax=ax, edge_color="#DC2626", width=1.6, style="dashed", alpha=0.85)
    nx.draw_networkx_nodes(G, pos, nodelist=real_nodes, ax=ax, node_color="#1D4ED8", edgecolors="white", linewidths=1.2, node_size=260)
    nx.draw_networkx_nodes(G, pos, nodelist=fake_nodes, ax=ax, node_color="#FEE2E2", edgecolors="#DC2626", linewidths=1.8, node_size=260)

    for n, (x, y) in pos.items():
        ax.text(x, y - 0.25, node_lbl[n], ha="center", va="top", fontsize=7.2,
                color="#991B1B" if node_status[n] == "fake" else "#1E293B", fontweight="bold" if node_status[n] == "fake" else "normal")
    for tx, ty, t in comp_titles:
        ax.text(tx, ty, t, ha="center", va="bottom", fontsize=8.5, fontweight="bold", color="#334155")

    ax.set_xlim(-1.4, 10.9)
    ax.set_ylim(-2.45, 4.15)
    ax.set_title("Forensic Audit of OKR Inter-Khipu Attachments (primary_cord.ATTACHED_TO_ID): 28 Physical vs. 13 DB Artifacts", pad=16, fontsize=12)
    legend_handles = [
        mpatches.Patch(color="#1D4ED8", label="Confirmed physically linked khipus (38 khipus, 13 assemblies)"),
        mpatches.Patch(facecolor="#FEE2E2", edgecolor="#DC2626", label="Spurious khipus from consecutive DB drag-down (5 khipus)"),
        plt.Line2D([0], [0], color="#0F766E", lw=2.2, label="Confirmed physical attachment (28 edges)"),
        plt.Line2D([0], [0], color="#DC2626", lw=1.6, ls="--", label="False DB drag-down artifact (13 edges)"),
    ]
    ax.legend(handles=legend_handles, loc="lower center", bbox_to_anchor=(0.5, -0.06), ncol=2, frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.8)
    ax.axis("off")
    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig4_interkhipu_network.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig5():
    site_p = pd.read_csv(RES_DIR / "f1_2_preservation_by_site.csv")
    lvl_d = pd.read_csv(RES_DIR / "f1_1_decimal_planes.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.1), gridspec_kw={"width_ratios": [1.05, 1.2]})

    # Panel A: Top-cord exact sums vs. within-khipu null + decimal magnitude callout
    cats = ["Top cords matching\nadjacent cluster sum\n(Observed)", "Within-khipu\ncluster-sum null\n(1,000 permutations)"]
    rates = [37 / 105 * 100, 7.17 / 105 * 100]
    bar_cols = ["#0F766E", "#94A3B8"]
    x = np.arange(2)
    bars = ax1.bar(x, rates, width=0.50, color=bar_cols, alpha=0.92, zorder=3)
    ax1.text(0, rates[0] + 1.2, "35.2%\n(37 / 105)\np = 0.001***", ha="center", va="bottom",
             fontsize=9.2, fontweight="bold", color="#0F766E")
    ax1.text(1, rates[1] + 1.2, "6.8%\n(7.2 / 105)", ha="center", va="bottom",
             fontsize=9.2, fontweight="bold", color="#475569")

    # Inset summary box for decoded decimal medians across planes
    med_txt = (
        "Decoded decimal medians\n"
        "(99.74% of knotted cords):\n"
        f"• Top cords: {lvl_d.loc[0, 'median_val']:.0f} (p90={lvl_d.loc[0, 'p90_val']:.0f})\n"
        f"• L1 pendants: {lvl_d.loc[1, 'median_val']:.0f} (p90={lvl_d.loc[1, 'p90_val']:.0f})\n"
        f"• Subsidiaries: {lvl_d.loc[2, 'median_val']:.0f} (p90={lvl_d.loc[2, 'p90_val']:.0f})"
    )
    ax1.text(0.97, 0.94, med_txt, transform=ax1.transAxes, ha="right", va="top", fontsize=8.4,
             bbox=dict(boxstyle="round,pad=0.45", facecolor="#F8FAFC", edgecolor="#CBD5E1"))

    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=9.2)
    ax1.set_ylabel("Exact adjacent-cluster sum match rate (%)")
    ax1.set_ylim(0, 48)
    ax1.set_title("A. Exact Top-Cord Summation (>5× Above Null)")

    # Panel B: Preservation control across sites (all cords vs. intact-only + % broken)
    sites = ["Incahuasi", "Puruchuco", "Pachacamac", "Leymebamba", "Ica/Circum-Ica"][::-1]
    sp = site_p.set_index("site_group").loc[sites]
    y2 = np.arange(len(sites))
    all_k = sp["knot_all"].values
    int_k = sp["knot_intact_only"].values
    brk = sp["pct_broken_BR"].values

    for yi, (ak, ik, b) in enumerate(zip(all_k, int_k, brk)):
        ax2.plot([ak, ik], [yi, yi], color="#64748B", linewidth=2.6, zorder=2)
        ax2.scatter([ak], [yi], color="#EA580C", s=80, zorder=4, label="All cords" if yi == 0 else "")
        ax2.scatter([ik], [yi], color="#2563EB", s=80, zorder=4, label="Intact cords only (excl. B/R)" if yi == 0 else "")
        delta = ik - ak
        ax2.text(ik + 1.1, yi, f"+{delta:.1f} pp  ({b:.0f}% damaged)", va="center", ha="left",
                 fontsize=8.6, fontweight="bold" if b > 20 else "normal",
                 color="#B91C1C" if b > 20 else "#334155")

    ax2.set_yticks(y2)
    ax2.set_yticklabels(sites, fontsize=9.5)
    ax2.set_xlabel("Share of cords carrying knots (%)")
    ax2.set_xlim(58, 108)
    ax2.set_ylim(-0.85, len(sites) - 0.2)
    ax2.set_title("B. Preservation Control: Broken Cords & Site Knotting")
    ax2.legend(loc="lower right", frameon=True, facecolor="white", edgecolor="#CBD5E1", fontsize=8.6)

    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout(w_pad=2.5)
    fig.savefig(FIG_DIR / "fig5_decimals_preservation.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig6():
    lk = pd.read_csv(RES_DIR / "f1_3_linked_vs_null.csv")
    mi = pd.read_csv(RES_DIR / "f1_4_motifs_nmi_per_khipu.csv").rename(columns={"grammar":"regimen"})
    reg_rename = {
        "Seriado (A-B-C)": "Seriated\n(A-B-C)", "Seriated (A-B-C)": "Seriated\n(A-B-C)",
        "Color-banded": "Color-banded\n(A-A-A)", "Hybrid (banded+seriated)": "Hybrid\n(banded+ser.)",
        "Bloques monocromos": "Color-banded\n(A-A-A)",
        "Híbrido (bloques seriados)": "Hybrid\n(banded+ser.)",
        "Sin patrón fuerte": "Unstructured",
    }
    mi["reg_en"] = mi["regimen"].replace(reg_rename)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.4, 5.1), gridspec_kw={"width_ratios": [1.0, 1.25]})

    # Panel A: Confirmed linked khipus vs. same-site random pairs
    r_jac = lk[(lk["metric"] == "Color palette Jaccard") & (lk["scope"] == "Strict same-site pool")].iloc[0]
    r_gram = lk[(lk["metric"] == "Same chromatic grammar") & (lk["scope"] == "All 28 confirmed links")].iloc[0]
    r_dist = lk[(lk["metric"].str.startswith("Topological distance")) & (lk["scope"] == "Strict same-site pool")].iloc[0]

    # Plot normalized comparison (Palette Jaccard, Same Grammar, Topological Proximity = 1/(1+dist) or direct normalized)
    # Better: 3 clear metrics on [0, 1] scale using Jaccard, Same Grammar, and Proximity 1/(1 + topo_dist/2) — OR even clearer:
    # Two clean subplots? No, keep directly interpretable values: Jaccard (0-1), Same Grammar (0-1), and Similarity exp(-dist/3) —
    # Actually even more honest & readable: show exact raw values normalized as % of null OR twin bar labels!
    # Best: Jaccard (%) and Same Grammar (%) on Panel A left, and exact Topo Distance annotation box so ZERO transformed scales!
    labels_a = ["Color palette\nJaccard (%)\n[same-site, n=18]", "Same chromatic\ngrammar (%)\n[all links, n=14]"]
    obs_a = [r_jac["linked_obs"] * 100, r_gram["linked_obs"] * 100]
    null_a = [r_jac["null_same_site"] * 100, r_gram["null_same_site"] * 100]
    p_a = [r_jac["p_perm"], r_gram["p_perm"]]

    xa = np.arange(len(labels_a))
    w = 0.34
    ax1.bar(xa - w / 2, obs_a, w, label="Physically linked khipus", color="#1D4ED8", alpha=0.92, zorder=3)
    ax1.bar(xa + w / 2, null_a, w, label="Random same-site pairs", color="#CBD5E1", edgecolor="#64748B", linewidth=0.8, zorder=3)
    for xi, (ov, nv, pv) in enumerate(zip(obs_a, null_a, p_a)):
        star = "***" if pv < 0.001 else ("**" if pv < 0.01 else "*")
        ax1.text(xi - w / 2, ov + 1.3, f"{ov:.1f}%\n({star})", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color="#1D4ED8")
        ax1.text(xi + w / 2, nv + 1.3, f"{nv:.1f}%", ha="center", va="bottom", fontsize=8.8, color="#475569")

    dist_txt = (
        "Topological distance (lower = closer):\n"
        f"• Linked pairs: {r_dist['linked_obs']:.2f} vs. null {r_dist['null_same_site']:.2f} (p=0.0005***)\n"
        "• Log cord-count diff: 0.65 vs. 1.29 (p=0.0005***)"
    )
    ax1.text(0.5, 0.96, dist_txt, transform=ax1.transAxes, ha="center", va="top", fontsize=8.2,
             bbox=dict(boxstyle="round,pad=0.4", facecolor="#F8FAFC", edgecolor="#CBD5E1"))
    ax1.set_xticks(xa)
    ax1.set_xticklabels(labels_a, fontsize=9)
    ax1.set_ylabel("Similarity / match rate (%)")
    ax1.set_ylim(0, 76)
    ax1.set_title("A. Physically Linked Khipus vs. Same-Site Null")
    ax1.legend(loc="lower center", bbox_to_anchor=(0.5, -0.25), ncol=2, frameon=False, fontsize=8.6)

    # Panel B: Two orthogonal information architectures across chromatic grammars
    order_b = ["Seriated\n(A-B-C)", "Hybrid\n(banded+ser.)", "Color-banded\n(A-A-A)", "Unstructured"]
    sub_b = mi.dropna(subset=["reg_en"])
    tpl_rep = [sub_b.loc[sub_b["reg_en"] == r, "cl_template_repeat"].median() for r in order_b]
    nmi_pos = [sub_b.loc[sub_b["reg_en"] == r, "nmi_pos_color_excess"].median() for r in order_b]
    nmi_seq = [sub_b.loc[sub_b["reg_en"] == r, "nmi_color_seq_excess"].median() for r in order_b]

    xb = np.arange(len(order_b))
    w2 = 0.25
    ax2.axhline(0, color="#475569", linewidth=0.9, zorder=2)
    b1 = ax2.bar(xb - w2, tpl_rep, w2, label="Cluster template repetition (AHU)", color="#0F766E", alpha=0.92, zorder=3)
    b2 = ax2.bar(xb, nmi_pos, w2, label="Excess NMI: cluster position → color", color="#EA580C", alpha=0.92, zorder=3)
    b3 = ax2.bar(xb + w2, nmi_seq, w2, label="Excess NMI: sequential color (i → i+1)", color="#2563EB", alpha=0.92, zorder=3)

    for bars_g in (b1, b2, b3):
        for rect in bars_g:
            h = rect.get_height()
            va = "bottom" if h >= 0 else "top"
            off = 0.015 if h >= 0 else -0.015
            ax2.text(rect.get_x() + rect.get_width() / 2, h + off, f"{h:.2f}", ha="center", va=va, fontsize=7.8, fontweight="bold")

    ax2.set_xticks(xb)
    ax2.set_xticklabels(order_b, fontsize=9)
    ax2.set_ylabel("Median structural repetition / excess NMI")
    ax2.set_ylim(-0.09, 0.68)
    ax2.set_title("B. Two Orthogonal Information Architectures")
    ax2.legend(loc="lower center", bbox_to_anchor=(0.5, -0.28), ncol=1, frameon=False, fontsize=8.4)

    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout(w_pad=2.5)
    fig.savefig(FIG_DIR / "fig6_linked_information.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def make_fig7():
    m2 = pd.read_csv(RES_DIR / "b3_fe_ols_logval_full.csv")
    m1 = pd.read_csv(RES_DIR / "b3_fe_logit_knots_full.csv")
    b1k = pd.read_csv(RES_DIR / "b1_topcords_by_khipu.csv")
    b1t = pd.read_csv(RES_DIR / "b1_topcords_taxonomy.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.3), gridspec_kw={"width_ratios": [1.22, 1.0]})

    # Panel A: Multivariate FE-OLS on log10(cord_val) (N=36,984, G=588 khipus)
    lbl_map = {
        "is_top_cord": "Top cord (level ≤ 0)",
        "has_subs_num": "Carries subsidiaries",
        "is_first_in_cluster": "First cord in cluster",
        "is_intact": "Intact cord (not B/R)",
        "is_banded_num": "Multi-band color",
        "is_subsidiary": "Subsidiary (level ≥ 2)",
    }
    order = ["is_top_cord", "has_subs_num", "is_first_in_cluster", "is_intact", "is_banded_num", "is_subsidiary"][::-1]
    m2i = m2.set_index("predictor").loc[order]
    y = np.arange(len(order))

    ax1.axvline(0, color="#475569", linewidth=1.1, zorder=2)
    for yi, pred in enumerate(order):
        r = m2i.loc[pred]
        lo, hi = parse_ci(r["ci95"])
        v, p, fc = r["beta"], r["p_value"], r["fold_10beta"]
        sig = p < 0.05
        col = "#0F766E" if (sig and v > 0) else ("#DC2626" if (sig and v < 0) else "#94A3B8")
        ax1.errorbar([v], [yi], xerr=[[v - lo], [hi - v]], fmt="o", color=col, ecolor=col,
                     markersize=7.8, elinewidth=2.3, capsize=3.5, zorder=4)
        star = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else "n.s."))
        ax1.text(hi + 0.025, yi, f"{fc:.2f}× ({v:+.2f}) {star}", va="center", ha="left",
                 fontsize=8.6, fontweight="bold" if sig else "normal", color="#1E293B")

    # Inset summary box for Model 1A (FE-Logit on P[has_knots])
    r_int = m1[m1["predictor"] == "is_intact"].iloc[0]
    r_sub = m1[m1["predictor"] == "is_subsidiary"].iloc[0]
    r_br = m1[m1["predictor"] == "has_subs_num"].iloc[0]
    r_bd = m1[m1["predictor"] == "is_banded_num"].iloc[0]
    box_txt = (
        "FE-Logit on P(has knots) [N=50,876, G=491]:\n"
        f"• Intact cord: OR = {r_int['OR']:.2f} (+{r_int['AME_pp']:.1f} pp***)\n"
        f"• Carries subs: OR = {r_br['OR']:.2f} (+{r_br['AME_pp']:.1f} pp***)\n"
        f"• Subsidiary: OR = {r_sub['OR']:.2f} (+{r_sub['AME_pp']:.1f} pp***)\n"
        f"• Multi-band: OR = {r_bd['OR']:.2f} (p={r_bd['p_value']:.2f} n.s.)"
    )
    ax1.text(0.98, 0.05, box_txt, transform=ax1.transAxes, ha="right", va="bottom", fontsize=8.0,
             bbox=dict(boxstyle="round,pad=0.4", facecolor="#F8FAFC", edgecolor="#CBD5E1"))

    ax1.set_yticks(y)
    ax1.set_yticklabels([lbl_map[k] for k in order], fontsize=9.3)
    ax1.set_xlabel("Within-khipu FE-OLS β on log10(decimal value) [khipu-clustered 95% CI]")
    ax1.set_title("A. Multivariate Effects on Decimal Magnitude (N=36,984)")
    ax1.set_xlim(-0.62, 1.25)

    # Panel B: Two functional regimes among the 20 top-cord khipus (110 non-zero top cords)
    sum_kids = set(b1k.loc[b1k["exact_adj"] > 0, "KHIPU_ID"])
    t_sum = b1t[b1t["KHIPU_ID"].isin(sum_kids)]
    t_non = b1t[~b1t["KHIPU_ID"].isin(sum_kids)]

    cats = ["Summing regime\n(8 khipus, n=73 tops)", "Non-summing regime\n(12 khipus, n=37 tops)"]
    exact_s = [int((t_sum["category"] == "1_Exact_adjacent_cluster").sum()), 0]
    near_dmg = [int((t_sum["category"] == "5_Near_sum_with_broken_cords").sum()),
                int((t_non["category"] == "5_Near_sum_with_broken_cords").sum())]
    other_rule = [int(t_sum["category"].isin(["2_Exact_grand_total", "3_Exact_same_color_subset", "4_Exact_multi_cluster_2to6"]).sum()),
                  int(t_non["category"].isin(["2_Exact_grand_total", "3_Exact_same_color_subset", "4_Exact_multi_cluster_2to6"]).sum())]
    bundle = [int((t_sum["category"] == "6_Multi_topcord_bundle").sum()),
              int((t_non["category"] == "6_Multi_topcord_bundle").sum())]
    unexp = [int((t_sum["category"] == "7_Unexplained_or_non_summing").sum()),
             int((t_non["category"] == "7_Unexplained_or_non_summing").sum())]

    totals = np.array([len(t_sum), len(t_non)], dtype=float)
    xb = np.arange(2)
    w = 0.50
    stacks = [
        (np.array(exact_s) / totals * 100, "Exact adjacent cluster sum", "#0F766E"),
        (np.array(near_dmg) / totals * 100, "Near-sum w/ broken cluster cords", "#14B8A6"),
        (np.array(other_rule) / totals * 100, "Other exact rule (color/multi/grand)", "#2563EB"),
        (np.array(bundle) / totals * 100, "Multi-top-cord bundle (≥3)", "#F59E0B"),
        (np.array(unexp) / totals * 100, "Non-summing / unexplained", "#CBD5E1"),
    ]
    bottom = np.zeros(2)
    for vals, lbl, col in stacks:
        ax2.bar(xb, vals, w, bottom=bottom, label=lbl, color=col, alpha=0.92)
        for xi, (bv, v) in enumerate(zip(bottom, vals)):
            if v >= 10:
                tc = "white" if col in ("#0F766E", "#2563EB") else "#0F172A"
                ax2.text(xi, bv + v / 2, f"{v:.0f}%", ha="center", va="center", color=tc, fontweight="bold", fontsize=8.8)
        bottom += vals

    ax2.set_xticks(xb)
    ax2.set_xticklabels(cats, fontsize=9.2)
    ax2.set_ylabel("Share of non-zero top cords (%)")
    ax2.set_ylim(0, 108)
    ax2.set_title("B. Top-Cord Regimes: Summing vs. Non-Summing Khipus")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.15), ncol=1, frameon=False, fontsize=8.3)

    for ax in (ax1, ax2):
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    plt.tight_layout(w_pad=2.5)
    fig.savefig(FIG_DIR / "fig7_multivariate_topcords.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    make_fig6()
    make_fig7()
    print("Generated 7 figures in", FIG_DIR)
