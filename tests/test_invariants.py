"""Automated unit & corpus-invariant tests for khipu-structural-graphs (Disentangle Lab)."""

import sys
import unittest
from pathlib import Path
import networkx as nx
import numpy as np
import pandas as pd

PROJ_DIR = Path(__file__).resolve().parent.parent
SRC_DIR = PROJ_DIR / "src" if (PROJ_DIR / "src").exists() else PROJ_DIR / "src_en"
RES_DIR = PROJ_DIR / "results" if (PROJ_DIR / "results").exists() else PROJ_DIR / "results_en"
FIG_DIR = PROJ_DIR / "figures"
DB_PATH = PROJ_DIR / "data" / "khipu.db"

sys.path.insert(0, str(SRC_DIR))

from run_f1_4_motifs_info import canonical_subtree_hash, mutual_info_and_nmi
from run_h1 import perm_test_mean_gt_zero
from run_h3 import kruskal_wallis_perm


class TestCoreAlgorithms(unittest.TestCase):
    """Pure unit tests that run anywhere (including CI without khipu.db)."""

    def test_ahu_subtree_isomorphism_invariance(self):
        # Two isomorphic trees with different node labels & insertion order
        g1 = nx.DiGraph()
        g1.add_edges_from([
            ("r", "a", {"relation": "suspends_from"}),
            ("r", "b", {"relation": "suspends_from"}),
            ("a", "c", {"relation": "suspends_from"}),
        ])
        g2 = nx.DiGraph()
        g2.add_edges_from([
            ("x", "y2", {"relation": "suspends_from"}),
            ("x", "y1", {"relation": "suspends_from"}),
            ("y1", "z", {"relation": "suspends_from"}),
        ])
        # Non-isomorphic tree (3 leaves, depth 1)
        g3 = nx.DiGraph()
        g3.add_edges_from([
            ("r", "a", {"relation": "suspends_from"}),
            ("r", "b", {"relation": "suspends_from"}),
            ("r", "c", {"relation": "suspends_from"}),
        ])
        h1 = canonical_subtree_hash(g1, "r")
        h2 = canonical_subtree_hash(g2, "x")
        h3 = canonical_subtree_hash(g3, "r")
        self.assertEqual(h1, h2)
        self.assertEqual(h1, "((())())")
        self.assertNotEqual(h1, h3)
        self.assertEqual(h3, "(()()())")

    def test_mutual_info_and_nmi_identities(self):
        x = np.array(["A", "B", "A", "B", "C", "C", "A", "B"])
        mi_same, nmi_same = mutual_info_and_nmi(x, x)
        self.assertAlmostEqual(nmi_same, 1.0, places=6)
        self.assertGreater(mi_same, 1.0)

        # Strictly independent 2x2 balanced joint distribution
        a = np.array([0, 0, 1, 1] * 10)
        b = np.array([0, 1, 0, 1] * 10)
        mi_ind, nmi_ind = mutual_info_and_nmi(a, b)
        self.assertAlmostEqual(mi_ind, 0.0, places=8)
        self.assertAlmostEqual(nmi_ind, 0.0, places=8)

    def test_permutation_tests_detect_signal_and_null(self):
        rng = np.random.default_rng(123)
        strong = np.full(40, 0.25) + rng.normal(0, 0.02, size=40)
        mean_v, lo, hi, pval = perm_test_mean_gt_zero(strong, n_perm=500, rng=rng)
        self.assertGreater(mean_v, 0.20)
        self.assertGreater(lo, 0.0)
        self.assertLess(pval, 0.01)

        g_a = rng.normal(0.0, 1.0, size=30)
        g_b = rng.normal(3.0, 1.0, size=30)
        H, eps2, p_kw = kruskal_wallis_perm([g_a, g_b], n_perm=500, rng=rng)
        self.assertGreater(H, 20.0)
        self.assertGreater(eps2, 0.3)
        self.assertLess(p_kw, 0.01)


class TestPublishedArtifacts(unittest.TestCase):
    """Verify all published CSV tables and figure outputs are present and valid."""

    EXPECTED_CSVS = [
        "auditoria_primary_cord.csv",
        "pcord_attachments.csv",
        "h1_homofilia.csv",
        "h1_frontera_cluster.csv",
        "h2a_niveles_agregado.csv",
        "h2a_niveles_pareado.csv",
        "h2b_binaria_nudos.csv",
        "h2cd_bandas_ramificacion.csv",
        "h3_perfiles_quipus.csv",
        "h3a_kruskal_regiones.csv",
        "h3b_kruskal_sitios.csv",
        "h3c_separabilidad_cv.csv",
        "c1_patrones_cromaticos.csv",
        "c2_enlaces_interquipu.csv",
        "f1_1_decimal_planes.csv",
        "f1_1_topcord_exact_sums.csv",
        "f1_1_linked_assembly_totals.csv",
        "f1_2_preservation_by_site.csv",
        "f1_2_h2_intact_robustness.csv",
        "f1_2_h3_intact_sites.csv",
        "f1_3_linked_pairs_detail.csv",
        "f1_3_linked_vs_null.csv",
        "f1_4_motifs_nmi_per_khipu.csv",
        "f1_4_nmi_summary.csv",
        "f1_4_sites_compressibility.csv",
        "b1_topcords_taxonomy.csv",
        "b1_topcords_by_khipu.csv",
        "b2_motif_concentration.csv",
        "b2_star_degree_distribution.csv",
        "b2_star8_breakdown.csv",
        "b3_fe_logit_knots_full.csv",
        "b3_fe_logit_knots_rv.csv",
        "b3_fe_ols_logval_full.csv",
        "b3_fe_ols_logval_rv.csv",
    ]

    EXPECTED_FIGS = [
        "fig1_homophily_clusters.png",
        "fig2_knots_hierarchy.png",
        "fig3_sites_chromatic.png",
        "fig4_interkhipu_network.png",
        "fig5_decimals_preservation.png",
        "fig6_linked_information.png",
        "fig7_multivariate_topcords.png",
    ]

    def test_all_results_csvs_present_and_nonempty(self):
        for fname in self.EXPECTED_CSVS:
            p = RES_DIR / fname
            self.assertTrue(p.exists(), f"Missing results CSV: {p}")
            df = pd.read_csv(p)
            self.assertGreater(len(df), 0, f"Empty CSV: {p}")
            for col in df.columns:
                if col.startswith("p_"):
                    vals = pd.to_numeric(df[col], errors="coerce").dropna()
                    self.assertTrue(((vals >= 0) & (vals <= 1)).all(), f"Invalid p-value in {fname}:{col}")

    def test_key_published_counts_consistent(self):
        ik = pd.read_csv(RES_DIR / "c2_enlaces_interquipu.csv")
        status_col = "status" if "status" in ik.columns else "estado"
        self.assertEqual(len(ik), 41)
        self.assertEqual(int(ik[status_col].isin(["Confirmed_physical", "Confirmado_fisico"]).sum()), 28)
        self.assertEqual(int(ik[status_col].isin(["False_DB_dragdown", "Arrastre_DB_falso"]).sum()), 13)

        chrom = pd.read_csv(RES_DIR / "c1_patrones_cromaticos.csv")
        self.assertEqual(len(chrom), 467)

    def test_all_figures_exist(self):
        for fname in self.EXPECTED_FIGS:
            p = FIG_DIR / fname
            self.assertTrue(p.exists(), f"Missing figure: {p}")
            self.assertGreater(p.stat().st_size, 50_000, f"Figure unexpectedly small: {p}")


@unittest.skipUnless(DB_PATH.exists(), "Local data/khipu.db not present (skipping full DB invariants)")
class TestOKRDatabaseInvariants(unittest.TestCase):
    """Full corpus-level graph invariants verified directly on khipu.db."""

    def test_enriched_graph_invariants(self):
        from run_h1 import load_enriched_graphs

        graphs, khipu, cord, _, _ = load_enriched_graphs(DB_PATH)
        self.assertEqual(len(graphs), 619)
        self.assertEqual(len(khipu), 619)
        self.assertEqual(len(cord), 54_403)

        n_pc = 0
        n_cords = 0
        mixed_next = 0
        for kid, g in graphs.items():
            pc_nodes = [n for n, d in g.nodes(data=True) if d.get("kind") == "primary_cord"]
            self.assertEqual(len(pc_nodes), 1, f"Khipu {kid} does not have exactly 1 primary_cord")
            n_pc += len(pc_nodes)
            n_cords += sum(d.get("kind") == "cord" for _, d in g.nodes(data=True))

            tree = nx.DiGraph(
                (u, v) for u, v, d in g.edges(data=True)
                if d["relation"] in {"has_primary_cord", "suspends_from", "top_cord_of"}
            )
            self.assertTrue(nx.is_directed_acyclic_graph(tree), f"Cycle detected in khipu {kid}")
            self.assertTrue(all(deg <= 1 for _, deg in tree.in_degree()), f"Multi-parent detected in khipu {kid}")

            for u, v, d in g.edges(data=True):
                if d["relation"] == "next_to" and g.nodes[u]["plane"] != g.nodes[v]["plane"]:
                    mixed_next += 1

        self.assertEqual(n_pc, 619)
        self.assertEqual(n_cords, 54_403)
        self.assertEqual(mixed_next, 0)


if __name__ == "__main__":
    unittest.main()
