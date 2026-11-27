"""Run the full reproducible Khipu Structural Graphs pipeline from start to finish."""

import argparse
import subprocess
import sys
import urllib.request
from pathlib import Path

PROJ_DIR = Path(__file__).resolve().parent.parent
SRC_DIR = PROJ_DIR / "src"
DATA_DIR = PROJ_DIR / "data"
DB_PATH = DATA_DIR / "khipu.db"
OKR_DB_URL = "https://raw.githubusercontent.com/khipulab/open-khipu-repository/master/data/khipu.db"

SCRIPTS = [
    "run_h1.py",
    "run_h2.py",
    "run_h3.py",
    "run_chromatic.py",
    "run_interkhipu.py",
    "run_f1_1_decimals_sums.py",
    "run_f1_2_preservation.py",
    "run_f1_3_linked_similarity.py",
    "run_f1_4_motifs_info.py",
    "run_b1_topcord_deepdive.py",
    "run_b2_star8_audit.py",
    "run_b3_multivariate_models.py",
]


def ensure_db(download: bool) -> None:
    if DB_PATH.exists():
        print(f"[OK] Found OKR database at {DB_PATH} ({DB_PATH.stat().st_size:,} bytes)")
        return
    if not download:
        raise FileNotFoundError(
            f"Missing {DB_PATH}. Place OKR khipu.db there or pass --download-db."
        )
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    print(f"Downloading public OKR khipu.db from {OKR_DB_URL} ...")
    urllib.request.urlretrieve(OKR_DB_URL, DB_PATH)
    print(f"[OK] Downloaded {DB_PATH} ({DB_PATH.stat().st_size:,} bytes)")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Reproduce all OKR khipu graph analyses and figures (Disentangle Lab)."
    )
    parser.add_argument("--download-db", action="store_true", help="Download khipu.db from OKR GitHub if absent.")
    parser.add_argument("--skip-figures", action="store_true", help="Skip regenerating PNG figures.")
    args = parser.parse_args()

    ensure_db(args.download_db)

    steps = list(SCRIPTS)
    if not args.skip_figures:
        steps.append("generate_figures.py")

    for script in steps:
        path = SRC_DIR / script
        print(f"\n{'=' * 72}\nRunning {script}\n{'=' * 72}")
        subprocess.run([sys.executable, str(path)], check=True)

    print("\n[DONE] Full pipeline completed successfully.")


if __name__ == "__main__":
    main()
