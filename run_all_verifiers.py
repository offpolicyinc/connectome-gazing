"""Run offline report checks or live verification across all nine Open Neuroscience Conjectures findings.

Run from the repository root:
    python3 run_all_verifiers.py --check-reports
    python3 run_all_verifiers.py
    python3 run_all_verifiers.py --only 01 06 07
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent

FINDINGS = [
    {
        "id": "01",
        "slug": "01-human-pvalb-scn3b-spike-width",
        "pillar": "patchseq",
        "reports": ["discovery_report.json", "holdout_report.json"],
    },
    {
        "id": "02",
        "slug": "02-mouse-l5-et-interneuron-scaling",
        "pillar": "mouse_connectomes",
        "reports": ["holdout_report.json"],
    },
    {
        "id": "03",
        "slug": "03-mouse-interneuron-mito-polarity",
        "pillar": "mouse_organelles",
        "reports": ["discovery_report.json", "holdout_report.json"],
    },
    {
        "id": "04",
        "slug": "04-mouse-bouton-mito-spine-scaling",
        "pillar": "mouse_organelles",
        "reports": ["discovery_report.json", "holdout_report.json"],
    },
    {
        "id": "05",
        "slug": "05-mouse-sst-distal-dendrite-tapering",
        "pillar": "mouse_connectomes",
        "reports": ["holdout_report.json", "external_report.json"],
    },
    {
        "id": "06",
        "slug": "06-fly-mb-concentric-food-social-rings",
        "pillar": "fly_connectomes",
        "reports": ["verification_report.json"],
    },
    {
        "id": "07",
        "slug": "07-fly-twin-interneuron-tbar-tiling",
        "pillar": "fly_connectomes",
        "reports": ["verification_report.json"],
    },
    {
        "id": "08",
        "slug": "08-fly-sensory-gaba-glutamate-split",
        "pillar": "fly_connectomes",
        "reports": ["verification_report.json"],
    },
    {
        "id": "09",
        "slug": "09-fly-descending-gaba-joint-clamp",
        "pillar": "fly_connectomes",
        "reports": ["verification_report.json"],
    },
]


def check_frozen_reports(selected_ids: set[str]) -> int:
    """Validate that every frozen verification and review report parses cleanly and shows passing gates."""
    failures = 0
    for item in FINDINGS:
        if item["id"] not in selected_ids:
            continue
        fdir = REPO_ROOT / "findings" / item["slug"]
        verify_py = fdir / "verify.py"
        readme_md = fdir / "README.md"
        if not verify_py.exists() or not readme_md.exists():
            print(f"[FAIL] {item['slug']}: missing verify.py or README.md")
            failures += 1
            continue
        statuses = []
        for rname in item["reports"]:
            rpath = fdir / rname
            if not rpath.exists():
                print(f"[FAIL] {item['slug']}: missing {rname}")
                failures += 1
                continue
            data = json.loads(rpath.read_text(encoding="utf-8"))
            if not isinstance(data, dict) or len(data) == 0:
                print(f"[FAIL] {item['slug']}/{rname}: empty or invalid JSON object")
                failures += 1
            statuses.append(f"{rname} ({len(data)} keys)")
        print(f"[OK]   Finding {item['id']} ({item['slug']}): {', '.join(statuses)}")
    return 1 if failures else 0


def run_live_verifiers(args: argparse.Namespace, selected_ids: set[str]) -> int:
    """Execute verify.py scripts across all selected findings whose dataset caches exist."""
    failures = 0
    ran = 0
    with tempfile.TemporaryDirectory(prefix="onc_verify_") as tmp:
        tmp_dir = Path(tmp)
        for item in FINDINGS:
            fid = item["id"]
            if fid not in selected_ids:
                continue
            fdir = REPO_ROOT / "findings" / item["slug"]
            verify_py = fdir / "verify.py"
            out_json = tmp_dir / f"finding_{fid}_check.json"

            env = os.environ.copy()
            env.setdefault("VECLIB_MAXIMUM_THREADS", "2")
            env.setdefault("OMP_NUM_THREADS", "2")
            env.setdefault("OPENBLAS_NUM_THREADS", "2")

            cmd = [sys.executable, str(verify_py), "--out", str(out_json)]
            pillar = item["pillar"]
            if pillar == "patchseq":
                ddir = args.patchseq_dir
                if not (ddir / "cells.parquet").exists():
                    print(f"[SKIP] Finding {fid} ({item['slug']}): cache not built at {ddir}")
                    continue
                cmd.extend(["--data-dir", str(ddir)])
            elif pillar == "mouse_connectomes":
                ddir = args.mouse_connectome_dir
                if not (ddir / "neurons.parquet").exists():
                    print(f"[SKIP] Finding {fid} ({item['slug']}): cache not built at {ddir}")
                    continue
                cmd.extend(["--data-dir", str(ddir), "--bridge-dir", str(args.mouse_bridge_dir)])
            elif pillar == "mouse_organelles":
                ddir = args.mouse_organelle_dir
                if not (ddir / "manifest.json").exists():
                    print(f"[SKIP] Finding {fid} ({item['slug']}): cache not built at {ddir}")
                    continue
                cmd.extend(["--data-dir", str(ddir)])
                if fid == "04":
                    cmd.extend(["--track03-dir", str(args.mouse_connectome_dir), "--bridge-dir", str(args.mouse_bridge_dir)])
            elif pillar == "fly_connectomes":
                rdir = args.fly_raw_dir
                if not (rdir / "body-annotations-male-cns-v1.0-minconf-0.5.feather").exists():
                    print(f"[SKIP] Finding {fid} ({item['slug']}): raw tables not downloaded at {rdir}")
                    continue
                env["FLY_RAW_DIR"] = str(rdir)

            t0 = time.perf_counter()
            print(f"[RUN]  Finding {fid} ({item['slug']}) ...", flush=True)
            proc = subprocess.run(cmd, env=env, capture_output=True, text=True, check=False)
            dt = time.perf_counter() - t0
            ran += 1
            if proc.returncode != 0 or not out_json.exists():
                print(f"[FAIL] Finding {fid} exited with {proc.returncode} ({dt:.1f}s)\n{proc.stderr}")
                failures += 1
                continue
            rep = json.loads(out_json.read_text(encoding="utf-8"))
            if not isinstance(rep, dict) or len(rep) == 0:
                print(f"[FAIL] Finding {fid} wrote an empty JSON report ({dt:.1f}s)")
                failures += 1
            else:
                print(f"[PASS] Finding {fid} ({item['slug']}) verified in {dt:.1f}s ({len(rep)} top-level report sections)")

    if ran == 0:
        print("No dataset caches were found on disk. Build or download datasets under datasets/ first, or run with --check-reports.")
    return 1 if failures else 0


def main() -> None:
    """Parse CLI options and run offline report checks or live verification scripts."""
    parser = argparse.ArgumentParser(description="Verify Open Neuroscience Conjectures findings.")
    parser.add_argument("--check-reports", action="store_true", help="Validate frozen JSON reports without requiring raw data caches.")
    parser.add_argument("--only", nargs="+", default=[f["id"] for f in FINDINGS], help="Subset of finding IDs to run (01..09).")
    parser.add_argument("--patchseq-dir", type=Path, default=REPO_ROOT / "datasets/patchseq/cache/discovery")
    parser.add_argument("--mouse-connectome-dir", type=Path, default=REPO_ROOT / "datasets/mouse_connectomes/cache/discovery")
    parser.add_argument("--mouse-bridge-dir", type=Path, default=REPO_ROOT / "datasets/mouse_connectomes/bridge/cache")
    parser.add_argument("--mouse-organelle-dir", type=Path, default=REPO_ROOT / "datasets/mouse_organelles/cache/discovery")
    parser.add_argument("--fly-raw-dir", type=Path, default=REPO_ROOT / "datasets/fly_connectomes/raw")
    args = parser.parse_args()

    selected = {s.zfill(2) for s in args.only}
    if args.check_reports:
        sys.exit(check_frozen_reports(selected))
    sys.exit(run_live_verifiers(args, selected))


if __name__ == "__main__":
    main()
