"""Run TimeAx in R from Python via subprocess.

Wraps `run_timeax.R`, dropping the data and metadata to disk, invoking R, and
reading back the model artefacts. Used by `timeax_alignment.py`.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from typing import Dict, Tuple

try:
    import numpy as np
    import pandas as pd
except ImportError:
    sys.exit("Install dependencies: pip install pandas numpy")


def check_r_available() -> bool:
    """Return True iff Rscript is on PATH."""
    try:
        out = subprocess.run(["Rscript", "--version"],
                             capture_output=True, text=True, timeout=10)
        return out.returncode == 0
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return False


def run_timeax_r(data: pd.DataFrame,
                 metadata: pd.DataFrame,
                 patient_column: str = "patient_id",
                 time_column: str = "timepoint",
                 n_iterations: int = 100,
                 n_seeds: int = 50,
                 random_state: int = 42,
                 r_script: str = "scripts/run_timeax.R") -> Tuple[Dict, list]:
    """Invoke the R TimeAx wrapper and read back the model artefacts.

    Args:
        data: features x samples DataFrame on a positive scale
        metadata: sample metadata with `patient_column` and `time_column`
        patient_column: name of the patient column in metadata
        time_column: name of the numeric timepoint column
        n_iterations: TimeAx consensus iterations
        n_seeds: number of seed features TimeAx will use
        random_state: seed for reproducibility
        r_script: path to run_timeax.R relative to the working directory

    Returns:
        (results_dict, plot_paths)
    """
    if not check_r_available():
        raise RuntimeError("Rscript not found on PATH")

    with tempfile.TemporaryDirectory() as workdir:
        data_path = os.path.join(workdir, "data.csv")
        meta_path = os.path.join(workdir, "metadata.csv")
        out_dir = os.path.join(workdir, "out")
        os.makedirs(out_dir, exist_ok=True)

        data.to_csv(data_path)
        metadata.to_csv(meta_path, index=False)

        if not os.path.exists(r_script):
            here = os.path.dirname(os.path.abspath(__file__))
            r_script = os.path.join(here, "run_timeax.R")

        cmd = [
            "Rscript", r_script,
            "--data", data_path,
            "--metadata", meta_path,
            "--patient-column", patient_column,
            "--time-column", time_column,
            "--n-iterations", str(n_iterations),
            "--n-seeds", str(n_seeds),
            "--random-state", str(random_state),
            "--out-dir", out_dir,
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
        if proc.returncode != 0:
            raise RuntimeError(
                f"R TimeAx failed (exit {proc.returncode}):\n{proc.stderr[-2000:]}")

        results_json = os.path.join(out_dir, "results.json")
        pseudotime_csv = os.path.join(out_dir, "pseudotime.csv")
        seeds_csv = os.path.join(out_dir, "seed_features.csv")

        if not os.path.exists(results_json):
            raise RuntimeError("TimeAx R run did not produce results.json")

        with open(results_json, "r", encoding="utf-8") as fh:
            payload = json.load(fh)

        pt_df = pd.read_csv(pseudotime_csv)
        payload["pseudotime"] = pt_df["pseudotime"].to_numpy()
        payload["pseudotime_index"] = pt_df["sample_id"].tolist()

        if os.path.exists(seeds_csv):
            payload["seed_features"] = pd.read_csv(seeds_csv)["feature"].tolist()
        else:
            payload["seed_features"] = []

        plot_paths = []
        target_dir = os.getcwd()
        for fn in os.listdir(out_dir):
            if fn.endswith((".png", ".svg")):
                src = os.path.join(out_dir, fn)
                dst = os.path.join(target_dir, fn)
                with open(src, "rb") as fr, open(dst, "wb") as fw:
                    fw.write(fr.read())
                plot_paths.append(dst)
        payload["r_plot_files"] = plot_paths

    return payload, plot_paths


def main() -> None:
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--n-iterations", type=int, default=100)
    parser.add_argument("--n-seeds", type=int, default=50)
    args = parser.parse_args()

    data = pd.read_csv(args.data, index_col=0)
    metadata = pd.read_csv(args.metadata)

    result, _ = run_timeax_r(data, metadata,
                              n_iterations=args.n_iterations,
                              n_seeds=args.n_seeds)
    print(f"okay TimeAx run finished; pseudotime length {len(result['pseudotime'])}")
    print(f"  monotonicity: {result.get('monotonicity', 'n/a')}")
    print(f"  robustness:   {result.get('robustness', 'n/a')}")


if __name__ == "__main__":
    main()
