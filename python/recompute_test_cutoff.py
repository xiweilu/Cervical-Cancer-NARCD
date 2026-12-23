"""Verify the published score and evaluate the held-out set without fitting any cutoff."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import pandas as pd

CUTOFF = -7.39560973925627
COEFFICIENTS = {"CIRBP": -0.6988597899082, "CDO1": 0.599251552031346,
                "SIAH2": -0.52648035365425, "UBA52": -0.267753982411835}


def logrank(df):
    work = df[["OS.time", "OS", "group"]].copy()
    work["OS.time"] = pd.to_numeric(work["OS.time"])
    work["OS"] = pd.to_numeric(work["OS"])
    times = np.sort(work.loc[work["OS"] == 1, "OS.time"].unique())
    observed = np.zeros(2)
    expected = np.zeros(2)
    variance = np.zeros((2, 2))
    groups = ["Low risk", "High risk"]
    for time in times:
        at_risk = work[work["OS.time"] >= time]
        n = np.array([(at_risk["group"] == group).sum() for group in groups], dtype=float)
        events = work[(work["OS.time"] == time) & (work["OS"] == 1)]
        d = np.array([(events["group"] == group).sum() for group in groups], dtype=float)
        n_total = n.sum()
        d_total = d.sum()
        if n_total == 0:
            continue
        observed += d
        expected += d_total * n / n_total
        if n_total > 1:
            factor = d_total * (n_total - d_total) / (n_total - 1)
            p = n / n_total
            variance += factor * (np.diag(p) - np.outer(p, p))
    delta = observed - expected
    statistic = float(delta[0] ** 2 / variance[0, 0])
    return {
        "p_value": float(math.erfc(math.sqrt(statistic / 2))),
        "chi_square": statistic,
        "observed_low_high": observed.tolist(),
        "expected_low_high": expected.tolist(),
    }


def classify(df, cutoff):
    out = df.copy()
    out["group"] = np.where(out["riskScore"] <= cutoff, "Low risk", "High risk")
    return out


def evaluate(data, out):
    data, out = Path(data), Path(out)
    coef = pd.read_csv(data / "03.riskScore_Lasso_gene_coef.csv").set_index("Gene")["Coefficient"]
    if len(coef) != 4 or set(coef.index) != set(COEFFICIENTS) or any(
            not math.isclose(coef[k], v, rel_tol=0, abs_tol=1e-10) for k, v in COEFFICIENTS.items()):
        raise ValueError("These are not the published model coefficients")
    results = {"cutoff": CUTOFF}
    ids = set()
    for label, stem, size in [("train", "train_data", 170), ("test", "test", 113)]:
        df = pd.read_csv(data / f"03.riskScore_{stem}_riskScore.csv", index_col=0,
                         float_precision="round_trip")
        df = df[["OS", "OS.time", *COEFFICIENTS, "riskScore"]].copy()
        if len(df) != size or not df.index.is_unique or ids.intersection(df.index):
            raise ValueError("Unexpected cohort size, duplicates or sample overlap")
        ids.update(df.index)
        if (not np.isfinite(df.to_numpy()).all() or not df.OS.isin([0, 1]).all()
                or (df["OS.time"] <= 0).any()):
            raise ValueError("Invalid expression, score or survival input")
        delta = (sum(df[k] * v for k, v in coef.items()) - df.riskScore).abs().max()
        if delta > 1e-9:
            raise ValueError("Stored risk score disagrees with the model")
        # Compare exported scores directly to avoid rounding a sample on the boundary.
        classified = classify(df, CUTOFF)
        counts = classified.groupby("group").agg(samples=("OS", "size"), deaths=("OS", "sum"))
        results[label] = {"counts": counts.to_dict("index"), "logrank": logrank(classified),
                          "max_score_error": float(delta)}
    out.mkdir(parents=True, exist_ok=True)
    (out / "risk_summary.json").write_text(json.dumps(results, indent=2), encoding="utf-8")
    return classified.rename(columns={"group": "risk_group"}), results


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="04_riskScore1 directory")
    parser.add_argument("out", type=Path, help="separate output directory")
    return parser.parse_args()


if __name__ == "__main__":
    args = arguments()
    _, summary = evaluate(args.data, args.out)
    print(json.dumps(summary, indent=2))
