"""Synthetic boundary check and optional validation against local R outputs."""
import sys
import tempfile
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from recompute_test_cutoff import CUTOFF, classify, evaluate

cases = pd.DataFrame({"riskScore": [CUTOFF - 1e-8, CUTOFF, CUTOFF + 1e-8]})
assert classify(cases, CUTOFF).group.tolist() == ["Low risk", "Low risk", "High risk"]
if len(sys.argv) == 2:
    with tempfile.TemporaryDirectory() as dest:
        test, summary = evaluate(sys.argv[1], dest)
        assert test.risk_group.value_counts().to_dict() == {"Low risk": 65, "High risk": 48}
        assert summary["train"]["counts"]["High risk"]["samples"] == 52
        assert round(summary["test"]["logrank"]["p_value"], 4) == 0.0121
print("Risk checks passed")
