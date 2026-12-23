"""Render supplementary panels S2A-C with the fixed training cutoff."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from recompute_test_cutoff import CUTOFF, arguments, evaluate

args = arguments()
OUT = args.out
df, summary = evaluate(args.data, OUT)
pvalue = summary["test"]["logrank"]["p_value"]
LOW = "#0072B5"
HIGH = "#BC3C29"
df = df.sort_values("riskScore")
low_n = int((df["risk_group"] == "Low risk").sum())
colors = np.where(df["risk_group"] == "Low risk", LOW, HIGH)

# S2A: risk-score distribution using the fixed training cutoff.
fig, ax = plt.subplots(figsize=(6, 5))
ax.scatter(np.arange(1, len(df) + 1), df["riskScore"], c=colors, s=18)
ax.axhline(CUTOFF, color="black", linestyle="--", linewidth=1)
ax.axvline(low_n + 0.5, color="black", linestyle="--", linewidth=1)
ax.set_xlabel("Patients (increasing risk score)")
ax.set_ylabel("Risk score")
ax.set_title("TCGA-Test: Training-Derived Cutoff")
for label, color in [("Low risk", LOW), ("High risk", HIGH)]:
    ax.scatter([], [], c=color, s=25, label=label)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(OUT / "Supplementary Figure S2A.pdf")
fig.savefig(OUT / "Supplementary Figure S2A.png", dpi=600)
plt.close(fig)

# S2B: survival status in the same sample order.
fig, ax = plt.subplots(figsize=(6, 5))
status_colors = np.where(df["OS"] == 1, HIGH, LOW)
ax.scatter(np.arange(1, len(df) + 1), df["OS.time"] / 365.0, c=status_colors, s=18)
ax.axvline(low_n + 0.5, color="black", linestyle="--", linewidth=1)
ax.set_xlabel("Patients (increasing risk score)")
ax.set_ylabel("Survival time (years)")
ax.set_title("Patient Survival Status")
for label, color in [("Alive/censored", LOW), ("Dead", HIGH)]:
    ax.scatter([], [], c=color, s=25, label=label)
ax.legend(frameon=False, loc="upper left")
fig.tight_layout()
fig.savefig(OUT / "Supplementary Figure S2B.pdf")
fig.savefig(OUT / "Supplementary Figure S2B.png", dpi=600)
plt.close(fig)


def km_estimate(data):
    times = np.sort(data.loc[data["OS"] == 1, "OS.time"].unique())
    curve_t = [0.0]
    curve_s = [1.0]
    survival = 1.0
    for time in times:
        at_risk = int((data["OS.time"] >= time).sum())
        events = int(((data["OS.time"] == time) & (data["OS"] == 1)).sum())
        if at_risk and events:
            survival *= 1.0 - events / at_risk
        curve_t.extend([time, time])
        curve_s.extend([curve_s[-1], survival])
    end = float(data["OS.time"].max())
    curve_t.append(end)
    curve_s.append(survival)
    return np.array(curve_t) / 365.0, np.array(curve_s)

# S2C: Kaplan–Meier curves and numbers at risk.
fig = plt.figure(figsize=(6, 6))
ax = fig.add_axes([0.25, 0.36, 0.70, 0.54])
for group, color in [("Low risk", LOW), ("High risk", HIGH)]:
    t, s = km_estimate(df[df["risk_group"] == group])
    ax.step(t, s, where="post", color=color, linewidth=1.8, label=group)
ax.set_ylim(0, 1.05)
ax.set_ylabel("Survival probability")
ax.set_title("TCGA-Test: Training-Derived Cutoff")
ax.text(0.03, 0.08, f"Log-rank P = {pvalue:.4f}", transform=ax.transAxes)
ax.legend(frameon=False, loc="upper right", title="Risk")
ax.tick_params(axis="x", labelbottom=False)
max_year = float(np.ceil(df["OS.time"].max() / 365.0))
tick_years = np.arange(0, max_year + 0.1, 2)
ax.set_xlim(0, max_year)

risk_ax = fig.add_axes([0.25, 0.12, 0.70, 0.16])
risk_ax.set_xlim(0, 1)
risk_ax.set_ylim(0, 1)
risk_ax.axis("off")
risk_ax.text(-0.20, 0.95, "Number at risk", transform=risk_ax.transAxes, ha="left", va="center")
for row, (group, color) in enumerate([("Low risk", LOW), ("High risk", HIGH)]):
    y = 0.60 - row * 0.45
    risk_ax.text(-0.20, y, group, transform=risk_ax.transAxes, color=color, ha="left", va="center")
    subset = df[df["risk_group"] == group]
    for year in tick_years:
        count = int((subset["OS.time"] >= year * 365).sum())
        risk_ax.text(year / max_year, y, str(count), transform=risk_ax.transAxes, ha="center", va="center", fontsize=9)
for year in tick_years:
    risk_ax.text(year / max_year, -0.20, str(int(year)), transform=risk_ax.transAxes, ha="center", va="center", fontsize=9)
fig.text(0.60, 0.035, "Time (years)", ha="center", va="center")
fig.savefig(OUT / "Supplementary Figure S2C.pdf")
fig.savefig(OUT / "Supplementary Figure S2C.png", dpi=600)
plt.close(fig)
