# 43: the tail-alternatives boxplot (supplement figure 3) drawn in Python (matplotlib / seaborn).
# Jamie, 2026-12-03: "just give me different version, like from a different graphics package or something".
# Same data as 39/42: tail_alternatives_results.csv, 288 specs per method per region, N = 187.
# Run from the repository root: python3 analysis/variants/43_tail_python.py
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt, seaborn as sns
from scipy import stats

o = "output"; out = "figures_review/3_variants"
reg_col = {"Amygdala": "#c0392b", "Hippocampus": "#f47230"}
alts = ["raw", "winsor95", "winsor90", "log", "rankit", "tertile", "quintile", "top20"]
lab = {"raw": "Raw (reference)", "winsor95": "Winsorized 95th", "winsor90": "Winsorized 90th", "log": "log(x + 1)",
       "rankit": "Rank-based normal", "tertile": "Tertiles (trend)", "quintile": "Quintiles (trend)", "top20": "Top 20% vs rest"}
d = pd.read_csv(f"{o}/tail_alternatives_results.csv")
assert (d.groupby(["region", "stress_version"]).size() == 288).all()
d["method"] = pd.Categorical(d.stress_version.map(lab), [lab[a] for a in alts], ordered=True)
dfr = 187 - 9; tc = stats.t.ppf(.975, dfr); rc = tc / np.sqrt(tc**2 + dfr)
pct = d.groupby(["region", "method"], observed=True).p.apply(lambda p: 100 * (p < .05).mean())
fmt = matplotlib.ticker.FuncFormatter(lambda x, _: "0" if abs(x) < 1e-9 else ("-" if x < 0 else "") + f"{abs(x):.2f}".lstrip("0"))
title = "Handling the high-stress tail without dropping participants"
sub = ("Each box: 288 specifications (ROI × head size × covariates × diagnostic group). N = 187.\n"
       "Darker = raw stress (reference). Dotted = approximate p = .05. Right: % of specifications with p < .05.")
plt.rcParams.update({"font.family": "Helvetica", "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})

def finish(fig, axes, name):
    for ax, rg in zip(axes, reg_col):
        ax.axvline(0, color="0.45", lw=.8); ax.axvline(-rc, color="0.5", ls=":", lw=1)
        ax.set_title(rg, fontweight="bold", fontsize=11); ax.set_xlabel("Partial r (stress, volume)")
        ax.set_xticks(np.arange(-.25, .001, .05)); ax.xaxis.set_major_formatter(fmt); ax.set_xlim(-.27, .065); ax.grid(axis="x", color=".92"); ax.set_axisbelow(True)
        for i, m in enumerate(d.method.cat.categories):
            ax.text(.06, i, f"{pct[(rg, m)]:.0f}%", ha="right", va="center", fontsize=9, color=".2",
                    fontweight="bold" if i == 0 else "normal")
    axes[1].set_ylabel(""); axes[0].set_ylabel("")
    fig.suptitle(title, x=.01, ha="left", fontweight="bold", fontsize=12.5, y=.995)
    fig.text(.01, .925, sub, ha="left", va="top", fontsize=9, color=".3")
    fig.savefig(f"{out}/J_tail_{name}.png", dpi=220, bbox_inches="tight", facecolor="white"); plt.close(fig)

# p1: seaborn boxplot + every specification as a strip of points
fig, axes = plt.subplots(1, 2, figsize=(10, 5.6), sharey=True); fig.subplots_adjust(top=.84, wspace=.08)
for ax, (rg, col) in zip(axes, reg_col.items()):
    s = d[d.region == rg]
    sns.boxplot(data=s, x="partial_r", y="method", ax=ax, color=col, width=.6, fliersize=0, linewidth=1,
                boxprops=dict(alpha=.35), medianprops=dict(color="black", lw=1.6), whiskerprops=dict(color=col), capprops=dict(color=col))
    sns.stripplot(data=s, x="partial_r", y="method", ax=ax, color=col, size=1.8, alpha=.35, jitter=.22)
    ax.patches[0].set_alpha(.75)
finish(fig, axes, "py1_seaborn_box_strip")

# p2: seaborn violins with quartile lines
fig, axes = plt.subplots(1, 2, figsize=(10, 5.6), sharey=True); fig.subplots_adjust(top=.84, wspace=.08)
for ax, (rg, col) in zip(axes, reg_col.items()):
    s = d[d.region == rg]
    sns.violinplot(data=s, x="partial_r", y="method", ax=ax, color=col, inner="quart", cut=0, linewidth=.8, width=.85, density_norm="width")
    for i, c in enumerate(ax.collections): c.set_alpha(.75 if i == 0 else .35)
finish(fig, axes, "py2_seaborn_violin")

# p3: matplotlib only: Tufte-style minimal box (median dot, IQR gap, whiskers as lines)
fig, axes = plt.subplots(1, 2, figsize=(10, 5.2), sharey=True); fig.subplots_adjust(top=.83, wspace=.08)
cats = list(d.method.cat.categories)
for ax, (rg, col) in zip(axes, reg_col.items()):
    for i, m in enumerate(cats):
        v = d[(d.region == rg) & (d.method == m)].partial_r.values
        q05, q25, q50, q75, q95 = np.percentile(v, [5, 25, 50, 75, 95])
        ax.plot([q05, q25], [i, i], color=col, lw=1.2, solid_capstyle="butt"); ax.plot([q75, q95], [i, i], color=col, lw=1.2)
        ax.plot([q25, q75], [i, i], color=col, lw=6, alpha=.75 if i == 0 else .3, solid_capstyle="butt")
        ax.plot(q50, i, "o", color="white", mec=col, mew=1.6, ms=7 if i == 0 else 6)
    ax.set_yticks(range(len(cats))); ax.set_yticklabels(cats); ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
axes[0].invert_yaxis()
sub_keep = sub
sub = sub.replace("Each box", "Each row").replace("Darker", "Thick bar = middle 50%; thin = middle 90%; circle = median. Darker")
finish(fig, axes, "py3_matplotlib_minimal")
sub = sub_keep
print("43 done")
