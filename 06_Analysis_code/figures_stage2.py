"""Figures for the two-stage manuscript. Usage: python figures_stage2.py <bundle_dir> <stage2.json> <out_dir> <stage1_reanalysis.json>"""
import json, sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.lines import Line2D
from scipy import stats
from PIL import Image
BUNDLE, RJ, OUT, R1J = sys.argv[1:5]
T, RU, BL, INK, GR, LG = "#008F96", "#B4532A", "#4F63A0", "#1E2A33", "#8A949B", "#E3E7EA"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7, "xtick.major.width": .7, "ytick.major.width": .7})
R = json.load(open(RJ)); R1 = json.load(open(R1J)); W2 = 7.16
S20 = [13, 37, 71, 101, 149, 211, 307, 401, 503, 601, 701, 809, 907, 1009, 1103, 1201, 1301, 1409, 1511, 1601]
def save(fig, name): fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight"); fig.savefig(f"{OUT}/{name}.png", dpi=450, bbox_inches="tight"); plt.close(fig)
def title(ax, s): ax.set_title(s, loc="left", fontsize=8, fontweight="bold", color=INK)
p = pd.read_csv(f"{BUNDLE}/results/predictions.csv", low_memory=False)
def mat(df, a, b, col):
    w = df[df.arm.isin([a, b]) & (df.reference_voxels > 0)]; pv = w.pivot_table(index=["case", "seed"], columns="arm", values=col); return (pv[a] - pv[b]).unstack("seed")

# ---------------- Fig 1 flowchart ----------------
fig, ax = plt.subplots(figsize=(W2, 5.1)); ax.set_xlim(-0.5, 100.8); ax.set_ylim(-1.5, 101); ax.axis("off")
def box(x, y, w, h, head, body, c, fs=6.4):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1", fc="white", ec=c, lw=1.1))
    ax.add_patch(FancyBboxPatch((x, y + h - 4.4), w, 4.4, boxstyle="round,pad=0.3,rounding_size=1", fc=c, ec=c, lw=1.1))
    ax.text(x + 1, y + h - 2.2, head, color="white", fontsize=6.9, fontweight="bold", va="center")
    ax.text(x + 1, y + h - 6.0, body, color=INK, fontsize=fs, va="top", linespacing=1.28)
def arr(x1, y1, x2, y2): ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color=GR, lw=1, shrinkA=0, shrinkB=0))
box(0, 74, 31, 26, "LiTS: 131 CTs", "91 training, 20 internal tuning,\n20 reserved test (never used)\nExcluded from the 91:\n  4 discordant image–mask frames\n  13 without verified mm units", T)
box(34, 74, 31, 26, "Matched training set: 74 CTs", "Distributed step 0.70–5.00 mm\nWithin a seed: same initial weights\nand case, plane and flip draws\nfor every operator; final EMA\nweights, no post-processing", T)
box(68, 74, 32, 26, "Unit counts", "Unique external CTs: 157\n  (Basel 89, AMOS 18, CHAOS 20,\n  WORD 30)\nTrained local models: 171\n  (23 Stage 1 + 148 Stage 2)\nPredictions are repeated\nevaluations, not patients", GR, fs=6.0)
arr(31.4, 87, 33.6, 87)
ax.plot([49.5, 49.5], [74, 71.5], color=GR, lw=1); ax.plot([24, 76], [71.5, 71.5], color=GR, lw=1); arr(24, 71.5, 24, 69.4); arr(76, 71.5, 76, 69.4)
box(0, 37, 48.5, 32, "Stage 1 (archived): 23 models, 1,920 updates", "Prespecified: adjacent, nearest ±3 mm and linear ±3 mm\nat seeds 13, 37, 71 (9 models); primary: linear minus\nadjacent HD95 on 70 positive Basel CTs\nPost hoc: fresh seeds 101, 149, 211; half-spans ±1.5\nand ±5 mm; doubled schedule; input crossover;\nlargest component; variance components;\ncoverage simulation (14 models)", BL)
box(51.5, 37, 48.5, 32, "Stage 2 (protocol frozen): 148 new models", "Budget: 1,920–7,680 updates on internal tuning only\n  (18 fits) → B = 7,680\nConfirmatory: adjacent and linear, 20 seeds (40)\nControls, 6 seeds: centre plane only, equal-weight\n  fusion, concatenation, DynUNet 2D, 256 × 256\n  (gated, concatenation), centre mixing ×2,\n  augmentation (90)\nRescoring: release grid, fixed gate, MeshMetrics", RU)
ax.plot([24, 24], [37, 34.5], color=GR, lw=1); ax.plot([76, 76], [37, 34.5], color=GR, lw=1); ax.plot([15.5, 76], [34.5, 34.5], color=GR, lw=1)
arr(15.5, 34.5, 15.5, 32.4); arr(49.5, 34.5, 49.5, 32.4); arr(84, 34.5, 84, 32.4); ax.plot([76, 84], [34.5, 34.5], color=GR, lw=1)
box(0, 0, 31, 32, "Primary test: Basel", "TotalSegmentator v2.0.1 test split\n89 CTs, 1.5-mm distributed lattice\n70 reference-positive:\n  65 ≥ 500 mL, 3 of 10–500 mL,\n  2 < 1 mL\n19 reference-negative\n  (reader audit pending)", T)
box(34, 0, 31, 32, "Secondary cohorts", "AMOS: 18 CTs, 1.25–5.00 mm\n  (14 at 5 mm)\nCHAOS: 20 CTs, 1.00–2.00 mm\nWORD (Stage 2 only): 30 CTs,\n  2.5–3.0 mm\nAll reference-positive", BL)
box(68, 0, 32, 32, "Contextual references", "TotalSegmentator fast\n  (3 mm, nnU-Net dataset 297)\nSwin UNETR (BTCV bundle 0.5.8;\n  official reader replay, 10 CTs)\nSame 89 Basel CTs, whole scans\nTest-subject independence\nunverified for these weights", GR)
save(fig, "Fig1_flowchart")

# ---------------- Fig 3 forest ----------------
C = {c["label"]: c for c in R["contrasts"]}; SS = R["spacing_strata"]
rows = [("Confirmatory", "Gated, 7,680 updates, 20 seeds", C["Gated, 7,680 updates, 20 seeds (confirmatory)"]),
        ("Stage 1", "Gated, 1,920 updates, 3 seeds (Stage 1 primary)", C["Gated, 1,920 updates, 3 seeds (original primary)"]),
        ("Stage 1", "Gated, 1,920 updates, 6 seeds", C["Gated, 1,920 updates, 6 seeds"]),
        ("Secondary", "Gated, 7,680 updates, 6 seeds", C["Gated, 7,680 updates, 6 seeds"]),
        ("Secondary", "Equal-weight fusion", C["Equal-weight fusion"]),
        ("Secondary", "Concatenation 2.5D", C["Concatenation 2.5D"]),
        ("Secondary", "DynUNet 2D (second backbone)", C["DynUNet 2D (second backbone)"]),
        ("Secondary", "Gated, 256 × 256", C["Gated, 256 × 256"]),
        ("Secondary", "Concatenation, 256 × 256", C["Concatenation, 256 × 256"]),
        ("Secondary", "Augmented training", C["Augmented training"]),
        ("Secondary", "Release grid, 20 seeds", C["Release grid, 7,680 updates, 20 seeds"]),
        ("Secondary", "AMOS, 20 seeds", C["AMOS, 7,680 updates, 20 seeds"]),
        ("Secondary", "CHAOS, 20 seeds", C["CHAOS, 7,680 updates, 20 seeds"]),
        ("Secondary", "WORD, 20 seeds", C["WORD, 7,680 updates, 20 seeds"]),
        ("Post hoc", "Secondary cohorts, exact-plane scans", SS["pooled_exact"]),
        ("Post hoc", "Secondary cohorts, between-plane scans", SS["pooled_between"])]
col = {"Confirmatory": INK, "Stage 1": GR, "Secondary": BL, "Post hoc": RU}
fig, axs = plt.subplots(1, 2, figsize=(W2, 4.6), sharey=True, gridspec_kw=dict(wspace=.06))
ys = np.arange(len(rows))[::-1]
for k, (ax, key, lab, lim) in enumerate(zip(axs, ["hd", "dice"], ["Change in HD95, mm (linear ±3 mm − adjacent)", "Change in Dice, percentage points"], [(-50, 40), (-2.5, 3.5)])):
    for y, (cls, name, e) in zip(ys, rows):
        if isinstance(e[key], dict): m, ci = e[key]["mean"], e[key]["crossed"]
        else: m, ci = e[key], e[key + "_ci"]
        c = col[cls]
        ax.plot(ci, [y, y], color=c, lw=1.7 if cls == "Confirmatory" else 1.1, solid_capstyle="round")
        ax.plot(m, y, "D" if cls == "Confirmatory" else "o", ms=5.5 if cls == "Confirmatory" else 4, color=c, mec="white", mew=.5)
    ax.axvline(0, color=GR, lw=.7, zorder=0); ax.set_xlim(*lim); ax.set_xlabel(lab); ax.grid(axis="x", color=LG, lw=.5); ax.set_axisbelow(True)
    ax.axhspan(ys[0] - .5, ys[0] + .5, color="#EEF2F4", zorder=-1)
    for yb in [ys[2] - .5, ys[9] - .5, ys[10] - .5, ys[13] - .5]: ax.axhline(yb, color=LG, lw=.6)
    l, r = ("favours ±3 mm", "favours adjacent") if key == "hd" else ("favours adjacent", "favours ±3 mm")
    ax.text(.01, 1.012, "← " + l, transform=ax.transAxes, fontsize=6.0, color=GR); ax.text(.99, 1.012, r + " →", transform=ax.transAxes, fontsize=6.0, color=GR, ha="right")
def nlab(e):
    if isinstance(e["hd"], dict): return f"[{e['hd']['scans']}×{e['hd']['seeds']}]"
    return f"[{e['scans']}×20]"
axs[0].set_yticks(ys); axs[0].set_yticklabels([f"{n}  {nlab(e)}" for _, n, e in rows], fontsize=6.4)
fig.legend([Line2D([], [], color=INK, marker="D", lw=1.7), Line2D([], [], color=GR, marker="o"), Line2D([], [], color=BL, marker="o"), Line2D([], [], color=RU, marker="o")],
           ["Confirmatory (Stage 2)", "Stage 1 (archived)", "Secondary (Stage 2 protocol)", "Post hoc"], ncol=4, frameon=False, fontsize=6.6, loc="lower center", bbox_to_anchor=(.55, -.035))
save(fig, "Fig3_forest")

# ---------------- Fig 4 seeds ----------------
fig = plt.figure(figsize=(W2, 2.85)); gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1, 1], wspace=.5)
ax = fig.add_subplot(gs[0]); title(ax, "A  Seed-specific contrasts")
r6 = p[(p.experiment == "R6") & (p.site == "basel") & (p.grid == "common")]; r4 = p[(p.experiment == "R4") & (p.site == "basel") & (p.grid == "common")]
m20 = mat(r6, "linear", "index", "hd95_mm").dropna(); m6 = mat(r4[r4.seed.isin(S20[:6])], "linear", "index", "hd95_mm").dropna()
rng = np.random.default_rng(3); y = 0; ticks = []
def seedrow(v, yy, c, mk):
    bs = [v.values[rng.integers(len(v), size=len(v))].mean() for _ in range(2000)]; lo, hi = np.quantile(bs, [.025, .975])
    ax.plot([lo, hi], [yy, yy], color=c, lw=.9); ax.plot(v.mean(), yy, mk, color=c, ms=3.2)
for s in S20[:6]: seedrow(m6[s], y, GR, "o"); ticks.append((y, f"{s}")); y += 1
y += .8
for s in S20: seedrow(m20[s], y, T, "o"); ticks.append((y, f"{s}")); y += 1
ax.axvline(0, color=GR, lw=.7); ax.set_yticks([t for t, _ in ticks]); ax.set_yticklabels([l for _, l in ticks], fontsize=5.2); ax.invert_yaxis()
ax.set_xlabel("HD95 change, mm"); ax.set_ylabel("Training seed")
ax.set_xlim(-78, 78)
ax.text(-76, 2.5, "1,920\nupdates", fontsize=5.6, color=GR, va="center", ha="left")
ax.text(-76, 18.3, "7,680\nupdates", fontsize=5.6, color=T, va="center", ha="left")
ax = fig.add_subplot(gs[1]); title(ax, "B  Estimate vs seeds")
run = R["running"]; ks = np.array([r["k"] for r in run])
for off, key, c, lab in [(-.35, "crossed", INK, "Crossed bootstrap"), (0, "satt", BL, "Satterthwaite"), (.35, "seed_t", RU, "Seed-level t")]:
    for r in run: ax.plot([r["k"] + off * 1.4] * 2, r[key], color=c, lw=1.1)
    ax.plot([], [], color=c, lw=1.1, label=lab)
ax.plot(ks, [r["mean"] for r in run], "o-", color=T, ms=3.5, lw=1, label="Mean")
ax.axhline(0, color=GR, lw=.7); ax.set_xticks(ks); ax.set_xlabel("Matched seed pairs (Stage 2)"); ax.set_ylabel("HD95 change, mm")
ax.legend(frameon=False, fontsize=5.6, loc="lower right"); ax.grid(axis="y", color=LG, lw=.5); ax.set_axisbelow(True)
ax = fig.add_subplot(gs[2]); title(ax, "C  Split-half agreement")
a, b = m20[S20[:10]].mean(axis=1), m20[S20[10:]].mean(axis=1)
ax.axhline(0, color=GR, lw=.6); ax.axvline(0, color=GR, lw=.6); lo_, hi_ = min(a.min(), b.min()) - 5, max(a.max(), b.max()) + 5
ax.plot([lo_, hi_], [lo_, hi_], ls=":", color=GR, lw=.8); ax.scatter(a, b, s=9, color=T, edgecolor="white", lw=.4)
sh = R["splithalf"]["hd95"]
ax.text(.03, .97, f"Spearman ρ = {sh['spearman']:.2f}\n(95% CI {sh['ci'][0]:.2f} to {sh['ci'][1]:.2f}; {sh['n']} scans)", transform=ax.transAxes, fontsize=6, va="top")
ax.set_xlabel("Scan mean, seeds 1–10 (mm)"); ax.set_ylabel("Scan mean, seeds 11–20 (mm)")
save(fig, "Fig5_seeds")

# ---------------- Fig 5 budget, gate, mechanism ----------------
fig = plt.figure(figsize=(W2, 4.6)); gs = fig.add_gridspec(2, 2, wspace=.32, hspace=.55)
ax = fig.add_subplot(gs[0, 0]); title(ax, "A  Training budget (internal tuning only)")
te = pd.read_csv(f"{BUNDLE}/results/tuning_eval.csv")
for arm, c, off in [("index", T, -60), ("linear", RU, 60)]:
    g = te[te.arm == arm].groupby(["budget", "seed"]).dice.mean().reset_index()
    for s, gg in g.groupby("seed"): ax.plot(gg.budget + off, gg.dice, color=c, lw=.5, alpha=.5)
    mm_ = g.groupby("budget").dice.mean(); ax.plot(mm_.index + off, mm_.values, "o-", color=c, ms=4, lw=1.3, label="Adjacent" if arm == "index" else "Linear ±3 mm")
ax.axvline(7680, color=GR, lw=.6, ls=":"); ax.text(7600, 88.6, "selected\nB = 7,680", fontsize=5.8, ha="right", color=GR)
ax.set_xticks([1920, 3840, 5760, 7680]); ax.set_xticklabels(["1,920", "3,840", "5,760", "7,680"]); ax.set_xlabel("Updates (complete cosine schedules)"); ax.set_ylabel("Mean Dice, 17 tuning CTs (%)")
ax.legend(frameon=False, fontsize=6, loc="upper left"); ax.grid(axis="y", color=LG, lw=.5); ax.set_axisbelow(True)
ax = fig.add_subplot(gs[0, 1]); title(ax, "B  Learned fusion gate (Stage 1 models)")
gq = pd.read_csv(f"{BUNDLE}/results/gate_flank_quantiles.csv"); gw = pd.read_csv(f"{BUNDLE}/results/gate_weights.csv")
gw["arm"] = gw.run_id.str.extract(r"R4_(\w+?)_\d+$")[0]; gq["arm"] = gq.run_id.str.extract(r"R4_(\w+?)_\d+$")[0]
names = [("a_minus", "a₋"), ("a_centre", "a₀"), ("a_plus", "a₊")]; yy = 0; yt = []
for arm, c in [("index", T), ("nearest", BL), ("linear", RU)]:
    for key, sym in names:
        mean = gw[gw.arm == arm][f"{key}_mean"]
        if key == "a_centre": lo, hi = gw[gw.arm == arm].a_centre_p05.min(), gw[gw.arm == arm].a_centre_p95.max()
        else: lo, hi = gq[gq.arm == arm][f"{key}_p05"].min(), gq[gq.arm == arm][f"{key}_p95"].max()
        ax.plot([lo, hi], [yy, yy], color=c, lw=1.1); ax.plot(mean.median(), yy, "o", color=c, ms=3.5); yt.append((yy, f"{ {'index':'adjacent','nearest':'nearest','linear':'linear'}[arm]} {sym}")); yy += 1
    yy += .6
ax.axvline(1 / 3, color=GR, lw=.7, ls=":"); ax.set_yticks([t for t, _ in yt]); ax.set_yticklabels([l for _, l in yt], fontsize=5.6); ax.invert_yaxis()
ax.set_xlabel("Gate weight (dot: median scan mean; line: extreme\nplane-level 5th–95th percentiles over 1,905 scan–model pairs)", fontsize=6.2); ax.set_xlim(.27, .40)
coh = [("basel", "Basel (67–70)"), ("amos", "AMOS (18)"), ("chaos", "CHAOS (20)"), ("ext", "WORD (30)")]
for k, (key, lab, unit) in enumerate([("fp_ml", "C  False-positive volume", "Change, mL (linear − adjacent)"), ("lcc_hd95_mm", "D  HD95 after keeping the largest component", "Change, mm (linear − adjacent)")]):
    ax = fig.add_subplot(gs[1, k]); title(ax, lab)
    for i, (site, nm) in enumerate(coh):
        e = R["mechanism"][site][key]; ax.plot(e["ci"], [i, i], color=BL if site != "basel" else INK, lw=1.2); ax.plot(e["mean"], i, "o", color=BL if site != "basel" else INK, ms=4)
    ax.axvline(0, color=GR, lw=.7); ax.set_yticks(range(len(coh))); ax.set_yticklabels([n for _, n in coh], fontsize=6.4); ax.invert_yaxis(); ax.set_xlabel(unit)
    ax.grid(axis="x", color=LG, lw=.5); ax.set_axisbelow(True)
save(fig, "Fig4_mechanism")

# ---------------- Fig 6 composite of R12 renders ----------------
a = Image.open(f"{BUNDLE}/figures/s0013_linear_13.png").convert("RGB"); b = Image.open(f"{BUNDLE}/figures/s0684_index_37.png").convert("RGB")
w = max(a.width, b.width); pad = 120
S = Image.new("RGB", (w * 2 + pad, max(a.height, b.height) + 160), "white"); S.paste(a, (0, 160)); S.paste(b, (w + pad, 160))
from PIL import ImageDraw, ImageFont
d = ImageDraw.Draw(S)
try: f = ImageFont.truetype("DejaVuSans-Bold.ttf", 120)
except Exception: f = ImageFont.load_default()
d.text((20, 10), "A", fill=INK, font=f); d.text((w + pad + 20, 10), "B", fill=INK, font=f)
S = S.resize((4320, round(S.height * 4320 / S.width)), Image.LANCZOS)
S.save(f"{OUT}/Fig6_components.png", dpi=(600, 600)); S.save(f"{OUT}/Fig6_components.tif", dpi=(600, 600), compression="tiff_lzw")

# ---------------- Supplementary Fig S1 training loss ----------------
tc = pd.read_csv(f"{BUNDLE}/results/training_curves.csv")
fig, axs = plt.subplots(1, 2, figsize=(W2 * .85, 2.2), sharey=True)
for ax, pref, lab in [(axs[0], "R4_", "Stage 1: 1,920 updates (15 fits)"), (axs[1], "R6_", "Stage 2: 7,680 updates (40 fits)")]:
    g = tc[tc.run_id.str.startswith(pref)]
    for rid, gg in g.groupby("run_id"): ax.plot(gg["update"], gg["loss_mean_80"], color=T if "index" in rid else RU, lw=.4, alpha=.6)
    ax.set_title(lab, fontsize=7.5, loc="left"); ax.set_xlabel("Update"); ax.set_yscale("log"); ax.grid(color=LG, lw=.4)
axs[0].set_ylabel("Training loss (mean per 80 updates)")
axs[1].legend([Line2D([], [], color=T), Line2D([], [], color=RU)], ["Adjacent", "Linear ±3 mm"], frameon=False, fontsize=6)
save(fig, "FigS2_training_traces")
print("figures written")
