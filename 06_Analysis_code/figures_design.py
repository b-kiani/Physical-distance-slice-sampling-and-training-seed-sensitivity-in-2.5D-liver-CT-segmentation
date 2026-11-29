"""Redesigned Figure 1 (data, stages and protocol timeline), Figure 2 (real CT, sampling operators, fusion variants and
backbone) and Supplementary Figure S2 (exploratory image review). Usage: python figures_design.py <bundle_dir> <review_pdf_images_dir> <out_dir>"""
import sys, glob, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch
from PIL import Image
BUNDLE, REVIMG, OUT = sys.argv[1:4]
T, RU, BL, INK, GR, LG = "#008F96", "#B4532A", "#4F63A0", "#1E2A33", "#8A949B", "#E3E7EA"
TL, RL, BLL, GL = "#E3F2F3", "#F6E7E0", "#E6E9F3", "#EEF0F2"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 7.5, "axes.edgecolor": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": .7})
W2 = 7.16
def save(fig, name): fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight"); fig.savefig(f"{OUT}/{name}.png", dpi=450, bbox_inches="tight"); plt.close(fig)
def title(ax, s): ax.set_title(s, loc="left", fontsize=8.2, fontweight="bold", color=INK, pad=4)

# ======================================================================= Figure 1
fig, ax = plt.subplots(figsize=(W2, 6.4)); ax.set_xlim(-0.5, 100.8); ax.set_ylim(-2, 101); ax.axis("off")
def box(x, y, w, h, head, body, c, fs=6.2, fill="white"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.3,rounding_size=1", fc=fill, ec=c, lw=1.1))
    ax.add_patch(FancyBboxPatch((x, y + h - 3.5), w, 3.5, boxstyle="round,pad=0.3,rounding_size=1", fc=c, ec=c, lw=1.1))
    ax.text(x + 1, y + h - 1.75, head, color="white", fontsize=6.7, fontweight="bold", va="center")
    ax.text(x + 1, y + h - 4.9, body, color=INK, fontsize=fs, va="top", linespacing=1.26)
def arr(x1, y1, x2, y2, c=GR): ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color=c, lw=1, shrinkA=0, shrinkB=0))
box(0, 81, 31, 19.5, "LiTS: 131 CTs", "91 training, 20 internal tuning,\n20 reserved test (never used)\nExcluded from the 91: 4 discordant\nimage–mask frames, 13 without\nverified millimetre units", T, fill=TL)
box(34, 81, 31, 19.5, "Matched training set: 74 CTs", "Distributed step 0.70–5.00 mm\nWithin a seed: identical initial\nweights and case/plane/flip draws\nfor every operator; final EMA\nweights; no post-processing", T, fill=TL)
box(68, 81, 32, 19.5, "Unit counts", "Unique external CTs: 157 (Basel 89,\nAMOS 18, CHAOS 20, WORD 30)\nTrained local models: 171\n(23 Stage 1 + 148 Stage 2)\nPredictions are repeated\nevaluations, not patients", GR, fill=GL, fs=6.0)
arr(31.4, 90.5, 33.6, 90.5)
ax.plot([49.5, 49.5], [81, 79.3], color=GR, lw=1); ax.plot([24, 76], [79.3, 79.3], color=GR, lw=1); arr(24, 79.3, 24, 78.0); arr(76, 79.3, 76, 78.0)
box(0, 50.5, 48.5, 27, "Stage 1 (archived): 23 models, 1,920 updates", "Prespecified (9 models): adjacent, nearest ±3 mm and\nlinear ±3 mm at seeds 13, 37, 71\nPrimary endpoint: linear − adjacent HD95 on 70\nreference-positive Basel CTs\nPost hoc (14 models): fresh seeds 101/149/211, half-spans\n±1.5 and ±5 mm, doubled schedule, input crossover,\nlargest component, variance components, coverage\nsimulation", BL, fill=BLL)
box(51.5, 50.5, 48.5, 27, "Stage 2 (protocol frozen): 148 new models", "Budget (18 fits): 3,840–7,680 updates, internal tuning\nonly → B = 7,680\nConfirmatory (40): adjacent and linear, 20 matched seeds\nControls at 6 seeds (90): centre plane only, equal-weight\nfusion, concatenation 2.5D, DynUNet 2D, 256 × 256\n(gated, concatenation), centre mixing ×2, augmentation\nRescoring: release grid, fixed gate, MeshMetrics,\ncalibration, official Swin UNETR reader", RU, fill=RL)
for x in (24, 76): ax.plot([x, x], [50.5, 49.2], color=GR, lw=1)
ax.plot([15.5, 84], [49.2, 49.2], color=GR, lw=1)
for x in (15.5, 49.5, 84): arr(x, 49.2, x, 47.9)
box(0, 25, 31, 22.5, "Primary test: Basel", "TotalSegmentator v2.0.1 test split\n89 CTs, 1.5-mm distributed lattice\n70 reference-positive (65 ≥ 500 mL)\n19 reference-negative; no liver in\nthe field on exploratory review\n(15 head/neck, 4 pelvis/limb)", T, fill=TL)
box(34, 25, 31, 22.5, "Secondary cohorts", "AMOS: 18 CTs, 1.25–5.00 mm\n(14 at 5 mm)\nCHAOS: 20 CTs, 1.00–2.00 mm\nWORD (Stage 2 only): 30 CTs,\n2.5–3.0 mm; all reference-positive\nNo tuning on any external cohort", BL, fill=BLL)
box(68, 25, 32, 22.5, "Contextual references", "TotalSegmentator fast\n(3 mm, nnU-Net dataset 297)\nSwin UNETR (BTCV bundle 0.5.8;\nofficial reader replay, 10 CTs)\nWhole Basel scans; test-subject\nindependence unverified", GR, fill=GL)
ax.text(0, 21.3, "Stage 2 protocol timeline (UTC, 28–29 November 2026)", fontsize=6.6, color=INK, fontweight="bold")
y0 = 8.2
ax.annotate("", xy=(100, y0), xytext=(1, y0), arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.1))
ev = [(5, "06:04", "Design, margin and\nreproduction protocols\nhashed", "up", GR), (17, "06:18", "WORD protocol\nhashed", "down", GR),
      (30, "06:26–07:23", "18 budget fits\n(internal tuning only)", "up", RU), (41, "07:24", "Budget B = 7,680 and\nconfirmatory protocol\nhashed", "down", RU),
      (55, "07:31–21:12", "130 models trained; each\nreceipt carries the\nconfirmatory hash", "up", RU),
      (72, "21:12", "External scoring\nbegins after the\nlast fit", "down", BL), (89, "29 Nov", "Independent verification\nand analysis; image\nreview", "up", T)]
ax.add_patch(Rectangle((25.5, y0 - .55), 9, 1.1, fc=RU, ec="none", alpha=.22))
ax.add_patch(Rectangle((47, y0 - .55), 16, 1.1, fc=RU, ec="none", alpha=.35))
for x, t, lab, pos, c in ev:
    ax.plot([x], [y0], "o", ms=5.5, color=c, mec="white", mew=.8, zorder=3)
    if pos == "up":
        ax.text(x, y0 + 1.3, t, ha="center", va="bottom", fontsize=6.3, fontweight="bold", color=c); ax.text(x, y0 + 3.6, lab, ha="center", va="bottom", fontsize=5.6, color=INK, linespacing=1.12)
    else:
        ax.text(x, y0 - 1.3, t, ha="center", va="top", fontsize=6.3, fontweight="bold", color=c); ax.text(x, y0 - 3.6, lab, ha="center", va="top", fontsize=5.6, color=INK, linespacing=1.12)
save(fig, "Fig1_flowchart")

# ======================================================================= Figure 2
fig = plt.figure(figsize=(W2, 6.0))
gs = fig.add_gridspec(2, 2, width_ratios=[0.8, 1.2], height_ratios=[1, 1.12], wspace=.12, hspace=.42)
# --- A: real CT with sampled planes
ax = fig.add_subplot(gs[0, 0]); title(ax, "A  Sampled planes on a real CT")
im = Image.open(f"{BUNDLE}/figures/s0013_linear_13.png").convert("RGB")
crop = np.asarray(im.crop((560, 2290, 1450, 2940)))          # coronal panel, liver region (source orientation labels excluded)
pxmm = 148 / 50.0                                              # 50-mm scale bar = 148 px in the source render
ax.imshow(crop); ax.set_xticks([]); ax.set_yticks([]); [s_.set_visible(False) for s_ in ax.spines.values()]
zc = 255; ax.axhline(zc, color="white", lw=.7, alpha=.9)
half = int(round(4.5 * pxmm)); zx0, zx1 = 150, 150 + int(round(20 * pxmm))
ax.add_patch(Rectangle((zx0, zc - half), zx1 - zx0, 2 * half, fill=False, ec="#FFD166", lw=1.1))
ins = ax.inset_axes([0.40, 0.04, 0.58, 0.42])
sub = crop[zc - half:zc + half, zx0:zx1]
ins.imshow(sub, interpolation="nearest", extent=(0, (zx1 - zx0) / pxmm, half / pxmm, -half / pxmm), aspect="auto")
for dz, c, ls, lab in [(0, "white", "-", "0"), (1.5, "#2EE6D6", "--", "±1.5"), (-1.5, "#2EE6D6", "--", None), (3, "#9DB4FF", "-", "±3"), (-3, "#9DB4FF", "-", None)]:
    ins.axhline(dz, color=c, lw=1.2, ls=ls)
    if lab: ins.text(.5, dz, lab + " mm", color=c, fontsize=5.2, ha="left", va="center", fontweight="bold", bbox=dict(boxstyle="round,pad=0.12", fc="black", ec="none", alpha=.55))
ins.set_xticks([]); ins.set_yticks([])
for s_ in ins.spines.values(): s_.set_color("#FFD166"); s_.set_linewidth(1.1); s_.set_visible(True)
ax.text(8, 16, "s0013 · coronal · 1.5-mm lattice", color="white", fontsize=5.8, va="top", bbox=dict(boxstyle="round,pad=0.2", fc="black", ec="none", alpha=.55))
ax.text(0, -0.03, "White: central plane; dashed: adjacent planes (±1.5 mm);\nblue: ±3 mm (nearest = linear on this lattice);\norange/cyan: prediction/reference outline.", transform=ax.transAxes, fontsize=5.4, va="top", color=INK, linespacing=1.2)
# --- B: operators on three lattices
ax = fig.add_subplot(gs[0, 1]); title(ax, "B  Axial sampling operators")
for h, y in [(1.0, 2.0), (1.5, 1.0), (5.0, 0.0)]:
    xs = np.arange(-6, 6.01, h) if h < 5 else np.array([-5, 0, 5])
    ax.plot([-6.6, 6.6], [y, y], color="#C9D0D4", lw=1, zorder=0); ax.scatter(xs, np.full(len(xs), y), s=16, color="#C9D0D4", zorder=1)
    ax.scatter([0], [y], s=30, color="white", edgecolor=INK, lw=.9, zorder=3)
    ax.scatter([-h, h], [y + .26] * 2, s=26, marker="s", color=T, zorder=3)
    nr = np.floor(3 / h + .5) * h; ax.scatter([-nr, nr], [y + .5] * 2, s=26, marker="o", facecolor="none", edgecolor=RU, lw=1.2, zorder=3)
    ax.scatter([-3, 3], [y - .28] * 2, s=28, marker="D", facecolor="none", edgecolor=BL, lw=1.1, zorder=3)
    ax.text(-7.0, y, f"{h:g}-mm\nlattice", ha="right", va="center", fontsize=6.8)
ax.annotate("x(+3 mm) = 0.4·x(0) + 0.6·x(+5 mm)", xy=(3, -.28), xytext=(-2.2, -1.0), fontsize=6.5, color=BL, ha="center", arrowprops=dict(arrowstyle="-", color=BL, lw=.7))
ax.set_xlim(-10.3, 6.9); ax.set_ylim(-1.45, 2.85); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xticks(range(-6, 7, 2)); ax.set_xlabel("Distance from central plane (mm)")
hs = [ax.scatter([], [], s=16, color="#C9D0D4"), ax.scatter([], [], s=26, marker="s", color=T), ax.scatter([], [], s=26, facecolor="none", edgecolor=RU, lw=1.2), ax.scatter([], [], s=28, marker="D", facecolor="none", edgecolor=BL, lw=1.1)]
ax.legend(hs, ["Distributed plane", "Adjacent (z±1)", "Nearest to ±3 mm", "Linear at ±3 mm"], ncol=4, frameon=False, fontsize=6.0, loc="upper center", bbox_to_anchor=(.45, -.19), columnspacing=.8, handletextpad=.3)
# --- C: fusion variants
ax = fig.add_subplot(gs[1, 0]); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(-3, 100); title(ax, "C  Plane fusion variants")
def planes(x, y, cols, lab=None):
    for i, c in enumerate(cols):
        ax.add_patch(Rectangle((x + i * 2.2, y - i * 2.2), 9, 9, fc=c, ec=INK, lw=.5))
rows = [("Learned gate (UniGDNetR)", [T, "#7FC4C8", T], "MLP(mean, SD) → softmax $a_d$\n[$x_0$, $\\Sigma_d\\,a_d x_d - x_0$] → 2-ch stem", RU),
        ("Equal-weight fusion", [T, "#7FC4C8", T], "$a_d$ = 1/3 fixed\n[$x_0$, mean($x$) $-$ $x_0$] → 2-ch stem", BL),
        ("Concatenation 2.5D", [T, "#7FC4C8", T], "[$x_-$, $x_0$, $x_+$] → 3-ch stem\n(gate removed)", BL),
        ("Centre plane only", ["#7FC4C8"] * 3, "[$x_0$, $x_0$, $x_0$] → context\nchannel is zero", BL),
        ("DynUNet 2D (2nd backbone)", [T, "#7FC4C8", T], "3-ch input; 4 scales 24–144;\nresidual blocks, group norm", BL)]
for i, (name, cols, desc, c) in enumerate(rows):
    y = 92 - i * 19.2
    ax.add_patch(FancyBboxPatch((1, y - 15.5), 97, 16.5, boxstyle="round,pad=0.2,rounding_size=1.2", fc=RL if i == 0 else "#F7F8FA", ec=c, lw=.8))
    planes(4, y - 9.5, cols); ax.text(22, y - 2.6, name, fontsize=6.6, fontweight="bold", color=INK, va="center")
    ax.text(22, y - 9.8, desc, fontsize=5.8, color=INK, va="center", linespacing=1.15)
# --- D: backbone
ax = fig.add_subplot(gs[1, 1]); ax.axis("off"); ax.set_xlim(0, 100); ax.set_ylim(-3, 100); title(ax, "D  UniGDNetR backbone")
def blk(x, y, w, h, top, bot, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.2,rounding_size=1", fc=fc, ec=INK, lw=.7))
    ax.text(x + w / 2, y + h / 2 + 2.2, top, ha="center", va="center", fontsize=6.3, fontweight="bold"); ax.text(x + w / 2, y + h / 2 - 2.8, bot, ha="center", va="center", fontsize=5.6)
lv = [(84, "24", "128²"), (62, "48", "64²"), (40, "96", "32²")]
blk(2, 84, 13, 11, "Stem", "2→24", "#F1F3F5")
for i, (y, ch, sz) in enumerate(lv):
    blk(19, y, 15, 11, f"E{i+1} · {ch}", sz, TL); blk(66, y, 15, 11, f"D{i+1} · {ch}", sz, BLL)
    ax.annotate("", xy=(65.5, y + 5.5), xytext=(34.5, y + 5.5), arrowprops=dict(arrowstyle="-|>", color=GR, lw=.9, ls="--"))
    ax.text(50, y + 7.3, "skip (concat)", ha="center", fontsize=5.3, color=GR)
blk(42.5, 16, 15, 11, "B · 144", "16²", "#FCEFD9")
ax.annotate("", xy=(18.5, 89.5), xytext=(15.4, 89.5), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9))
for (ya, yb) in [(84, 73), (62, 51)]:
    ax.annotate("", xy=(26.5, yb), xytext=(26.5, ya - .4), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9))
    ax.annotate("", xy=(73.5, ya - .4), xytext=(73.5, yb), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9))
ax.annotate("", xy=(42, 21.5), xytext=(26.5, 39.6), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9, connectionstyle="angle,angleA=-90,angleB=180"))
ax.annotate("", xy=(73.5, 39.6), xytext=(58, 21.5), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9, connectionstyle="angle,angleA=0,angleB=-90"))
blk(85, 84, 13, 11, "Head", "1×1 → 3", "#F1F3F5")
ax.annotate("", xy=(84.6, 89.5), xytext=(81.4, 89.5), arrowprops=dict(arrowstyle="-|>", color=INK, lw=.9))
ax.text(1, 31, "↓ 3×3 conv,\n   stride 2", fontsize=5.6, color=INK); ax.text(80, 33, "↑ 2×2 transposed\n   conv, stride 2", fontsize=5.6, color=INK)
ax.add_patch(FancyBboxPatch((1, -1.5), 98, 13, boxstyle="round,pad=0.2,rounding_size=1", fc="#F7F8FA", ec=GR, lw=.6))
ax.text(50, 5, "E, B, D: FiLM residual units (conv–GroupNorm–FiLM–SiLU–dropout 0.10–\nconv–GroupNorm + skip). Classes: background, liver, tumour (liver ∪ tumour\nscored). 1,246,148 parameters.", ha="center", va="center", fontsize=5.3, linespacing=1.2)
save(fig, "Fig2_operator_architecture")

# ======================================================================= Supplementary Figure S2 (exploratory image review)
strips = sorted(glob.glob(f"{REVIMG}/img-*.png"))
labels = ["s0543 · remote reference label in the pelvis (axial 153)", "s0933 · three-voxel label outside the body (axial 147)", "s1412 · separate inferior reference focus (axial 127)",
          "s1423 · isolated lower abdominal label (axial 132)", "s0684 · partial liver at the cardiac field edge", "s0907 · 134-voxel reference on two planes", "s0951 · 15-voxel reference on one plane"]
fig, axs = plt.subplots(4, 2, figsize=(W2, 4.9), gridspec_kw=dict(hspace=.32, wspace=.04))
axs = axs.ravel()
for ax, f, lab in zip(axs, strips, labels):
    ax.imshow(Image.open(f)); ax.axis("off"); ax.set_title(lab, loc="left", fontsize=6.4, color=INK, pad=2)
axs[-1].axis("off")
axs[-1].text(0.02, 0.85, "Each panel: axial CT, CT with the released reference\n(turquoise), magnified CT, magnified contour,\nadjacent CT. Panels 1–4: masks with possible excess\nlabels; panels 5–7: limited coverage or tiny labels.\nImages produced during the exploratory, non-blinded\nAI review. CT and masks from TotalSegmentator\nv2.0.1 (CC BY 4.0).", fontsize=6, color=INK, va="top", transform=axs[-1].transAxes, linespacing=1.25)
save(fig, "FigS1_image_review")
print("design figures written")
