"""Stage-2 (confirmatory) analysis of Study1_scirep_runs_20261129.
Usage: python analysis_stage2.py <bundle_dir> <out_json>
Reads only the returned measurement tables; no image is read and no model is run.
All intervals are computed here (protocol_confirmatory.md: 'Claude will compute all intervals and final analyses')."""
import json, sys
import numpy as np, pandas as pd
from scipy import stats

BUNDLE, OUT = sys.argv[1], sys.argv[2]
REVIEW = sys.argv[3] if len(sys.argv) > 3 else None
R = {}
p = pd.read_csv(f"{BUNDLE}/results/predictions.csv", low_memory=False)
p["rid_family"] = p.run_id.str.replace(r"_\d+$", "", regex=True)
pos_mask = p.reference_voxels > 0
p["ape"] = np.where(pos_mask, 100 * (p.pred_ml - p.ref_ml).abs() / p.ref_ml, np.nan)
p["abs_ml"] = np.where(pos_mask, (p.pred_ml - p.ref_ml).abs(), np.nan)
p["pen_hd"] = np.where(pos_mask & (p.predicted_voxels == 0), p.diag_mm, p.hd95_mm)
p["nooverlap"] = pos_mask & (p.predicted_voxels > 0) & (p.tp_voxels == 0)
p["is_empty"] = p.predicted_voxels == 0
# R5 has two arms both labelled centremix: separate by run id
p.loc[p.run_id.str.startswith("R5_spacingmix"), "arm"] = "spacingmix"
S20 = [13, 37, 71, 101, 149, 211, 307, 401, 503, 601, 701, 809, 907, 1009, 1103, 1201, 1301, 1409, 1511, 1601]
S6, S3 = S20[:6], S20[:3]


def sel(exp, site="basel", grid="common", seeds=None, arms=None):
    q = p[(p.experiment == exp) & (p.site == site) & (p.grid == grid)]
    if seeds is not None: q = q[q.seed.isin(seeds)]
    if arms is not None: q = q[q.arm.isin(arms)]
    return q


def mat(df, a, b, col, positives=True):
    w = df[df.arm.isin([a, b])]
    if positives: w = w[w.reference_voxels > 0]
    pv = w.pivot_table(index=["case", "seed"], columns="arm", values=col, dropna=False)
    return (pv[a] - pv[b]).unstack("seed")


def crossed(m, q=(.025, .975), seed=24619):
    """Identical algorithm to the archived analyse.py interval(): 20 x 500 crossed scan-and-seed resamples."""
    d = m.dropna().to_numpy(float); n, s = d.shape; rng = np.random.default_rng(seed); reps = []
    for _ in range(20):
        rows = rng.integers(n, size=(500, n)); cols = rng.integers(s, size=(500, s))
        reps.append(d[rows[:, :, None], cols[:, None, :]].mean((1, 2)))
    return [float(x) for x in np.quantile(np.concatenate(reps), q)]


def anova(m):
    x = m.dropna().to_numpy(float); n, s = x.shape; g = x.mean(); r = x.mean(axis=1); c = x.mean(axis=0)
    msa = s * ((r - g) ** 2).sum() / (n - 1); msb = n * ((c - g) ** 2).sum() / (s - 1)
    e = x - r[:, None] - c[None, :] + g; mse = (e ** 2).sum() / ((n - 1) * (s - 1))
    return dict(n=n, s=s, mean=g, msa=msa, msb=msb, mse=mse, va=(msa - mse) / s, vb=(msb - mse) / n, ve=mse)


def satterthwaite(a, level=.95):
    n, s = a["n"], a["s"]; var = (a["msa"] + a["msb"] - a["mse"]) / (n * s)
    num = (a["msa"] + a["msb"] - a["mse"]) ** 2
    den = a["msa"] ** 2 / (n - 1) + a["msb"] ** 2 / (s - 1) + a["mse"] ** 2 / ((n - 1) * (s - 1))
    df = num / den
    if var <= 0: var = a["msb"] / (n * s); df = s - 1
    t = stats.t.ppf(1 - (1 - level) / 2, df); se = np.sqrt(var)
    return [float(a["mean"] - t * se), float(a["mean"] + t * se)], float(df)


def seed_t(m, level=.95):
    sm = m.dropna().mean(axis=0).to_numpy(); s = len(sm); t = stats.t.ppf(1 - (1 - level) / 2, s - 1)
    h = t * sm.std(ddof=1) / np.sqrt(s); return [float(sm.mean() - h), float(sm.mean() + h)]


def summary(m, label, full=False):
    m = m.dropna(); x = m.to_numpy(float)
    out = dict(label=label, scans=int(m.shape[0]), seeds=int(m.shape[1]), mean=float(x.mean()), crossed=crossed(m))
    if m.shape[1] >= 2 and full:
        a = anova(m); out["satterthwaite"], out["satt_df"] = satterthwaite(a); out["seed_t"] = seed_t(m)
        rng = np.random.default_rng(7); sc = [x[rng.integers(len(x), size=len(x))].mean() for _ in range(10000)]
        out["scan_only"] = [float(v) for v in np.quantile(sc, [.025, .975])]
        out["seed_means"] = {int(k): float(v) for k, v in m.mean(axis=0).items()}
        out["median_scan"] = float(np.median(x.mean(axis=1))); out["iqr_scan"] = [float(np.quantile(x.mean(axis=1), .25)), float(np.quantile(x.mean(axis=1), .75))]
    return out


def equivalence(m, margin, label):
    m = m.dropna(); ci90 = crossed(m, (.05, .95)); a = anova(m); sat90, df = satterthwaite(a, .90); st90 = seed_t(m, .90)
    inside = lambda ci: bool(ci[0] > -margin and ci[1] < margin)
    return dict(label=label, margin=margin, mean=float(m.to_numpy().mean()), scans=int(m.shape[0]), seeds=int(m.shape[1]),
                crossed90=ci90, satterthwaite90=sat90, seed_t90=st90,
                equivalent_crossed=inside(ci90), equivalent_satt=inside(sat90), equivalent_seed_t=inside(st90))


def absolute(df, label):
    g = df[df.reference_voxels > 0]; n = df[df.reference_voxels == 0]
    big = g[g.ref_ml >= 500]
    return dict(arm=label, preds=len(g), scans=int(g.case.nunique()), seeds=int(g.seed.nunique()),
                dice=float(g.dice.mean()), dice_median=float(g.dice.median()),
                hd95_mean=float(g.hd95_mm.mean()), hd95_median=float(g.hd95_mm.median()), hd95_p90=float(g.hd95_mm.quantile(.9)),
                finite=int(g.hd95_mm.notna().sum()), pen_mean=float(g.pen_hd.mean()),
                nsd2=float(g.nsd2.mean()), nsd3=float(g.nsd3.mean()),
                empty=int(g.is_empty.sum()), nooverlap=int(g.nooverlap.sum()),
                ape_median=float(g.ape.median()), ape_iqr=[float(g.ape.quantile(.25)), float(g.ape.quantile(.75))],
                ape500_median=float(big.ape.median()), lcc_hd95_mean=float(g.lcc_hd95_mm.mean()), lcc_hd95_median=float(g.lcc_hd95_mm.median()),
                lcc_dice=float(g.lcc_dice.mean()), lcc_total_loss=int(((g.tp_voxels > 0) & (g.lcc_tp_voxels == 0)).sum()),
                components_median=float(g.components.median()),
                neg_preds=len(n), neg_any=int((n.predicted_voxels > 0).sum()), neg_ml=float(n.pred_ml.mean()) if len(n) else None,
                neg_ml_median=float(n.pred_ml.median()) if len(n) else None)


# ---------------------------------------------------------------- 1. primary confirmatory contrast (R6, B=7680, 20 seeds)
r6 = sel("R6")
prim = {}
prim["hd95"] = summary(mat(r6, "linear", "index", "hd95_mm"), "HD95 (complete scans)", True)
prim["pen_hd"] = summary(mat(r6, "linear", "index", "pen_hd"), "HD95, empty-prediction penalty (all 70)", True)
prim["dice"] = summary(mat(r6, "linear", "index", "dice"), "Dice", True)
for k in ["nsd1", "nsd2", "nsd3", "nsd5"]:
    prim[k] = summary(mat(r6, "linear", "index", k), k.upper(), True)
prim["abs_ml"] = summary(mat(r6, "linear", "index", "abs_ml"), "Absolute volume error, mL", True)
big = r6[(r6.reference_voxels > 0) & (r6.ref_ml >= 500)]
prim["ape500"] = summary(mat(big, "linear", "index", "ape"), "Absolute volume error, % of reference, >=500 mL", True)
prim["lcc_hd"] = summary(mat(r6, "linear", "index", "lcc_hd95_mm"), "HD95 after largest component", True)
excl = mat(r6, "linear", "index", "hd95_mm"); excl = excl[excl.isna().any(axis=1)]
miss = r6[(r6.reference_voxels > 0) & r6.hd95_mm.isna()][["case", "seed", "arm", "predicted_voxels", "tp_voxels"]]
prim["excluded_scans"] = sorted(excl.index.tolist()); prim["undefined_hd95"] = miss.to_dict("records")
prim["equivalence"] = [equivalence(mat(r6, "linear", "index", "dice"), 1.0, "Dice, pp (margin 1.0)"),
                       equivalence(mat(big, "linear", "index", "ape"), 2.0, "Volume error, pp of reference volume, >=500 mL (margin 2.0)")]
# scans with higher HD95 / lower Dice (conditional scan-level tests, exploratory)
mh = mat(r6, "linear", "index", "hd95_mm").dropna().mean(axis=1); md = mat(r6, "linear", "index", "dice").mean(axis=1)
prim["scan_tests"] = dict(hd_higher=int((mh > 0).sum()), hd_n=int(len(mh)), hd_p=float(stats.wilcoxon(mh).pvalue),
                          dice_lower=int((md < 0).sum()), dice_n=int(len(md)), dice_p=float(stats.wilcoxon(md).pvalue))
R["primary"] = prim

# variance components (20 seeds)
def comps(m, label, nboot=2000):
    m = m.dropna(); a = anova(m); n, s = a["n"], a["s"]; rng = np.random.default_rng(11)
    va, vb, ve = max(a["va"], 0), max(a["vb"], 0), a["ve"]; bs = []
    for _ in range(nboot):
        x = a["mean"] + rng.normal(0, np.sqrt(va), (n, 1)) + rng.normal(0, np.sqrt(vb), (1, s)) + rng.normal(0, np.sqrt(ve), (n, s))
        bb = anova(pd.DataFrame(x)); bs.append([bb["va"], bb["vb"], bb["ve"]])
    bs = np.array(bs); q = lambda k: [float(np.quantile(bs[:, k], .025)), float(np.quantile(bs[:, k], .975))]
    rel = va / (va + ve / s) if va + ve / s > 0 else 0.0
    relb = np.clip(bs[:, 0], 0, None) / (np.clip(bs[:, 0], 0, None) + bs[:, 2] / s)
    return dict(label=label, n=n, s=s, untruncated=[float(a["va"]), float(a["vb"]), float(a["ve"])], ms=[float(a["msa"]), float(a["msb"]), float(a["mse"])],
                param_ci=[q(0), q(1), q(2)], reliability=float(rel), reliability_ci=[float(np.quantile(relb, .025)), float(np.quantile(relb, .975))],
                sd_seed_means=float(m.mean(axis=0).std(ddof=1)), sd_all=float(np.std(m.to_numpy().ravel(), ddof=1)))
R["components"] = [comps(mat(r6, "linear", "index", "hd95_mm"), "HD95, 20 seeds, B=7680"),
                   comps(mat(r6, "linear", "index", "dice"), "Dice, 20 seeds, B=7680"),
                   comps(mat(r6, "linear", "index", "lcc_hd95_mm"), "HD95 largest component, 20 seeds")]
# split-half scan-level agreement (seeds 1-10 vs 11-20), conditional on models
def splithalf(col):
    m = mat(r6, "linear", "index", col)
    a, b = m[S20[:10]].dropna().mean(axis=1), m[S20[10:]].dropna().mean(axis=1); j = pd.concat([a, b], axis=1, keys=["a", "b"]).dropna()
    r = stats.spearmanr(j.a, j.b).statistic; rng = np.random.default_rng(1)
    bs = [stats.spearmanr(j.a.values[i], j.b.values[i]).statistic for i in (rng.integers(len(j), size=len(j)) for _ in range(5000))]
    return dict(n=len(j), spearman=float(r), ci=[float(np.quantile(bs, .025)), float(np.quantile(bs, .975))])
R["splithalf"] = dict(hd95=splithalf("hd95_mm"), dice=splithalf("dice"))
# running estimate by number of seeds (first k seeds in prespecified order)
run = []
mh_full = mat(r6, "linear", "index", "hd95_mm")
for k in [3, 6, 10, 15, 20]:
    mk = mh_full[S20[:k]].dropna(); a = anova(mk)
    run.append(dict(k=k, scans=int(mk.shape[0]), mean=float(mk.to_numpy().mean()), crossed=crossed(mk), satt=satterthwaite(a)[0], seed_t=seed_t(mk)))
R["running"] = run
R["per_seed_hd"] = {int(k): float(v) for k, v in mh_full.dropna().mean(axis=0).items()}
R["per_seed_dice"] = {int(k): float(v) for k, v in mat(r6, "linear", "index", "dice").mean(axis=0).items()}
R["per_seed_arm"] = [dict(seed=int(s), arm=a, hd95=float(g.hd95_mm.mean()), dice=float(g.dice.mean()))
                     for (s, a), g in r6[r6.reference_voxels > 0].groupby(["seed", "arm"])]

# ---------------------------------------------------------------- 2. absolute performance tables
absr = []
specs = [("R4", ["index"], S3, "Adjacent, 1,920 updates (seeds 13/37/71)"), ("R4", ["linear"], S3, "Linear ±3 mm, 1,920 updates (seeds 13/37/71)"),
         ("R4", ["nearest"], S3, "Nearest ±3 mm, 1,920 updates (seeds 13/37/71)"),
         ("R6", ["index"], S20, "Adjacent, 7,680 updates (20 seeds)"), ("R6", ["linear"], S20, "Linear ±3 mm, 7,680 updates (20 seeds)"),
         ("R6", ["index"], S6, "Adjacent, 7,680 updates (6 seeds)"), ("R6", ["linear"], S6, "Linear ±3 mm, 7,680 updates (6 seeds)"),
         ("R2", ["centre_only"], S6, "Centre plane only"), ("R2", ["equal_index"], S6, "Equal-weight fusion, adjacent"), ("R2", ["equal_linear"], S6, "Equal-weight fusion, linear"),
         ("R2", ["concat_index"], S6, "Concatenation 2.5D, adjacent"), ("R2", ["concat_linear"], S6, "Concatenation 2.5D, linear"),
         ("R2", ["bb2_index"], S6, "DynUNet 2D, adjacent"), ("R2", ["bb2_linear"], S6, "DynUNet 2D, linear"),
         ("R3", ["index_256"], S6, "Gated, 256, adjacent"), ("R3", ["linear_256"], S6, "Gated, 256, linear"),
         ("R3", ["concat_index"], S6, "Concatenation, 256, adjacent"), ("R3", ["concat_linear"], S6, "Concatenation, 256, linear"),
         ("R5", ["centremix"], S6, "Adjacent with fixed 0.4 centre mixing"), ("R5", ["spacingmix"], S6, "Adjacent with spacing-matched centre mixing"),
         ("R9", ["aug_index"], S6, "Augmented, adjacent"), ("R9", ["aug_linear"], S6, "Augmented, linear")]
for grid in ["common", "release"]:
    for exp, arms, seeds, lab in specs:
        q = sel(exp, grid=grid, seeds=seeds, arms=arms)
        if len(q): absr.append(dict(absolute(q, lab), grid=grid, experiment=exp))
R["absolute"] = absr
# per-cohort absolute for main pair at 7680
coh = []
for site in ["amos", "chaos"]:
    for a in ["index", "linear"]:
        coh.append(dict(absolute(sel("R6", site=site, arms=[a]), a), site=site))
for exp, arms, seeds in [("R8", ["index"], S20), ("R8", ["linear"], S20), ("R8", ["concat_index"], S6), ("R8", ["concat_linear"], S6), ("R8", ["bb2_index"], S6), ("R8", ["bb2_linear"], S6), ("R8", ["centre_only"], S6)]:
    for grid in ["common", "release"]:
        coh.append(dict(absolute(sel(exp, site="ext", grid=grid, seeds=seeds, arms=arms), arms[0]), site="word", grid=grid))
R["cohorts_abs"] = coh

# ---------------------------------------------------------------- 3. operator contrasts by family, grid and cohort (linear minus adjacent)
fam = []
def add(lab, df, a, b, group, extra=None):
    h = mat(df, a, b, "hd95_mm"); d = mat(df, a, b, "dice"); n2 = mat(df, a, b, "nsd2")
    e = dict(label=lab, group=group, hd=summary(h, "hd"), dice=summary(d, "dice"), nsd2=summary(n2, "nsd2"))
    if extra: e.update(extra)
    fam.append(e)
add("Gated, 1,920 updates, 3 seeds (original primary)", sel("R4", seeds=S3), "linear", "index", "budget")
add("Gated, 1,920 updates, 6 seeds", sel("R4", seeds=S6), "linear", "index", "budget")
add("Gated, 7,680 updates, 20 seeds (confirmatory)", r6, "linear", "index", "primary")
add("Gated, 7,680 updates, 6 seeds", sel("R6", seeds=S6), "linear", "index", "architecture")
add("Equal-weight fusion", sel("R2", seeds=S6), "equal_linear", "equal_index", "architecture")
add("Concatenation 2.5D", sel("R2", seeds=S6), "concat_linear", "concat_index", "architecture")
add("DynUNet 2D (second backbone)", sel("R2", seeds=S6), "bb2_linear", "bb2_index", "architecture")
add("Gated, 256 × 256", sel("R3", seeds=S6), "linear_256", "index_256", "resolution")
add("Concatenation, 256 × 256", sel("R3", seeds=S6), "concat_linear", "concat_index", "resolution")
add("Augmented training", sel("R9", seeds=S6), "aug_linear", "aug_index", "augmentation")
add("Release grid, 7,680 updates, 20 seeds", sel("R6", grid="release"), "linear", "index", "grid")
add("Release grid, 1,920 updates, 3 seeds", sel("R4", grid="release", seeds=S3), "linear", "index", "grid")
add("Release grid, 256 × 256 gated", sel("R3", grid="release", seeds=S6), "linear_256", "index_256", "grid")
add("AMOS, 7,680 updates, 20 seeds", sel("R6", site="amos"), "linear", "index", "cohort")
add("CHAOS, 7,680 updates, 20 seeds", sel("R6", site="chaos"), "linear", "index", "cohort")
add("WORD, 7,680 updates, 20 seeds", sel("R8", site="ext", seeds=S20), "linear", "index", "cohort")
add("WORD, concatenation 2.5D", sel("R8", site="ext", seeds=S6), "concat_linear", "concat_index", "cohort")
add("WORD, DynUNet 2D", sel("R8", site="ext", seeds=S6), "bb2_linear", "bb2_index", "cohort")
add("WORD, release grid, 20 seeds", sel("R8", site="ext", grid="release", seeds=S20), "linear", "index", "cohort")
R["contrasts"] = fam

# ---------------------------------------------------------------- 4. controls against the gated adjacent model (Basel, 6 seeds, B=7680)
ctrl = []
base = sel("R6", seeds=S6, arms=["index"])
for exp, arm, lab in [("R2", "centre_only", "Centre plane only minus adjacent"), ("R2", "equal_index", "Equal-weight minus learned gate (adjacent)"),
                      ("R2", "concat_index", "Concatenation minus gated (adjacent)"), ("R2", "bb2_index", "DynUNet minus gated (adjacent)"),
                      ("R5", "centremix", "Fixed centre mixing minus adjacent"), ("R5", "spacingmix", "Spacing-matched centre mixing minus adjacent"),
                      ("R9", "aug_index", "Augmented minus non-augmented (adjacent)")]:
    q = pd.concat([base, sel(exp, seeds=S6, arms=[arm])]); ctrl.append(dict(label=lab, hd=summary(mat(q, arm, "index", "hd95_mm"), "hd"),
                                                                           dice=summary(mat(q, arm, "index", "dice"), "dice")))
base_l = sel("R6", seeds=S6, arms=["linear"])
for exp, arm, lab in [("R5", "centremix", "Fixed centre mixing minus linear"), ("R5", "spacingmix", "Spacing-matched centre mixing minus linear"),
                      ("R2", "equal_linear", "Equal-weight minus learned gate (linear)")]:
    q = pd.concat([base_l, sel(exp, seeds=S6, arms=[arm])])
    ctrl.append(dict(label=lab, hd=summary(mat(q, arm, "linear", "hd95_mm"), "hd"), dice=summary(mat(q, arm, "linear", "dice"), "dice")))
# budget effect: 7680 minus 1920 (same 6 seeds, gated)
for a in ["index", "linear"]:
    q = pd.concat([sel("R4", seeds=S6, arms=[a]).assign(arm="b1920"), sel("R6", seeds=S6, arms=[a]).assign(arm="b7680")])
    ctrl.append(dict(label=f"7,680 minus 1,920 updates ({a})", hd=summary(mat(q, "b7680", "b1920", "hd95_mm"), "hd"), dice=summary(mat(q, "b7680", "b1920", "dice"), "dice")))
# resolution effect: 256 minus 128 (gated, 6 seeds)
for a, a2 in [("index", "index_256"), ("linear", "linear_256")]:
    q = pd.concat([sel("R6", seeds=S6, arms=[a]).assign(arm="r128"), sel("R3", seeds=S6, arms=[a2]).assign(arm="r256")])
    ctrl.append(dict(label=f"256 minus 128 ({a})", hd=summary(mat(q, "r256", "r128", "hd95_mm"), "hd"), dice=summary(mat(q, "r256", "r128", "dice"), "dice")))
# fixed gate at 1/3 minus learned gate (archived 1920 fits, inference only)
for a in ["index", "linear", "nearest"]:
    seeds = S6 if a != "nearest" else S3
    q = pd.concat([sel("R4", seeds=seeds, arms=[a]), sel("R11", seeds=seeds, arms=[a + "_gate_fixed"]).assign(arm="fixed")])
    m_ = mat(q, "fixed", a, "hd95_mm").dropna(); d_ = mat(q, "fixed", a, "dice")
    ctrl.append(dict(label=f"Gate fixed at 1/3 minus learned ({a}, 1,920)", hd=dict(mean=float(m_.to_numpy().mean()), maxabs=float(np.abs(m_.to_numpy()).max())),
                     dice=dict(mean=float(d_.to_numpy().mean()), maxabs=float(np.nanmax(np.abs(d_.to_numpy()))))))
R["controls"] = ctrl

# ---------------------------------------------------------------- 5. budget selection (R1) and trajectories
te = pd.read_csv(f"{BUNDLE}/results/tuning_eval.csv")
R["budget"] = te.groupby(["budget", "arm"]).agg(dice=("dice", "mean"), hd95=("hd95_mm", "mean")).reset_index().to_dict("records")
R["budget_pooled"] = te.groupby("budget").dice.mean().to_dict()
tj = pd.read_csv(f"{BUNDLE}/results/tuning_trajectories.csv")
long = tj[tj.budget == 7680]
R["traj7680_tail"] = long.groupby("update").dice.mean().loc[lambda s: s.index >= 5760].to_dict()

# ---------------------------------------------------------------- 6. gate weights, calibration, metric cross-check, Swin replay, subgroups
gw = pd.read_csv(f"{BUNDLE}/results/gate_weights.csv")
R["gate"] = dict(centre_mean=float(gw.a_centre_mean.mean()), centre_min=float(gw.a_centre_p05.min()), centre_max=float(gw.a_centre_p95.max()),
                 flank_sd_max=float(gw[["a_minus_sd", "a_plus_sd"]].max().max()), minus_min=float(gw.a_minus_mean.min()), plus_max=float(gw.a_plus_mean.max()),
                 rows=len(gw))
gq = pd.read_csv(f"{BUNDLE}/results/gate_flank_quantiles.csv")
R["gate"]["flank_p05_min"] = float(gq[["a_minus_p05", "a_plus_p05"]].min().min()); R["gate"]["flank_p95_max"] = float(gq[["a_minus_p95", "a_plus_p95"]].max().max())
cb = pd.read_csv(f"{BUNDLE}/results/calibration_bins.csv")
cb["arm"] = cb.run_id.str.extract(r"R4_(\w+?)_\d+$")[0]
ece = []
for (rid, case), g in cb.groupby(["run_id", "case"]):
    w = g.n_voxels / g.n_voxels.sum(); ece.append(dict(run_id=rid, arm=g.arm.iloc[0], case=case, ece=float((w * (g.mean_prob - g.frac_positive).abs()).sum())))
ece = pd.DataFrame(ece)
R["calibration"] = ece.groupby("arm").ece.agg(["mean", "median", "count"]).reset_index().to_dict("records")
mm = pd.read_csv(f"{BUNDLE}/results/meshmetrics_nsd_comparison.csv")
dd = (mm.hd95_meshmetrics_mm - mm.hd95_archived_mm).dropna()
R["meshmetrics"] = dict(rows=len(mm), defined=int(len(dd)), median_abs=float(dd.abs().median()), p95_abs=float(dd.abs().quantile(.95)), max_abs=float(dd.abs().max()),
                        spearman=float(stats.spearmanr(mm.hd95_meshmetrics_mm, mm.hd95_archived_mm, nan_policy="omit").statistic),
                        nsd2_median_diff=float((mm.nsd2_meshmetrics - mm.nsd2_archived).median()), nsd3_median_diff=float((mm.nsd3_meshmetrics - mm.nsd3_archived).median()),
                        nsd2_median_absdiff=float((mm.nsd2_meshmetrics - mm.nsd2_archived).abs().median()))

r4c = p[(p.experiment == "R4") & (p.grid == "common") & (p.site == "basel")][["run_id", "case", "hd95_mm", "lcc_hd95_mm", "components"]]
mmj = mm.merge(r4c, on=["run_id", "case"], how="left"); mmj["d"] = (mmj.hd95_meshmetrics_mm - mmj.hd95_archived_mm).abs(); mmj["gap"] = mmj.hd95_mm - mmj.lcc_hd95_mm
R["meshmetrics"].update(single_component_n=int((mmj.components == 1).sum()), single_component_max=float(mmj[mmj.components == 1].d.max()),
                        spearman_d_vs_island_gap=float(mmj[["d", "gap"]].corr("spearman").iloc[0, 1]))
sw = pd.read_csv(f"{BUNDLE}/results/swin_reader_comparison.csv")
pv = sw.pivot_table(index=["case", "grid"], columns="method", values=["dice", "hd95"])
R["swin_replay"] = dict(scans=int(sw.case.nunique()), max_abs_dice_pp=float((pv["dice"]["official"] - pv["dice"]["archived"]).abs().max()),
                        max_abs_hd_mm=float((pv["hd95"]["official"] - pv["hd95"]["archived"]).abs().max()))
meta = pd.read_csv(f"{BUNDLE}/data/basel_meta_89_comma.csv").rename(columns={"image_id": "case"})
mh20 = mat(r6, "linear", "index", "hd95_mm"); md20 = mat(r6, "linear", "index", "dice")
meta["age_group"] = pd.cut(meta.age.astype(float), [0, 50, 65, 120], labels=["<50", "50-64", ">=65"], right=False)
meta["pathology_any"] = np.where(meta.pathology.str.lower().eq("no_pathology"), "no pathology", "pathology")
sub = []
for var in ["gender", "age_group", "manufacturer", "institute", "pathology_any"]:
    for lev, g in meta.groupby(var, observed=True):
        cases = set(g.case)
        h = mh20[mh20.index.isin(cases)].dropna(); d = md20[md20.index.isin(cases)]
        if len(d) >= 5:
            sub.append(dict(var=var, level=str(lev), scans=int(len(d)), hd_scans=int(len(h)), hd=float(h.to_numpy().mean()) if len(h) else None,
                            hd_ci=crossed(h) if len(h) >= 5 else None, dice=float(d.to_numpy().mean()), dice_ci=crossed(d)))
R["subgroups"] = sub
R["meta_counts"] = {v: meta[meta.case.isin(r6[r6.reference_voxels > 0].case.unique())][v].astype(str).value_counts().to_dict() for v in ["gender", "manufacturer", "institute", "pathology_any", "age_group"]}
R["meta_age"] = dict(median=float(meta[meta.case.isin(r6[r6.reference_voxels > 0].case.unique())].age.astype(float).median()))
# negatives at 7680 per seed
R["negatives_7680"] = {a: dict(any=int((g.predicted_voxels > 0).sum()), n=len(g), all_seeds_all_scans=bool((g.predicted_voxels > 0).all()),
                               scans_any=int(g[g.predicted_voxels > 0].case.nunique()), mean_ml=float(g.pred_ml.mean()), median_ml=float(g.pred_ml.median()))
                       for a, g in r6[r6.reference_voxels == 0].groupby("arm")}
R["word"] = dict(scans=int(sel("R8", site="ext").case.nunique()), pos=int(sel("R8", site="ext").query("reference_voxels>0").case.nunique()))

# ---------------------------------------------------------------- 7. post hoc: spacing strata in secondary cohorts and false-positive mechanism
sp = pd.read_csv(f"{BUNDLE}/data/surface_method_by_case.csv")
sp = sp[(sp.grid == "common") & (sp.resolution == 128)][["site", "case", "slice_spacing_mm"]]
p2 = p.merge(sp, on=["site", "case"], how="left")
p2["fp_ml"] = (p2.predicted_voxels - p2.tp_voxels) * (p2.pred_ml / p2.predicted_voxels.replace(0, np.nan))
ext = p2[(((p2.experiment == "R8") & (p2.site == "ext")) | ((p2.experiment == "R6") & p2.site.isin(["amos", "chaos"]))) & (p2.grid == "common")]
ext = ext[ext.arm.isin(["index", "linear"]) & ext.seed.isin(S20)].assign(case=lambda x: x.site + "_" + x.case)
gg = 3 / ext.slice_spacing_mm; ext["exact"] = np.isclose(gg, np.round(gg))
strata = {}
for lab, g in [("pooled_all", ext), ("pooled_exact", ext[ext.exact]), ("pooled_between", ext[~ext.exact]),
               ("word_3.0", ext[(ext.site == "ext") & np.isclose(ext.slice_spacing_mm, 3.0)]), ("word_2.5", ext[(ext.site == "ext") & np.isclose(ext.slice_spacing_mm, 2.5)]),
               ("amos_5.0", ext[(ext.site == "amos") & np.isclose(ext.slice_spacing_mm, 5.0)])]:
    h = mat(g, "linear", "index", "hd95_mm").dropna(); d = mat(g, "linear", "index", "dice")
    strata[lab] = dict(scans=int(h.shape[0]), hd=float(h.to_numpy().mean()), hd_ci=crossed(h), dice=float(d.to_numpy().mean()), dice_ci=crossed(d))
R["spacing_strata"] = strata
mech = {}
for site, exp in [("basel", "R6"), ("amos", "R6"), ("chaos", "R6"), ("ext", "R8")]:
    q = p2[(p2.experiment == exp) & (p2.site == site) & (p2.grid == "common") & p2.arm.isin(["index", "linear"]) & p2.seed.isin(S20)]
    mech[site] = {c: dict(mean=float(mat(q, "linear", "index", c).dropna().to_numpy().mean()), ci=crossed(mat(q, "linear", "index", c).dropna()))
                  for c in ["lcc_hd95_mm", "components", "fp_ml"]}
R["mechanism"] = mech

# ---------------------------------------------------------------- 8. Stage 1 equivalence intervals (same algorithm, original seeds, rescored archived fits)
r4o = sel("R4", seeds=S3, arms=["index", "linear"])
d1 = mat(r4o, "linear", "index", "dice"); v1 = mat(r4o[(r4o.reference_voxels > 0) & (r4o.ref_ml >= 500)], "linear", "index", "ape")
R["stage1_equiv"] = dict(dice90=crossed(d1, (.05, .95)), dice_mean=float(d1.to_numpy().mean()), vol90=crossed(v1, (.05, .95)), vol_mean=float(v1.to_numpy().mean()),
                         vol95=crossed(v1), n_vol=int(v1.shape[0]))

# ---------------------------------------------------------------- 9. post hoc: exploratory, non-blinded AI image review of the 89 Basel series
if REVIEW:
    rv = pd.read_csv(REVIEW)
    R["review_counts"] = {c: rv[c].value_counts().to_dict() for c in ["visible", "coverage", "phase", "mask", "absent_field"]}
    pos6 = r6[r6.reference_voxels > 0].merge(rv, on="case", how="left")
    def cstr(df, lab):
        h = mat(df, "linear", "index", "hd95_mm").dropna(); d = mat(df, "linear", "index", "dice")
        return dict(label=lab, scans=int(d.shape[0]), hd_scans=int(h.shape[0]), hd=float(h.to_numpy().mean()), hd_ci=crossed(h), dice=float(d.to_numpy().mean()), dice_ci=crossed(d))
    rs = [cstr(pos6[pos6.coverage == "full"], "Full liver coverage"), cstr(pos6[pos6.coverage.isin(["partial", "uncertain"])], "Partial or uncertain coverage"),
          cstr(pos6[pos6["mask"] != "possible excess"], "Excluding 4 masks with possible excess labels"),
          cstr(pos6[pos6["mask"] == "consistent"], "Masks consistent with the visible liver only"),
          cstr(pos6[pos6.phase == "arterial-appearing"], "Arterial-appearing"), cstr(pos6[pos6.phase == "venous-appearing"], "Venous-appearing"),
          cstr(pos6[pos6.phase == "indeterminate"], "Phase indeterminate")]
    R["review_strata"] = rs
    absc = []
    for lab, sub in [("full", pos6[pos6.coverage == "full"]), ("partial/uncertain", pos6[pos6.coverage.isin(["partial", "uncertain"])]),
                     ("possible excess", pos6[pos6["mask"] == "possible excess"]), ("consistent", pos6[pos6["mask"] == "consistent"])]:
        absc.append(dict(group=lab, scans=int(sub.case.nunique()), preds=len(sub), dice=float(sub.dice.mean()), dice_median=float(sub.dice.median()),
                         hd95_median=float(sub.hd95_mm.median()), lcc_hd95_median=float(sub.lcc_hd95_mm.median()), nooverlap=int(sub.nooverlap.sum()), empty=int(sub.is_empty.sum())))
    R["review_abs"] = absc
    neg6 = r6[r6.reference_voxels == 0].merge(rv, on="case", how="left")
    R["review_negatives"] = [dict(field=f, scans=int(g.case.nunique()), preds=len(g), with_liver=int((g.predicted_voxels > 0).sum()), mean_ml=float(g.pred_ml.mean()), median_ml=float(g.pred_ml.median()))
                             for f, g in neg6.groupby("absent_field")]
json.dump(R, open(OUT, "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
print("written", OUT)
