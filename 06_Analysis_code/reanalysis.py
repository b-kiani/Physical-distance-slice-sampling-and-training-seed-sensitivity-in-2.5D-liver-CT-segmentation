"""JBHI revision: extended statistical reanalysis from released case-level measurements.
Usage: python reanalysis.py --results <pkg/Results> --prev <prev/origrel/Results> --out <dir>
Only released measurements are used; no image is read and no model is run."""
import argparse, json, os
import numpy as np, pandas as pd
from scipy import stats

ap = argparse.ArgumentParser()
ap.add_argument("--results"); ap.add_argument("--prev"); ap.add_argument("--out")
A = ap.parse_args(); os.makedirs(A.out, exist_ok=True)
R = {}
cm = pd.read_csv(os.path.join(A.results, "case_measurements.csv"))
comp = pd.read_csv(os.path.join(A.results, "component_measurements.csv"))
old = pd.read_csv(os.path.join(A.prev, "measurements.csv"))
O, F, ALL = [13, 37, 71], [101, 149, 211], [13, 37, 71, 101, 149, 211]
# voxel volume (mL) per case on the common grid
vv = cm[cm.predicted > 0].assign(v=lambda x: x.pred_ml / x.predicted).groupby(["site", "case"]).v.median()
cm = cm.join(vv.rename("voxml"), on=["site", "case"])
cm["dice"] = np.where(cm.reference > 0, 200 * cm.tp / (cm.reference + cm.predicted).replace(0, np.nan), np.nan)
cm["ref_ml"] = cm.reference * cm.voxml
cm["ape"] = np.where(cm.reference > 0, 100 * np.abs(cm.pred_ml - cm.ref_ml) / cm.ref_ml, np.nan)
cm["pen_hd"] = np.where((cm.reference > 0) & (cm.predicted == 0), cm.diag_mm, cm.hd95)
cm["detfail"] = (cm.reference > 0) & (cm.tp == 0)
nearest = old[(old.site == "basel") & (old.grid == "common") & (old.model == "nearest")].copy()
B = cm[cm.site == "basel"]; P = B[B.reference > 0]; N = B[B.reference == 0]

def mat(df, a, b, seeds, col):
    w = df[df.seed.isin(seeds) & df.model.isin([a, b])]
    p = w.pivot_table(index=["case", "seed"], columns="model", values=col)
    return (p[a] - p[b]).unstack("seed")

def crossed(m, seed=24619):
    """Identical to the archived analyse.py interval(): 20 x 500 crossed scan-and-seed resamples."""
    d = m.dropna().to_numpy(float); n, s = d.shape; rng = np.random.default_rng(seed); reps = []
    for _ in range(20):
        rows = rng.integers(n, size=(500, n)); cols = rng.integers(s, size=(500, s))
        reps.append(d[rows[:, :, None], cols[:, None, :]].mean((1, 2)))
    return np.quantile(np.concatenate(reps), [.025, .975])

def anova(m):
    x = m.dropna().to_numpy(float); n, s = x.shape; g = x.mean(); r = x.mean(1); c = x.mean(0)
    msa = s * ((r - g) ** 2).sum() / (n - 1); msb = n * ((c - g) ** 2).sum() / (s - 1)
    e = x - r[:, None] - c[None, :] + g; mse = (e ** 2).sum() / ((n - 1) * (s - 1))
    return dict(n=n, s=s, mean=g, msa=msa, msb=msb, mse=mse, va=(msa - mse) / s, vb=(msb - mse) / n, ve=mse)

def satterthwaite(a):
    n, s = a["n"], a["s"]
    var = (a["msa"] + a["msb"] - a["mse"]) / (n * s)
    terms = [(a["msa"], n - 1), (a["msb"], s - 1), (-a["mse"], (n - 1) * (s - 1))]
    num = (a["msa"] + a["msb"] - a["mse"]) ** 2
    den = sum(t ** 2 / df for t, df in terms)
    df = num / den
    if var <= 0:  # fall back to seed-only conservative variance
        var = a["msb"] / (n * s); df = s - 1
    se = np.sqrt(var); t = stats.t.ppf(.975, df)
    return dict(se=se, df=df, lo=a["mean"] - t * se, hi=a["mean"] + t * se)

def estimands(m, label):
    m = m.dropna(); a = anova(m); sm = m.mean(0).to_numpy(); n, s = m.shape
    sat = satterthwaite(a)
    t = stats.t.ppf(.975, s - 1); seedonly = (sm.mean() - t * sm.std(ddof=1) / np.sqrt(s), sm.mean() + t * sm.std(ddof=1) / np.sqrt(s))
    rng = np.random.default_rng(7); x = m.to_numpy(); sc = [x[rng.integers(n, size=n)].mean() for _ in range(10000)]
    cr = crossed(m)
    loso = [m.drop(columns=c).to_numpy().mean() for c in m.columns]
    return dict(label=label, scans=n, seeds=s, mean=float(x.mean()), crossed=list(map(float, cr)),
                satterthwaite=[float(sat["lo"]), float(sat["hi"])], satt_df=float(sat["df"]),
                seed_only_t=list(map(float, seedonly)), scan_only=list(map(float, np.quantile(sc, [.025, .975]))),
                seed_means=dict(zip(map(int, m.columns), map(float, sm))), loso=dict(zip(map(int, m.columns), map(float, loso))))

# 1. Estimand table for the primary contrast and extensions
est = []
for lab, seeds, col in [("HD95 original (70)", O, "hd95"), ("HD95 fresh (67)", F, "hd95"), ("HD95 six seeds (67)", ALL, "hd95"),
                        ("Penalised HD95 original (70)", O, "pen_hd"), ("Penalised HD95 fresh (70)", F, "pen_hd"), ("Penalised HD95 six seeds (70)", ALL, "pen_hd"),
                        ("Dice original (70)", O, "dice"), ("Dice fresh (70)", F, "dice"), ("Dice six seeds (70)", ALL, "dice")]:
    m = mat(P, "linear", "index", seeds, col)
    est.append(estimands(m, lab))
# HD95 original on the common 67-scan panel
common67 = mat(P, "linear", "index", ALL, "hd95").dropna().index
est.append(estimands(mat(P, "linear", "index", O, "hd95").loc[common67], "HD95 original, common panel (67)"))
R["estimands"] = est
# excluded scans
excl = P[P.model.isin(["linear", "index"]) & P.hd95.isna()][["case", "seed", "model", "reference", "predicted", "tp"]]
R["excluded_hd95"] = excl.to_dict("records")

# 2. Absolute per-arm results (Basel), by seed panel
def absolute(df_pos, df_neg, label):
    g = df_pos
    per_scan = g.groupby("case").agg(dice=("dice", "mean"), ape=("ape", "mean"))
    return dict(arm=label, preds=len(g), scans=g.case.nunique(), dice=g.dice.mean(), dice_median=g.dice.median(),
                hd95_mean=g.hd95.mean(), hd95_median=g.hd95.median(), hd95_p90=g.hd95.quantile(.9), finite=int(g.hd95.notna().sum()),
                pen_mean=g.pen_hd.mean(), empty=int((g.predicted == 0).sum()), zero_overlap=int(((g.predicted > 0) & (g.tp == 0)).sum()),
                ape_median=g.ape.median(), ape_iqr=[g.ape.quantile(.25), g.ape.quantile(.75)],
                neg_preds=len(df_neg), neg_any=int((df_neg.predicted > 0).sum()), neg_ml=df_neg.pred_ml.mean(), neg_ml_median=df_neg.pred_ml.median())
absr = []
for model, seeds, lab in [("index", O, "Adjacent (13/37/71)"), ("linear", O, "Linear ±3 mm (13/37/71)"), ("index", F, "Adjacent (101/149/211)"),
                          ("linear", F, "Linear ±3 mm (101/149/211)"), ("index_as_linear", O, "Adjacent-trained, ±3-mm input"),
                          ("linear_as_index", O, "Linear-trained, adjacent input"), ("span15", O, "Linear ±1.5 mm"), ("span50", O, "Linear ±5 mm")]:
    absr.append(absolute(P[(P.model == model) & P.seed.isin(seeds)], N[(N.model == model) & N.seed.isin(seeds)], lab))
# nearest from previous measurements
nn = nearest.copy(); nn["dice"] = np.where(nn.reference > 0, 200 * nn.tp / (nn.reference + nn.predicted), np.nan)
nn = nn.join(vv.loc["basel"].rename("voxml"), on="case"); nn["ref_ml"] = nn.reference * nn.voxml
nn["ape"] = np.where(nn.reference > 0, 100 * np.abs(nn.pred_ml - nn.ref_ml) / nn.ref_ml, np.nan)
nn["pen_hd"] = nn.hd95
absr.append(absolute(nn[nn.reference > 0], nn[nn.reference == 0], "Nearest ±3 mm (13/37/71)"))
# published models (release values known only as aggregates for common grid; compute from previous measurements)
for mdl, lab in [("swin", "Swin UNETR"), ("total", "TotalSegmentator fast")]:
    q = old[(old.site == "basel") & (old.grid == "common") & (old.model == mdl)].copy()
    q["dice"] = np.where(q.reference > 0, 200 * q.tp / (q.reference + q.predicted), np.nan)
    q = q.join(vv.loc["basel"].rename("voxml"), on="case"); q["ref_ml"] = q.reference * q.voxml
    q["ape"] = np.where(q.reference > 0, 100 * np.abs(q.pred_ml - q.ref_ml) / q.ref_ml, np.nan)
    q["pen_hd"] = np.where((q.reference > 0) & (q.predicted == 0), q.diag_mm, q.hd95)
    absr.append(absolute(q[q.reference > 0], q[q.reference == 0], lab))
R["absolute"] = absr
# per-seed absolute
ps = []
for seed in ALL:
    for model in ["index", "linear"]:
        g = P[(P.model == model) & (P.seed == seed)]
        ps.append(dict(seed=seed, arm=model, dice=g.dice.mean(), hd95_mean=g.hd95.mean(), hd95_median=g.hd95.median(), pen=g.pen_hd.mean(),
                       empty=int((g.predicted == 0).sum()), neg_ml=N[(N.model == model) & (N.seed == seed)].pred_ml.mean()))
R["per_seed"] = ps
# volume error contrast (clinical translation)
P = P.assign(abs_ml=lambda x: (x.pred_ml - x.ref_ml).abs())
big = P.groupby("case").ref_ml.first(); big = big[big >= 500].index
for lab_, seeds_ in [("original", O), ("six", ALL)]:
    mm = mat(P, "linear", "index", seeds_, "abs_ml").dropna(); R[f"absml_contrast_{lab_}"] = dict(mean=float(mm.to_numpy().mean()), ci=list(map(float, crossed(mm))), scans=int(mm.shape[0]))
    mm = mat(P[P.case.isin(big)], "linear", "index", seeds_, "ape").dropna(); R[f"ape500_contrast_{lab_}"] = dict(mean=float(mm.to_numpy().mean()), ci=list(map(float, crossed(mm))), scans=int(mm.shape[0]))
for model in ["index", "linear"]:
    g = P[(P.model == model) & P.seed.isin(O) & P.case.isin(big)]
    R[f"ape500_{model}"] = dict(median=float(g.ape.median()), iqr=[float(g.ape.quantile(.25)), float(g.ape.quantile(.75))], absml_median=float(g.abs_ml.median()))
mv = mat(P, "linear", "index", O, "ape"); R["ape_contrast_original"] = dict(mean=float(mv.dropna().to_numpy().mean()), ci=list(map(float, crossed(mv.dropna()))), scans=int(mv.dropna().shape[0]))
mv6 = mat(P, "linear", "index", ALL, "ape"); R["ape_contrast_six"] = dict(mean=float(mv6.dropna().to_numpy().mean()), ci=list(map(float, crossed(mv6.dropna()))), scans=int(mv6.dropna().shape[0]))

# 3. Variance components with uncertainty (untruncated + parametric bootstrap)
def comps(m, label, nboot=2000):
    m = m.dropna(); a = anova(m); n, s = a["n"], a["s"]; rng = np.random.default_rng(11)
    va, vb, ve = max(a["va"], 0), max(a["vb"], 0), a["ve"]
    bs = []
    for _ in range(nboot):
        x = a["mean"] + rng.normal(0, np.sqrt(va), (n, 1)) + rng.normal(0, np.sqrt(vb), (1, s)) + rng.normal(0, np.sqrt(ve), (n, s))
        bb = anova(pd.DataFrame(x)); bs.append([bb["va"], bb["vb"], bb["ve"]])
    bs = np.array(bs)
    # nonparametric crossed bootstrap of components
    x0 = m.to_numpy(); nb = []
    for _ in range(nboot):
        r = rng.integers(n, size=n); c = rng.integers(s, size=s)
        if len(set(c)) < 2: continue
        bb = anova(pd.DataFrame(x0[np.ix_(r, c)])); nb.append([bb["va"], bb["vb"], bb["ve"]])
    nb = np.array(nb)
    q = lambda arr, k: [float(np.quantile(arr[:, k], .025)), float(np.quantile(arr[:, k], .975))]
    rel = va / (va + ve / s) if (va + ve / s) > 0 else 0.0
    relb = np.clip(bs[:, 0], 0, None) / (np.clip(bs[:, 0], 0, None) + bs[:, 2] / s)
    return dict(label=label, n=n, s=s, mean=a["mean"], ms=[a["msa"], a["msb"], a["mse"]], df=[n - 1, s - 1, (n - 1) * (s - 1)],
                untruncated=[a["va"], a["vb"], a["ve"]], truncated=[va, vb, ve],
                param_ci=[q(bs, 0), q(bs, 1), q(bs, 2)], nonpar_ci=[q(nb, 0), q(nb, 1), q(nb, 2)],
                reliability=rel, reliability_ci=[float(np.quantile(relb, .025)), float(np.quantile(relb, .975))],
                empirical_sd_all=float(np.std(x0.ravel(), ddof=1)), sd_scan_means=float(x0.mean(1).std(ddof=1)), sd_seed_means=float(x0.mean(0).std(ddof=1)),
                boot=bs.tolist() if label.startswith("HD95, six") else None)
cp = comps(mat(P, "linear", "index", ALL, "hd95"), "HD95, six seeds")
lcc = comp.pivot_table(index=["case", "seed"], columns="model", values=["raw_hd", "lcc_hd", "raw_dice", "lcc_dice"])
lccm = (lcc["lcc_hd"]["linear"] - lcc["lcc_hd"]["index"]).unstack("seed"); rawm = (lcc["raw_hd"]["linear"] - lcc["raw_hd"]["index"]).unstack("seed")
R["components"] = [cp, comps(mat(P, "linear", "index", O, "hd95"), "HD95, original"), comps(mat(P, "linear", "index", F, "hd95"), "HD95, fresh"),
                   comps(lccm, "HD95 largest component, original"), comps(mat(P, "linear", "index", ALL, "dice"), "Dice, six seeds"),
                   comps(mat(P, "linear", "index", ALL, "pen_hd"), "Penalised HD95, six seeds")]
# projection with uncertainty band (plug-in from parametric bootstrap draws)
bs = np.clip(np.array(cp["boot"]), 0, None); S = np.arange(1, 21); proj = {}
for ns in [70, 280]:
    pt = 1.96 * np.sqrt(cp["truncated"][0] / ns + cp["truncated"][1] / S + cp["truncated"][2] / (ns * S))
    band = 1.96 * np.sqrt(bs[:, [0]] / ns + bs[:, [1]] / S[None] + bs[:, [2]] / (ns * S[None]))
    proj[ns] = dict(point=pt.tolist(), lo=np.quantile(band, .1, axis=0).tolist(), hi=np.quantile(band, .9, axis=0).tolist())
R["projection"] = proj
R["components"][0]["boot"] = None
# precision analysis: minimal detectable effect (80% power, two-sided 5%) with plug-in variance
def mde(c, n, s):
    va, vb, ve = c["truncated"]; se = np.sqrt(va / n + vb / s + ve / (n * s)); return 2.80 * se, se
R["precision"] = {f"{lab}|{n}|{s}": dict(zip(["mde", "se"], map(float, mde(c, n, s))))
                  for c, lab in [(R["components"][0], "HD95"), (R["components"][4], "Dice")] for n in [70, 140, 280] for s in [3, 6, 10, 20]}

# 4. Scan-level reproducibility (conditional on trained models)
def rho(metric):
    j = pd.concat([mat(P, "linear", "index", O, metric).mean(axis=1), mat(P, "linear", "index", F, metric).dropna().mean(axis=1)], axis=1, keys=["o", "f"]).dropna()
    r = stats.spearmanr(j.o, j.f).statistic; rng = np.random.default_rng(1)
    bs = [stats.spearmanr(j.o.values[i], j.f.values[i]).statistic for i in (rng.integers(len(j), size=len(j)) for _ in range(10000))]
    pr = stats.pearsonr(j.o, j.f).statistic
    return dict(n=len(j), spearman=float(r), ci=[float(np.quantile(bs, .025)), float(np.quantile(bs, .975))], pearson=float(pr))
R["rho"] = dict(hd95=rho("hd95"), dice=rho("dice"))
tests = {}
for metric in ["hd95", "dice", "pen_hd"]:
    for lab, seeds in [("original", O), ("six", ALL)]:
        v = mat(P, "linear", "index", seeds, metric).dropna().mean(axis=1); pos, neg = int((v > 0).sum()), int((v < 0).sum())
        tests[f"{metric}_{lab}"] = dict(n=len(v), median=float(v.median()), q=[float(v.quantile(.25)), float(v.quantile(.75))], higher=pos, lower=neg,
                                       wilcoxon=float(stats.wilcoxon(v).pvalue), sign=float(stats.binomtest(pos, pos + neg).pvalue))
R["scan_tests"] = tests

# 5. Two-part endpoint: detection failure and finite surface error
tp_ = []
for seeds, lab in [(O, "original"), (F, "fresh")]:
    for model in ["index", "linear"]:
        g = P[(P.model == model) & P.seed.isin(seeds)]
        tp_.append(dict(panel=lab, arm=model, preds=len(g), empty=int((g.predicted == 0).sum()), zero_overlap=int(((g.predicted > 0) & (g.tp == 0)).sum()),
                        scans_with_failure=int(g[g.tp == 0].case.nunique()), failure_cases=sorted(g[g.tp == 0].case.unique().tolist())))
R["two_part"] = tp_
# finite surface error among scans detected (tp>0) in both arms at all seeds
for seeds, lab in [(O, "original"), (ALL, "six")]:
    det = P[P.model.isin(["index", "linear"]) & P.seed.isin(seeds)].groupby("case").tp.min()
    keep = det[det > 0].index
    m = mat(P[P.case.isin(keep)], "linear", "index", seeds, "hd95").dropna()
    R[f"detected_only_{lab}"] = dict(scans=int(m.shape[0]), mean=float(m.to_numpy().mean()), ci=list(map(float, crossed(m))))

# 6. Full 2x2 factorial (original seeds), all cohorts
fac = []
for site in ["basel", "amos", "chaos"]:
    S_ = cm[(cm.site == site) & (cm.reference > 0) & cm.seed.isin(O)]
    for model, tr, inp in [("index", "Adjacent", "Adjacent"), ("index_as_linear", "Adjacent", "±3 mm"), ("linear_as_index", "Linear ±3 mm", "Adjacent"), ("linear", "Linear ±3 mm", "±3 mm")]:
        g = S_[S_.model == model]
        fac.append(dict(site=site, training=tr, inference=inp, scans=g.case.nunique(), preds=len(g), dice=g.dice.mean(), hd95=g.hd95.mean(), hd95_median=g.hd95.median(),
                        empty=int((g.predicted == 0).sum()), zero_overlap=int(((g.predicted > 0) & (g.tp == 0)).sum())))
R["factorial"] = fac

# 7. Largest-component detail
cd = comp.copy(); cd["tp_lost_frac"] = np.where(cd.raw_tp > 0, cd.lost_tp / cd.raw_tp, np.nan); cd["dice_change"] = cd.lcc_dice - cd.raw_dice
lc = []
for model in ["index", "linear"]:
    g = cd[cd.model == model]
    lc.append(dict(arm=model, preds=len(g), comps_median=float(g.components.median()), comps_iqr=[float(g.components.quantile(.25)), float(g.components.quantile(.75))],
                   comps_max=int(g.components.max()), removed_ml_median=float(g.removed_ml.median()), removed_ml_iqr=[float(g.removed_ml.quantile(.25)), float(g.removed_ml.quantile(.75))],
                   any_tp_lost=int((g.lost_tp > 0).sum()), tp_lost_frac_median_when_lost=float(g[g.lost_tp > 0].tp_lost_frac.median()),
                   tp_lost_ge10pct=int((g.tp_lost_frac >= .10).sum()), all_lost=int(((g.raw_tp > 0) & (g.kept_tp == 0)).sum()),
                   hd_worse=int((g.lcc_hd > g.raw_hd + 1e-7).sum()), dice_worse=int((g.dice_change < -1e-9).sum()),
                   raw_hd_median=float(g.raw_hd.median()), lcc_hd_median=float(g.lcc_hd.median())))
R["lcc"] = lc
lost = cd[(cd.raw_tp > 0) & (cd.kept_tp == 0)].merge(P[["case", "ref_ml"]].drop_duplicates(), on="case")
R["lcc_total_loss"] = lost[["case", "seed", "model", "components", "raw_dice", "removed_ml", "ref_ml", "raw_hd", "lcc_hd"]].to_dict("records")

# 8. CHAOS exact-plane versus between-plane strata (exploratory)
sp = old[old.site == "chaos"].groupby("case").spacing_mm.first()
g_ = 3.0 / sp; exact = (np.abs(g_ - np.round(g_)) < 1e-3)
ch = cm[(cm.site == "chaos") & cm.seed.isin(O)]
strata = {}
for lab, cases in [("exact", sp[exact].index), ("between", sp[~exact].index)]:
    q = ch[ch.case.isin(cases)]
    out = dict(scans=len(cases), spacings=sorted(set(np.round(sp[cases], 2).tolist())))
    for a, b, name in [("linear", "index", "trained"), ("index_as_linear", "index", "input_switch_adjacent_trained"), ("linear", "linear_as_index", "input_switch_linear_trained")]:
        for col in ["hd95", "dice"]:
            m = mat(q, a, b, O, col).dropna(); out[f"{name}_{col}"] = dict(mean=float(m.to_numpy().mean()), ci=list(map(float, crossed(m))))
    strata[lab] = out
R["chaos_strata"] = strata
# AMOS spacing composition
R["amos_spacing"] = old[old.site == "amos"].groupby("case").spacing_mm.first().round(2).value_counts().to_dict()

# 9. Basel membership subgroup (original v1 test vs added in v2), exploratory
mem = old[(old.site == "basel")].groupby("case").test_version.first()
sub = {}
for v in ["original test", "added in v2"]:
    cases = mem[mem == v].index; q = P[P.case.isin(cases)]
    m = mat(q, "linear", "index", O, "hd95").dropna(); md = mat(q, "linear", "index", O, "dice").dropna()
    sub[v] = dict(pos_scans=int(q.case.nunique()), neg_scans=int(N[N.case.isin(cases)].case.nunique()), hd95=float(m.to_numpy().mean()), hd95_ci=list(map(float, crossed(m))),
                  dice=float(md.to_numpy().mean()), dice_ci=list(map(float, crossed(md))))
R["membership"] = sub
# reference volumes of negatives / tiny positives
rv = P.groupby("case").ref_ml.first()
R["coverage_bins"] = dict(negative=int(N.case.nunique()), lt10=int((rv < 10).sum()), b10_500=int(((rv >= 10) & (rv < 500)).sum()), ge500=int((rv >= 500).sum()))
R["tiny_positives"] = rv[rv < 10].round(3).to_dict()

json.dump(R, open(os.path.join(A.out, "reanalysis.json"), "w"), indent=1, default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else str(o))
print("done")
