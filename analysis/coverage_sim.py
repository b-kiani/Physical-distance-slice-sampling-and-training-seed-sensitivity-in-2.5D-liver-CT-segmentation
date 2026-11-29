"""Finite-sample coverage of 95% intervals for a paired scan x seed design (JBHI revision, post hoc).
Residuals are resampled from the observed double-centred HD95 residuals (original panel) to keep skewness and
heavy tails; seed effects are normal with SD sigma_b; scan main effects are zero (as estimated). True mean = 0."""
import json, sys, numpy as np, pandas as pd
from scipy import stats
res_dir, out = sys.argv[1], sys.argv[2]
cm = pd.read_csv(f"{res_dir}/case_measurements.csv"); P = cm[(cm.site == "basel") & (cm.reference > 0)]
w = P[P.seed.isin([13, 37, 71]) & P.model.isin(["linear", "index"])].pivot_table(index=["case", "seed"], columns="model", values="hd95")
x = (w["linear"] - w["index"]).unstack("seed").dropna().to_numpy()
n, s0 = x.shape
e = x - x.mean(1, keepdims=True) - x.mean(0, keepdims=True) + x.mean()
e = (e * np.sqrt(n * s0 / ((n - 1) * (s0 - 1)))).ravel()   # variance-corrected empirical residual pool
rng = np.random.default_rng(2026)

def anova(d):
    n, s = d.shape; g = d.mean(); r = d.mean(1); c = d.mean(0)
    msa = s * ((r - g) ** 2).sum() / (n - 1); msb = n * ((c - g) ** 2).sum() / (s - 1)
    ee = d - r[:, None] - c[None, :] + g; mse = (ee ** 2).sum() / ((n - 1) * (s - 1))
    return g, msa, msb, mse

def intervals(d, B=2000):
    n, s = d.shape; g, msa, msb, mse = anova(d)
    wr = rng.multinomial(n, np.full(n, 1 / n), size=B); wc = rng.multinomial(s, np.full(s, 1 / s), size=B)
    bm = np.einsum("bi,ij,bj->b", wr, d, wc) / (n * s); cb = np.quantile(bm, [.025, .975])
    var = (msa + msb - mse) / (n * s); num = (msa + msb - mse) ** 2
    den = msa ** 2 / (n - 1) + msb ** 2 / (s - 1) + mse ** 2 / ((n - 1) * (s - 1)); df = num / den
    if var <= 0: var, df = msb / (n * s), s - 1
    sa = g + np.array([-1, 1]) * stats.t.ppf(.975, df) * np.sqrt(var)
    sm = d.mean(0); so = sm.mean() + np.array([-1, 1]) * stats.t.ppf(.975, s - 1) * sm.std(ddof=1) / np.sqrt(s)
    return cb, sa, so

results = []
for sb in [0.0, 12.7, 18.2, 30.0]:
    for s in [3, 6, 10]:
        hit = np.zeros(3); W = [[], [], []]; nsim = 1000
        for _ in range(nsim):
            d = rng.normal(0, sb, (1, s)) + rng.choice(e, size=(n, s), replace=True)
            for k, ci in enumerate(intervals(d)):
                hit[k] += ci[0] <= 0 <= ci[1]; W[k].append(ci[1] - ci[0])
        results.append(dict(seed_sd=sb, seeds=s, scans=n, crossed_cov=float(hit[0] / nsim), satt_cov=float(hit[1] / nsim), seed_t_cov=float(hit[2] / nsim),
                            crossed_width=float(np.median(W[0])), satt_width=float(np.median(W[1])), seed_t_width=float(np.median(W[2]))))
        print({k: round(float(v), 3) for k, v in results[-1].items()}, flush=True)
json.dump(results, open(out, "w"), indent=1)
