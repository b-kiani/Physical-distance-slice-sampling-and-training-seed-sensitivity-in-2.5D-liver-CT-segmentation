"""Generate main and supplementary tables from the analysis outputs (no typed numbers except archived pretrained/Stage-1 items marked)."""
import json, os
S2 = json.load(open(os.environ.get("STAGE2_JSON", "/home/claude/stage2/stage2.json")))
S1 = json.load(open(os.environ.get("STAGE1_JSON", "/home/claude/jbhi/analysis/out/reanalysis.json")))
EQ1 = S2["stage1_equiv"]
M = "−"


def n(x, d=2, sign=False):
    if x is None: return "–"
    s = f"{abs(x):,.{d}f}"
    if x < 0 and float(s.replace(",", "")) != 0: return M + s
    return ("+" + s) if sign and x > 0 else s


def ci(v, d=2): return f"{n(v[0], d)}, {n(v[1], d)}"


def absrow(a, lab, pre=None):
    neg = f"{a['neg_any']}/{a['neg_preds']}" if a["neg_preds"] else "–"
    negml = f"{n(a['neg_ml'])} ({n(a['neg_ml_median'])})" if a["neg_preds"] else "–"
    return [lab, f"{n(a['dice'])} ({n(a['dice_median'])})", n(a["hd95_mean"]), n(a["hd95_median"]), n(a["lcc_hd95_median"], 1),
            f"{a['empty']}/{a['preds']:,}", f"{a['nooverlap']}/{a['preds']:,}", neg, negml, n(a["ape_median"], 1)]


ABS = {(a["arm"], a["grid"]): a for a in S2["absolute"]}


def latex_tabular(header, rows, align=None):
    align = align or "l" + "c" * (len(header) - 1)
    out = ["\\begin{tabular}{" + align + "}", "\\hline", " & ".join(header) + " \\\\", "\\hline"]
    for r in rows:
        out.append(" & ".join(r) + " \\\\")
    out += ["\\hline", "\\end{tabular}"]
    import re
    return re.sub(r"(?<!\\)%", r"\\%", "\n".join(out))


# ------------------------------------------------------------------ main Table 1
def table1():
    hdr = ["Model (seeds)", "Dice, mean (median)", "HD95, mean", "HD95, median", "HD95 after LCC, median", "Empty", "No overlap",
           "Negatives with liver", "Negatives, mean mL (median)", "Volume error, %, median"]
    rows = []
    for lab, key in [("Stage 1: adjacent (13/37/71)", "Adjacent, 1,920 updates (seeds 13/37/71)"), ("Stage 1: nearest ±3 mm (13/37/71)", "Nearest ±3 mm, 1,920 updates (seeds 13/37/71)"),
                     ("Stage 1: linear ±3 mm (13/37/71)", "Linear ±3 mm, 1,920 updates (seeds 13/37/71)"),
                     ("Stage 2: adjacent (20 seeds)", "Adjacent, 7,680 updates (20 seeds)"), ("Stage 2: linear ±3 mm (20 seeds)", "Linear ±3 mm, 7,680 updates (20 seeds)"),
                     ("Centre plane only (6)", "Centre plane only"), ("Equal-weight fusion, adjacent (6)", "Equal-weight fusion, adjacent"), ("Equal-weight fusion, linear (6)", "Equal-weight fusion, linear"),
                     ("Concatenation 2.5D, adjacent (6)", "Concatenation 2.5D, adjacent"), ("Concatenation 2.5D, linear (6)", "Concatenation 2.5D, linear"),
                     ("DynUNet 2D, adjacent (6)", "DynUNet 2D, adjacent"), ("DynUNet 2D, linear (6)", "DynUNet 2D, linear")]:
        rows.append(absrow(ABS[(key, "common")], lab))
    # archived pretrained context rows (from the Stage 1 archive)
    for a in S1["absolute"]:
        if a["arm"] in ("Swin UNETR", "TotalSegmentator fast"):
            hd = n(a["hd95_mean"]) + ("\\textsuperscript{b}" if a["finite"] < a["preds"] else "")
            rows.append([a["arm"] + " (pretrained)", f"{n(a['dice'])} ({n(a['dice_median'])})", hd, n(a["hd95_median"]), "–", f"{a['empty']}/{a['preds']}",
                         f"{a['zero_overlap']}/{a['preds']}", f"{a['neg_any']}/{a['neg_preds']}", f"{n(a['neg_ml'])} ({n(a['neg_ml_median'])})", n(a["ape_median"], 1)])
    return latex_tabular(hdr, rows)


# ------------------------------------------------------------------ main Table 2
def table2():
    s1 = {e["label"]: e for e in S1["estimands"]}
    o = s1["HD95 original (70)"]; od = s1["Dice original (70)"]; P = S2["primary"]
    c1 = {c["label"]: c for c in S2["contrasts"]}["Gated, 1,920 updates, 3 seeds (original primary)"]
    e2 = {e["label"][:4]: e for e in P["equivalence"]}
    seeds1 = list(o["seed_means"].values())
    rows = [["Scans in HD95 panel × matched seed pairs", f"{o['scans']} × {o['seeds']}", f"{P['hd95']['scans']} × {P['hd95']['seeds']}"],
            ["Mean HD95 change, mm", n(o["mean"], sign=True), n(P["hd95"]["mean"], sign=True)],
            ["  Crossed bootstrap 95% interval\\textsuperscript{a}", ci(o["crossed"]), ci(P["hd95"]["crossed"])],
            ["  Satterthwaite 95% interval (df)", f"{ci(o['satterthwaite'])} ({o['satt_df']:.1f})", f"{ci(P['hd95']['satterthwaite'])} ({P['hd95']['satt_df']:.1f})"],
            ["  Seed-level t 95% interval", ci(o["seed_only_t"]), ci(P["hd95"]["seed_t"])],
            ["  Scan-only 95% interval, conditional", ci(o["scan_only"]), ci(P["hd95"]["scan_only"])],
            ["  Range of seed-specific changes", f"{n(min(seeds1), sign=True)} to {n(max(seeds1), sign=True)}", f"{n(min(P['hd95']['seed_means'].values()), sign=True)} to {n(max(P['hd95']['seed_means'].values()), sign=True)}"],
            ["HD95 change with empty-prediction penalty, all 70 scans, mm", f"{n(s1['Penalised HD95 original (70)']['mean'], sign=True)} ({ci(s1['Penalised HD95 original (70)']['crossed'])})", f"{n(P['pen_hd']['mean'], sign=True)} ({ci(P['pen_hd']['crossed'])})"],
            ["Dice change, pp, 70 scans", f"{n(od['mean'], sign=True)} ({ci(od['crossed'])})", f"{n(P['dice']['mean'], sign=True)} ({ci(P['dice']['crossed'])})"],
            ["NSD 2-mm change, pp", f"{n(c1['nsd2']['mean'], sign=True)} ({ci(c1['nsd2']['crossed'])})", f"{n(P['nsd2']['mean'], sign=True)} ({ci(P['nsd2']['crossed'])})"],
            ["Volume-error change, pp of reference volume, 65 scans ≥500 mL", f"{n(EQ1['vol_mean'], sign=True)} ({ci(EQ1['vol95'])})", f"{n(P['ape500']['mean'], sign=True)} ({ci(P['ape500']['crossed'])})"],
            ["Equivalence, Dice (margin ±1 pp): 90% interval", f"{ci(EQ1['dice90'])}; not shown", f"{ci(e2['Dice']['crossed90'])}; shown"],
            ["Equivalence, volume error (margin ±2 pp): 90% interval", f"{ci(EQ1['vol90'])}; shown", f"{ci(e2['Volu']['crossed90'])}; shown"]]
    return latex_tabular(["Estimand or interval", "Stage 1: 1,920 updates, seeds 13/37/71", "Stage 2: 7,680 updates, 20 seeds"], rows, "lcc")


# ------------------------------------------------------------------ supplementary tables (pdflatex)
def tex_table(caption, header, rows, colspec, note=None, size="\\small", sep=None):
    out = ["\\begin{table}[H]", f"\\caption{{{caption}}}", "\\centering" + size + (f"\\setlength{{\\tabcolsep}}{{{sep}}}" if sep else ""), f"\\begin{{tabular}}{{{colspec}}}", "\\toprule",
           " & ".join(header) + " \\\\", "\\midrule"]
    for r in rows:
        out.append(r if isinstance(r, str) else " & ".join(r) + " \\\\")
    out += ["\\bottomrule", "\\end{tabular}"]
    if note: out += ["", "\\vspace{3pt}", f"\\begin{{minipage}}{{0.95\\textwidth}}\\footnotesize {note}\\end{{minipage}}"]
    out.append("\\end{table}")
    return "\n".join(out).replace("−", "$-$").replace("±", "$\\pm$").replace("≥", "$\\geq$").replace("×", "$\\times$")


def s_stage1_estimands():
    s1 = {e["label"]: e for e in S1["estimands"]}
    rows = [["Scans in HD95 panel"] + [str(s1[k]["scans"]) for k in ["HD95 original (70)", "HD95 fresh (67)", "HD95 six seeds (67)"]],
            ["Mean HD95 change, mm"] + [n(s1[k]["mean"], sign=True) for k in ["HD95 original (70)", "HD95 fresh (67)", "HD95 six seeds (67)"]]]
    for lab, key, df in [("Crossed bootstrap", "crossed", False), ("Satterthwaite (df)", "satterthwaite", True), ("Seed-only t", "seed_only_t", False), ("Scan-only, conditional", "scan_only", False)]:
        rows.append([lab] + [ci(s1[k][key]) + (f" ({s1[k]['satt_df']:.1f})" if df else "") for k in ["HD95 original (70)", "HD95 fresh (67)", "HD95 six seeds (67)"]])
    rows.append(["Penalised HD95 change, 70 scans, mm"] + [f"{n(s1[k]['mean'], sign=True)} ({ci(s1[k]['crossed'])})" for k in ["Penalised HD95 original (70)", "Penalised HD95 fresh (70)", "Penalised HD95 six seeds (70)"]])
    rows.append(["Dice change, pp"] + [f"{n(s1[k]['mean'], sign=True)} ({ci(s1[k]['crossed'])})" for k in ["Dice original (70)", "Dice fresh (70)", "Dice six seeds (70)"]])
    rows.append(["Leave-one-seed-out means, mm", f"{n(min(s1['HD95 original (70)']['loso'].values()), sign=True)} to {n(max(s1['HD95 original (70)']['loso'].values()), sign=True)}", "–", "–"])
    return tex_table("Stage 1: linear $\\pm$3-mm minus adjacent sampling under alternative estimands (Basel, 1,920 updates).",
                     ["Estimand or interval", "Seeds 13/37/71", "Seeds 101/149/211", "All six"], rows, "@{}lccc@{}",
                     "Intervals are 95\\%. The crossed bootstrap was prespecified for the first column only. Excluded from the 67-scan panels: s0951 (adjacent, seed 211), s1096 (linear, seed 149) and s1428 (linear, seed 211), each an empty prediction.")


def s_budget():
    b = {(r["budget"], r["arm"]): r for r in S2["budget"]}; rows = []
    for u in [1920, 3840, 5760, 7680]:
        rows.append([f"{u:,}", n(b[(u, 'index')]["dice"]), n(b[(u, 'linear')]["dice"]), n(S2["budget_pooled"][str(u)]), n(b[(u, 'index')]["hd95"], 1), n(b[(u, 'linear')]["hd95"], 1)])
    tail = S2["traj7680_tail"]
    note = ("Seventeen unit-verified LiTS internal-tuning CTs, seeds 13, 37 and 71; each budget is a complete cosine schedule. Prespecified rule: the smallest budget whose pooled mean Dice is within 0.2 percentage points of the best budget; selected B = 7,680. "
            f"Within the 7,680-update schedules, checkpoint Dice was {n(tail['6400'])}\\% at 6,400 updates and {n(tail['7680'])}\\% at 7,680 updates. No external data entered this selection.")
    return tex_table("Stage 2 training-budget selection on internal-tuning data.", ["Updates", "Dice, adjacent", "Dice, linear", "Dice, pooled", "HD95, adjacent (mm)", "HD95, linear (mm)"],
                     rows, "@{}lccccc@{}", note)


def s_absfull():
    rows = []
    for a in S2["absolute"]:
        if a["grid"] != "common": continue
        rows.append([a["arm"].replace("±", "$\\pm$"), f"{n(a['dice'])} ({n(a['dice_median'])})", n(a["hd95_mean"], 1), n(a["hd95_median"], 1), n(a["nsd2"], 1), f"{a['empty']}/{a['nooverlap']}",
                     f"{a['neg_any']}/{a['neg_preds']}", n(a["ape500_median"], 1), n(a["lcc_hd95_median"], 1), f"{a['lcc_total_loss']}", n(a["components_median"], 1)])
    rows.append("\\midrule\\multicolumn{11}{@{}l}{\\textit{Release grid}} \\\\")
    for a in S2["absolute"]:
        if a["grid"] != "release": continue
        rows.append([a["arm"].replace("±", "$\\pm$"), f"{n(a['dice'])} ({n(a['dice_median'])})", n(a["hd95_mean"], 1), n(a["hd95_median"], 1), n(a["nsd2"], 1), f"{a['empty']}/{a['nooverlap']}",
                     f"{a['neg_any']}/{a['neg_preds']}", n(a["ape500_median"], 1), n(a["lcc_hd95_median"], 1), f"{a['lcc_total_loss']}", n(a["components_median"], 1)])
    return tex_table("Absolute performance of every local model on Basel (common grid, then release grid).",
                     ["Model", "Dice (median)", "HD95 mean", "HD95 median", "NSD2", "Empty/no overlap", "Negatives with liver", "Vol. err. $\\geq$500 mL, \\%", "LCC HD95 median", "LCC total loss", "Components"],
                     rows, "@{}lcccccccccc@{}", "Dice and NSD in \\%, distances in mm. Stage 2 controls use the first six prespecified seeds at 7,680 updates; Stage 1 rows use 1,920 updates. LCC, largest six-connected component; total loss, predictions whose overlap was entirely removed by LCC retention. Release-grid scores upsample foreground probabilities bilinearly in-plane before the argmax.",
                     size="\\tiny\\renewcommand{\\arraystretch}{1.05}", sep="3.5pt")


def s_var2():
    rows = []
    for c in S2["components"]:
        u = c["untruncated"]; q = c["param_ci"]
        rows.append([c["label"], f"{n(u[0], 1)} ({ci(q[0], 1)})", f"{n(u[1], 1)} ({ci(q[1], 1)})", f"{n(u[2], 1)} ({ci(q[2], 1)})", f"{c['reliability']:.2f} ({c['reliability_ci'][0]:.2f}–{c['reliability_ci'][1]:.2f})"])
    t1 = tex_table("Stage 2 variance components of the linear $\\pm$3-mm minus adjacent contrast (Basel, 20 seeds).", ["Outcome", "Scan", "Seed", "Residual", "Reliability"], rows, "@{}lcccc@{}",
                   f"Untruncated method-of-moments estimates (mm$^2$ for HD95, pp$^2$ for Dice) with parametric-bootstrap 95\\% intervals. Split-half rank agreement of scan-level contrasts (seeds 1–10 versus 11–20): HD95 $\\rho$ = {S2['splithalf']['hd95']['spearman']:.2f} ({S2['splithalf']['hd95']['ci'][0]:.2f} to {S2['splithalf']['hd95']['ci'][1]:.2f}; {S2['splithalf']['hd95']['n']} scans), Dice $\\rho$ = {S2['splithalf']['dice']['spearman']:.2f} ({S2['splithalf']['dice']['ci'][0]:.2f} to {S2['splithalf']['dice']['ci'][1]:.2f}).", size="\\footnotesize", sep="4pt")
    rows = [[str(r["k"]), str(r["scans"]), n(r["mean"], sign=True), ci(r["crossed"]), ci(r["satt"]), ci(r["seed_t"])] for r in S2["running"]]
    t2 = tex_table("Stage 2 HD95 contrast using the first k prespecified seeds.", ["Seeds (k)", "Scans", "Mean, mm", "Crossed bootstrap", "Satterthwaite", "Seed-level t"], rows, "@{}cccccc@{}",
                   "Seeds in prespecified order 13, 37, 71, 101, 149, 211, 307, 401, 503, 601, 701, 809, 907, 1009, 1103, 1201, 1301, 1409, 1511, 1601. Intervals are 95\\%.")
    return t1, t2


def s_ctrl():
    rows = []
    for c in S2["controls"]:
        h, d = c["hd"], c["dice"]
        if "crossed" in h:
            rows.append([c["label"].replace("±", "$\\pm$"), f"{n(h['mean'], sign=True)} ({ci(h['crossed'])})", f"{n(d['mean'], sign=True)} ({ci(d['crossed'])})", str(h["scans"])])
        else:
            rows.append([c["label"], f"{n(h['mean'], sign=True)} (max |change| {n(h['maxabs'])})", f"{n(d['mean'], 3, sign=True)} (max {n(d['maxabs'])})", "70"])
    return tex_table("Controls and design effects on Basel (paired differences, 95\\% crossed bootstrap intervals).", ["Comparison", "HD95, mm", "Dice, pp", "HD95 scans"], rows, "@{}lccc@{}",
                     "Architecture, mixing and augmentation controls: first six prespecified seeds at 7,680 updates, compared with the matched gated model. Budget effect: same six seeds, 7,680 minus 1,920 updates. Resolution effect: 256 minus 128 grid at 7,680 updates (budget selected at 128). Fixed-gate rows: inference-only rescoring of the archived 1,920-update models with all gate weights set to 1/3.",
                     size="\\footnotesize")


def s_cohorts():
    rows = []
    for c in S2["cohorts_abs"]:
        g = c.get("grid", "common")
        name = {"amos": "AMOS", "chaos": "CHAOS", "word": "WORD"}[c["site"]]
        arm = {"index": "adjacent", "linear": "linear", "concat_index": "concat., adjacent", "concat_linear": "concat., linear", "bb2_index": "DynUNet, adjacent", "bb2_linear": "DynUNet, linear", "centre_only": "centre only"}[c["arm"]]
        rows.append([f"{name}, {arm}" + (" (release)" if g == "release" else ""), str(c["preds"]), f"{n(c['dice'])} ({n(c['dice_median'])})", n(c["hd95_mean"], 1), n(c["hd95_median"], 1), str(c["nooverlap"]), n(c["ape500_median"], 1)])
    t1 = tex_table("Absolute performance in the secondary cohorts at 7,680 updates.", ["Cohort, model", "Predictions", "Dice (median)", "HD95 mean", "HD95 median", "No overlap", "Vol. err. $\\geq$500 mL, \\%"], rows, "@{}lcccccc@{}",
                   "Main pair: 20 seeds; controls: six seeds. No empty predictions occurred in these cohorts.", size="\\scriptsize", sep="4pt")
    C = {c["label"]: c for c in S2["contrasts"]}; ss = S2["spacing_strata"]; me = S2["mechanism"]
    rows = []
    for lab in ["AMOS, 7,680 updates, 20 seeds", "CHAOS, 7,680 updates, 20 seeds", "WORD, 7,680 updates, 20 seeds", "WORD, release grid, 20 seeds", "WORD, concatenation 2.5D", "WORD, DynUNet 2D"]:
        c = C[lab]; rows.append([lab, f"{c['hd']['scans']} × {c['hd']['seeds']}", f"{n(c['hd']['mean'], sign=True)} ({ci(c['hd']['crossed'])})", f"{n(c['dice']['mean'], sign=True)} ({ci(c['dice']['crossed'])})"])
    rows.append("\\midrule\\multicolumn{4}{@{}l}{\\textit{Post hoc: spacing strata (AMOS, CHAOS and WORD pooled unless named; 20 seeds)}} \\\\")
    for k, lab in [("pooled_all", "All 68 secondary-cohort scans"), ("pooled_exact", "Exact-plane scans (identical inputs)"), ("pooled_between", "Between-plane scans"), ("word_3.0", "WORD, 3.0 mm (identical inputs)"), ("word_2.5", "WORD, 2.5 mm"), ("amos_5.0", "AMOS, 5.0 mm")]:
        e = ss[k]; rows.append([lab, f"{e['scans']} × 20", f"{n(e['hd'], sign=True)} ({ci(e['hd_ci'])})", f"{n(e['dice'], sign=True)} ({ci(e['dice_ci'])})"])
    t2 = tex_table("Secondary-cohort contrasts (linear $\\pm$3 mm minus adjacent) and post hoc spacing strata.", ["Cohort or stratum", "Scans × seeds", "HD95, mm", "Dice, pp"], rows, "@{}lccc@{}",
                   "Exact-plane: the 3-mm offset is an integer number of distributed planes (WORD 3.0 mm, CHAOS 1.0 and 1.5 mm), so nearest and linear inputs equal planes at $\\pm$3 mm and, at 3.0 mm, equal the adjacent planes; any difference then comes from the fitted weights.", size="\\footnotesize")
    rows = []
    for site, nm in [("basel", "Basel"), ("amos", "AMOS"), ("chaos", "CHAOS"), ("ext", "WORD")]:
        m = me[site]; rows.append([nm, f"{n(m['fp_ml']['mean'], sign=True)} ({ci(m['fp_ml']['ci'])})", f"{n(m['components']['mean'], sign=True)} ({ci(m['components']['ci'])})", f"{n(m['lcc_hd95_mm']['mean'], sign=True)} ({ci(m['lcc_hd95_mm']['ci'])})"])
    t3 = tex_table("Post hoc mechanism: false-positive volume, component count and HD95 after largest-component retention (linear $\\pm$3 mm minus adjacent, 20 seeds).",
                   ["Cohort", "False-positive volume, mL", "Components", "HD95 after LCC, mm"], rows, "@{}lccc@{}", "False-positive volume = (predicted − true-positive voxels) × voxel volume on the common grid.", size="\\footnotesize")
    return t1, t2, t3


def s_sub():
    rows = []
    names = {"gender": "Sex", "age_group": "Age, years", "manufacturer": "Manufacturer", "institute": "Institution code", "pathology_any": "Pathology label"}
    for s in S2["subgroups"]:
        rows.append([f"{names[s['var']]}: {s['level']}", str(s["scans"]), f"{n(s['hd'], sign=True)} ({ci(s['hd_ci'])})" if s["hd"] is not None else "–", f"{n(s['dice'], sign=True)} ({ci(s['dice_ci'])})"])
    return tex_table("Exploratory subgroups of the confirmatory contrast (Basel, 20 seeds, linear $\\pm$3 mm minus adjacent).", ["Subgroup", "Scans", "HD95, mm", "Dice, pp"], rows, "@{}lccc@{}",
                     "Release metadata (TotalSegmentator v2.0.1 meta.csv). Levels with fewer than five positive scans are not shown. Intervals are nominal 95\\% crossed bootstrap intervals without multiplicity adjustment.", size="\\footnotesize")


def s_checks():
    mm, sw, g, cal = S2["meshmetrics"], S2["swin_replay"], S2["gate"], {c["arm"]: c for c in S2["calibration"]}
    rows = [["MeshMetrics 1.4.1 vs archived HD95 (Stage 1, 801 predictions)", f"{mm['defined']} defined pairs; median |difference| {n(mm['median_abs'])} mm; 95th percentile {n(mm['p95_abs'], 1)} mm; Spearman {mm['spearman']:.2f}; single-component predictions ({mm['single_component_n']}) within {n(mm['single_component_max'])} mm; |difference| vs island contribution, Spearman {mm['spearman_d_vs_island_gap']:.2f}"],
            ["MeshMetrics vs archived NSD", f"median difference {n(mm['nsd2_median_diff'])} pp (2 mm) and {n(mm['nsd3_median_diff'])} pp (3 mm)"],
            ["Official Swin UNETR reader replay (10 Basel scans, two grids)", f"max |Dice difference| {mm and n(sw['max_abs_dice_pp'], 4)} pp; max |HD95 difference| {n(sw['max_abs_hd_mm'])} mm"],
            ["Learned gate weights (Stage 1 models, 1,905 scan–model pairs)", f"mean centre weight {g['centre_mean']:.4f}; plane-level 5th–95th percentiles within {g['flank_p05_min']:.3f}–{g['flank_p95_max']:.3f}"],
            ["Calibration error (15 bins, Stage 1, Basel positives)", f"adjacent {cal['index']['mean']:.4f}; linear {cal['linear']['mean']:.4f} (mean expected calibration error)"]]
    return tex_table("Metric, comparator, gate and calibration checks.", ["Check", "Result"], rows, "@{}p{6.2cm}p{9.6cm}@{}", None, size="\\footnotesize")


if __name__ == "__main__":
    print(table1()[:400]); print(table2()[:600])


def s_review():
    rc = S2["review_counts"]; rows = []
    cov = rc["coverage"]; mk = rc["mask"]; ph = rc["phase"]; af = rc["absent_field"]
    rows.append(["Liver coverage", f"full {cov['full']}; partial {cov['partial']}; uncertain {cov['uncertain']}; absent {cov['absent']} (head or neck {af['head/neck']}, pelvis or lower limb {af['pelvis/lower limb']})"])
    rows.append(["Released reference mask", f"consistent with visible liver {mk['consistent']}; possible excess label {mk['possible excess']}; indeterminate {mk['indeterminate']}; not applicable (empty) {mk['not applicable']}"])
    rows.append(["Visual contrast phase", f"venous-appearing {ph['venous-appearing']}; arterial-appearing {ph['arterial-appearing']}; indeterminate {ph['indeterminate']}"])
    t1 = tex_table("Exploratory AI image review of the 89 Basel series: counts.", ["Item", "Counts (series)"], [[a, "\\parbox[t]{11cm}{" + b + "}"] for a, b in rows], "@{}ll@{}", None, size="\\footnotesize")
    rows = []
    for a in S2["review_strata"]:
        rows.append([a["label"], f"{a['scans']} ({a['hd_scans']})", f"{n(a['hd'], sign=True)} ({ci(a['hd_ci'])})", f"{n(a['dice'], sign=True)} ({ci(a['dice_ci'])})"])
    t2 = tex_table("x", ["Review stratum", "Scans (HD95 scans)", "HD95, mm", "Dice, pp"], rows, "@{}lccc@{}", size="\\footnotesize")
    names = {"full": "Full coverage", "partial/uncertain": "Partial or uncertain coverage", "possible excess": "Possible excess label", "consistent": "Consistent with visible liver"}
    rows = [[names[a["group"]], str(a["scans"]), str(a["preds"]), f"{n(a['dice'])} ({n(a['dice_median'])})", n(a["hd95_median"], 1), n(a["lcc_hd95_median"], 1), f"{a['empty']}/{a['nooverlap']}"] for a in S2["review_abs"]]
    t3 = tex_table("x", ["Group", "Scans", "Predictions", "Dice (median)", "HD95 median", "LCC HD95 median", "Empty/no overlap"], rows, "@{}lcccccc@{}", size="\\footnotesize", sep="4pt")
    fields = {"head/neck": "Head or neck", "pelvis/lower limb": "Pelvis or lower limb"}
    rows = [[fields[a["field"]], str(a["scans"]), f"{a['with_liver']}/{a['preds']}", n(a["mean_ml"]), n(a["median_ml"])] for a in S2["review_negatives"]]
    t4 = tex_table("x", ["Field of view", "Scans", "Predictions with liver", "Mean volume, mL", "Median volume, mL"], rows, "@{}lcccc@{}", size="\\footnotesize")
    return t1, t2, t3, t4
