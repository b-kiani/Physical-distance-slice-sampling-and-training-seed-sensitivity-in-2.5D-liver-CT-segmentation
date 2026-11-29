"""Assemble the Supplementary Information for the two-stage manuscript.
Stage 1 tables are reused verbatim from the traced Stage 1 supplement; Stage 2 tables are generated from stage2.json by tables.py."""
import re, json
from pathlib import Path
import tables as TB

OLD = Path("/home/claude/scirep/src/supplementary.tex").read_text()
blocks = re.findall(r"\\begin\{table\}\[H\].*?\\end\{table\}", OLD, re.S)
assert len(blocks) == 11, len(blocks)
old = dict(zip(["prior", "cohort", "var", "cov", "fact", "strata", "lcc", "lost", "mde", "metric", "prov"], blocks))
preamble = OLD.split("\\begin{document}")[0].replace("\\usepackage[hidelinks]{hyperref}", "\\usepackage{pdflscape}\n\\usepackage[hidelinks]{hyperref}")
S2 = json.load(open("/home/claude/stage2/stage2.json"))

# cohort table: add WORD row
old["cohort"] = old["cohort"].replace("CHAOS, secondary & 20 & 1.00--2.00 & All positive; 8 exact-plane, 12 between-plane at 3 mm \\\\",
    "CHAOS, secondary & 20 & 1.00--2.00 & All positive; 8 exact-plane, 12 between-plane at 3 mm \\\\\nWORD, secondary (Stage 2) & 30 & 2.50--3.00 & All positive; 20 at 3.0 mm (inputs identical for all operators), 10 at 2.5 mm \\\\")
assert "WORD, secondary" in old["cohort"]
old["cohort"] = old["cohort"].replace("reader audit of negatives pending", "reader audit pending")
old["var"] = old["var"].replace("\\caption{Variance components of the linear", "\\caption{Stage 1 variance components of the linear")
old["fact"] = old["fact"].replace("\\caption{Training-by-inference factorial, original seeds", "\\caption{Stage 1 training-by-inference factorial, original seeds")
old["strata"] = old["strata"].replace("\\caption{Exploratory strata and endpoints", "\\caption{Stage 1 exploratory strata and endpoints")
old["lcc"] = old["lcc"].replace("\\caption{Largest-component retention, original seeds", "\\caption{Stage 1 largest-component retention, original seeds")
old["lost"] = old["lost"].replace("\\caption{Predictions in which largest-component retention removed all reference overlap.}", "\\caption{Stage 1 predictions in which largest-component retention removed all reference overlap.}")
old["cov"] = old["cov"].replace("\\caption{Simulated coverage", "\\caption{Stage 1 simulation: coverage")
old["metric"] = old["metric"]
# provenance: extend the note with Stage 2 environment
old["prov"] = old["prov"].replace("\\caption{Model provenance (first 16 hexadecimal characters of SHA-256).}", "\\caption{Stage 1 model provenance (first 16 hexadecimal characters of SHA-256) and software environment.}")
old["prov"] = old["prov"].replace("Statistical reanalysis: Python 3 with NumPy, pandas and SciPy.",
    "Stage 2: PyTorch 2.11.0 with ROCm 7.14.1 (isolated native HIP runtime), Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, NiBabel 5.5.0, MONAI 1.4.0 (DynUNet and comparator), DeepMind surface-distance 0.1, MeshMetrics 1.4.1, SimpleITK 2.5.8; AMD Radeon RX 9070, Windows 11. Weight, initial-state and draw digests of all 148 Stage 2 models are listed in results/models.csv of the Stage 2 bundle. Statistical analysis: Python 3 with NumPy, pandas and SciPy.")
assert "MONAI 1.4.0" in old["prov"]


def merge(caption, parts, note=None):
    body = []
    for sub, tex in parts:
        inner = tex.split("\\centering", 1)[1].rsplit("\\end{table}", 1)[0]
        body.append(f"\\par\\smallskip\\textit{{{sub}}}\\par\\smallskip\n\\centering" + inner)
    out = "\\begin{table}[H]\n\\caption{" + caption + "}\n" + "\n".join(body)
    if note: out += f"\n\\vspace{{3pt}}\n\\begin{{minipage}}{{0.95\\textwidth}}\\footnotesize {note}\\end{{minipage}}"
    return out + "\n\\end{table}"


v1, v2 = TB.s_var2()
c1, c2, c3 = TB.s_cohorts()
var2 = merge("Stage 2 seed variability (Basel, 20 seeds).", [("(a) Variance components and split-half agreement", v1), ("(b) Estimates using the first k prespecified seeds", v2)])
r1, r2, r3, r4 = TB.s_review()
review = merge("Exploratory, non-blinded AI image review of the Basel series (post hoc).", [("(a) Review counts", r1), ("(b) Confirmatory contrast (linear $\\pm$3 mm minus adjacent, 20 seeds) by review stratum; 95\\% crossed bootstrap intervals", r2), ("(c) Absolute performance of the Stage 2 main pair (adjacent and linear, 20 seeds each) by review group", r3), ("(d) Stage 2 main-pair predictions on the 19 liver-absent scans", r4)],
    "The review was performed by OpenAI Codex after the Stage 2 analysis, in two passes (CT only at window 350 HU, level 30 HU; then released reference contours), without displaying model predictions. The reviewer had seen case-level mask counts and some study results; the review is neither blinded nor prespecified and does not replace the pending blinded radiologist audit. Dice and NSD in \\%, distances in mm; no overlap counts nonempty predictions with zero true-positive voxels. Groups in (c) overlap: the four possible-excess masks are full-coverage scans.")
cohorts = merge("Secondary cohorts at 7,680 updates.", [("(a) Absolute performance", c1), ("(b) Linear $\\pm$3 mm minus adjacent contrasts and post hoc spacing strata", c2), ("(c) Post hoc mechanism", c3)])

doc = preamble + r"""\begin{document}

{\Large\bfseries Supplementary Information\par}
\vspace{4pt}
{\large Physical-distance slice sampling and training-seed sensitivity in 2.5D liver CT segmentation\par}
\vspace{4pt}
Behnam Kiani Kalejahi and Mohammad Javad Rajabi\par
\vspace{8pt}

\subsection*{Supplementary Note 1. Scope, stages and archive}
This document contains the additional analyses cited in the article. Stage 1 values were regenerated from the archived case-level measurements by \texttt{reanalysis.py}, \texttt{coverage\_sim.py} and \texttt{metric\_tests.py}. Stage 2 values were computed by \texttt{analysis\_stage2.py} from the measurement tables of the Stage 2 results bundle (\texttt{Study1\_scirep\_runs\_20261129}), whose 765 files verify against their SHA-256 manifest. Before analysis, the 15 archived Stage 1 fits rescored in the Stage 2 pipeline were compared with the archived measurements: all 1,677 matched rows had identical reference, predicted and true-positive voxel counts and HD95 within $10^{-12}$ mm, and every Stage 2 external score post-dated the hashed confirmatory protocol. Reference numbers in square brackets refer to the reference list of the main article.

""" + old["prior"] + "\n\n" + old["cohort"] + r"""

\subsection*{Supplementary Note 2. Stage 1 analyses}
Stage 1 used 1,920 updates. Supplementary Tables S3--S9 give its alternative estimands, variance components, coverage simulation, training-by-inference factorial, exploratory strata and largest-component analyses. All Stage 1 analyses other than the primary contrast and the prespecified secondary comparisons are post hoc.

""" + TB.s_stage1_estimands() + "\n\n" + old["var"] + "\n\n" + old["cov"] + "\n\n" + old["fact"] + "\n\n" + old["strata"] + "\n\n" + old["lcc"] + "\n\n" + old["lost"] + r"""

\subsection*{Supplementary Note 3. Stage 2 budget, absolute performance and seed variability}
The budget was selected on internal-tuning data only (Supplementary Table S10). Supplementary Table S11 lists absolute performance for every local model on both scoring grids, and Supplementary Table S12 the variance components and the estimate as seeds are added.

""" + TB.s_budget() + "\n\n\\begin{landscape}\n" + TB.s_absfull() + "\n\\end{landscape}\n\n" + var2 + r"""

\subsection*{Supplementary Note 4. Controls, secondary cohorts and subgroups}
Controls were trained at the first six prespecified seeds with the Stage 2 budget (Supplementary Table S13). Supplementary Table S14 gives the secondary-cohort results; the spacing strata and the false-positive mechanism were defined after the Stage 2 results were seen. Supplementary Table S15 and Supplementary Fig. S1 report the post hoc AI image review, and subgroups (Supplementary Table S16) are exploratory.

""" + TB.s_ctrl() + "\n\n" + cohorts + "\n\n" + review + "\n\n" + r"""\begin{figure}[H]
\centering
\includegraphics[width=\textwidth]{FigS1_image_review.png}
\caption{Examples from the exploratory AI image review (Basel). Panels 1--4: released references with small labels remote from the liver (axial plane given in brackets). Panels 5--7: limited liver coverage or tiny references that could not be confirmed as liver. Each panel shows the axial CT, the CT with the released reference contour (turquoise), a magnified CT, the magnified contour and the adjacent plane. CT and masks from TotalSegmentator v2.0.1 (CC BY 4.0).}
\end{figure}

""" + TB.s_sub() + r"""

\subsection*{Supplementary Note 5. Metric, comparator and implementation checks}
Supplementary Table S17 summarises the MeshMetrics cross-check, the official Swin UNETR reader replay, the learned gate weights and calibration. The archived HD95 (maximum of the two directed 95th percentiles of nearest boundary-voxel-centre distances, boundary = mask minus 6-connected erosion) was also compared with three variants on synthetic spheres with analytic distances (Supplementary Table S18). With a disconnected island, the maximum-of-directed definition returned 11--14 mm, whereas a pooled 95th percentile returned 0 mm because the island formed less than 5\% of the pooled surface; HD95 values are comparable only within one stated definition.

""" + TB.s_checks() + "\n\n" + old["metric"] + r"""

\subsection*{Supplementary Note 6. Training traces, provenance and exclusions}
Training loss was still declining at 1,920 updates and had flattened by the end of the 7,680-update schedules (Supplementary Fig. S2). Supplementary Table S19 lists the identifiers needed to audit the Stage 1 models and the software environment of both stages.

\begin{figure}[H]
\centering
\includegraphics[width=0.85\textwidth]{FigS2_training_traces.pdf}
\caption{Mean training loss per 80 updates (log scale) for the 15 Stage 1 fits (1,920 updates) and the 40 Stage 2 confirmatory fits (7,680 updates).}
\end{figure}

""" + old["prov"] + r"""

LiTS training exclusions: discordant image--mask frames 0048, 0049, 0051, 0052; no declared spatial unit 0028, 0032--0038, 0040, 0041, 0045--0047. Three internal-tuning cases also lacked units and were not used for budget selection. Predictions were produced and scored on the model grid using the canonical affine scaled by the resize factor; binary argmax labels, not probabilities, were scored; volumes use the absolute determinant of the scaled affine. WORD fingerprints were compared with all registered LiTS, AMOS, CHAOS and Basel series; cross-provider person-level linkage is unavailable.

\end{document}
"""
Path("/home/claude/stage2/build/supplementary.tex").write_text(doc)
print("written; tables:", doc.count("\\begin{table}"))
