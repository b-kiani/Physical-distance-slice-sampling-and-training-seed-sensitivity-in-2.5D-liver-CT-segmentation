# Physical-distance slice sampling and training-seed sensitivity in 2.5D liver CT segmentation

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24644452.svg)](https://doi.org/10.5281/zenodo.24644452)

Code, protocols, model digests and per-prediction measurements for the article

> Kiani Kalejahi B, Rajabi MJ. *Physical-distance slice sampling and training-seed sensitivity in 2.5D liver CT segmentation: a two-stage matched-seed study.* Submitted to BMC Medical Imaging, 2026.

The repository regenerates every number, table and figure of the article from released measurements. No images and no GPU are needed.

## What the study tested

A compact 2.5D liver segmentation network (UniGDNetR, 1,246,148 parameters) received its two flanking axial planes in one of three ways:

- **adjacent**: planes *z* − 1 and *z* + 1;
- **nearest**: the planes nearest to ±3 mm;
- **linear**: planes linearly interpolated at ±3 mm.

Within a training seed, the architecture, the initial weights and every training draw (case, plane, flip) were identical across operators. The operator was the only difference.

| | Stage 1 (archived) | Stage 2 (protocol frozen) |
|---|---|---|
| Models | 23 | 148 new |
| Training | 1,920 updates, 3 seeds (+3 fresh seeds post hoc) | budget 7,680 updates chosen on internal tuning data; 20 matched seeds |
| Controls | — | centre plane only, equal-weight fusion, 3-channel concatenation, DynUNet 2D, 256 × 256, centre mixing, augmentation |
| Test cohorts | TotalSegmentator v2.0.1 test split (Basel, 89 CTs), AMOS (18), CHAOS (20) | the same plus WORD (30) |

**Main results.**

- **Primary contrast (Basel, 20 seeds, linear ±3 mm minus adjacent):**
  - HD95 changed by −2.81 mm (95% crossed scan-and-seed bootstrap interval −15.68 to +9.36).
  - Dice and volume error were equivalent within study-defined margins.
- **AMOS and WORD:** HD95 fell by 20.63 and 11.93 mm. The cause was fewer disconnected false positives; the liver boundary did not change.
- **Seed sensitivity:** seed-specific contrasts ranged from −38.84 to +41.22 mm.

## Repository layout

```
analysis/            analysis and figure scripts (Python)
  inputs/            case-level records of the exploratory AI image review and its panels
outputs/             JSON outputs behind every number in the article
figures/             main and supplementary figures
stage2_bundle/       Stage 2 results bundle, verbatim (verify with stage2_bundle/SHA256SUMS.txt)
  protocols/         dated protocol files and PROTOCOL_HASHES.txt
  receipts/          one training receipt per model (weights, initial-state and draw digests)
  results/           predictions.csv (45,560 per-prediction rows) and all other measurement tables
  code/              training, inference and scoring code as executed
  data/              cohort metadata and manifests; reader/ holds the blinded reader sheet
stage1/
  original_release/  original Stage 1 measurements, audit receipts, prior statistics and replay code
  stability_archive/ Stage 1 fresh-seed and reciprocal-input measurements, evidence and replay code
  review_experiments/ Stage 1 post hoc review experiments (half-spans 1.5 and 5 mm, doubled schedule)
reproduce.sh         regenerates all outputs and figures
```

Model weights of all 23 Stage 1 models are in `Stage1_model_weights.zip` in the Zenodo record, not on GitHub. The 148 Stage 2 models are identified by SHA-256 digests in `stage2_bundle/results/models.csv`.

## Reproducing the analysis

```bash
python -m pip install -r requirements.txt
bash reproduce.sh reproduced
```

`reproduce.sh` runs, in order:

| Script | Produces |
|---|---|
| `analysis/reanalysis.py` | Stage 1 estimands, variance components, strata, largest-component analyses |
| `analysis/coverage_sim.py` | Stage 1 coverage simulation of the interval methods (about an hour on a laptop) |
| `analysis/metric_tests.py` | synthetic tests of the HD95 implementation against pooled, 26-connected and mesh variants |
| `analysis/analysis_stage2.py` | all Stage 2 analyses, including the image-review strata |
| `analysis/figures_stage2.py` | Figures 3–6 and Supplementary Figure S2 |
| `analysis/figures_design.py` | Figures 1–2 and Supplementary Figure S1 |

The random generator seeds are fixed. With the library versions in `requirements.txt`, `reproduced/stage2_results.json` is byte-identical to `outputs/stage2_results.json`. The Stage 1 outputs equal `outputs/stage1_reanalysis.json` and `outputs/metric_unit_tests.json`.

Training and inference are not needed to reproduce the article. They require the source images and a PyTorch environment: the Stage 2 runs used PyTorch 2.11 with ROCm 7.14 on an AMD Radeon RX 9070 under Windows 11. To repeat them:

- See `stage2_bundle/RUN_REPORT.md` and `stage2_bundle/env.txt`.
- The executed code is in `stage2_bundle/code/`.
- The network class `UniGDNetR` is defined in `stage2_bundle/code/archive_reference/methods_revision/CT_replay/native_ct.py`.

## Important caveats

- **Image review.** The image review in `analysis/inputs/ai_review_cases.csv` is an exploratory review performed by an AI model (OpenAI Codex). It was not blinded and was done after the results were known. It is not a radiologist reading. The prespecified blinded reader audit (task R7, sheet in `stage2_bundle/reader/`) has not been performed.
- **Equivalence margins.** They were chosen by the investigators and are statistical, not clinical.
- **Clinical use.** The models are research instruments, not clinical tools.

## Data sources

No patient images are redistributed. The source images are available from their providers under their own terms:

- LiTS (Bilic et al., *Med Image Anal* 2023)
- AMOS (Ji et al., NeurIPS 2022)
- CHAOS v1.03 (Kavur et al., *Med Image Anal* 2021)
- WORD v0.1.0 (Luo et al., *Med Image Anal* 2022)
- TotalSegmentator v2.0.1 (Wasserthal, https://doi.org/10.5281/zenodo.10047292, CC BY 4.0)

CT examples and reference contours in the figures are adapted from the TotalSegmentator dataset v2.0.1 (Jakob Wasserthal, University Hospital Basel, CC BY 4.0).

## Licence

- **Code:** MIT (`LICENSE`).
- **Derived measurements, protocols and figures:** Creative Commons Attribution 4.0 International (`LICENSE-DATA.md`).
- **Source datasets:** keep their own licences.

## Citation

Please cite the article and the archived release (`CITATION.cff`):

> Kiani Kalejahi B, Rajabi MJ. Physical-distance slice sampling and training-seed sensitivity in 2.5D liver CT segmentation: code, protocols and measurements. Zenodo; 2026. https://doi.org/10.5281/zenodo.24644452

## Contact

Behnam Kiani Kalejahi, Department of Computer Science, School of Engineering, Central Asian University, Tashkent, Uzbekistan; Faculty of Data Science and Information Technology, INTI International University, Nilai, Malaysia. b.kiani@centralasian.uz · ORCID [0000-0002-7118-0382](https://orcid.org/0000-0002-7118-0382)
