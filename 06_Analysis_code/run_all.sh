#!/usr/bin/env bash
# Regenerates every table value and figure of the two-stage manuscript from released measurements (no GPU).
# Usage: bash run_all.sh <stage1_archive>/Results <Original_study_release>/Results <Study1_scirep_runs_20261129> <out_dir>
set -euo pipefail
RES="$1"; PREV="$2"; BUNDLE="$3"; OUT="${4:-out}"
mkdir -p "$OUT/stage1" "$OUT/figs"
python -I reanalysis.py --results "$RES" --prev "$PREV" --out "$OUT/stage1"       # Stage 1 estimands, components, strata, LCC
python -I coverage_sim.py "$RES" "$OUT/stage1/coverage.json"                       # Stage 1 coverage simulation
python -I metric_tests.py "$OUT/stage1/metric_tests.json"                          # synthetic HD95 implementation tests
python -I analysis_stage2.py "$BUNDLE" "$OUT/stage2.json" inputs/ai_review_cases.csv   # Stage 2 analyses, incl. post hoc image-review strata
python -I figures_stage2.py "$BUNDLE" "$OUT/stage2.json" "$OUT/figs" "$OUT/stage1/reanalysis.json"   # Figures 3-6 and S2
python -I figures_design.py "$BUNDLE" inputs/review_images "$OUT/figs"             # Figures 1 and 2 and S1 (run last: replaces the draft Figure 1)
echo "Done: $OUT"
