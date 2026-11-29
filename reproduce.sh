#!/usr/bin/env bash
# Regenerates every number, table and figure of the manuscript from the released measurements.
# No images and no GPU are needed. Usage: bash reproduce.sh [output_dir]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
OUT="$(mkdir -p "${1:-$ROOT/reproduced}" && cd "${1:-$ROOT/reproduced}" && pwd)"
mkdir -p "$OUT/stage1" "$OUT/figures"
cd "$ROOT/analysis"
S1R="$ROOT/stage1/stability_archive/Results"; S1O="$ROOT/stage1/original_release/Results"; B="$ROOT/stage2_bundle"
python -I reanalysis.py --results "$S1R" --prev "$S1O" --out "$OUT/stage1"          # Stage 1 estimands, variance components, strata, LCC
python -I coverage_sim.py "$S1R" "$OUT/stage1/coverage.json"                        # Stage 1 coverage simulation (slow: about 1 h on a laptop)
python -I metric_tests.py "$OUT/stage1/metric_tests.json"                           # synthetic HD95 implementation tests
python -I analysis_stage2.py "$B" "$OUT/stage2_results.json" inputs/ai_review_cases.csv   # Stage 2 analyses and image-review strata
python -I figures_stage2.py "$B" "$OUT/stage2_results.json" "$OUT/figures" "$OUT/stage1/reanalysis.json"   # Figures 3-6, S2
python -I figures_design.py "$B" inputs/review_images "$OUT/figures"                # Figures 1, 2, S1 (run last)
echo "Done. Compare $OUT/stage2_results.json with outputs/stage2_results.json"
