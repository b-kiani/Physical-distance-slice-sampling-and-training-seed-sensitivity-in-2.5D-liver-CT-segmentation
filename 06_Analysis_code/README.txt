Analysis code for the two-stage manuscript. All scripts read released measurement tables only.

Stage 1 (archived 1,920-update models)
  reanalysis.py       estimands, variance components, strata, factorial, largest-component analyses
  coverage_sim.py     finite-sample coverage of crossed bootstrap, Satterthwaite and seed-level t intervals
  metric_tests.py     synthetic tests of the archived HD95 against pooled, 26-connected and mesh variants
Stage 2 (Study1_scirep_runs_20261129 bundle)
  analysis_stage2.py  confirmatory contrast (crossed bootstrap identical to the archived algorithm, Satterthwaite,
                      seed-level t, scan-only), equivalence (90% intervals), absolute performance, controls,
                      budget, cohorts, spacing strata, false-positive mechanism, variance components, split-half
                      agreement, gate weights, calibration, MeshMetrics and Swin replay summaries, subgroups and,
                      with the optional third argument, the post hoc image-review strata (Supplementary Table S15)
  figures_stage2.py   Figures 3, 4, 5, 6 and Supplementary Figure S2 (it also draws a draft Figure 1 that
                      figures_design.py replaces)
  figures_design.py   Figure 1 (study design and protocol timeline), Figure 2 (real CT with sampled planes,
                      operators, fusion variants, backbone) and Supplementary Figure S1 (image-review panels)
inputs/
  ai_review_cases.csv case-level output of the exploratory, non-blinded AI image review (OpenAI Codex,
                      29 Nov 2026): visibility, coverage, visual phase, mask judgement, notes
  review_images/      the seven review panels used in Supplementary Figure S1
run_all.sh runs everything. Random generator seeds are fixed; outputs reproduce exactly with the same library versions.
The analysis outputs used in the manuscript are in ../08_Analysis_outputs.
