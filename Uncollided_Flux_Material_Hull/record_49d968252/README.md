# Record of the runs of the manuscript (OpenSn 49d968252)

Copies of the scripts that produced the data of the manuscript in `data/`. They ran on the
machine of the author, outside this repository: the paths in them are those of that machine, and
some read raw runs that are not stored here. They are kept as the record of how the data were
made. They are not needed to run the cases again: `run_campaign.sh`, `scripts/campaign.py` and
`kobayashi_benchmark/run_kobayashi3_real.sh` do that with any OpenSn.

Build: commit 49d968252 (tag `hull-paper-results` of `github.com/ragusa/opensn`), Intel oneAPI
2026.2.0, Release.

## Timing campaign (2026-12-06 and 2026-12-07)

| Script | Role |
|---|---|
| `run_paper_update_unfold.sh`, `run_paper_update_unfold_resume.sh` | the timing campaign: `idle_timing.py` on the 245 cases of `paper_update_unfold_cases.txt` (resumed with `paper_update_unfold_remaining.txt`) |
| `idle_timing.py` | runs the stored command of a case with the executable of 49d968252; three repetitions, one case at a time, on a machine used by nothing else; appends to `timing.jsonl` |
| `queue_missing_timing.sh`, `queue_sd256_timing.sh` | the 29 cases the 245-case list left out (`paper_update_unfold_missing.txt`: the 27 searches with 256 bins, `paper_update_unfold_missing_sd256.txt`, and `blocks_b3_A` and `blocks_b3_B`, one run each) |
| `build_mirror_runs.py` | writes `runs/<set>/cases.json` and links the files of the runs for `scripts/reduce_campaign.py` |
| `paper_tables_timing.py` | the driver: `build_mirror_runs.py`, `reduce_campaign.py` on kobayashi3, blocks, dogleg, chamber, search, then the tables and figures |
| `run_cube_49d968252.sh` | the cube, 34 cases of `paper_update_cube_cases.txt`, one run each (it has no timing) |
| `queue_counts_after_timing.sh` | the count study (`search_counts/run_search_campaign.py`) |
| `add_polyhedral_errors.py` | the error norms of the polyhedral mesh P added to `data/dogleg_49d968252` (2026-12-10); the routine is checked by `scripts/check_polyhedral_errors.py` |
| `reduce_manuscript_questions.py` | `data/diagnostics_49d968252/` and `data/dogleg_49d968252/agreement.csv` (2026-12-08 and 2026-12-09) |

## Cases added for Section 6 (2026-12-19 and 2026-12-20)

The cases are the sets `followup` and `followup_walk` of `scripts/campaign_cases.py`. Their data
are in `data/section6_followup_49d968252/`.

| Script | Role |
|---|---|
| `section6_timing.py` | runs the cases; three repetitions of the Trace-Hull cases, one run of the Trace-Walk cases |
| `section6_summary.py`, `section6_consolidate.py` | tables of the times |
| `section6_flux_check.py`, `section6_tw_accuracy.py` | flux of each new run against a run of the campaign |
| `section6_balance.py` | balance of the cells before the conservation correction (build with added diagnostics) |
| `section6_random_blocks.py` | error of the flux in the cube of two materials assigned at random |
| `section6_recover.py` | convergence and lineouts of Trace-Hull without the correction, from files of the campaign |
| `section6_package.py` | inventory of the cases |

## Kobayashi problem 3 with the source of the benchmark (`kobayashi/`)

| Script | Role |
|---|---|
| `run_sn_after_timing.sh` | discrete ordinates alone, after the timing campaign |
| `run_sw_T3_large.sh` | Sweep-Walk on the finest mesh with 216 and 512 point sources |
| `run_tu_T3_quadratures.sh` | case ii with Trace-Hull without the correction and the quadratures 4x8, 8x16, 24x96 (`kobayashi_benchmark/run_kobayashi3_real.sh` now makes these runs) |
| `run_volumetric_threshold.sh`, `volumetric_study_*.py`, `volumetric_pointwise.py` | study of the quadrature of the volumetric source with a build that has added switches: `data/volumetric_threshold_49d968252/` |
| `volumetric_box_followup.py` | the two changes of the volumetric source kept for the manuscript, before and after: `data/volumetric_box_followup_2026-12-20/` |
| `run_points_at_commit.sh`, `points_vs_volumetric.py` | 512 point sources against the volumetric source with the same executable (OpenSn 32b531923, tag `hull-paper-volumetric-box` of the same fork): `data/points_vs_volumetric_32b531923/` |
