# Offline reviewer protocol · 1.2.0

Use Python 3.12.16, a new environment and a new output path outside the distribution. Run from the extracted root. For the ARM64 replay use requirements-macos-arm64.txt or requirements-linux-arm64.txt to pin all 15 runtime packages. Use a single BLAS and OpenMP thread on Linux. The shorter requirements.txt pins direct dependencies. Keep assertions enabled.

## Full paper workflow

Prepare the 20 independently obtained files listed in [upstream.sha256](upstream.sha256). The names there are relative to the directory **above** the two input folders. Obtain permission to use each source and cite it separately. See [source and license notes](SOURCES.md). The software performs no downloads. Matching digests establish identity only.

| Location | Required files and provenance |
|---|---|
| inputs | From [ENsiRNA-mod](https://github.com/tanwenchong/ENsiRNA/tree/028824341635903f3c661f5d1cc737de106493d5/ENsiRNA-mod/dataset), test_88.xlsx and all five train_88_i.xlsx and valid_88_i.xlsx files (i = 1…5). |
| inputs | The [parsed siRNAmod workbook](https://raw.githubusercontent.com/GenerativeMolMachines/siRNA/66da359f0852408a26eabdbaf65c40f5ce4aca33/datasets/initial%20datasets/siRNAmod_db_parsed_concs.xlsx) renamed sirnamod_siRNAmod_db_parsed_concs.xlsx. |
| inputs | [cmsirnadb_full_raw.tsv](https://raw.githubusercontent.com/BrandonWalk/sirna-data-grabber/98e3403d33be2dbd27e9303af36978b91c721731/data/raw/cmsirnadb_full_raw.tsv). Pinned Git blob fd28ba1376a11fd27fae878dd0c42e100abfd2ad and confirm SHA-256. |
| inputs | [MEG-mod dataset.xlsx](https://raw.githubusercontent.com/YuantingChen111/MEG-mod/c335a4c69d56ef73754677da8bfe627c8112b350/data_split/dataset.xlsx) renamed meg.xlsx, [GMM CSV](https://media.githubusercontent.com/media/GenerativeMolMachines/siRNA/66da359f0852408a26eabdbaf65c40f5ce4aca33/datasets/final_datasets/final_data_before_getting_descriptors.csv) with its original name, and the original [FENNEC gzip](https://zenodo.org/api/records/21824464/files/train_data_v1.3.1.6_publication_set_public.csv.gz/content). |
| inputs | [siRBench-data.zip](https://zenodo.org/api/records/23457018/files/siRBench-data.zip/content) and Supplemental Tables.xlsx from the [Davis supplement](https://pmc-oa-opendata.s3.amazonaws.com/PMC12205987.1/gkaf479_supplemental_files.zip). Extract the workbook without resaving. |
| pg-inputs | Both pinned ProteinGym files from SOURCES.md under the short names external.csv and official.csv. |

```sh
python -m pip install -r requirements-linux-arm64.txt  # or the macOS lock
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B test_portability.py
python -B paper.py --inputs ../inputs --pg ../pg-inputs --out ../private/run
```

For two-stage verification, first run `python -B fit.py ../inputs ../private/run/fit` with just the 13 cohort files (EN, siRNAmod and CM). Then use the paper command above with the additional flag `--from-fit` and all 20 inputs. Reuse only your own completed fit. For repeated analysis copy the pristine fit folder to a fresh run directory. Never publish the private run directory, including its copied inputs, local database, derived cells, logs and individual weight vectors.

## Evidence chain

1. fit.py checks file digests. study/rebuild.py constructs a new local SQLite projection from 4,894 metadata rows and 43,153 CM records. The local digest is checked before and after evaluation. The historical SQLite database is unnecessary. Study metadata document four patent-clause matches establishing two incorporation links. This is a frozen grouping decision.
2. study/evaluate_v9.py retains 3,272 linked EN observations, 1,300 after excluding the largest source, and 32,315 CM observations. It checks ID and protected-group separation at the outer folds, refits six estimators and writes private fold_ledger.jsonl. Each entry contains ordered index and prediction digests, selected parameters, sample sizes, intersections and absolute-error sums. Entries cover 202 fold evaluations including controls. An index digest is local to its cohort and ordering.
3. bridge.py checks all primary and control errors, preserves pair membership across splits and independently sums prediction credits for 30 model-by-split comparisons. Half-credit applies to prediction ties within 1e-12. The eligible pair totals are 245,615, 8,394 and 7,948. The fitted layers must match the public reference exactly, even in diagnostic mode.
4. The study scripts generate 32 analysis CSVs. study/expected.sha256 covers 16 fitted/provenance CSVs, a bootstrap JSON and those 32 tables. Fold logs and database metadata are checked separately. Four freshly generated inputs replace their fixed counterparts before the ranking analysis. EN coverage graphs are reconstructed from the workbooks. The final 21 CSVs are checked against expected.sha256.
5. Run python -B check_replay.py ../private/run after completion. Inspect verification.json, fit/credit_check.csv, panels/ and figures/. Use --strict to require the reference table bytes. The default is portable verification. --numeric is its alias.

## Numerical protocol for 1.2.0

The sampled squared distances used for the RBF bandwidth now come from direct coordinate differences (SciPy pdist). Diagonals and exact duplicates contribute no positive distances. Each distinct pair of row indices occurs once, with the same median as duplicating every positive value. There is no small-distance cutoff. This avoids platform-dependent cancellation in the old norm expansion, which changed EN model selection. Full kernel evaluation retains the Gram formula. Cosines are computed in binary64 and rounded to nine decimals, then sorted by descending value and ascending training position, including all candidates tied at the boundary. Learned outer predictions are rounded to six decimals before scoring. Training means and inner loss calculations retain their original precision. These revised conventions can change tied ranks and reported effects. Do not mix releases.

Input SHA-256 checks, ordered fold allocations and tuning choices, pair membership and half-credit layers must match exactly. When bytes differ, portable.json checks the ordered fields of private tables using SHA-256 after formatting finite floating-point fields to six decimal places in private study results and eight for ranking tables (zero has a single representation). This is a fixed grid, so even a small change across a bin edge can fail. Nonunique LP weight vectors and their extrema are excluded from this digest. Generated witnesses are tested in v10/code/verify.py and v10_bounded/bounded.py, including feasibility and bounded winner dual certificates. Private ProteinGym rows contribute to signatures without redistribution. Public panel and continuous bridge comparisons use atol 1e-8 and rtol 1e-9. Output hashes in verification.json detect changes after generation. The fixed-score mode without PG checks the corresponding public subset. The regression test also rejects a half-credit edit.

## Figure and supplement map

| Evidence | Files under the private run directory |
|---|---|
| Fig. 1 | panels/split_overlap.csv and panels/archive_counts.csv, fit/data/overlap.csv. Training only gives 330, 331, 331, 331 and 331 of 332 linked records. All five combined development sets give 331. There are 352 test IDs. MEG, GMM and FENNEC linkage counts are recomputed. The final three recurrence bars use historical counts 6, 2 and 1 out of 210. Their original QC eligibility and patent review are outside the automated run. |
| Fig. 2 and S1–S5 | fit/data/*metrics.csv, *by_group.csv, bootstrap_and_within_group.json, size_controls.csv and fit/results/size.csv. Panel D uses source or disclosure holdout minus matched ID MAE. Five matched allocations per EN cohort and three for CM give 39 dependent contrasts across three models. Group and record averages differ. |
| Fig. 3 and S6–S11 | fit/data/components.csv, moves.csv, fit/results/strata.csv, thresholds.csv, paired_runs.csv and sign_repeats.csv. The same-fold intervention includes five matched refits. For S7 and S10 use panels/duplex_bootstrap.csv. For S13 use panels/upper_bootstrap.csv. Each uses 10,000 draws. |
| Fig. 4 and S12–S14 | audit/v10/results and audit/v10_bounded/results. Display EN as Ridge minus KRR and CM as kNN minus KRR. In local.csv both raw differences are KRR minus challenger, so negate and exchange both endpoints. draw.py tests the plotted coordinates. |
| Fig. S1 | sirbench/paired.csv includes test and HeLa rows. Use only the 180 hela.csv rows grouped by model and protocol. |
| Fig. S2 | davis/comparison.tsv, decomposition.csv, omit_one.csv and missing.csv. Two arms at identical original target sites yield 186 pairs, 177 complete. Baseline votes exclude the held target. |

The resampling uses fixed scores. The reported rank sets describe feasibility under shared weights, not probabilities. The model fits belong to retrospective evaluation of the two frozen cohorts. No prospective effectiveness claim is implied.

## Rounding sensitivity

precision.py computes a conditional envelope for counts of reversible pairs. Suppose each assay score is rounded to the nearest 0.001. Nonnegative normalized weights preserve the per-model error bound 0.0005. A gap therefore changes by at most 0.001, including after maximization or minimization over a fixed feasible set. Counts with bidirectional margin above 0.006 give a conservative lower bound for the 0.005 rule. Margins at least 0.004 give an upper bound, with a numerical guard at each endpoint. See precision.csv. These are bounds, not confidence intervals or proof that either extreme is jointly attainable. This supplemental check was designed after inspecting the results.

## Independent verification after a completed run

Run `python -B check_replay.py ../private/run`. This reads the files afresh, checks package, bridge, source-derived and output digests, and rebuilds all 39 Fig. 2D differences from fold error sums and test sizes, independently of the evaluation summaries. The distributions omit the private ledger. It is created locally by the optional fit. The readback does not rerun optimization.
