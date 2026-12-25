# Source register and file boundaries

Checked 2026-12-17. This register distinguishes project notices, article terms and particular datasets. Distributed data consist of study summaries and provenance metadata. The local options read files that the user must have permission to process. No source license is inferred from free access or from an anonymized filename. The source files and their licenses are not part of the author's license grant.

## ProteinGym

Notin et al., [ProteinGym, NeurIPS 2023](https://proteingym.org/). The [repository at 144fe22b](https://github.com/OATML-Markslab/ProteinGym/tree/144fe22b07dfaeec2b366f2346203a9838a55b4c/benchmarks/DMS_zero_shot/substitutions/Spearman) carries an [MIT notice](https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/144fe22b07dfaeec2b366f2346203a9838a55b4c/LICENSE), copyright 2023 OATML-Markslab, Pascal Notin, Aaron Kollasch, Daniel Ritter, Lood van Niekerk. No separate assurance for rights in all contributed measurements was established. Neither the original source code nor its input and official score matrices are bundled.

For optional local recomputation put both fixed CSVs in one private directory outside the repository. Acceptable names are the original names below or the short aliases in v10/raw.sha256.

- [DMS_substitutions_Spearman_DMS_level.csv](https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/144fe22b07dfaeec2b366f2346203a9838a55b4c/benchmarks/DMS_zero_shot/substitutions/Spearman/DMS_substitutions_Spearman_DMS_level.csv) (external.csv)
- [Summary_performance_DMS_substitutions_Spearman.csv](https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/144fe22b07dfaeec2b366f2346203a9838a55b4c/benchmarks/DMS_zero_shot/substitutions/Spearman/Summary_performance_DMS_substitutions_Spearman.csv) (official.csv)

The program locally derives 96 complete model columns across 217 assays, checks the derived hashes and compares the recomputed type-balanced means with the published three-decimal values. Detailed model scores, cell assignments and model-specific weight vectors for this benchmark are not part of the public payload.

## ENsiRNA-mod and siRNAmod

Tan et al., [ENsiRNA](https://doi.org/10.1016/j.jmb.2025.169131). The [project README](https://github.com/tanwenchong/ENsiRNA/blob/028824341635903f3c661f5d1cc737de106493d5/README.md) states Apache 2.0. The [dataset directory](https://github.com/tanwenchong/ENsiRNA/tree/028824341635903f3c661f5d1cc737de106493d5/ENsiRNA-mod/dataset) has no separate grant identified for the underlying records. For the optional control, place test_88.xlsx, train_88_1.xlsx and valid_88_1.xlsx from that directory in a private folder.

Dar et al., [siRNAmod](https://doi.org/10.1038/srep20031). The [original portal](https://crdd.osdd.net/servers/sirnamod/) could not be independently verified for redistribution. A [third-party repository license](https://github.com/GenerativeMolMachines/siRNA/blob/66da359f0852408a26eabdbaf65c40f5ce4aca33/LICENSE) is Apache 2.0. The article and repository do not establish a separate chain of rights for all curated rows. In the same private folder, save the [pinned parsed workbook](https://raw.githubusercontent.com/GenerativeMolMachines/siRNA/66da359f0852408a26eabdbaf65c40f5ce4aca33/datasets/initial%20datasets/siRNAmod_db_parsed_concs.xlsx) under the local alias sirnamod_siRNAmod_db_parsed_concs.xlsx. The control does not need further workbooks. None of these four inputs, record mappings, outcome vectors or order permutations are distributed.

## CMsiRNAdb

He et al., [article](https://doi.org/10.1186/s12859-025-06359-y), [database](https://cellknowledge.com.cn/CMsiRNAdb/). The article carries CC BY-NC-ND 4.0. The [mirror notice](https://github.com/BrandonWalk/sirna-data-grabber/blob/main/NOTICE.md) separately identifies the raw table as CC BY-NC-ND 4.0 and distinguishes the loader license from data terms. This is evidence from the mirror, not a new grant from the database owner. Original portal terms could not be confirmed independently. See [Sections 2 and 4](https://creativecommons.org/licenses/by-nc-nd/4.0/legalcode.en). Historical input identity: Git blob fd28ba1376a11fd27fae878dd0c42e100abfd2ad, SHA-256 dfddf5c7829a036029a59e822dc4faa73cded9c8ec6aafe1a74361c43831722b.

The raw table, cleaned derivatives, patent-to-disclosure crosswalk, assay records and molecular structures are excluded. The fixed-score modes do not need this database. The paper workflow requires the local raw snapshot. Four clause hashes in study/metadata/matched_clauses.tsv document two publication-level links derived from public patent documents, without the record crosswalk or patent text. The CM input to the audit is an independent model-evaluation statistic per comparison cell, with project-local integer group labels, numbers of evaluated pairs and summed prediction credits. It has no raw assay value, sequence, modification identifier, patent identifier or row key. No license is claimed over underlying database content.

## Other studies

FENNEC, MEG-mod, siRBench and Davis case-study assets are outside this software release. Do not infer redistribution permission for them. The hashes identify fixed versions, not authorization to obtain or use them.

## Submission checklist

| Upstream input | Access or rights evidence | Distribution in this bundle |
| --- | --- | --- |
| ENsiRNA-mod | Repository Apache notice, separate data rights not established | Metadata, digests and original summaries only |
| siRNAmod and GMM | Follow the pinned workbook and CSV links, no reliance on a blanket redistribution grant | No source workbook, data CSV or raw identifiers list |
| CMsiRNAdb | Article terms and mirror notices do not establish rehosting rights for the database | No raw table or cleaned database |
| MEG-mod | Pinned spreadsheet for archive membership | No spreadsheet |
| FENNEC | Publication archive identified in REPLAY.md | No original archive |
| siRBench | Published evaluation files in the pinned archive | No per-record predictions or labels |
| Davis et al. | Published supplementary workbook | No workbook or assay rows |
| ProteinGym | Repository MIT notice, underlying contributions may have separate terms | No assay-level score matrices or official file |

Use [REPLAY.md](REPLAY.md) for source links and filenames. Verify the terms for independent retrieval and reuse at the original source. None of these upstream inputs is relicensed under the study's software or original-summary licenses.
