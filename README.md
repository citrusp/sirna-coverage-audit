# Coverage and rank sensitivity in hierarchical biological benchmarks

**Software 1.2.0 · Yao Gong** · [Citation](CITATION.cff) · [Terms by file](RIGHTS.md) · [Source register](SOURCES.md)

Audit how group coverage limits simultaneous weighting targets, then find which model rankings remain attainable under common weights. Calculations use fixed evaluation scores. They estimate neither retraining uncertainty nor the probability of a rank change.

## Choose the replay level

Run all commands from a fresh extracted root. No automatic downloads. Do not place local results under the distribution directory.

- For full refitting, matched sizes, credit reconstruction and all six figures see [Paper replay](REPLAY.md). Use separately authorized inputs.
- For figures from archived panel summaries run `python -B draw.py ../private/figures` after installation. No models are fitted by this command.
- For the fixed-score audit use the commands below. The four counts below refer only to this audit.

## Run offline

Use a new checkout and Python 3.12.16 with the package versions in requirements.txt. Install the requirements in an isolated environment or use a matching environment. Run from the repository root with assertions enabled.

```sh
python -m pip install -r requirements.txt
python -B reproduce.py
```

The analysis makes no network requests. Append --out ../private/audit to keep a new, private result directory. The driver checks all shipped files against SHA256SUMS.txt, works in temporary storage, and compares newly generated tables against reference values. Temporary files are discarded on exit. The tables to inspect are in v10/results and v10_bounded/results. Keep line endings unchanged. Portable checks are the default. See REPLAY.md for numerical conventions and --strict for exact reference table bytes. Different platforms or linear programming libraries can produce equivalent but byte-different optimal witnesses.

| Mode | Recomputed CSVs | Scope |
| --- | ---: | --- |
| Default | 15 | Fixed-score EN and CM evaluation, analytic controls, cut certificates, rank and perturbation bounds. ProteinGym rows are excluded from the comparisons. |
| Add --en | 17 | Also reconstruct the two EN control tables, including 2,000 repartitions. |
| Add --pg | 19 | Also recompute the ProteinGym frontier and four bounded-weight tables. |
| Both inputs | 21 | Check all 21 tables including private rows with exact or portable signatures. |

## Optional local modes

See [SOURCES.md](SOURCES.md) for exact input filenames, pinned locations and terms. Place authorized copies outside this repository. The requirements include openpyxl for workbook checks. For example, with private folders adjacent to the checkout:

```sh
python -B reproduce.py --pg ../pg-inputs
python -B reproduce.py --en ../en-inputs
python -B reproduce.py --pg ../pg-inputs --en ../en-inputs
```

The optional modes validate source files before parsing, regenerate sensitive inputs locally and check their hashes. Do not publish those inputs or temporary outputs. v10/raw.sha256 uses filename then digest. v10/local_inputs.sha256 pins the four locally generated files. expected.sha256 identifies the full research outputs, including non-distributed rows. Only SHA256SUMS.txt is a manifest of files actually shipped.

## How to inspect the evidence

- v10/data/layers.csv contains study-generated comparison counts and credits per nonempty cell. Source identifiers in EN are citation keys. CM labels are local group indices. original.csv and alternate.csv describe two EN coverage graphs. components.csv, paired_runs.csv and sign_repeats.csv contain diagnostics from earlier fits.
- v10/results/summary.csv describes minimum total variation shortfalls. cert.csv gives restricted sets and their neighbours for the siRNA and toy cases. Scores and gaps in ranges.csv use the explicitly named left model minus the right model. wins.csv requires one shared vector against every rival. Model-level ProteinGym rows are generated only in local mode.
- v10/results/means.csv and reshuffle.csv are archived controls unless --en is supplied. The other aggregate tables cover fixed scores, small-source sensitivity, concentration caps and perturbation analyses. The two toy graphs have identical single-level concentration but different compatibility.
- v10_bounded/results/pg_bounded_summary.csv reports study counts. At a two-sided margin above 0.005 Spearman, 22, 480 and 2,196 of 4,560 pairs are reversible under the three positive bounds. A common positive floor is infeasible on this particular exact frontier. Blank fields mean infeasible or inapplicable. The intersection with the type-exact result is not a retention rate.

The fixed-score audit starts at aggregate evaluations. The separate paper workflow refits the frozen models and reconstructs the case studies. The 210-duplex recurrence subset remains historical evidence. External validity for a new modified-siRNA screen has not been established.

## Attribution

Software is [MIT licensed](LICENSE). Original summary tables and documentation use [CC BY 4.0](RIGHTS.md). Cite this version and the upstream sources relevant to your analysis. The software license does not extend to third-party data. AI assistance was used in software development, analysis and documentation.

## Submission assets and provenance

The computational core is release 1.2.0, including the bounded positive-weight ProteinGym audit (T-004). The full 1.2.0 workflow passed on macOS and Linux ARM64. This submission bundle adds the table extracts and a version label to Figure 2D. The numerical core is unchanged. No new training run is claimed for this packaging step.

- [Table 1](tables/Table1.csv) reports MAE in percentage points, record / group. The rows reproduce Supplementary Tables S1a–c. EN uses references and CM uses targets for group averaging. Contrasts in panels/bootstrap.csv use unrounded values.
- [Table 2](tables/Table2.csv) gives the five reporting questions. These are reporting recommendations.
- Figure 2D plots panels/size.csv. The [archived control](tables/size_1.1.0.csv) identifies the original EN range of 7.92–10.91 beside the portable 7.93–10.91. CM gives 6.05–8.46 in both analyses. The older summary is an input for the annotation only.
- [Supplementary Table S15](tables/S15_support.csv) is an optional summary from archived sensitivity analyses. Count pairwise reversals with pair > 1e-7. For each threshold, count peak, fixed1 and fixed2 above it across the 60 rows. The floor and required ratios refer to the structural minimum and the cap at 0.10 without restoration. protected_cap refers to one restoration. This file permits aggregate checks only. The 1.2.0 workflow does not rerun the later experiments.
- Run `shasum -a 256 -c SHA256SUMS.txt` or `sha256sum -c SHA256SUMS.txt` from this directory. Inputs for an authorized full replay are listed in [upstream.sha256](upstream.sha256). The current [source register](SOURCES.md) and [file terms](RIGHTS.md) apply. The original software version remains 1.2.0.
