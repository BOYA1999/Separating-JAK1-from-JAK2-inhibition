# Extended analysis (V15)

This workflow recalculates the JAK coverage comparison, external patent comparisons, missing-measurement bounds, cross-system analyses and Figure 7. The [original workflow](../README.md#original-frozen-analysis) remains available separately.

## Quick start

Use a fresh Python 3.12 environment. From the repository root, point `--source` to the separately supplied Online Resource 4 (`ESM_4.zip`) or its extracted root containing `external/`, `systems/` and `coverage/`. The example assumes that the ZIP and the repository are siblings. This workflow does not require a separate copy of ESM 2.

```sh
python -m pip install -r v15/requirements.txt
python v15/replay.py --source "../ESM_4.zip"
```

Each run prints its output directory under `runs/`. After dependency installation the analysis runs offline. A successful run ends with `PASS`. Use a normal Python interpreter with assertions enabled. Arial is used for plotting when available, with DejaVu Sans as a fallback. Font and platform differences may change image bytes.

## Input checks and options

The [input manifest](inputs.json) lists 22 paths and SHA-256 digests. The runner checks the files before creating a working directory. It reads only the listed inputs from Online Resource 4. All executable scripts come from this checkout, including the shared curation modules under `code/`. The ZIP may also contain reference results and other scripts, which the runner ignores.

| Option | Behaviour |
| --- | --- |
| `--check-only` | Validate the input files and exit without running the analyses. |
| `--out PATH` | Create a named, new working directory. Existing directories are refused to prevent mixing runs. |
| `--graphs` | Rebuild the external patent matched pairs with mmpdb. The JAK and cross-system graphs still use their frozen inputs. |

For example, use the extracted data to recalculate the patent pairs.

```sh
python v15/replay.py --source "../ESM_4" --graphs --out runs/with-external-graphs
```

## Output guide

All paths below are relative to the printed run directory.

| File | Contents |
| --- | --- |
| `coverage/coverage.csv` | Frozen and expanded ChEMBL analyses, side by side |
| `coverage/ki_sensitivity.csv` | Sensitivity to duplicate and overlapping Ki measurements |
| `external/screen.csv` | Patent screening decisions and entry identifiers |
| `external/summary.csv` | External outcomes by source, cohort and connectivity rule |
| `external/sensitivity.csv` | Preference thresholds and individual source omissions |
| `checks/patent_bounds.csv` | Feasible limits under incomplete measurements |
| `systems/results/systems_summary.csv` | Both target directions and the JAK control |
| `systems/results/direction_counts.csv` | Evaluable directions and event counts by scenario |
| `systems/results/verification.json` | Independent cross-system checks |
| `figures/Figure_7.*` | PDF, PNG and TIFF versions of Figure 7 |

For the main external series, select `mode=first`, `tier=clean_both` and `source=TOTAL`. The `prior` and `new_clean` rows report the earlier and newly identified sources separately. The `mixed` rows describe sources with detected structural overlap. Cross-system pair counts can include the same molecular pair in different systems. Empty fractions denote zero evaluable observations.

## What the checks cover

The runner recomputes external classifications using rational arithmetic, verifies feasible assignments for the bounds, compares the two JAK extracts by activity and pair identity, and checks the cross-system medians and classifications with a separate implementation. It does not refit the original exploratory models on the expanded extract.

For an optional full graph refresh, work in a copy of the generated run directory. Run `python coverage/rebuild_graph.py` for the enlarged JAK graph and `python systems/extract.py --mmp-only` for the cross-system graph. Then rerun the downstream scripts from that copy in order.

```sh
python coverage/compare.py
python coverage/verify_and_stress.py
python systems/analyse.py
python systems/verify.py
python figure.py
```

## Source extraction

The optional source scripts document the extraction from a local ChEMBL 37 SQLite database and the BindingDB 202612 patent, assay and reactant-set mapping archives. The primary replay uses the frozen extracts. For source inspection, copy `extract_bdb.py`, `reference.py` and `coverage/verify_sqlite.py` from this directory to the corresponding paths in a disposable copy of the run. Set `BDB_202612` to the archive directory and `CHEMBL37_SQLITE` to the local database path. The SQL verification script accepts the database path as its first argument. These refresh scripts write new extracts and can change file hashes.

ChEMBL data are attributed to [EMBL-EBI](https://www.ebi.ac.uk/chembl/). Patent records are attributed to [BindingDB](https://www.bindingdb.org/) and the individual source documents. The repository licence applies to the code. Source data retain their respective terms.

