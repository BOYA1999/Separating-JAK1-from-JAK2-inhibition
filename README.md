# Separating JAK1 from JAK2 inhibition

This workflow compares JAK1 and JAK2 potency in matched molecular pairs. It calculates selectivity changes, tracks JAK1 potency relative to each starting compound and generates the figures.

## Choose a workflow

Use Python 3.12 in a fresh environment. The input archives are distributed separately as Online Resources. They are not included in this code repository.

| Task | Local input | Instructions |
| --- | --- | --- |
| Extended analysis (V15), including the expanded JAK extract, external compounds, additional target systems and Figure 7 | `ESM_4.zip` | [Run the extended workflow](v15/README.md) |
| Original frozen analysis, Figures 1–6 and comparator tables | Extracted `ESM_2.zip` | [Run the original workflow](#original-frozen-analysis) |

## Extended analysis (V15)

From the repository root, with the archive next to the repository, run

```sh
python -m pip install -r v15/requirements.txt
python v15/replay.py --source "../ESM_4.zip"
```

The runner verifies the selected inputs, uses the code from this checkout and writes to a fresh directory under `runs/`. See [the V15 guide](v15/README.md) for graph reconstruction, output paths and verification. The coverage comparison reports the frozen and expanded extracts separately.

## Original frozen analysis

Extract Online Resource 2 (`ESM_2.zip`) into a folder named `ESM_2` alongside the repository. Open a terminal in the repository root and run the following commands in a Python environment.

```sh
python -m pip install -r requirements.txt
python prepare_inputs.py --source "../ESM_2"
python run_reproduction.py
python jcamd_comparison_units.py
```

If you extract the archive elsewhere, set `--source` to the folder containing `data/`. The preparation script checks the SHA-256 hashes of all 16 inputs against `input_manifest.json` and copies them into the analysis directory.

## Outputs

| Location | Contents |
| --- | --- |
| `data/processed/` | Curated activity records and matched pairs |
| `results/` | Pair-level results, source and scaffold summaries, model scores and figure data |
| `figures/` | Six main figures, three supplementary figures and the graphical abstract |

## Compare starting compounds

To reproduce the comparator analysis directly from the extracted tables, run the following command from the repository root.

```sh
python jcamd_comparison_units.py "../ESM_2"
```

The script reads `TableS7_preference_transition.csv` and `TableS7_within_source_IC50.csv` in the selected folder’s `results/` directory. It writes three files there.

| File | Contents |
| --- | --- |
| `TableS7_comparison_units.csv` | Counts of comparisons, distinct partners and changes in JAK1 potency |
| `TableS7_repeated_pooled.csv` | One row per JAK1-preferring partner |
| `TableS7_repeated_first_document.csv` | One row per partner and source document |

## Data sources and licence

The extended analysis also uses [BindingDB](https://www.bindingdb.org/) patent records. The inputs use [ChEMBL 37](https://www.ebi.ac.uk/chembl/) ([database reference](https://doi.org/10.1093/nar/gkad1004)), the original patent assay tables and structural records from the [Protein Data Bank](https://www.rcsb.org/). The code is available under the [MIT licence](LICENSE). Each data source retains its own terms of use.

