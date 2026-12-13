# Separating JAK1 from JAK2 inhibition

This workflow compares JAK1 and JAK2 potency in matched molecular pairs. It calculates selectivity changes, tracks JAK1 potency relative to each starting compound and generates the figures.

## Run the analysis

Use Python 3.12. Extract Online Resource 2 (`ESM_2.zip`) into a folder named `ESM_2` alongside the repository. Open a terminal in the repository root and run the following commands in a Python environment.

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

The inputs use [ChEMBL 37](https://www.ebi.ac.uk/chembl/) ([database reference](https://doi.org/10.1093/nar/gkad1004)), the original patent assay tables and structural records from the [Protein Data Bank](https://www.rcsb.org/). The code is available under the [MIT licence](LICENSE). Each data source retains its own terms of use.
