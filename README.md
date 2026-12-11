# Separating JAK1 from JAK2 inhibition

Reproduction code for source-aware JAK1/JAK2 matched-pair analyses. This repository contains analysis code, plotting code, dependencies and an input checksum manifest. Documents and generated outputs are excluded.

## Run

Tested with Python 3.12 and the pinned package versions in `requirements.txt`.

```sh
python -m venv .venv
# Activate .venv for your operating system.
python -m pip install -r requirements.txt
python prepare_inputs.py --source /path/to/unpacked/frozen-input-archive
python run_reproduction.py
```

The archive root passed to `--source` must contain `data/`. Inputs are **not downloaded or included by this repository**. `input_manifest.json` names and hashes every required input. The full local study archive contains these files; a separate data-only archive is also prepared for the authors. A live ChEMBL query is not an interchangeable substitute for the frozen ChEMBL 37 extract.

The reproduction starts from four frozen activity extracts, five original-source transcriptions, archived molecular structures, a single-cut pair enumeration and precomputed crystallographic mappings. It recalculates the source corrections, endpoints, source weights, parent summaries, grouped models, scaffold summaries and plots. It does not regenerate the initial database extraction, pair enumeration or crystallographic mapping from network services. Those provenance stages are explicitly cached inputs, not newly validated experimental results.

## Workflow

| Scripts | Operation |
|---|---|
| `70`, `71`, `source_curation`, `jak_endpoints` | Screen sources, reconcile patent records, collapse repeated reports and recompute exact-grid endpoints |
| `78`, `79`, `85`, `86` | Compare source coverage, orient pairs, retain target potency, weight eligible groups and trace original sources |
| `72`, `82`, `73`, `74`, `75` | Family comparisons, fragment assignments, scaffold variation, grouped models and numerical summaries |
| `76`, `84`, `88`, `89` | Draw all numerical graphics, the common-parent example and the graphical abstract |
| `verify_results.py` | Verify decoded endpoints in decimal arithmetic, parent/source weights and threshold-grid counts |

Outputs are created locally in `results/`, `figures/` and `data/processed/`. No manuscript-rendering scripts are present. The six main figure filenames are `fig1_lead_optimization`, `fig2_parent_neighbourhoods`, `fig3_source_sensitivity`, `fig4_threshold_profiles`, `fig2_coupling` and `fig3_chemotype`; the final two retain their historical filenames. The three supplementary graphics are `fig1_binned`, `fig4_leakage` and `fig5_structure`.

## Interpretation and provenance

These are retrospective descriptions of published measured neighbours. Recorded equality is an equality at database precision. Source resampling does not make the sources independent, and the raw-nM/rounded-pChEMBL comparison is not a validation confusion matrix. The source tables retain censoring signs; the bound-valued illustrative analogue is excluded from the exact-value archive.

ChEMBL: https://www.ebi.ac.uk/chembl/ (database citation: https://doi.org/10.1093/nar/gkad1004). Original sources include US20160272632A1, US9216999B2, US9346810B2 and US9556187B2. The reference coordinate is PDB 6N7A. Third-party data retain their original terms; the repository's MIT license applies to the code.
