# Data

The cleaned and source files below are committed, so the notebook runs on a fresh
clone. To regenerate them from ChEMBL instead, use `src/data.py` and `src/clean.py`.

| File | What it is | How to get it |
| --- | --- | --- |
| `mab_raw.csv` | ChEMBL activity records for *M. abscessus* | `python -m src.data abscessus` |
| `mtb_published.csv` | ChEMBL *M. tuberculosis* compilation (not redistributed; the notebook falls back to `mtb_clean_5uM.csv` when it is absent) | clone `gu-yaowen/Anti-TB`, use `dataset/ChEMBL_dataset.csv` |
| `mab_clean_5uM.csv` | Cleaned, labelled at 5 uM | `src.clean.clean_censored` |
| `mtb_clean_5uM.csv` | Cleaned, labelled at 5 uM | `src.clean.clean_pmic` |
| `FDA_library.csv` | Screened approved-drug library (zinc_id, smiles) | supplied with the docking study |
| `6QRB_combined_docking_all_runs.csv` | Consensus docking results | supplied with the docking study |

ChEMBL data is released under CC BY-SA 3.0. The *M. tuberculosis* compilation itself
is **not** redistributed here: `mtb_published.csv` is absent from this repository and
must be obtained from https://github.com/gu-yaowen/Anti-TB under that project's terms.
What is committed is `mtb_clean_5uM.csv`, the output of `src.clean.clean_pmic` applied
to that compilation, i.e. a derived dataset of structures and binary labels.
