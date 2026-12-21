# Data

Raw and cleaned files are not committed (see `.gitignore`); regenerate them with
`src/data.py` and `src/clean.py`, or place them here manually.

| File | What it is | How to get it |
| --- | --- | --- |
| `mab_raw.csv` | ChEMBL activity records for *M. abscessus* | `python -m src.data abscessus` |
| `mtb_published.csv` | ChEMBL *M. tuberculosis* compilation | clone `gu-yaowen/Anti-TB`, use `dataset/ChEMBL_dataset.csv` |
| `mab_clean_5uM.csv` | Cleaned, labelled at 5 uM | `src.clean.clean_censored` |
| `mtb_clean_5uM.csv` | Cleaned, labelled at 5 uM | `src.clean.clean_pmic` |
| `FDA_library.csv` | Screened approved-drug library (zinc_id, smiles) | supplied with the docking study |
| `6QRB_combined_docking_all_runs.csv` | Consensus docking results | supplied with the docking study |

ChEMBL data is released under CC BY-SA 3.0. The *M. tuberculosis* compilation is
redistributed from https://github.com/gu-yaowen/Anti-TB under that project's terms.
