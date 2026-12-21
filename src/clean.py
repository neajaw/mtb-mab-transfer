"""Structure standardisation and activity labelling.

Two cleaning paths are needed because the two source datasets store activity
differently:

* ChEMBL activity records carry a value, a unit and a relation. Censored records
  (``>``, ``<=``) are informative for a classification task and are kept.
* The published M. tuberculosis compilation stores pMIC in a column whose units
  field reads "uM". Labels must be re-derived from the raw values; reading them
  as micromolar inverts the activity assignment.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

UNITS_UM = ["um", "umol/l"]
UNITS_NM = ["nm", "nmol/l"]
UNITS_UGML = ["ug.ml-1", "ug/ml"]


def parent(smiles: str) -> pd.Series:
    """Standardise one structure: strip salts, neutralise, key by InChIKey.

    Returns (canonical SMILES, InChIKey, molecular weight). InChIKey is the
    deduplication key: the same drug appears in screening libraries under several
    protonation and stereochemical variants, which SMILES does not collapse.
    """
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return pd.Series([None, None, None])
    mol = rdMolStandardize.ChargeParent(mol)
    return pd.Series(
        [Chem.MolToSmiles(mol), Chem.MolToInchiKey(mol), Descriptors.MolWt(mol)]
    )


def _standardise(frame: pd.DataFrame, smiles_col: str) -> pd.DataFrame:
    """Parse unique structures once, then join back onto every record."""
    uniq = pd.DataFrame({smiles_col: frame[smiles_col].dropna().unique()})
    uniq[["smiles_std", "inchikey", "mw"]] = uniq[smiles_col].apply(parent)
    merged = frame.merge(uniq, on=smiles_col, how="left")
    return merged.dropna(subset=["inchikey"])


def clean_censored(df: pd.DataFrame, label: str, thresh_um: float) -> pd.DataFrame:
    """Clean ChEMBL activity records, retaining censored measurements.

    A record of "MIC > 128 uM" cannot be averaged, but at a 5 uM threshold it is a
    confident inactive. Discarding such records loses genuine negatives and skews
    the set toward actives, since published compounds are already active-enriched.
    On the M. abscessus set this step doubled the usable compounds (345 -> 691)
    and moved the active fraction from 45% to 23%.
    """
    d = df.copy()
    d["standard_value"] = pd.to_numeric(d["standard_value"], errors="coerce")
    d = d.dropna(subset=["standard_value", "standard_units", "canonical_smiles"])
    d = d[
        (d["standard_value"] > 0)
        & d["standard_relation"].isin(["=", ">", "<", ">=", "<="])
    ]

    d = _standardise(d, "canonical_smiles")

    units = d["standard_units"].str.lower()
    value = d["standard_value"]
    d["mic_um"] = np.select(
        [units.isin(UNITS_UM), units.isin(UNITS_NM), units.isin(UNITS_UGML)],
        [value, value / 1000, value / d["mw"] * 1000],
        default=np.nan,
    )
    d = d.dropna(subset=["mic_um"])

    rel = d["standard_relation"]
    d["lab"] = np.select(
        [
            rel.isin(["=", "<", "<="]) & (d["mic_um"] <= thresh_um),
            rel.isin(["=", ">", ">="]) & (d["mic_um"] > thresh_um),
        ],
        [1.0, 0.0],
        default=np.nan,
    )
    d = d.dropna(subset=["lab"])

    agg = (
        d.groupby("inchikey")
        .agg(
            smiles=("smiles_std", "first"),
            vote=("lab", "mean"),
            n=("lab", "size"),
            mic_um=("mic_um", "median"),
        )
        .reset_index()
    )
    agg = agg[agg["vote"] != 0.5]  # drop compounds whose records disagree
    agg["active"] = (agg["vote"] > 0.5).astype(int)
    print(
        f"{label} @ {thresh_um} uM: {len(agg)} compounds, "
        f"{agg['active'].mean():.0%} active"
    )
    return agg


def clean_pmic(df: pd.DataFrame, label: str, thresh_um: float) -> pd.DataFrame:
    """Clean the published M. tuberculosis compilation, which stores pMIC.

    The ``Standard Value`` column holds pMIC (-log10 of the molar MIC) even though
    ``Standard Units`` reads "uM"; their own Label_clf splits at exactly 6.0,
    i.e. 1 uM. Infinite values arise from division by zero in their conversion and
    are dropped.
    """
    d = df.rename(columns={"SMILES": "canonical_smiles"}).copy()
    d["pmic"] = pd.to_numeric(d["Standard Value"], errors="coerce")
    d = d[np.isfinite(d["pmic"])]
    d["mic_um"] = 10 ** (6 - d["pmic"])

    d = _standardise(d, "canonical_smiles")

    agg = (
        d.groupby("inchikey")
        .agg(
            smiles=("smiles_std", "first"),
            mic_um=("mic_um", "median"),
            n=("mic_um", "size"),
        )
        .reset_index()
    )
    agg["active"] = (agg["mic_um"] <= thresh_um).astype(int)
    print(
        f"{label} @ {thresh_um} uM: {len(agg)} compounds, "
        f"{agg['active'].mean():.0%} active"
    )
    return agg
