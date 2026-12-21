"""Molecular representations and chemical-distance measures."""

from __future__ import annotations

from typing import Iterable, Sequence

import numpy as np
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def featurize(smiles: Iterable[str]) -> np.ndarray:
    """Morgan fingerprints (radius 2, 2048 bits) as a dense array."""
    return np.array([GEN.GetFingerprintAsNumPy(Chem.MolFromSmiles(s)) for s in smiles])


def bitvecs(smiles: Iterable[str]) -> list:
    """Bit vectors, for Tanimoto comparisons."""
    return [GEN.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]


def nearest_neighbour_similarity(
    query_smiles: Sequence[str], reference_smiles: Sequence[str]
) -> np.ndarray:
    """Max Tanimoto similarity of each query compound to any reference compound.

    This is the applicability-domain measure. A prediction for a compound far from
    everything in the training set is an extrapolation, and in this study the
    0.3-0.4 band was measurably worse than chance.
    """
    ref = bitvecs(reference_smiles)
    return np.array(
        [max(DataStructs.BulkTanimotoSimilarity(fp, ref)) for fp in bitvecs(query_smiles)]
    )
