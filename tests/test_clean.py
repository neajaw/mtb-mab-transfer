"""Regression tests for the two labelling paths.

The M. tuberculosis compilation stores pMIC in a column whose units field reads
"uM". Reading those values as micromolar inverts the activity assignment, so the
direction of the labels produced by ``clean_pmic`` is pinned here.
"""

import numpy as np
import pandas as pd

from src.clean import clean_censored, clean_pmic, parent

POTENT, WEAK = "CCO", "c1ccccc1O"
# clean_* return standardised SMILES, so look results up by the same key the
# pipeline builds rather than by the input string.
POTENT_STD, WEAK_STD = parent(POTENT)[0], parent(WEAK)[0]


def _pmic_frame():
    # pMIC 7.0 -> 0.1 uM (potent); pMIC 4.0 -> 100 uM (weak)
    return pd.DataFrame({"SMILES": [POTENT, WEAK], "Standard Value": [7.0, 4.0]})


def _labels(out):
    return dict(zip(out["smiles"], out["active"]))


def test_pmic_high_value_is_active():
    """High pMIC means potent, so it must label active at a 5 uM threshold."""
    labels = _labels(clean_pmic(_pmic_frame(), "test", 5.0))
    assert labels[POTENT_STD] == 1
    assert labels[WEAK_STD] == 0


def test_pmic_naive_micromolar_reading_would_invert():
    """Guard against regressing to a direct uM reading of Standard Value.

    Read as micromolar, 7.0 uM is inactive and 4.0 uM is active at a 5 uM cut --
    the exact inversion this cleaning path exists to prevent.
    """
    frame = _pmic_frame()
    naive = dict(zip([POTENT_STD, WEAK_STD], (frame["Standard Value"] <= 5.0).astype(int)))
    correct = _labels(clean_pmic(frame, "test", 5.0))
    for smiles in (POTENT_STD, WEAK_STD):
        assert correct[smiles] != naive[smiles]


def test_pmic_six_is_one_micromolar():
    """pMIC 6.0 is 1 uM, the split used by the source dataset's own Label_clf."""
    out = clean_pmic(pd.DataFrame({"SMILES": [POTENT], "Standard Value": [6.0]}), "test", 5.0)
    assert np.isclose(out["mic_um"].iloc[0], 1.0)


def test_pmic_drops_infinite_values():
    frame = pd.DataFrame({"SMILES": [POTENT, WEAK], "Standard Value": [np.inf, 4.0]})
    out = clean_pmic(frame, "test", 5.0)
    assert list(out["smiles"]) == [WEAK_STD]


def _censored_frame(relation, value):
    return pd.DataFrame(
        {
            "canonical_smiles": [POTENT],
            "standard_value": [value],
            "standard_units": ["uM"],
            "standard_relation": [relation],
        }
    )


def test_censored_greater_than_is_a_confident_inactive():
    """"MIC > 128 uM" cannot be averaged but is an unambiguous inactive at 5 uM."""
    out = clean_censored(_censored_frame(">", 128.0), "test", 5.0)
    assert len(out) == 1
    assert out["active"].iloc[0] == 0


def test_censored_less_than_or_equal_is_active():
    out = clean_censored(_censored_frame("<=", 1.0), "test", 5.0)
    assert out["active"].iloc[0] == 1


def test_censored_uninformative_record_is_dropped():
    """"> 1 uM" says nothing either way at a 5 uM threshold."""
    assert len(clean_censored(_censored_frame(">", 1.0), "test", 5.0)) == 0
