# Cross-species transfer of antimycobacterial activity models

[![CI](https://github.com/neajaw/mtb-mab-transfer/actions/workflows/ci.yml/badge.svg)](https://github.com/neajaw/mtb-mab-transfer/actions/workflows/ci.yml)

A machine-learning model trained on *Mycobacterium tuberculosis* activity data predicts
*Mycobacterium abscessus* activity at **AUC 0.789** across diverse chemical space — and
**cannot be applied to an FDA-approved drug library at all**, because 72% of that library
falls outside the chemical region where the model was ever shown to work.

That second finding is the point of this repository. Training a classifier on ChEMBL
*M. tuberculosis* data and using it to rank a drug library is a common repurposing
workflow. The applicability-domain check that invalidates it here is rarely reported.

## Results

Random Forest, 300 trees, Morgan fingerprints (radius 2, 2048 bits), balanced class
weights. Compounds labelled active below 5 µM.

### Transfer performance

| Evaluation | n | % active | AUC | AUPRC | MCC | Balanced acc. |
| --- | --- | --- | --- | --- | --- | --- |
| Mtb, random split | 3,280 | 30% | 0.886 | 0.797 | 0.598 | 0.785 |
| Mtb, scaffold split | 3,280 | 28% | 0.796 | 0.652 | 0.419 | 0.688 |
| Mtb → Mab, all compounds | 691 | 23% | 0.799 | 0.591 | 0.436 | 0.721 |
| Mtb → Mab, disjoint | 523 | 18% | **0.789** [0.739–0.836] | 0.507 | 0.360 | 0.662 |

Random splitting inflates every metric. Cross-species transfer matches within-species
generalisation to unseen scaffolds, and survives removing all 168 compounds shared
between the two datasets.

### Where it stops working

Performance on the disjoint set by Tanimoto similarity to the nearest training compound
(median similarity of the set: 0.49).

| Similarity | n | % active | AUC | 95% CI |
| --- | --- | --- | --- | --- |
| < 0.3 | 32 | 59% | 0.700 | [0.500, 0.871] — uninformative |
| 0.3–0.4 | 91 | 9% | 0.349 | [0.209, 0.485] — **below chance** |
| 0.4–0.6 | 235 | 7% | 0.767 | [0.664, 0.856] |
| > 0.6 | 165 | 32% | 0.839 | [0.774, 0.897] |

The 0.3–0.4 band is the worst of the four and spans at least five independent source
documents, so it is not a single-assay artefact. How strongly it inverts is
stack-dependent: on the Colab run of record the whole 95% interval lies below 0.5, while
a rerun on a newer RDKit and scikit-learn puts it at 0.464 [0.320, 0.606], straddling
chance (`results/similarity_bands.csv`). What is robust is that the band performs no
better than chance and worse than the bands on either side of it.

### No demonstrable within-series signal

The 691 *M. abscessus* compounds come from 52 documents, the ten largest contributing
~68% of records. Counting concordant pairs only within documents gives a stratified AUC
of **0.58, 95% CI [0.455, 0.688]** over 735 pairs — consistent with chance. The model
distinguishes active chemotypes; it does not rank analogues within a series.

### The library is out of domain

| Similarity to training set | n | % of library |
| --- | --- | --- |
| < 0.3 | 1,304 | 40.4% |
| 0.3–0.4 | 1,022 | 31.6% |
| 0.4–0.6 | 576 | 17.8% |
| > 0.6 | 328 | 10.2% |

Median similarity 0.33, against 0.49 for the test set where the model scored 0.789.
Among the 82 docked compounds that *are* in domain, predicted activity and docking
affinity are uncorrelated (Spearman ρ = −0.050, p = 0.655).

## Two incidental findings

**A published dataset is mislabelled.** The widely used *M. tuberculosis* compilation
stores pMIC in a column whose units field reads `uM`. Reading those values as micromolar
inverts the activity assignment. Labels here are re-derived from the raw values
(`src/clean.py:clean_pmic`).

**Censored records matter.** Dropping `>` and `<=` measurements — standard practice for
regression — discarded 40% of the *M. abscessus* data and left an active fraction of 45%.
Retaining them as confident class assignments doubled the set to 691 compounds and moved
the active fraction to 23%, much closer to reality.

## Layout

```
src/data.py       ChEMBL REST download (paged, retried)
src/clean.py      standardisation, unit conversion, labelling
src/features.py   Morgan fingerprints, Tanimoto applicability domain
src/splits.py     Bemis-Murcko scaffold splitting
src/evaluate.py   metrics, bootstrap CIs, campaign-stratified AUC
tests/            labelling regression tests (pytest)
notebooks/        end-to-end walkthrough
data/             ChEMBL records, cleaned sets, docking results (see data/README.md)
results/          metrics exported by the notebook (see results/README.md)
```

## Reproducing

```bash
pip install -r requirements.txt
python -m src.data abscessus          # ~2 minutes
python -m src.data tuberculosis       # slow; see data/README.md for the alternative
jupyter notebook notebooks/
```

The *M. tuberculosis* download is >56,000 records from CHEMBL360 alone. The notebook uses
the published compilation from [gu-yaowen/Anti-TB](https://github.com/gu-yaowen/Anti-TB)
instead, with labels re-derived as described above.
That compilation is not redistributed here, so on a fresh clone the notebook falls back
to the committed `data/mtb_clean_5uM.csv`, which is the output of the same cleaning step.

## Limitations

One model family and one molecular representation. A second representation, and a
comparison against published pretrained *M. tuberculosis* models, would both strengthen
the transfer claim. The *M. abscessus* test set is 691 compounds from 52 papers, so
campaign-level conclusions rest on four campaigns with usable class balance. The
0.3–0.4 inversion is reported as an observation; the proposed explanation — anti-TB
chemotypes that *M. abscessus* resists — is consistent with the data but not established
by it.
## Reproducibility

The results in this README were produced on Google Colab in December 2026. Exact
values depend on RDKit and scikit-learn versions: fingerprint generation and
Random Forest internals vary slightly between releases even with a fixed seed.
Rerunning on a different stack reproduced the headline transfer result as
AUC 0.801 (95% CI [0.755, 0.846]) against the 0.789 [0.739, 0.836] reported
here — well within each other's intervals, with no conclusion affected.

The rerun's own output is committed under `results/`, with the versions that produced
it in `results/environment.txt` and a table of the differences in `results/README.md`.
To pin your own environment, record your versions:

    python -c "import rdkit, sklearn; print(rdkit.__version__, sklearn.__version__)"

## Data sources

ChEMBL (CC BY-SA 3.0). The *M. tuberculosis* compilation is **not** redistributed here;
obtain it from [gu-yaowen/Anti-TB](https://github.com/gu-yaowen/Anti-TB). The committed
`data/mtb_clean_5uM.csv` is a derived dataset produced from it by `src.clean.clean_pmic`.
Docking results and screening library are from a companion structure-based study of
*M. abscessus* TrmD (PDB 6QRB).

## License

Code is MIT (see `LICENSE`). Data in `data/` derives from ChEMBL and is CC BY-SA 3.0.
The *M. tuberculosis* compilation from
[gu-yaowen/Anti-TB](https://github.com/gu-yaowen/Anti-TB) is not redistributed here;
`data/mtb_clean_5uM.csv` is derived from it and is shared on the same CC BY-SA 3.0 terms
as the underlying ChEMBL records.
