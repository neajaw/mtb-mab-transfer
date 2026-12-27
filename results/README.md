# Results

These CSVs are written by the last cell of
`notebooks/01_cross_species_transfer.ipynb`, so every number in the top-level
README can be checked without rerunning the notebook.

| File | Contents |
| --- | --- |
| `transfer_metrics.csv` | one row per evaluation (Mtb random, Mtb scaffold, Mtb → Mab all, Mtb → Mab disjoint) |
| `headline_numbers.csv` | disjoint-set AUC, within-document stratified AUC, in-domain docking comparison, Spearman ρ |
| `similarity_bands.csv` | disjoint-set performance by Tanimoto similarity to the nearest training compound |
| `library_domain.csv` | how the FDA-approved library distributes across those similarity bands |
| `environment.txt` | the package versions that produced these files |

## Which run these are

The tables in the top-level README come from the original Google Colab run of
December 2026. The files here come from the rerun on a newer stack described in
that README's Reproducibility section, so a few values differ slightly. The two
runs agree on every structural conclusion and their confidence intervals overlap
throughout:

| Quantity | README (Colab) | Here |
| --- | --- | --- |
| Mtb → Mab, disjoint AUC | 0.789 [0.739–0.836] | 0.801 [0.755–0.846] |
| Within-document stratified AUC | 0.58 [0.455–0.688] | 0.605 [0.496–0.693] |
| Library share outside 0.4 similarity | 72.0% | 72.0% |
| Spearman ρ, docking vs predicted | −0.050 | −0.053 |

The one claim that does **not** survive the change of stack unaltered is the
strength of the 0.3–0.4 similarity inversion: the Colab run put the whole 95%
interval below 0.5 ([0.209, 0.485]), while here the interval straddles it
([0.320, 0.606]). The band is still the worst of the four and still consistent
with chance, but "entirely below chance" is a property of the Colab run rather
than of the data. The README states it in the weaker form for that reason.

Fingerprint generation and Random Forest internals both vary between RDKit and
scikit-learn releases even with a fixed seed, which is why neither run is
reproducible from the other to the third decimal.
