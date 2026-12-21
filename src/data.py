"""Download bioactivity records from the ChEMBL REST API.

The chembl_webresource_client paginates at ~20 records per request, which is far
too slow for organism-level targets (CHEMBL360 alone holds >56,000 MIC records).
This module talks to the REST endpoint directly with a page size of 1,000 and
requests only the nine fields used downstream.
"""

from __future__ import annotations

import time

import pandas as pd
import requests

BASE = "https://www.ebi.ac.uk/chembl/api/data/activity.json"


FIELDS = (
    "molecule_chembl_id,canonical_smiles,standard_type,standard_relation,"
    "standard_value,standard_units,assay_chembl_id,document_chembl_id,"
    "target_chembl_id"
)

# Organism-level targets used for the training species.
MTB_TARGETS = ["CHEMBL360", "CHEMBL2111188", "CHEMBL2366634"]


def find_targets(query: str, organism_contains: str) -> pd.DataFrame:
    """Search ChEMBL targets and filter by organism name.

    ChEMBL's target search is fuzzy: searching "Mycobacterium abscessus" returns
    every target in the genus, including CHEMBL360 (M. tuberculosis). Filtering on
    the organism field is required, not optional - without it the download pulls
    tens of thousands of irrelevant records.
    """
    from chembl_webresource_client.new_client import new_client

    targets = list(new_client.target.search(query))
    df = pd.DataFrame(
        [
            (t["target_chembl_id"], t.get("organism"), t.get("target_type"))
            for t in targets
        ],
        columns=["id", "organism", "type"],
    )
    return df[df["organism"].str.contains(organism_contains, case=False, na=False)]


def count_records(target_id: str) -> int:
    """Return how many MIC records exist for a target, without downloading them."""
    r = requests.get(
        BASE,
        params={
            "target_chembl_id": target_id,
            "standard_type__in": "MIC,MIC50,MIC90",
            "only": FIELDS,
            "limit": 1,
        },
        timeout=60,
    )
    r.raise_for_status()
    return r.json()["page_meta"]["total_count"]


def pull(target_id: str, limit: int = 1000, tries: int = 4) -> pd.DataFrame:
    """Download every MIC/MIC50/MIC90 record for one target, with retries.

    EBI returns intermittent 502s and dropped connections; each page is retried
    with linear backoff before the download is abandoned.
    """
    rows: list[dict] = []
    offset = 0
    while True:
        for attempt in range(tries):
            try:
                r = requests.get(
                    BASE,
                    timeout=120,
                    params={
                        "target_chembl_id": target_id,
                        "standard_type__in": "MIC,MIC50,MIC90",
                        "only": FIELDS,
                        "limit": limit,
                        "offset": offset,
                    },
                )
                r.raise_for_status()
                payload = r.json()
                break
            except Exception as exc:  # noqa: BLE001 - network errors are varied
                print(f"   retry {attempt + 1} ({type(exc).__name__})")
                time.sleep(5 * (attempt + 1))
        else:
            print(f"   FAILED at offset {offset}")
            return pd.DataFrame(rows)

        rows.extend(payload["activities"])
        print(f"  {target_id}: {len(rows)} records")
        if not payload["page_meta"].get("next"):
            return pd.DataFrame(rows)
        offset += limit


def pull_many(target_ids: list[str], label: str) -> pd.DataFrame:
    frames = [pull(t) for t in target_ids]
    out = pd.concat([f for f in frames if len(f)], ignore_index=True)
    n = out["canonical_smiles"].nunique() if len(out) else 0
    print(f"{label}: {len(out)} records, {n} unique structures")
    return out


if __name__ == "__main__":
    import sys

    which = sys.argv[1] if len(sys.argv) > 1 else "abscessus"
    if which == "abscessus":
        targets = find_targets("Mycobacterium abscessus", "abscessus")
        print(targets)
        pull_many(targets["id"].tolist(), "M. abscessus").to_csv(
            "data/mab_raw.csv", index=False
        )
    else:
        pull_many(MTB_TARGETS, "M. tuberculosis").to_csv(
            "data/mtb_raw.csv", index=False
        )
