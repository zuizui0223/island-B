"""Shared Article B carrier gate extracted without unrelated GloBI pipeline.
Original island source and blob recorded in the migration manifest.
"""
from __future__ import annotations
import pandas as pd

TRAITS=("flower_primary_color","floral_form","floral_symmetry")
GUILDS=("bombus","non_bombus_bees","lepidoptera",
        "flower_visiting_birds","diptera")
ACCEPTED_ORIGINS={"native","introduced","unresolved","endemic"}


def strict_direct_928_flora(
        original_direct:pd.DataFrame, original_flora:pd.DataFrame
)->tuple[pd.DataFrame,dict]:
    required={"accepted_species","trait_name","normalized_value",
              "evidence_scope","evidence_quality"}
    if not required.issubset(original_direct):
        raise ValueError("Missing original Direct floral source contract")
    if not {"island_id","accepted_species","origin_status"}.issubset(original_flora):
        raise ValueError("Original island flora/origin evidence missing")
    d=original_direct.loc[
        original_direct.trait_name.isin(TRAITS) &
        original_direct.evidence_scope.eq("species_direct") &
        original_direct.evidence_quality.isin(("high","medium")) &
        original_direct.normalized_value.notna() &
        ~original_direct.normalized_value.astype(str).str.contains("|",regex=False)
    ]
    if d.duplicated(["accepted_species","trait_name"]).any():
        raise ValueError("Ambiguous original species-direct floral trait")
    x=d.pivot(index="accepted_species",columns="trait_name",
              values="normalized_value")
    if not set(TRAITS).issubset(x):
        raise ValueError("All 3 original direct trait categories required")
    complete=x.dropna(subset=list(TRAITS))
    flora=original_flora.loc[
        original_flora.accepted_species.isin(complete.index),
        ["island_id","accepted_species","origin_status"]].copy()
    if flora.isna().any().any() or flora.duplicated(["island_id","accepted_species"]).any():
        raise ValueError("Incomplete or duplicate island-by-plant original flora")
    if not flora.origin_status.isin(ACCEPTED_ORIGINS).all():
        raise ValueError("Unknown plant origin category")
    counts=flora.groupby("island_id").accepted_species.nunique()
    eligible=set(counts[counts>=30].index)
    if len(eligible)!=928:
        raise ValueError("Original exactly 928 Direct triple-complete flora islands drifted")
    flora=flora[flora.island_id.isin(eligible)].copy()
    return flora,{
        "n_original_eligible_islands":len(eligible),
        "n_original_complete_plant_species":int(flora.accepted_species.nunique()),
        "n_original_island_plant_species_rows":int(len(flora)),
        "n_strict_native_island_plant_species_rows":
            int(flora.origin_status.eq("native").sum()),
        "n_origin_unresolved_island_plant_species_rows":
            int(flora.origin_status.eq("unresolved").sum()),
        "strict_native_claim_applied_to_unresolved_origins":False,
        "plant_or_island_names_in_receipt":False,
    }
