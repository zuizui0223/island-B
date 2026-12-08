"""Article B prediction-only helpers extracted from frozen shared source.
No Article A inference entry point; data paths supplied explicitly.
"""
from __future__ import annotations
import hashlib, io, json, os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(os.environ["ISLAND_B_INPUT_ROOT"]).resolve() if os.environ.get("ISLAND_B_INPUT_ROOT") else None

PINS={
    "analysis":"b7d7f357d9d4d93062abc4671f27434725f6e0da07c48c1c574c2b601c64f999",
    "ledger":"5e9c887e093c42eb720f3abd2dc85701ce123fb7fe888c916dc4098ac898ccdd",
    "flora":"6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a",
    "audit":"4890da7df53b2e240c4b1493ef93c0814a68435a5e1670e3c0e7c3e6717b90e7",
    "atomic":"7e86170218814abe2845da9a0282aecfdc930819b9d0c439bae8df4a0679c577",
    "geography":"08218617b5880153986012e79817de65a74dd4e44b5a65e8a537dab8cb2cd0a7",
    "h1_config_historical_crlf":"b20a672f9a23463f21d1be6d713c5550ced69cc303d620f49fb1f54871d1e9a7",
}
def sha(b):return hashlib.sha256(b).hexdigest()
def assert_hash(b,k):
    if sha(b)!=PINS[k]:raise ValueError("source digest mismatch: "+k)
def read_zip(z,p,k,**kwargs):
    b=z.read(p);assert_hash(b,k)
    return pd.read_csv(io.BytesIO(b),compression="gzip",**kwargs)
def truthy(s):return s.astype(str).str.lower().isin(["true","1","yes"])
def strict_mask(a,d):
    key=["accepted_species","trait_name"]
    assert not a.duplicated(key).any() and not d.duplicated(key).any()
    good=d[d.quality.isin(["high","medium"]) & d.resolution_status.eq("resolved")].copy()
    good["atomic_signature"]=good.state_set.map(lambda x:"|".join(sorted(set(json.loads(x)))))
    x=a.merge(good[key+["atomic_signature"]],on=key,how="left",validate="one_to_one",sort=False)
    # Use exactly the original state-audit signature; preserve all original
    # columns and row order, including multistate signatures if eligible.
    keep=truthy(x.resolved_for_primary)&x.canonical_signature.eq(x.atomic_signature)
    assert len(x)==len(a)
    return a.loc[keep.to_numpy()].copy(),x

def _classify_signature(value: object, positive: set[str], negative: set[str]) -> float:
    tokens = {x.strip() for x in str(value or "").split("|") if x.strip()}
    if not tokens:
        return float("nan")
    if tokens <= positive:
        return 1.0
    if tokens <= negative:
        return 0.0
    return float("nan")

REGIONS = ("northern_midlatitude", "northern_high_latitude", "tropical", "southern_extratropical")
REPRO = ("self_compatibility", "selfing_mating_system", "autonomous_selfing")
FLORAL = ("plain_colour", "generalized_form", "actinomorphic_symmetry", "shallow_open_tube")
DIST = "log_distance_to_continent_km"
COV = ("log_island_area_km2", "climate_pc1", "climate_pc2", "climate_pc3", "climate_pc4")
BLOCK = "spatial_block"
REGION = "analysis_regime"
SEED = 20261129
DRAWS = 199
SCOPES = ("strict", "axis", "high", "native", "strict_n30")


def states(audit, cfg):
    audit = audit.loc[truthy(audit.resolved_for_primary)]
    columns = {}
    for outcome in REPRO + FLORAL:
        spec = cfg["broad_outcomes"][outcome]
        x = audit.loc[audit.trait_name.eq(spec["trait_name"])]
        assert x.accepted_species.is_unique
        columns[outcome] = pd.Series(
            [_classify_signature(v, set(spec["positive_states"]), set(spec["negative_states"]))
             for v in x.canonical_signature],
            index=x.accepted_species, dtype=float,
        )
    return pd.DataFrame(columns)


def make_pair(f, geo, pair, outcomes):
    s = outcomes[list(pair)].dropna()
    species = s.index
    si = pd.Series(np.arange(len(s)), index=species)
    j = f[["island_id", "accepted_species"]].merge(
        si.rename("si"), left_on="accepted_species", right_index=True, validate="many_to_one"
    )
    ids = pd.Index(sorted(j.island_id.unique()))
    ii = pd.Series(np.arange(len(ids)), index=ids)
    mat = sparse.csr_matrix((np.ones(len(j)), (j.island_id.map(ii).to_numpy(),
                            j.si.to_numpy())), shape=(len(ids), len(s)))
    assert mat.nnz == len(j) and np.all(mat.data == 1)
    n = np.asarray(mat.sum(1)).ravel()
    d = pd.DataFrame({"island_id": ids, "idx": np.arange(len(ids)), "n": n})
    d["coverage"] = d.n / d.island_id.map(f.groupby("island_id").size())
    d["log_n"] = np.log(d.n)
    d = d.merge(geo[["island_id", REGION, BLOCK, DIST, *COV]], on="island_id", validate="one_to_one")
    d = d.replace([np.inf, -np.inf], np.nan).dropna(subset=[DIST, *COV, REGION, BLOCK, "coverage"])
    d = d.loc[d[REGION].isin(REGIONS) & d[BLOCK].astype(str).str.strip().ne("")]
    gcode = pd.factorize(species.str.split().str[0], sort=True)[0]
    return d, mat, s.to_numpy(float), gcode


def design(d):
    x = d[[DIST, *COV, "log_n", "coverage"]].to_numpy(float)
    # Drop constant nuisance columns, not the exposure; report the dimension.
    sd = x.std(0)
    if sd[0] <= 1e-12:
        return None
    keep = sd > 1e-12
    x = x[:, keep] - x[:, keep].mean(0)
    x[:, 1:] /= sd[keep][1:]
    x = np.column_stack([np.ones(len(x)), x])
    if np.linalg.matrix_rank(x) != x.shape[1]:
        return None
    return x
