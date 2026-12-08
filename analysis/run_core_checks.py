#!/usr/bin/env python3
"""Offline synthetic core checks; never open protected biological data."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
ROOT = Path(__file__).resolve().parent
LEGACY = ROOT / "legacy" / "scripts"
PORT = ROOT / "portable"
TESTS = [
    ("legacy/scripts/run_island_b_same_k_identity.py", "--self-test"),
    ("legacy/scripts/run_island_b_rare_common_diagnostic.py", "--self-test"),
    ("legacy/scripts/run_island_b_rarity_geometry.py", "--self-test"),
    ("legacy/scripts/run_island_b_alternative_donor.py", "--self-test"),
    ("legacy/scripts/run_island_b_axis_neighborhood.py", "--self-test"),
    ("legacy/scripts/run_island_b_axis_fixed_marginal.py", "--self-test"),
    ("legacy/scripts/run_island_b_native_status_frame.py", "--self-test"),
    ("legacy/scripts/run_island_b_native_opportunity.py", "--self-test"),
    ("legacy/scripts/run_island_b_disputed_membership_envelope.py", "--test-only"),
    ("portable/prediction/joint_profile_transport.py", "--self-test"),
    ("portable/prediction/common_or_transport.py", "--self-test"),
    ("portable/prediction/stratified_or_transport.py", "--self-test"),
]
def sha1_blob(raw):
    return hashlib.sha1(("blob %d\0" % len(raw)).encode()+raw).hexdigest()
def main():
    repository=ROOT.parent
    inv=json.loads((ROOT/"legacy/SOURCE_INVENTORY.json").read_text())
    for f in inv["files"]:
        raw=(repository/f["destination"]).read_bytes()
        if sha1_blob(raw)!=f["git_blob_sha1"]:
            raise ValueError("original source hash differs: "+f["destination"])
    env=dict(os.environ)
    env.pop("ISLAND_B_INPUT_ROOT",None)
    env.update(PYTHONPATH=os.pathsep.join(map(str,(PORT/"vendor",PORT/"helpers",LEGACY))),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    results=[]
    for file,flag in TESTS:
        subprocess.run([sys.executable,str(ROOT/file),flag],env=env,cwd=repository,check=True)
        results.append(file)
    print("ISLAND_B_PORTABLE_CHECKS "+json.dumps({"original_files":len(inv["files"]),"synthetic_checks_passed":results,"biological_refit":False,"protected_inputs_opened":False,"reviewer_access_verified":False}))
if __name__=="__main__":
    main()
