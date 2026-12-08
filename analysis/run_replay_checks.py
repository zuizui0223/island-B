#!/usr/bin/env python3
"""Original fixtures and import closure for local-only empirical entrypoints."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent
REPO=HERE.parent
PORT=HERE/"portable"
LEGACY=HERE/"legacy/scripts"
def main():
    inventory=json.loads((PORT/"REPLAY_DEPENDENCIES.json").read_text())
    for row in inventory["source_files"]:
        b=(REPO/row["destination"]).read_bytes()
        assert hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()==row["git_blob_sha1"]
    env=dict(os.environ)
    env.pop("ISLAND_B_INPUT_ROOT",None)
    env.update(PYTHONPATH=os.pathsep.join(map(str,(PORT/"vendor",PORT/"helpers",LEGACY))),
               OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    subprocess.run([sys.executable,"-m","pytest","-q",str(PORT/"tests")],cwd=REPO,env=env,check=True)
    for name,flag in [
        ("run_island_b_status_opportunity.py","--self-test"),
        ("run_island_b_atomic_concordance_sensitivity.py","--test-only"),
        ("run_island_b_upstream_metadata_audit.py","--test-only"),
        ("run_island_b_source_assisted_sensitivity.py","--help"),
        ("run_island_b_origin_dispute_provenance.py","--help"),
        ("run_island_b_disputed_membership_envelope.py","--help"),
    ]:
        subprocess.run([sys.executable,str(LEGACY/name),flag],cwd=REPO,env=env,check=True)
    subprocess.run([sys.executable,str(PORT/"helpers/run_fd_genus_shapley_functional_volume.py"),"--help"],cwd=REPO,env=env,check=True)
    # Direct import in a clean process exercises the deferred empirical membership
    # imports, not just the synthetic fixture path.
    subprocess.run([sys.executable,"-c","import run_island_b_origin_dispute_provenance; import run_island_b_catalogue_gift_same_source; import run_island_b_native_status_budget; import island_v2.gshhg_source"],cwd=REPO,env=env,check=True)
    print("B_LOCAL_REPLAY_CHECKS "+json.dumps({"exact_dependency_files":len(inventory["source_files"]),"original_unit_tests_run":True,"additional_original_fixtures":3,"entrypoint_import_smokes":5,"biological_refit":False,"protected_inputs_opened":False}))
if __name__=="__main__":
    main()
