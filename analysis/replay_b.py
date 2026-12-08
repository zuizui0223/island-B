#!/usr/bin/env python3
"""B-only, local authorized-data replay. Never downloads or stages data in Git."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
PORT = HERE / "portable"
LEGACY = HERE / "legacy/scripts"
FIXED = {
    "fixed/source/current/evidence/direct_only_trait_ledger.csv.gz": "9ddac1cedf2bf6235f3b426f37688550391ee8d96586e8d6a095ea3150bbe745",
    "fixed/canonical/input/chapter1_status_flora.csv.gz": "6b5006322d15dd87aa3aad3b4dd050d4c6420485521be314ae511f39e05b859a",
    "fixed/isolation/results/purpose_shortest_island_data.csv": "9aa10f6a9364a42be0a0c6b644581044c57986bdcc06a0bd912ded886469982a",
    "fixed/source/result/island_source_assignments.csv.gz": "8a9d79c698afa20e611663adb884c8caf648e1a3836853fad94e6a0cd6facb44",
    "fixed/source/source/gift_native_mainland_flora.csv.gz": "3f106d1dfecfc4f79d8421999dcdb30e8d31992712f33e4aa133f3efdf8e2cef",
}
# Each task keeps the original CLI and estimand. No changed seeds/support gates.
TASKS = {
    "same-k": ("run_island_b_same_k_identity.py", ("old-richness", "old-shapley")),
    "rarity": ("run_island_b_rarity_geometry.py", ("old",)),
    "alternative-donor": ("run_island_b_alternative_donor.py", ("prior",)),
    "axis-neighborhood": ("run_island_b_axis_neighborhood.py", ("prior",)),
    "axis-fixed-marginal": ("run_island_b_axis_fixed_marginal.py", ("prior",)),
    "native-frame": ("run_island_b_native_status_frame.py", ("prior", "native")),
    "native-opportunity": ("run_island_b_native_opportunity.py", ("prior",)),
    "status-opportunity": ("run_island_b_status_opportunity.py", ("prior",)),
    "membership-envelope": ("run_island_b_disputed_membership_envelope.py",
                            ("folder", "poly", "pdf", "prior-glonaf", "prior-sensitivity", "prior-workload", "prior-frame")),
    "atomic-concordance": ("run_island_b_atomic_concordance_sensitivity.py", ("v1", "geometry", "native")),
}
PREDICTIONS = {
    "joint-prediction": "joint_profile_transport.py",
    "common-or": "common_or_transport.py",
    "stratified-or": "stratified_or_transport.py",
}
def outside(path):
    p = Path(path).expanduser().resolve()
    if p == REPO or REPO in p.parents:
        raise ValueError("biological input/output must be outside the Git checkout")
    return p

def hash_file(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def fixed_inputs(root):
    for name, expected in FIXED.items():
        p = outside(root / name)
        if not p.is_relative_to(root) or not p.is_file() or hash_file(p) != expected:
            raise ValueError("missing or nonidentical frozen source member: " + name)

def parse_inputs(values, expected):
    result = {}
    for value in values:
        name, sep, path = value.partition("=")
        if not sep or name not in expected or name in result or not path:
            raise ValueError("unexpected or duplicate named input: " + name)
        p = outside(path)
        if not p.exists():
            raise ValueError("named input unavailable: " + name)
        result[name] = p
    if set(result) != set(expected):
        raise ValueError("required inputs: " + ", ".join(expected))
    return result

def environment(root):
    env = dict(os.environ)
    env.update(PYTHONPATH=os.pathsep.join(map(str, (PORT/"vendor", PORT/"helpers", LEGACY))),
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONDONTWRITEBYTECODE="1",
               ISLAND_B_INPUT_ROOT=str(root))
    return env

def run(script, args, env):
    subprocess.run([sys.executable, str(script), *map(str, args)], cwd=REPO, env=env, check=True)

def replay_richness(root, out, env):
    run(PORT/"helpers/run_fd_genus_richness_rare_volume.py",
        ["--progressive-root", root, "--repeats", 40, "--reference-null", 399, "--output", out], env)

def replay_shapley(root, out, env):
    run(PORT/"helpers/run_fd_genus_shapley_functional_volume.py",
        ["--original-progressive-root", root, "--rarefactions", 40, "--reference-null-draws", 399,
         "--seed", 20261113, "--output", out], env)

def run_task(task, root, output, inputs, env, scratch):
    if task in PREDICTIONS:
        run(PORT/"prediction"/PREDICTIONS[task],
            ["--analysis", inputs["analysis"], "--ledger", inputs["ledger"], "--out", output], env)
        return
    script, expected = TASKS[task]
    args = ["--root", root, "--output", output]
    for k in expected:
        args += ["--"+k, inputs[k]]
    if task in ("same-k", "rarity"):
        rich = scratch/"replay-richness.json"
        replay_richness(root, rich, env)
        if task == "same-k":
            shap = scratch/"replay-shapley.json"
            replay_shapley(root, shap, env)
            args += ["--replay-richness", rich, "--replay-shapley", shap]
        else:
            args += ["--replay", rich]
    run(LEGACY/script, args, env)

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("task", choices=sorted(set(TASKS)|set(PREDICTIONS)))
    p.add_argument("--input-root", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True, help="new aggregate JSON outside Git checkout")
    p.add_argument("--input", action="append", default=[], metavar="NAME=PATH")
    p.add_argument("--authorized-local-inputs", action="store_true",
                   help="confirm authorized local access; not permission to redistribute")
    a = p.parse_args()
    if not a.authorized_local_inputs or os.environ.get("GITHUB_ACTIONS","").lower()=="true":
        p.error("authorized local execution only; no biological replay in hosted CI")
    root = outside(a.input_root)
    out = outside(a.output)
    if not root.is_dir() or out.suffix != ".json" or out.exists():
        p.error("require an existing external input root and a new external JSON output")
    if out.is_relative_to(root):
        p.error("keep output separate from the immutable input directory")
    expected = ("analysis", "ledger") if a.task in PREDICTIONS else TASKS[a.task][1]
    inputs = parse_inputs(a.input, expected)
    if a.task not in PREDICTIONS:
        fixed_inputs(root)
    # Prediction scripts already authenticate both archive files and exact nested inputs.
    env = environment(root)
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="island-b-local-", dir=out.parent) as tmp:
        pending = Path(tmp)/"aggregate.json"
        run_task(a.task, root, pending, inputs, env, Path(tmp))
        if not isinstance(json.loads(pending.read_text()), dict):
            raise ValueError("aggregate must be a JSON object")
        # No silent replacement of previous results, including a concurrent writer.
        with out.open("xb") as f:
            f.write(pending.read_bytes())
    print("Local aggregate generated; not a data release or approval to submit.")

if __name__ == "__main__":
    main()
