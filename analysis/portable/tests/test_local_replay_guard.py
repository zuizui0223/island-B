"""Synthetic runner tests; never inspect real inputs."""
import importlib.util
from pathlib import Path
import pytest

p=Path(__file__).resolve().parents[2]/"replay_b.py"
spec=importlib.util.spec_from_file_location("b_replay",p)
r=importlib.util.module_from_spec(spec)
spec.loader.exec_module(r)

def test_no_checkout_data():
    with pytest.raises(ValueError):
        r.outside(r.REPO/"protected.csv")

def test_no_missing_or_duplicate_named_inputs(tmp_path):
    f=tmp_path/"toy.json"; f.write_text("{}")
    with pytest.raises(ValueError):
        r.parse_inputs([],("prior",))
    with pytest.raises(ValueError):
        r.parse_inputs([f"prior={f}",f"prior={f}"],("prior",))
    assert r.parse_inputs([f"prior={f}"],("prior",))=={"prior":f}

def test_fails_closed_on_wrong_frozen_bytes(tmp_path):
    p=tmp_path/next(iter(r.FIXED))
    p.parent.mkdir(parents=True); p.write_bytes(b"toy")
    with pytest.raises(ValueError,match="nonidentical"):
        r.fixed_inputs(tmp_path)

def test_same_k_generates_both_replays(monkeypatch,tmp_path):
    calls=[]
    monkeypatch.setattr(r,"run",lambda script,args,env:calls.append((script.name,list(map(str,args)))))
    r.run_task("same-k",tmp_path,tmp_path/"new.json",{"old-richness":tmp_path/"r.json","old-shapley":tmp_path/"s.json"},{},tmp_path)
    assert [x[0] for x in calls]==["run_fd_genus_richness_rare_volume.py","run_fd_genus_shapley_functional_volume.py","run_island_b_same_k_identity.py"]
    assert "--replay-richness" in calls[2][1] and "--replay-shapley" in calls[2][1]
