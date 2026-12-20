import json
from pathlib import Path

import pytest

import erratum_worker as worker
from neutrinomass.database.checkpoints import WorkBudget
from neutrinomass.database.work_queue import WorkQueue


@pytest.fixture
def campaign(tmp_path, monkeypatch):
    config=dict(queue=str(tmp_path/"queue.sqlite3"),phase="validation",root=str(tmp_path/"run"),
                assignment_size=2,operators=["1"],seeds=[0],_sha256="test")
    provenance={key:None for key in ("source_commit","dirty_worktree","working_tree_digest",
        "lockfile_sha256","dependencies","python_version")}
    provenance.update(source_commit="tested",hash_seed="0")
    monkeypatch.setenv("SLURM_JOB_ID","test-worker")
    monkeypatch.setenv("SLURM_TMPDIR",str(tmp_path))
    monkeypatch.setenv("PYTHONHASHSEED","0")
    return config,provenance


def test_each_worker_reads_one_plan_for_all_units_and_finalisation(campaign, monkeypatch):
    from unittest.mock import Mock
    from neutrinomass.database import pipeline

    config,provenance=campaign
    archive=Path(__file__).parent/"tests/fixtures/historical"
    config.update(seeds=[0,1],historical=str(archive),
                  historical_hashes={"1":worker.digest_file(archive/"op_1.dat")})
    build=Mock(wraps=worker.generation_plan)
    monkeypatch.setattr(worker,"generation_plan",build)
    worker.prepare(config,provenance)
    build.assert_called_once_with("1",2)
    root=Path(config["root"])
    prepared=json.loads((root/"prepared.json").read_text())
    paths=[root/f"seed-{seed}/1/plan.json" for seed in config["seeds"]]
    for seed,path in enumerate(paths):
        assert json.loads(path.read_text())["contract"]["hash_seed"]==str(seed)
        assert prepared["plan_sha256"][str(seed)]["1"]==worker.digest_file(path)

    def unexpected_build(*args):
        pytest.fail("A worker rebuilt the generation plan")
    monkeypatch.setattr(worker,"generation_plan",unexpected_build)
    monkeypatch.setattr(pipeline,"generation_plan",unexpected_build)
    reads=[]
    original_open=Path.open
    def track_open(path,*args,**kwargs):
        if path.name=="plan.json":
            reads.append(path)
        return original_open(path,*args,**kwargs)
    monkeypatch.setattr(Path,"open",track_open)
    for seed,path in enumerate(paths):
        monkeypatch.setenv("PYTHONHASHSEED",str(seed))
        assert worker.work(config,dict(provenance,hash_seed=str(seed)))==0
        report=json.loads((path.parent/"report.json").read_text())
        assert report["historical"]["reproduced"]==3
        assert report["stage_manifest"]["plan"]["sha256"]==prepared["plan_sha256"][str(seed)]["1"]
    assert reads==paths


def test_worker_rejects_changed_plan_before_first_claim_runs(campaign):
    config,provenance=campaign
    worker.prepare(config,provenance)
    path=Path(config["root"])/"seed-0/1/plan.json"
    plan=json.loads(path.read_text())
    plan["units"].reverse()
    path.write_text(json.dumps(plan))
    with pytest.raises(ValueError,match="changed since preparation"):
        worker.work(config,provenance)
    assert not (path.parent/"units").exists()
    with pytest.raises(ValueError,match="Incompatible operator execution plan"):
        worker.prepare(config,provenance)
    assert json.loads(path.read_text())==plan


def test_new_worker_rechecks_plan_on_continuation(campaign,monkeypatch):
    config,provenance=campaign
    worker.prepare(config,provenance)
    path=Path(config["root"])/"seed-0/1/plan.json"
    monkeypatch.setattr(worker,"WorkBudget",lambda seconds: WorkBudget(seconds,fault_after=1))
    assert worker.work(config,provenance)==75
    path.write_text("{}")
    monkeypatch.setenv("SLURM_JOB_ID","restarted-worker")
    with pytest.raises(ValueError,match="changed since preparation"):
        worker.work(config,provenance)


def test_worker_rejects_plan_replaced_between_claims(campaign,monkeypatch):
    config,provenance=campaign
    worker.prepare(config,provenance)
    root=Path(config["root"])/"seed-0/1"
    original=worker.run_operator
    def replace_after_first(*args,**kwargs):
        result=original(*args,**kwargs)
        if kwargs["unit"]==0:
            (root/"plan.json").write_text("{}")
        return result
    monkeypatch.setattr(worker,"run_operator",replace_after_first)
    with pytest.raises(ValueError,match="Incompatible operator execution plan"):
        worker.work(config,provenance)
    assert (root/"units/00000000/structural/checkpoint.json").exists()
    assert not (root/"units/00000001").exists()


def test_worker_rejects_wrong_preparation_or_runtime(campaign):
    config,provenance=campaign
    worker.prepare(config,provenance)
    with pytest.raises(ValueError,match="Incompatible queue preparation"):
        worker.work(dict(config,assignment_size=4),provenance)
    with pytest.raises(ValueError,match="Incompatible operator execution plan"):
        worker.work(config,dict(provenance,python_version="changed"))


def test_queue_verifies_the_archive_only_when_comparing(campaign):
    config,provenance=campaign
    worker.prepare(config,provenance)
    config.update(historical=str(Path(__file__).parent/"tests/fixtures/historical"),
                  historical_hashes={"1":"wrong"})
    with pytest.raises(ValueError,match="HISTORICAL_INPUT_HASH_MISMATCH"):
        worker.work(config,provenance)
    summary=WorkQueue(config["queue"]).summary()
    assert [row["id"] for row in summary["blocked"]]==["1/seed-0/finalise"]
    root=Path(config["root"])/"seed-0/1"
    assert json.loads((root/"global-lagrangians/checkpoint.json").read_text())["complete"]
    assert not (root/"historical").exists()
    assert not (root/"report.json").exists()
