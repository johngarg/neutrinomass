import json
from pathlib import Path
import pytest

from neutrinomass.database.pipeline import run_operator
from neutrinomass.database.checkpoints import WorkBudget,BudgetExpired
from rebuild_completion_database import stable_report_data


def test_complete_staged_operator_matches_recovered_run(tmp_path):
    historical=Path(__file__).resolve().parents[2]/"tests/fixtures/historical/op_1.dat"
    contract=dict(hash_seed="0",test="staged-pipeline")
    full=run_operator("1",historical,tmp_path/"full",contract,assignment_size=2)
    with pytest.raises(BudgetExpired):
        run_operator("1",historical,tmp_path/"resumed",contract,assignment_size=2,
                     budget=WorkBudget(fault_after=5))
    recovered=run_operator("1",historical,tmp_path/"resumed",contract,assignment_size=2,resume=True)
    assert stable_report_data(full) == stable_report_data(recovered)
    assert recovered["records"]["generator"] == 8
    assert recovered["exact_classes"]["all"] == recovered["global_lagrangians"] == 3
    assert recovered["historical"]["reproduced"] == 3
    assert recovered["historical"]["missing"] == 0
    assert run_operator("1",historical,tmp_path/"resumed",contract,assignment_size=2,resume=True) == recovered


def test_worker_reuses_only_matching_plans(tmp_path, monkeypatch):
    from neutrinomass.database import pipeline
    from unittest.mock import Mock

    generate = Mock(wraps=pipeline.generation_plan)
    monkeypatch.setattr(pipeline, "generation_plan", generate)
    worker = pipeline.WorkerInputs()
    plan = worker.plan("1", 2, selected=True)
    assert worker.plan("1", 2, selected=True) is plan
    assert generate.call_count == 1
    worker.plan("1", 4, selected=True)
    worker.plan("1", 4, selected=False)
    assert generate.call_count == 3

    options = dict(inputs=worker, stage="generation", unit=0, resume=True)
    run_operator("1", None, tmp_path, {}, **options)
    (tmp_path/"plan.json").write_text("{}")
    with pytest.raises(ValueError, match="Incompatible operator execution plan"):
        run_operator("1", None, tmp_path, {}, **options)


def test_archive_is_only_required_by_comparison(tmp_path, monkeypatch):
    from neutrinomass.database import pipeline, rebuild

    root = tmp_path/"run"
    missing = tmp_path/"missing.dat"
    source = Path(__file__).resolve().parents[2]/"tests/fixtures/historical/op_1.dat"
    expected = pipeline.digest_file(source)
    options = dict(resume=True, inputs=pipeline.WorkerInputs(), assignment_size=2)
    with pytest.raises(BudgetExpired):
        run_operator("1", None, root, {}, stage="generation", budget=WorkBudget(fault_after=1), **options)
    for stage in ("generation", "decoded", "local-reduction", "structural", "amplitudes", "global-lagrangians"):
        result = run_operator("1", missing, root, {}, stage=stage, expected_historical_sha256="wrong", **options)
        assert result["complete"]
    saved = {p: p.read_bytes() for p in [root/"plan.json", *root.rglob("checkpoint.json")]}
    assert all("historical_sha256" not in json.loads(data)["contract"] for data in saved.values())

    def unexpected_generation(*args, **kwargs):
        pytest.fail("A comparison re-entered the completion generator")
    monkeypatch.setattr(rebuild, "completion_stream", unexpected_generation)
    with pytest.raises(ValueError, match="requires an archive"):
        run_operator("1", None, root, {}, **options)
    with pytest.raises(FileNotFoundError):
        run_operator("1", missing, root, {}, **options)
    with pytest.raises(ValueError, match="HISTORICAL_INPUT_HASH_MISMATCH"):
        run_operator("1", source, root, {}, expected_historical_sha256="wrong", **options)
    assert not (root/"historical").exists()
    assert not (root/"report.json").exists()

    first = run_operator("1", source, root, {}, expected_historical_sha256=expected, **options)
    published = (root/"report.json").read_bytes()
    assert first["historical"]["reproduced"] == 3
    for stage in ("historical", "historical-reduction", "coverage", "publication"):
        assert json.loads((root/stage/"checkpoint.json").read_text())["contract"]["historical_sha256"] == expected
    other = tmp_path/"other.dat"
    other.write_bytes(source.read_bytes()+b"\n")
    with pytest.raises(ValueError, match="HISTORICAL_INPUT_HASH_MISMATCH"):
        run_operator("1", other, root, {}, expected_historical_sha256=expected, **options)
    with pytest.raises(ValueError, match="Incompatible checkpoint contract"):
        run_operator("1", other, root, {}, **options)
    alternate = tmp_path/"comparison"
    second = run_operator("1", other, root, {}, comparison_dir=alternate, **options)
    assert second["historical"]["artifact"]["sha256"] == pipeline.digest_file(other)
    assert second["completion_digests"] == first["completion_digests"]
    assert second["historical"]["reproduced"] == first["historical"]["reproduced"]
    assert json.loads((alternate/"report.json").read_text()) == second
    assert (root/"report.json").read_bytes() == published
    assert all(p.read_bytes() == data for p, data in saved.items())


def test_archive_replaced_during_verification_is_rejected(tmp_path, monkeypatch):
    from neutrinomass.database import stages
    from neutrinomass.database.checkpoints import digest_file

    path = tmp_path/"op_1.dat"
    path.write_bytes(b"first")
    expected = digest_file(path)
    original = stages.input_contract
    def replace_after_hash(paths):
        actual = original(paths)
        replacement = tmp_path/"other"
        replacement.write_bytes(b"other")
        replacement.replace(path)
        return actual
    monkeypatch.setattr(stages, "input_contract", replace_after_hash)
    with pytest.raises(ValueError, match="HISTORICAL_INPUT_HASH_MISMATCH"):
        stages.normalize_historical("1", path, tmp_path/"historical", {}, expected_sha256=expected)
    assert not (tmp_path/"historical").exists()
