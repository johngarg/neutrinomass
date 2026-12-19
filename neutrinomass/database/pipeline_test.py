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


def test_worker_rechecks_archive_and_plan(tmp_path, monkeypatch):
    from neutrinomass.database import pipeline
    from unittest.mock import Mock

    source = tmp_path / "input.dat"
    source.write_bytes(b"first")
    expected = {"1": pipeline.digest_file(source)}
    for name in ("generation_plan", "digest_file"):
        monkeypatch.setattr(pipeline, name, Mock(wraps=getattr(pipeline, name)))
    worker = pipeline.WorkerInputs(expected)
    for _ in range(2):
        worker.prepare("1", source, 2, selected=True)
    assert pipeline.generation_plan.call_count == pipeline.digest_file.call_count == 1
    worker.prepare("1", source, 4, selected=True)
    assert pipeline.generation_plan.call_count == 2
    worker.prepare("1", source, 4, selected=False)
    assert pipeline.digest_file.call_count == 2
    pipeline.WorkerInputs(expected).prepare("1", source, 4, selected=True)
    assert pipeline.digest_file.call_count == 3

    replacement = tmp_path / "new"
    replacement.write_bytes(b"other")
    replacement.replace(source)
    for inputs in (worker, pipeline.WorkerInputs(expected)):
        with pytest.raises(ValueError, match="HISTORICAL_INPUT_HASH_MISMATCH"):
            inputs.prepare("1", source, 4, selected=True)


def test_unchanged_worker_input_does_not_authorise_modified_plan(tmp_path):
    from neutrinomass.database.pipeline import WorkerInputs, digest_file

    source = tmp_path / "input.dat"
    source.write_bytes(b"")
    inputs = WorkerInputs({"1": digest_file(source)})
    folder = tmp_path / "worker"
    options = dict(inputs=inputs, stage="generation", unit=0, resume=True)
    run_operator("1", source, folder, {}, **options)
    (folder / "plan.json").write_text("{}")
    with pytest.raises(ValueError, match="Incompatible operator execution plan"):
        run_operator("1", source, folder, {}, **options)
