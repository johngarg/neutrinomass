import json
import pytest
from scripts.index_repair_actions import immutable,stage_spec,execute,ref
from neutrinomass.database.checkpoints import atomic_json


def test_action_inputs_cannot_change_between_continuations(tmp_path):
    path=tmp_path/'spec.json';data=dict(evidence={'path':'result','sha256':'original'})
    assert immutable(path,data)==data and immutable(path,data)==data
    with pytest.raises(ValueError,match='INPUT_CHANGED'):immutable(path,dict(evidence={'path':'result','sha256':'changed'}))
    assert json.loads(path.read_text())==data


def test_dynamic_admission_spec_binds_complete_evidence(tmp_path):
    destination=tmp_path/'census';root=tmp_path/'repair'
    for path in (destination/'acceptance/gate.json',destination/'validated-reuse.json',root/'acceptance/repair-acceptance.json'):
        atomic_json(path,dict(passed=True))
    settings=dict(repair_root=str(root),destination=str(destination),original_gate={'path':'old','sha256':'old'},
        original_block={'work_id':'old_failure'},producer_commit='tested',ledger='ledger.json')
    spec=stage_spec('admit',settings)
    assert spec['gate']==ref(destination/'acceptance/gate.json') and spec['original_block']==settings['original_block']
    (destination/'acceptance/gate.json').unlink()
    with pytest.raises(FileNotFoundError):stage_spec('admit',settings)


def test_action_rejects_unfrozen_producer_before_publication(tmp_path,monkeypatch):
    from scripts import index_repair_actions as actions
    path=tmp_path/'settings.json';atomic_json(path,dict(producer_commit='tested'))
    monkeypatch.setattr(actions,'runtime_provenance',lambda:dict(source_commit='other',dirty_worktree=False))
    with pytest.raises(ValueError,match='PRODUCER_CHANGED'):execute('execution',ref(path),None)
