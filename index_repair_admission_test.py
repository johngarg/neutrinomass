import json
from pathlib import Path
import pytest
from scripts.admit_index_campaign import admit
from neutrinomass.database.validated_reuse_test import fixture
from neutrinomass.database.campaign import CampaignLedger
from neutrinomass.database.checkpoints import atomic_json,digest_file


def setup(tmp_path):
    _,_,_,manifest,_=fixture(tmp_path)
    def ref(p):return dict(path=str(p),sha256=digest_file(p))
    original=tmp_path/'old-gate.json';atomic_json(original,dict(passed=True,producer_commit='old'))
    acceptance=tmp_path/'accepted.json';atomic_json(acceptance,dict(passed=True,target_source_commit='new',evidence=[]))
    gate=tmp_path/'gate.json';atomic_json(gate,dict(passed=True,producer_commit='new',repair_acceptance=ref(acceptance),
        original_gate=ref(original),reuse_manifest=ref(manifest),validator_sha256=digest_file(Path(__file__).parent/'scripts/validate_index_repair.py')))
    ledger=CampaignLedger(tmp_path/'ledger.json');block=dict(work_id='original-scientific-failure')
    with ledger.transaction() as state:state.update(production_gate=dict(ref(original),producer_commit='old'),submission_block=block)
    spec=dict(gate=ref(gate),acceptance=ref(acceptance),original_gate=ref(original),reuse_manifest=ref(manifest),producer_commit='new',
        original_block=block,ledger=str(ledger.path),output=str(tmp_path/'admission.json'))
    return spec,ledger


def test_admission_preserves_block_history_and_is_idempotent(tmp_path):
    spec,ledger=setup(tmp_path);result=admit(spec)
    assert admit(spec)==result
    state=ledger.summary();assert not state.get('submission_block') and state['production_gate']['producer_commit']=='new'
    assert state['resolved_submission_blocks']==[result] and result['original_block']==spec['original_block']
    with ledger.transaction() as state:state['submission_block']=dict(work_id='new-failure')
    with pytest.raises(ValueError,match='STATE_CHANGED'):admit(spec)
    assert ledger.summary()['submission_block']['work_id']=='new-failure'


def test_admission_rejects_changed_block_and_budget_exhaustion(tmp_path):
    spec,ledger=setup(tmp_path)
    with ledger.transaction() as state:state['submission_block']=dict(work_id='different-failure')
    with pytest.raises(ValueError,match='BLOCK_CHANGED'):admit(spec)
    with ledger.transaction() as state:
        state['submission_block']=spec['original_block'];state['jobs']['overspend']=dict(phase='validation',allocated_core_seconds=226*3600,reserved_core_seconds=226*3600)
    with pytest.raises(ValueError,match='BUDGET_EXHAUSTED'):admit(spec)
    assert ledger.summary()['submission_block']==spec['original_block']
