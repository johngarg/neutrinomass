import pytest
from scripts import run_index_repair as driver
from neutrinomass.database.checkpoints import atomic_json,digest_file
from neutrinomass.database.campaign import CampaignLedger


def test_repair_driver_waits_for_proof_and_stops_on_a_different_failure(tmp_path,monkeypatch):
    ledger=CampaignLedger(tmp_path/'ledger.json');block=dict(work_id='original')
    with ledger.transaction() as state:state['submission_block']=block
    config=tmp_path/'metadata.json';atomic_json(config,dict(ledger=str(ledger.path),queue=str(tmp_path/'meta.sqlite3')))
    proof=tmp_path/'proof.json';source=tmp_path/'source.py';source.write_text('immutable')
    chain=dict(orchestrator_sources=[dict(path=str(source),sha256=digest_file(source))],metadata_config=str(config),
        repair_submission_block=block,fresh_queue=str(tmp_path/'fresh.sqlite3'),actions=[dict(id='validate',
        requires=[dict(path=str(proof),values={'passed':True})],specification={'phase':'validation'})])
    monkeypatch.setattr(driver,'reconcile',lambda *a:None);calls=[]
    monkeypatch.setattr(driver,'external',lambda *a:calls.append(a) or 'running')
    assert driver.step(chain)['status']=='awaiting-required-evidence' and not calls
    atomic_json(proof,dict(passed=False))
    with pytest.raises(ValueError,match='EVIDENCE_FAILED'):driver.step(chain)
    atomic_json(proof,dict(passed=True));assert driver.step(chain)==dict(status='running',stage='validate')
    with ledger.transaction() as state:state['submission_block']=dict(work_id='new-scientific-failure')
    with pytest.raises(ValueError,match='NEW_SUBMISSION_BLOCK'):driver.step(chain)
    assert len(calls)==1
    source.write_text('edited')
    with pytest.raises(ValueError,match='REFERENCE_CHANGED'):driver.step(chain)
