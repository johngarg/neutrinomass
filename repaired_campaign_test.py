import json
import pytest
from scripts import run_repaired_campaign as driver
from neutrinomass.database.checkpoints import atomic_json
from neutrinomass.database.work_queue import WorkQueue


def test_scale_up_requires_new_completed_work_terminal_allocation_and_headroom(tmp_path,monkeypatch):
    root=tmp_path/'controller';root.mkdir();config_path=tmp_path/'production.json'
    config=dict(root=str(tmp_path/'production'),queue=str(tmp_path/'queue.sqlite3'),source_commit='tested',worker_limit=1)
    atomic_json(config_path,config);queue=WorkQueue(config['queue']);queue.add('unit',{},phase='production',seed=0)
    config_ref=str(config_path.resolve());state={'jobs':{}};called=[]
    monkeypatch.setattr(driver,'resource_gate',lambda *a:called.append(a) or dict(headroom_verified=True))
    driver.maybe_scale(config_path,config,state,0,root)
    assert not called and json.loads(config_path.read_text())['worker_limit']==1
    state['jobs']['work']=dict(queue_config=config_ref,command='work',job_id='123',status='submitted')
    driver.maybe_scale(config_path,config,state,0,root);assert not called
    state['jobs']['work'].update(allocated_core_seconds=10,status='COMPLETED',failure_class=None)
    driver.maybe_scale(config_path,config,state,0,root);assert not called
    queue.claim('123',phase='production',seed=0);queue.finish('unit','123',dict(report='verified'))
    driver.maybe_scale(config_path,config,state,0,root)
    assert called and json.loads(config_path.read_text())['worker_limit']==4
    proof=json.loads((root/'scaling.json').read_text());assert proof['first_worker_jobs']==['123'] and proof['completed_units']==1
    driver.maybe_scale(config_path,json.loads(config_path.read_text()),state,0,root)
    assert len(called)==1


def test_scaling_cannot_start_at_four_or_follow_a_failed_first_batch(tmp_path):
    root=tmp_path/'controller';root.mkdir();path=tmp_path/'config.json';config=dict(source_commit='tested',worker_limit=4)
    with pytest.raises(ValueError,match='ONE_WORKER'):driver.maybe_scale(path,config,{'jobs':{}},0,root)
    config['worker_limit']=1
    ledger=dict(jobs={'bad':dict(queue_config=str(path),command='work',allocated_core_seconds=10,status='FAILED',failure_class='scientific')})
    with pytest.raises(ValueError,match='FIRST_BATCH_FAILED'):driver.maybe_scale(path,config,ledger,0,root)
