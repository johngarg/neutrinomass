import fcntl,json
import pytest
from pathlib import Path
from scripts.prepare_index_reuse import prepare
from neutrinomass.database.planning import generation_plan
from neutrinomass.database.checkpoints import CheckpointStore,atomic_json,digest_file,WorkBudget,BudgetExpired
from neutrinomass.database.validated_reuse import approved_reuse


def test_preparation_preserves_producer_is_repeatable_and_locks(tmp_path):
    old=tmp_path/'old';new=tmp_path/'new';old.mkdir()
    contract=dict(source_commit='old',operator='1',hash_seed='0',input_hash='abc',historical_sha256='legacy')
    atomic_json(old/'plan.json',dict(contract=contract,units=generation_plan('1')))
    directory=old/'units/00000000/generation'
    with CheckpointStore(directory,dict(contract,algorithm='generation-v1')) as store:
        artifact=store.publish_lines(['record']);store.save({'cursor':1},artifacts={'output':artifact},complete=True)
    def ref(p):return dict(path=str(p),sha256=digest_file(p))
    approval=tmp_path/'approval.json';atomic_json(approval,dict(passed=True,target_source_commit='new',assignment_size=256,
        operators=[dict(root=str(old),operator='1',seed=0,reason='EXACT_REPLAY',plan=ref(old/'plan.json'),stages={'units/00000000/generation':ref(directory/'checkpoint.json')})]))
    with pytest.raises(BudgetExpired):
        prepare(ref(approval),new,{'source_commit':'new','hash_seed':'0'},budget=WorkBudget(fault_after=1))
    result=prepare(ref(approval),new,{'source_commit':'new','hash_seed':'0'},budget=WorkBudget())
    assert prepare(ref(approval),new,{'source_commit':'new','hash_seed':'0'})==result
    target=new/'seed-0/1/units/00000000/generation'
    assert (directory/'checkpoint.json').read_bytes()==(target/'checkpoint.json').read_bytes()
    generation_contract=json.loads((new/'seed-0/1/plan.json').read_text())['contract']
    assert generation_contract==dict(source_commit='new',operator='1',hash_seed='0',input_hash='abc')
    with approved_reuse(result['path'],source_commit='new'):
        with CheckpointStore(target,dict(generation_contract,algorithm='generation-v1')) as store:
            assert store.state['contract']['source_commit']=='old' and store.read_only
            assert store.state['contract']['historical_sha256']=='legacy'
    with (new/'reuse-preparation.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        with pytest.raises(BlockingIOError):prepare(ref(approval),new,{'source_commit':'new'})


def test_amplitude_audit_rejects_possible_internal_name_capture():
    from scripts.audit_index_reuse import amplitude_names_safe
    assert amplitude_names_safe({'terms':[[{'indices':['c_0','-c_0','i1_']}]]})
    assert not amplitude_names_safe({'terms':[[{'indices':['c7_','-c7_']}]]})
    assert not amplitude_names_safe({'terms':[[{'indices':['_c7','-c7_']}]]})
    assert amplitude_names_safe({'terms':[[{'indices':['g7_','-g7_']}]]})


def test_artifact_audit_resumes_and_rejects_corruption(tmp_path):
    from scripts.audit_index_reuse import audit
    from neutrinomass.database.checkpoints import WorkBudget,BudgetExpired
    root=tmp_path/'old';op=root/'seed-0/1';op.mkdir(parents=True)
    contract=dict(source_commit='old',operator='1',hash_seed='0')
    atomic_json(op/'plan.json',dict(contract=contract,units=generation_plan('1')))
    directories=['structural','units/00000000/generation']
    for name in directories:
        with CheckpointStore(op/name,dict(contract,algorithm=name)) as store:
            record=json.dumps({'terms':[[{'indices':['c_0','-c_0']}]]})
            output=store.publish_lines([record]);store.save({},artifacts={'output':output},complete=True)
    interrupted=tmp_path/'interrupted'
    with pytest.raises(BudgetExpired):
        audit([root],interrupted,old_commit='old',budget=WorkBudget(fault_after=1))
    resumed=audit([root],interrupted,old_commit='old',budget=WorkBudget())
    continuous=audit([root],tmp_path/'continuous',old_commit='old',budget=WorkBudget())
    assert resumed==continuous and len(resumed['operators'][0]['stages'])==2
    (op/directories[-1]/output['path']).write_bytes(b'truncated')
    with pytest.raises(ValueError,match='Damaged'):
        audit([root],tmp_path/'corrupt',old_commit='old',budget=WorkBudget())


def test_fresh_campaign_reuse_requires_accepted_report_and_complete_stages(tmp_path):
    from scripts.prepare_index_campaign import fresh_candidate,ref
    from neutrinomass.database.pipeline import run_operator
    root=tmp_path/'fresh';historical=Path(__file__).parent/'tests/fixtures/historical/op_1.dat'
    run_operator('1',historical,root,dict(source_commit='tested',hash_seed='0'))
    with pytest.raises(ValueError,match='NOT_ACCEPTED'):
        fresh_candidate(root,'1',0,{'evidence':[]},'tested',digest_file(historical))
    acceptance={'evidence':[ref(root/'report.json')]}
    candidate=fresh_candidate(root,'1',0,acceptance,'tested',digest_file(historical))
    assert candidate['stages'] and 'publication' not in candidate['stages']
    path=root/'structural/checkpoint.json';state=json.loads(path.read_text());state['complete']=False;atomic_json(path,state)
    with pytest.raises(ValueError,match='INCOMPLETE'):
        fresh_candidate(root,'1',0,acceptance,'tested',digest_file(historical))
