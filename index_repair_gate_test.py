import json
from pathlib import Path
import pytest
from neutrinomass.database.checkpoints import atomic_json,CheckpointStore,digest_file
from neutrinomass.database.planning import generation_plan
from scripts.prepare_index_reuse import prepare
from scripts.validate_index_repair import check_tests,reference,verify_reused_tree,scientific_source_agreement


def test_reuse_gate_requires_actual_approved_complete_tree(tmp_path):
    old=tmp_path/'old';old.mkdir();contract=dict(source_commit='old',operator='1',hash_seed='0')
    atomic_json(old/'plan.json',dict(contract=contract,units=generation_plan('1')))
    with CheckpointStore(old/'structural',dict(contract,algorithm='physical')) as store:
        a=store.publish_lines(['record']);store.save({},artifacts={'output':a},complete=True)
    approval=tmp_path/'approval.json';atomic_json(approval,dict(passed=True,target_source_commit='new',assignment_size=256,
        operators=[dict(root=str(old),operator='1',seed=0,reason='EXACT_REPLAY',plan=reference(old/'plan.json'),
        stages={'structural':reference(old/'structural/checkpoint.json')})]))
    new=tmp_path/'new';manifest=prepare(reference(approval),new,dict(source_commit='new',hash_seed='0'))
    root=new/'seed-0/1';assert verify_reused_tree(root,'new',manifest['path'])==dict(stages=1,reused_stages=1)
    (root/'structural'/a['path']).write_bytes(b'truncated')
    with pytest.raises(ValueError,match='Damaged'):verify_reused_tree(root,'new',manifest['path'])


def test_full_test_certificate_binds_junit_seed_host_and_source(tmp_path):
    xml=tmp_path/'seed-0.xml';xml.write_text('<testsuites><testsuite tests="391" failures="0" errors="0" skipped="0"/></testsuites>')
    path=tmp_path/'seed-0.json';data=dict(passed=True,tests=391,junit_sha256=digest_file(xml),environment=dict(source_commit='new',dirty_worktree=False,hash_seed='0',python_version='3.11.3',slurm_job_id='123'))
    atomic_json(path,data);assert check_tests(reference(path),producer='new',host='spartan')=='0'
    with pytest.raises(ValueError,match='SOURCE'):check_tests(reference(path),producer='other',host='spartan')
    data['environment']['slurm_job_id']=None;atomic_json(path,data)
    with pytest.raises(ValueError,match='SLURM'):check_tests(reference(path),producer='new',host='spartan')
    data['environment']['slurm_job_id']='123';atomic_json(path,data);xml.write_text('<testsuites/>')
    with pytest.raises(ValueError,match='JUNIT'):check_tests(reference(path),producer='new',host='spartan')


def test_pilot_source_bridge_rejects_unreviewed_scientific_changes(tmp_path):
    old=tmp_path/'old';new=tmp_path/'new'
    for root in (old,new):
        p=root/'neutrinomass/completions';p.mkdir(parents=True);(p/'amplitudes.py').write_text('original')
    assert len(scientific_source_agreement(old,new))==2
    (new/'neutrinomass/completions/amplitudes.py').write_text('changed')
    with pytest.raises(ValueError,match='SOURCE_CHANGED'):scientific_source_agreement(old,new)
    (new/'neutrinomass/completions/amplitudes.py').write_text('original')
    (new/'neutrinomass/completions/new_physics.py').write_text('new')
    with pytest.raises(ValueError,match='NEW_SCIENTIFIC_MODULE'):scientific_source_agreement(old,new)


def test_raw_unit_comparison_reads_generation_wrappers_and_resumes(tmp_path):
    from scripts.validate_index_repair import ordered_raw_generation,compare_saved_generation
    from neutrinomass.database.stages import generate_unit,output_paths
    from neutrinomass.database.checkpoints import WorkBudget,BudgetExpired
    from neutrinomass.database.resumable_reduction import lines_from_paths
    old=tmp_path/'old';new=tmp_path/'new';plan=generation_plan('1')
    sides=[]
    for root,commit in ((old,'old'),(new,'new')):
        contract=dict(source_commit=commit,operator='1',hash_seed='0')
        atomic_json(root/'plan.json',dict(contract=contract,units=plan))
        stage=root/'units/00000000/generation';s=generate_unit('1',plan[0],stage,contract)
        sides.append([reference(p) for p in output_paths(stage,s)])
    # Checkpoint segmentation must not change the comparison.
    with pytest.raises(BudgetExpired):ordered_raw_generation(sides,tmp_path/'compare',{},WorkBudget(fault_after=1))
    result=ordered_raw_generation(sides,tmp_path/'compare',{},WorkBudget())
    assert result['agreement'] and result['compared_pairs']>0
    count=compare_saved_generation(old,new,tmp_path/'saved',{},WorkBudget(),expected_units=1)
    assert count['records']==result['compared_pairs'] and count['units']==1
