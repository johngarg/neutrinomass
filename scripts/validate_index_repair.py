"""Fail-closed evidence checks for the index repair and renewed 71p gate.

Run exact comparisons in Slurm with the frozen producer on PYTHONPATH. This
validator records its own hash separately from the scientific producer.
"""
import argparse
import json
import os
import subprocess
from pathlib import Path
from xml.etree import ElementTree

from neutrinomass.database.checkpoints import CheckpointStore,WorkBudget,BudgetExpired,atomic_json,digest_file
from neutrinomass.database.provenance import runtime_provenance,scientific_contract
from neutrinomass.database.validated_reuse import approved_reuse,verified
from neutrinomass.database.pipeline import artifact_path
from neutrinomass.database.stages import output_paths
from neutrinomass.database.resumable_reduction import lines_from_paths
from neutrinomass.database.campaign import CampaignLedger
from neutrinomass.database.work_queue import WorkQueue
from scripts.validate_71p_gate import (require,verify_reference,identical_artifacts,
    ordered_seed_agreement,compare_seed_artifacts,report_gate,resource_gate,recovery_gate,verify_tree)
from rebuild_completion_database import stable_report_data


def reference(path):
    path=Path(path).resolve()
    return dict(path=str(path),sha256=digest_file(path))


def check_tests(ref,*,producer,host,minimum=391):
    path=verified(ref);data=json.loads(path.read_text());env=data['environment']
    require(data.get('passed') is True and data['tests']>=minimum,'REPAIR_TESTS_INCOMPLETE')
    require(env['source_commit']==producer and not env['dirty_worktree'],'REPAIR_TEST_SOURCE_CHANGED')
    require(env['hash_seed'] in {'0','1'},'REPAIR_TEST_SEED_MISSING')
    require(env['python_version']==('3.11.3' if host=='spartan' else '3.11.18'),'REPAIR_TEST_INTERPRETER_CHANGED')
    if host=='spartan':require(bool(env['slurm_job_id']),'REPAIR_TEST_NOT_IN_SLURM')
    xml=path.with_suffix('.xml');require(digest_file(xml)==data['junit_sha256'],'REPAIR_JUNIT_CHANGED')
    suites=ElementTree.parse(xml).getroot().findall('testsuite')
    require(sum(int(s.attrib['tests']) for s in suites)==data['tests'] and
            all(not any(int(s.attrib[k]) for k in ('errors','failures','skipped')) for s in suites),
            'REPAIR_JUNIT_NOT_PASSED')
    return env['hash_seed']


def compare_controls(root,directory,contract,budget):
    expected={'1':(3,3),'D3':(5,4),'D5b':(44,30),'D20':(279,129)};result={}
    for operator,(physical,historical) in expected.items():
        paths=[Path(root)/f'seed-{seed}'/operator/'report.json' for seed in (0,1)]
        reports=[json.loads(p.read_text()) for p in paths]
        for report in reports:
            require(report['source_commit']==contract['source_commit'] and
                    report['exact_classes']['all']==physical and report['historical']['reproduced']==historical and
                    report['historical']['missing']==0 and not report['historical']['amplitude_unsupported'],
                    'REPAIR_CONTROL_CHANGED')
            for artifact in report['artifacts'].values():verify_reference(artifact)
        require(stable_report_data(reports[0])==stable_report_data(reports[1]),'REPAIR_CONTROL_SEED_CHANGED')
        exact,global_=compare_seed_artifacts(reports,directory/operator,contract,budget)
        generated=ordered_seed_agreement([r['artifacts']['generator'] for r in reports],
            directory/operator/'generation',contract,'physical',budget)
        require(generated['agreement'] and generated['compared_pairs']==reports[0]['records']['generator'],
                'REPAIR_GENERATION_ORDER_CHANGED')
        result[operator]=dict(reports=[reference(p) for p in paths],physical=exact,global_lagrangians=global_,generation=generated)
    return result


def compare_saved_generation(old_root,new_root,directory,contract,budget,*,expected_units):
    old_root=Path(old_root);new_root=Path(new_root)
    old_plan=json.loads((old_root/'plan.json').read_text());new_plan=json.loads((new_root/'plan.json').read_text())
    require(old_plan['units']==new_plan['units'],'REPAIR_ASSIGNMENT_PLAN_CHANGED')
    rows=[]
    for ordinal,selection in enumerate(old_plan['units']):
        old=old_root/'units'/f'{ordinal:08d}'/'generation';new=new_root/'units'/f'{ordinal:08d}'/'generation'
        if not (old/'checkpoint.json').exists():continue
        a=json.loads((old/'checkpoint.json').read_text())
        if not a['complete']:continue
        b=json.loads((new/'checkpoint.json').read_text());refs=[]
        require(b['complete'] and a['contract']['selection']==b['contract']['selection']==selection,'REPAIR_UNIT_INCOMPLETE')
        for stage,state in ((old,a),(new,b)):
            with CheckpointStore(stage,state['contract']) as store:
                refs.append([reference(path) for path in output_paths(stage,store.state)])
        if len(refs[0])==len(refs[1]) and all(identical_artifacts(pair) for pair in zip(*refs)):
            count=a['progress']['records'];require(count==b['progress']['records'],'REPAIR_RAW_COUNT_CHANGED')
            compared=dict(agreement=True,compared_pairs=count,method='identical-serialized-bytes')
        else:
            compared=ordered_raw_generation(refs,directory/f'{ordinal:08d}',contract,budget)
            require(compared['agreement'] and compared['compared_pairs']==a['progress']['records']==b['progress']['records'],
                    'REPAIR_ORDERED_GENERATION_CHANGED')
        rows.append(dict(unit=ordinal,comparison=compared,inputs=refs))
    require(len(rows)==expected_units,'REPAIR_SAVED_UNIT_COVERAGE_CHANGED')
    return dict(passed=True,units=len(rows),records=sum(r['comparison']['compared_pairs'] for r in rows),comparisons=rows)


def ordered_raw_generation(references,directory,contract,budget):
    """Compare wrapped raw records, independent of checkpoint chunk boundaries."""
    from itertools import zip_longest
    from neutrinomass.database.serialization import loads_completion
    from neutrinomass.completions.completions import are_equivalent_completions
    paths=[[verified(ref) for ref in side] for side in references]
    identity=dict(contract,algorithm='repair-ordered-raw-generation-v1',inputs=references)
    with CheckpointStore(directory,identity) as store:
        if store.state['complete']:return store.state['progress']
        progress=dict(store.state['progress'] or dict(agreement=True,compared_pairs=0,comparisons=0))
        for ordinal,(a,b) in enumerate(zip_longest(*(lines_from_paths(side) for side in paths)),1):
            if ordinal<=progress['compared_pairs']:continue
            require(a is not None and b is not None,'REPAIR_RAW_LENGTH_CHANGED')
            left,right=[loads_completion(json.loads(line)['payload']) for line in (a,b)]
            require(are_equivalent_completions(left,right) and are_equivalent_completions(right,left),
                    'REPAIR_ORDERED_RAW_RECORD_CHANGED: '+str(ordinal))
            progress['compared_pairs']=ordinal;progress['comparisons']+=2
            budget.boundary(lambda:store.save(progress),progress=dict(stage='repair-raw-comparison',**progress))
        store.save(progress,complete=True);return progress


def verify_reused_tree(root,producer,manifest):
    """Check actual copied manifests and payloads against their approved contracts."""
    data=json.loads(Path(manifest).read_text());count=0;reused=0
    base=json.loads((Path(root)/'plan.json').read_text())['contract']
    with approved_reuse(manifest,source_commit=producer):
        for path in sorted(Path(root).rglob('checkpoint.json')):
            state=json.loads(path.read_text());require(state['complete'],'REPAIR_INCOMPLETE_PILOT_STAGE')
            actual=state['contract'];target=actual
            if actual.get('source_commit')!=producer:
                entry=data['entries'].get(str(path.parent.resolve()))
                require(entry is not None,'REPAIR_UNAPPROVED_PILOT_STAGE')
                target=entry['target_contract'];reused+=1
            require(target.get('source_commit')==producer and all(target.get(k)==v for k,v in base.items()),
                    'REPAIR_PILOT_CONTRACT_CHANGED')
            with CheckpointStore(path.parent,target):pass
            count+=1
    return dict(stages=count,reused_stages=reused)


def scientific_source_agreement(old_source,new_source):
    """Bridge the fresh pilot to the reuse revision using actual source bytes."""
    old_source=Path(old_source);new_source=Path(new_source);files=[]
    # These are the reviewed reuse/admission hooks, not scientific algorithms.
    orchestration={'database/checkpoints.py','database/pipeline.py','database/campaign.py',
                   'database/validated_reuse.py'}
    for path in sorted((old_source/'neutrinomass').rglob('*.py')):
        relative=path.relative_to(old_source/'neutrinomass')
        if path.name.endswith('_test.py') or str(relative) in orchestration:continue
        other=new_source/'neutrinomass'/relative
        require(other.is_file() and digest_file(path)==digest_file(other),'REPAIR_SCIENTIFIC_SOURCE_CHANGED: '+str(relative))
        files.extend((reference(path),reference(other)))
    old_files={str(p.relative_to(old_source/'neutrinomass')) for p in (old_source/'neutrinomass').rglob('*.py')}
    new_files={str(p.relative_to(new_source/'neutrinomass')) for p in (new_source/'neutrinomass').rglob('*.py')}
    require(all(p in orchestration or p.endswith('_test.py') for p in new_files-old_files),'REPAIR_NEW_SCIENTIFIC_MODULE')
    return files


def accept_repair(spec,budget):
    provenance=runtime_provenance();producer=provenance['source_commit'];contract=scientific_contract(provenance)
    directory=Path(spec['acceptance_directory']);directory.mkdir(parents=True,exist_ok=True)
    fresh_config=json.loads(verified(spec['fresh_config']).read_text());fresh_root=Path(fresh_config['root'])
    queue=WorkQueue(fresh_config['queue']).summary()
    require(not queue['blocked'] and queue['counts'] and all(r['status']=='complete' for r in queue['counts']),
            'REPAIR_FRESH_52A_INCOMPLETE')
    require(fresh_config['operators']==['52a'] and fresh_config['seeds']==[0,1],'REPAIR_FRESH_SCOPE_CHANGED')
    evidence=[spec['fresh_config'],spec['audit']]
    for host in ('local','spartan'):
        refs=spec['tests'][host]
        require(len(refs)==2 and {check_tests(ref,producer=producer,host=host) for ref in refs}=={'0','1'},
                'REPAIR_TEST_SEEDS_INCOMPLETE')
        evidence.extend(refs)
    driver_root=Path(__file__).resolve().parents[1]
    driver_commit=subprocess.check_output(['git','rev-parse','HEAD'],cwd=driver_root,text=True).strip()
    refs=spec['orchestration_tests']
    require(len(refs)==2 and {check_tests(ref,producer=driver_commit,host='spartan',minimum=44) for ref in refs}=={'0','1'},
            'REPAIR_ORCHESTRATION_TESTS_INCOMPLETE')
    evidence.extend(refs)
    source_files=scientific_source_agreement(fresh_config['source'],provenance['source_directory'])
    evidence.extend(source_files)
    audit=json.loads(verified(spec['audit']).read_text())
    require(audit['passed'] and audit['source_commit']==spec['old_source_commit'],'REPAIR_ARTIFACT_AUDIT_FAILED')
    original_gate=json.loads(verified(spec['original_gate']).read_text())
    require(original_gate['passed'] and original_gate['producer_commit']==audit['source_commit'],'REPAIR_ORIGINAL_GATE_CHANGED')
    backend=original_gate.get('performance_backend')
    if backend:
        verified(backend['module']);verified(backend['validation'])
        require(digest_file(Path(provenance['source_directory'])/'neutrinomass/completions/equivalence.py')==backend['module']['sha256'],
                'REPAIR_CERTIFIED_MATCHER_CHANGED')
        require(digest_file(Path(provenance['source_directory'])/'neutrinomass/database/global_equivalence.py')==backend['baseline_files']['global_equivalence'],
                'REPAIR_GLOBAL_RELATION_CHANGED')
    for candidate in audit['operators']:
        for ref in candidate['stages'].values():
            state=json.loads(verified(ref).read_text())
            if state['contract'].get('performance_backend') is not None:
                require(state['contract']['performance_backend']==backend,'REPAIR_UNVALIDATED_BACKEND')
    evidence.append(spec['original_gate'])
    controls=compare_controls(Path(spec['controls']),directory/'controls',contract,budget)
    for op,item in controls.items():
        evidence.extend(item['reports'])
        for seed in (0,1):
            old_path=Path(spec['original_controls'])/f'seed-{seed}'/op/'report.json'
            new_path=Path(spec['controls'])/f'seed-{seed}'/op/'report.json'
            old,new=[json.loads(p.read_text()) for p in (old_path,new_path)]
            require(stable_report_data(old)==stable_report_data(new),'REPAIR_OLD_CONTROL_CHANGED')
            compare_seed_artifacts([old,new],directory/'old-controls'/f'seed-{seed}'/op,contract,budget)
            compared=ordered_seed_agreement([r['artifacts']['generator'] for r in (old,new)],
                directory/'old-controls'/f'seed-{seed}'/op/'generation',contract,'physical',budget)
            require(compared['agreement'] and compared['compared_pairs']==old['records']['generator'],'REPAIR_OLD_GENERATION_CHANGED')
            evidence.append(reference(old_path))
    reports=[];trees=[]
    for seed in (0,1):
        root=fresh_root/f'seed-{seed}'/'52a';report_path=root/'report.json';report=json.loads(report_path.read_text())
        require(report['operator']=='52a' and report['hash_seed']==str(seed) and
                report['source_commit']==fresh_config['source_commit'] and report['historical']['missing']==0 and
                report['historical']['valid_classes']==report['historical']['reproduced'] and
                not report['historical']['amplitude_unsupported'],'REPAIR_52A_SCIENTIFIC_FAILURE')
        plan=json.loads((root/'plan.json').read_text());require(len(plan['units'])==630,'REPAIR_52A_PLAN_CHANGED')
        require(report['stage_manifest']['generation_units']==630 and
                set(report['stage_manifest']['topologies'])=={u['topology'] for u in plan['units']},'REPAIR_52A_COVERAGE_CHANGED')
        for ordinal,selection in enumerate(plan['units']):
            for stage in ('generation','decoded','structural'):
                path=root/'units'/f'{ordinal:08d}'/stage/'checkpoint.json'
                state=json.loads(path.read_text());require(state['complete'],'REPAIR_52A_UNIT_INCOMPLETE')
                if stage=='generation':require(state['contract']['selection']==selection,'REPAIR_52A_ASSIGNMENTS_CHANGED')
        trees.append(verify_tree(root,fresh_config['source_commit']));reports.append(report);evidence.append(reference(report_path))
    require(stable_report_data(reports[0])==stable_report_data(reports[1]),'REPAIR_52A_SEEDS_DIFFER')
    exact,global_=compare_seed_artifacts(reports,directory/'52a-seeds',contract,budget)
    raw=ordered_seed_agreement([r['artifacts']['generator'] for r in reports],directory/'52a-seeds/generation',contract,'physical',budget)
    require(raw['agreement'] and raw['compared_pairs']==reports[0]['records']['generator'],'REPAIR_52A_RAW_SEEDS_DIFFER')
    old_units=compare_saved_generation(spec['original_52a'],fresh_root/'seed-0/52a',directory/'saved-52a',
        contract,budget,expected_units=476)
    # Load the companion validator explicitly: PYTHONPATH deliberately selects
    # the frozen scientific producer, which may carry an older driver copy.
    import importlib.util
    module_spec=importlib.util.spec_from_file_location('repair_recovery_validator',Path(__file__).with_name('validate_71p_gate.py'))
    module=importlib.util.module_from_spec(module_spec);module_spec.loader.exec_module(module)
    recovery=module.recovery_gate(spec['recovery_directories'],fresh_config['source_commit'],operator='52a')
    evidence.extend(recovery)
    require(max(t['peak_checkpoint_rss_mib'] for t in trees)<6*1024,'REPAIR_CHECKPOINT_MEMORY_HEADROOM')
    accounting=CampaignLedger(fresh_config['ledger']).summary()
    require(accounting['validation_charged_core_hours']<=accounting['pilot_limit_core_seconds']/3600<=225,
            'REPAIR_VALIDATION_BUDGET_EXHAUSTED')
    resources=resource_gate(fresh_root,accounting,spec['fresh_config']['path'])
    result=dict(passed=True,target_source_commit=producer,validator_sha256=digest_file(__file__),evidence=evidence,
        controls=controls,fresh_52a=dict(verified=trees,physical=exact,global_lagrangians=global_,generation=raw,saved_generation=old_units),
        resources=resources,allocated_validation_core_hours=accounting['validation_charged_core_hours'])
    atomic_json(directory/'repair-acceptance.json',result);return result


def renew_71p(spec,budget):
    """Renew the pilot only after repair acceptance and certified republication."""
    provenance=runtime_provenance();producer=provenance['source_commit'];contract=scientific_contract(provenance)
    acceptance=json.loads(verified(spec['repair_acceptance']).read_text())
    require(acceptance.get('passed') is True and acceptance['target_source_commit']==producer,'REPAIR_ACCEPTANCE_MISSING')
    # Keep every constituent proof live; a boolean certificate alone is insufficient.
    for ref in acceptance['evidence']:verified(ref)
    old=json.loads(verified(spec['original_gate']).read_text());require(old['passed'],'REPAIR_ORIGINAL_GATE_FAILED')
    for ref in [old['baseline'],*old['reports'],*old['controls'],*old['recovery']]:verified(ref)
    recovery_gate([Path(ref['path']).parent for ref in old['recovery']],old['producer_commit'])
    root=Path(spec['root']);reports=[];trees=[];comparisons=[]
    manifest=verified(spec['reuse_manifest'])
    for seed in (0,1):
        target=root/f'seed-{seed}'/'71p';path=target/'report.json';new=json.loads(path.read_text())
        previous=json.loads(verified(old['reports'][seed]).read_text());plan=json.loads((target/'plan.json').read_text())
        report_gate(new,seed=seed,producer=producer,unit_count=len(plan['units']))
        require(set(u['topology'] for u in plan['units'])==set(new['stage_manifest']['topologies']),'REPAIR_PILOT_TOPOLOGIES_CHANGED')
        require(stable_report_data(previous)==stable_report_data(new),'REPAIR_PILOT_SCIENCE_CHANGED')
        require(new['stage_manifest']['reuse_manifest']==spec['reuse_manifest'],'REPAIR_PILOT_REUSE_UNRECORDED')
        for ordinal,selection in enumerate(plan['units']):
            for stage in ('generation','decoded','structural'):
                checkpoint=target/'units'/f'{ordinal:08d}'/stage/'checkpoint.json'
                require(checkpoint.is_file(),'REPAIR_PILOT_UNIT_MISSING')
                state=json.loads(checkpoint.read_text());require(state['complete'],'REPAIR_PILOT_UNIT_INCOMPLETE')
                if stage=='generation':require(state['contract']['selection']==selection,'REPAIR_PILOT_ASSIGNMENTS_CHANGED')
        for key in previous['artifacts']:
            require(identical_artifacts([previous['artifacts'][key],new['artifacts'][key]]),'REPAIR_PILOT_BYTES_CHANGED: '+key)
        trees.append(verify_reused_tree(target,producer,manifest));reports.append(new);comparisons.append(reference(path))
    require(stable_report_data(reports[0])==stable_report_data(reports[1]),'REPAIR_PILOT_SEEDS_DIFFER')
    exact,global_=compare_seed_artifacts(reports,root/'acceptance',contract,budget)
    result=dict(schema_version=1,passed=True,producer_commit=producer,validator_sha256=digest_file(__file__),
        reports=comparisons,verified=trees,exact_seed_coverage=exact,global_seed_union=global_,
        original_gate=spec['original_gate'],repair_acceptance=spec['repair_acceptance'],reuse_manifest=spec['reuse_manifest'],
        recovery=old['recovery'],baseline=old['baseline'],resources=acceptance['resources'],low_scale_genuineness_proved=False)
    atomic_json(root/'acceptance/gate.json',result)
    # Admission is a separate, explicit metadata action after this artifact exists.
    return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('spec',type=Path);args=parser.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):parser.error('Acceptance computation requires Slurm')
    spec=json.loads(args.spec.read_text());budget=WorkBudget(3300)
    try:
        with budget.signals():result=accept_repair(spec,budget) if spec.get('mode')=='accept-repair' else renew_71p(spec,budget)
    except BudgetExpired:raise SystemExit(75)
    print(json.dumps(dict(passed=result['passed'],producer_commit=result.get('producer_commit',result.get('target_source_commit')))))
