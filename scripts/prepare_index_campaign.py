"""Prepare certified old stages and fresh controls under the repaired producer.

This neither opens production admission nor changes any original run. All
selected stages are tied to the completed repair acceptance evidence first.
"""
import argparse,importlib.util,json,os
from pathlib import Path
from neutrinomass.database.checkpoints import WorkBudget,BudgetExpired,atomic_json,digest_file
from neutrinomass.database.provenance import runtime_provenance,scientific_contract
from neutrinomass.database.validated_reuse import verified


def ref(path):return dict(path=str(Path(path).resolve()),sha256=digest_file(path))


def fresh_candidate(root,operator,seed,acceptance,source_commit,historical_hash):
    root=Path(root).resolve();report_ref=ref(root/'report.json')
    if report_ref not in acceptance['evidence']:raise ValueError('PREPARATION_FRESH_REPORT_NOT_ACCEPTED')
    report=json.loads((root/'report.json').read_text());plan_ref=report['stage_manifest']['plan'];plan=json.loads(verified(plan_ref).read_text())
    if (report['operator']!=operator or report['hash_seed']!=str(seed) or report['source_commit']!=source_commit or
        Path(plan_ref['path']).resolve()!=root/'plan.json' or report['historical']['artifact']['sha256']!=historical_hash):
        raise ValueError('PREPARATION_FRESH_IDENTITY_CHANGED')
    stages={}
    for path in sorted(root.rglob('checkpoint.json')):
        relative=str(path.parent.relative_to(root))
        if relative=='publication' or relative.startswith('summary-'):continue
        state=json.loads(path.read_text())
        if not state['complete'] or any(state['contract'].get(k)!=v for k,v in plan['contract'].items()):
            raise ValueError('PREPARATION_FRESH_STAGE_INCOMPLETE')
        if Path(relative).parts[0] in {'historical','historical-reduction','coverage'} and state['contract'].get('historical_sha256')!=historical_hash:
            raise ValueError('PREPARATION_HISTORICAL_INPUT_CHANGED')
        stages[relative]=ref(path)
    return dict(root=str(root),operator=operator,seed=seed,plan=plan_ref,stages=stages,reason='UNAFFECTED_ALGORITHM')


def prepare_campaign(spec,budget):
    p=runtime_provenance();producer=scientific_contract(p);accepted=json.loads(verified(spec['acceptance']).read_text())
    if not accepted['passed'] or accepted['target_source_commit']!=p['source_commit']:
        raise ValueError('PREPARATION_REPAIR_NOT_ACCEPTED')
    if accepted['validator_sha256']!=digest_file(Path(__file__).with_name('validate_index_repair.py')):
        raise ValueError('PREPARATION_ACCEPTANCE_VALIDATOR_CHANGED')
    for evidence in accepted['evidence']:verified(evidence)
    if spec['audit'] not in accepted['evidence'] or spec['fresh_config'] not in accepted['evidence']:
        raise ValueError('PREPARATION_AUDIT_NOT_ACCEPTED')
    audit=json.loads(verified(spec['audit']).read_text());fresh=json.loads(verified(spec['fresh_config']).read_text())
    if not audit['passed']:raise ValueError('PREPARATION_AUDIT_FAILED')
    selected={};preferred={'1','D3','D5b','D20','52a','71p'}
    old_production=Path(spec['original_production']).resolve();old_pilot=Path(spec['original_pilot']).resolve()
    for item in audit['operators']:
        root=Path(item['root']).resolve();op=item['operator'];seed=item['seed']
        retain=(root==old_production/f'seed-{seed}'/op and op not in preferred) or (op=='71p' and root==old_pilot/f'seed-{seed}'/op)
        if not retain:continue
        key=(seed,op)
        if key in selected:raise ValueError('PREPARATION_DUPLICATE_OPERATOR')
        # A change of comparison data cannot invalidate approved physics work.
        stages={}
        for relative,reference in item['stages'].items():
            if Path(relative).parts[0] in {'historical','historical-reduction','coverage'}:
                state=json.loads(verified(reference).read_text())
                if state['contract'].get('historical_sha256')!=fresh['historical_hashes'][op]:
                    continue
            stages[relative]=reference
        selected[key]=dict(item,stages=stages)
    for seed in (0,1):
        if (seed,'71p') not in selected:raise ValueError('PREPARATION_PILOT_AUDIT_MISSING')
        for op in ('1','D3','D5b','D20'):
            selected[seed,op]=fresh_candidate(Path(spec['controls'])/f'seed-{seed}'/op,op,seed,accepted,
                p['source_commit'],fresh['historical_hashes'][op])
        selected[seed,'52a']=fresh_candidate(Path(fresh['root'])/f'seed-{seed}'/'52a','52a',seed,accepted,
            fresh['source_commit'],fresh['historical_hashes']['52a'])
    approval=dict(passed=True,target_source_commit=p['source_commit'],assignment_size=fresh['assignment_size'],
        repair_acceptance=spec['acceptance'],audit=spec['audit'],
        operators=[selected[key] for key in sorted(selected)])
    path=Path(spec['approval']);path.parent.mkdir(parents=True,exist_ok=True)
    if path.exists():
        if json.loads(path.read_text())!=approval:raise ValueError('PREPARATION_APPROVAL_CHANGED')
    else:atomic_json(path,approval)
    module_spec=importlib.util.spec_from_file_location('repair_preparer',Path(__file__).with_name('prepare_index_reuse.py'))
    module=importlib.util.module_from_spec(module_spec);module_spec.loader.exec_module(module)
    return module.prepare(ref(path),spec['destination'],producer,budget=budget)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('spec',type=Path);a=parser.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):parser.error('Artifact preparation requires Slurm')
    budget=WorkBudget(3300)
    try:
        with budget.signals():result=prepare_campaign(json.loads(a.spec.read_text()),budget)
    except BudgetExpired:raise SystemExit(75)
    print(json.dumps(result))
