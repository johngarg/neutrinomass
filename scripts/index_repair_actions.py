"""Bind completed evidence to each bounded repair/admission action.

The immutable deployment settings name inputs; a stage-specific specification
captures their hashes before use. Companion scripts are loaded explicitly while
PYTHONPATH continues to select the frozen scientific producer.
"""
import argparse,importlib.util,json,os
from pathlib import Path
from neutrinomass.database.checkpoints import WorkBudget,BudgetExpired,atomic_json,digest_file
from neutrinomass.database.provenance import runtime_provenance,scientific_contract
from neutrinomass.database.validated_reuse import approved_reuse,verified


def ref(path):return dict(path=str(Path(path).resolve()),sha256=digest_file(path))


def companion(name):
    spec=importlib.util.spec_from_file_location('repair_action_'+name,Path(__file__).with_name(name+'.py'))
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module);return module


def immutable(path,data):
    path=Path(path)
    if path.exists():
        if json.loads(path.read_text())!=data:raise ValueError('REPAIR_ACTION_INPUT_CHANGED: '+str(path))
    else:atomic_json(path,data)
    return data


def stage_spec(stage,s):
    root=Path(s['repair_root']);destination=Path(s['destination'])
    acceptance=root/'acceptance/repair-acceptance.json';reuse=destination/'validated-reuse.json'
    common=dict(original_gate=s['original_gate'])
    if stage=='accept':
        return dict(mode='accept-repair',acceptance_directory=str(root/'acceptance'),
            fresh_config=s['fresh_config'],audit=ref(root/'reuse-audit/audit.json'),old_source_commit=s['old_source_commit'],
            tests={host:[ref(Path(s['test_directories'][host])/f'seed-{seed}.json') for seed in (0,1)] for host in ('local','spartan')},
            orchestration_tests=[ref(Path(s['orchestration_tests'])/f'seed-{seed}.json') for seed in (0,1)],
            controls=s['controls'],original_controls=s['original_controls'],original_52a=s['original_52a'],
            recovery_directories=s['recovery_directories'],**common)
    if stage=='reuse':
        return dict(acceptance=ref(acceptance),audit=ref(root/'reuse-audit/audit.json'),fresh_config=s['fresh_config'],
            original_production=s['original_production'],original_pilot=s['original_pilot'],controls=s['controls'],
            approval=str(root/'reuse-approval.json'),destination=str(destination))
    if stage=='renew':
        return dict(mode='renew-71p',repair_acceptance=ref(acceptance),reuse_manifest=ref(reuse),root=str(destination),**common)
    if stage=='admit':
        return dict(gate=ref(destination/'acceptance/gate.json'),acceptance=ref(acceptance),reuse_manifest=ref(reuse),
            producer_commit=s['producer_commit'],original_block=s['original_block'],ledger=s['ledger'],output=str(root/'admission.json'),**common)
    if stage=='execution':
        return dict(gate=ref(destination/'acceptance/gate.json'),admission=ref(root/'admission.json'),reuse_manifest=ref(reuse),
            baseline=s['baseline'],baseline_models=s['baseline_models'],fresh_config=s['fresh_config'])
    if stage in {'pilot-0','pilot-1'}:
        return dict(reuse_manifest=ref(reuse),acceptance=ref(acceptance),seed=int(stage[-1]),fresh_config=s['fresh_config'])
    raise ValueError('REPAIR_UNKNOWN_ACTION')


def execute(stage,settings,budget):
    s=json.loads(verified(settings).read_text());p=runtime_provenance()
    if p['source_commit']!=s['producer_commit'] or p['dirty_worktree']:raise ValueError('REPAIR_ACTION_PRODUCER_CHANGED')
    for item in s['orchestrator_sources']:verified(item)
    spec=immutable(Path(s['repair_root'])/'action-specs'/(stage+'.json'),stage_spec(stage,s))
    if stage=='accept':return companion('validate_index_repair').accept_repair(spec,budget)
    if stage=='reuse':return companion('prepare_index_campaign').prepare_campaign(spec,budget)
    if stage=='renew':return companion('validate_index_repair').renew_71p(spec,budget)
    if stage=='admit':return companion('admit_index_campaign').admit(spec)
    if stage.startswith('pilot-'):
        from neutrinomass.database.pipeline import run_operator
        config=json.loads(verified(spec['fresh_config']).read_text());seed=spec['seed']
        # Each seed must select its interpreter hash seed before this process starts.
        if os.environ.get('PYTHONHASHSEED')!=str(seed):raise ValueError('REPAIR_PILOT_PROCESS_SEED_CHANGED')
        with approved_reuse(verified(spec['reuse_manifest']),source_commit=p['source_commit']):
            return run_operator('71p',Path(config['historical'])/'op_71p.dat',Path(s['destination'])/f'seed-{seed}'/'71p',
                scientific_contract(p),resume=True,assignment_size=config['assignment_size'],budget=budget,
                expected_historical_sha256=config['historical_hashes']['71p'])
    if stage=='execution':
        admission=json.loads(verified(spec['admission']).read_text())
        if not admission['passed'] or admission['gate']!=dict(spec['gate'],producer_commit=p['source_commit']):
            raise ValueError('REPAIR_EXECUTION_NOT_ADMITTED')
        config=json.loads(verified(spec['fresh_config']).read_text())
        config.update(source=p['source_directory'],source_commit=p['source_commit'],root=s['destination'])
        pilot=Path(s['repair_root'])/'repaired-pilot-config.json';immutable(pilot,config)
        manifest=companion('prepare_erratum_campaign').prepare(pilot,spec['baseline'],spec['baseline_models'],s['destination'],
            dict(environment=scientific_contract(p),script=ref(__file__),settings=settings),reused=set(),stage_reuse=spec['reuse_manifest'],worker_limit=1)
        destination=Path(s['destination']);production=destination/'production-config.json';config=json.loads(production.read_text())
        from erratum_worker import prepare
        prepared=destination/'prepared.json'
        if prepared.exists():
            data=json.loads(prepared.read_text())
            if data['config_sha256']!=digest_file(production) or data['source_commit']!=p['source_commit']:
                raise ValueError('REPAIR_PREPARED_QUEUE_CHANGED')
        else:prepare(dict(config,_sha256=digest_file(production)),p)
        imported=destination/'queue-import'
        companion('import_reused_queue').import_queue(production,imported,budget=budget)
        controller=dict(id='census-'+p['source_commit'][:7]+'-completion',root=s['production_controller_root'],
            metadata_config=s['metadata_config'],production_config=str(production),gate=spec['gate'],
            execution=ref(manifest),import_=ref(imported/'checkpoint.json'),scripts=str(Path(__file__).parent),
            finalisation_root=str(destination/'finalisation'),comparison_root=str(destination/'global-model-comparison'),
            orchestrator_sources=s['orchestrator_sources'])
        controller['import']=controller.pop('import_')
        immutable(Path(s['production_controller_root'])/'config.json',controller)
        atomic_json(Path(s['repair_root'])/'execution-ready.json',dict(passed=True,source_commit=p['source_commit'],
            execution=ref(manifest),import_checkpoint=controller['import'],controller=ref(Path(s['production_controller_root'])/'config.json')))
        return dict(passed=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('stage');parser.add_argument('settings',type=Path);a=parser.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):parser.error('Repair computation requires Slurm')
    # external() starts metadata commands with seed zero; re-exec before importing
    # any scientific calculation for the independent seed-one publication.
    if a.stage=='pilot-1' and os.environ.get('PYTHONHASHSEED')!='1':
        import sys
        os.execve(sys.executable,[sys.executable,*sys.argv],dict(os.environ,PYTHONHASHSEED='1'))
    budget=WorkBudget(3300)
    try:
        with budget.signals():execute(a.stage,ref(a.settings),budget)
    except BudgetExpired:raise SystemExit(75)
    print(json.dumps(dict(stage=a.stage,complete=True)))
