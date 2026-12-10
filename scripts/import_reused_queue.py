"""Populate a fresh execution queue from individually verified complete stages.

This runs in Slurm after queue preparation and before its first worker. It
preserves old producer manifests, never marks an incomplete unit complete, and
can resume after interruption without changing any already imported result.
"""
import argparse,json,os,time
from pathlib import Path
from neutrinomass.database.checkpoints import CheckpointStore,WorkBudget,BudgetExpired,atomic_json,canonical_json,digest_file
from neutrinomass.database.validated_reuse import approved_reuse,verified
from neutrinomass.database.stages import generate_unit,map_records,output_paths,decode_record
from neutrinomass.database.resumable_reduction import reduce_resumable
from neutrinomass.database.pipeline import artifact_path
from neutrinomass.database.work_queue import WorkQueue
from neutrinomass.database.rebuild import operator_kind,DERIVATIVE_KIND
from neutrinomass.database.provenance import runtime_provenance


def import_unit(queue,identifier,payload,result):
    encoded=canonical_json(result)
    with queue.connection() as db:
        db.execute('BEGIN IMMEDIATE')
        row=db.execute('select * from units where id=?',(identifier,)).fetchone()
        if row is None or row['payload']!=canonical_json(payload):raise ValueError('REUSE_QUEUE_PAYLOAD_CHANGED')
        if row['status']=='complete':
            if row['result']!=encoded:raise ValueError('REUSE_QUEUE_RESULT_CHANGED')
            return
        if row['status']!='pending':raise ValueError('REUSE_QUEUE_UNIT_ALREADY_OWNED')
        db.execute("update units set status='complete',worker='certified-reuse-import',result=?,updated=? where id=?",
            (encoded,time.time(),identifier))


def import_queue(config_path,directory,*,budget):
    config_path=Path(config_path).resolve();config=json.loads(config_path.read_text());p=runtime_provenance()
    if config['source_commit']!=p['source_commit']:raise ValueError('REUSE_QUEUE_PRODUCER_CHANGED')
    manifest=Path(config['reuse_manifest']).resolve();data=json.loads(manifest.read_text());queue=WorkQueue(config['queue'])
    with queue.connection() as db:
        if db.execute("select 1 from units where status='running'").fetchone():raise ValueError('REUSE_QUEUE_ALREADY_RUNNING')
    root=Path(config['root']);identity=dict(source_commit=p['source_commit'],algorithm='import-certified-reuse-v1',
        config=dict(path=str(config_path),sha256=digest_file(config_path)),manifest=dict(path=str(manifest),sha256=digest_file(manifest)))
    candidates=[];plans=[]
    for seed in config['seeds']:
        for op in config['operators']:
            path=root/f'seed-{seed}'/op/'plan.json'
            if not path.exists():continue
            if operator_kind(op)==DERIVATIVE_KIND:continue
            plan=json.loads(path.read_text())
            plans.append(dict(path=str(path),sha256=digest_file(path)))
            for ordinal,selection in enumerate(plan['units']):
                base=path.parent/'units'/f'{ordinal:08d}'
                stages=[base/name for name in ('generation','decoded','structural')]
                if all(str(stage.resolve()) in data['entries'] for stage in stages):
                    if not all((stage/'checkpoint.json').is_file() for stage in stages):raise ValueError('REUSE_QUEUE_CHECKPOINT_MISSING')
                    candidates.append((seed,op,ordinal,selection,plan['contract'],base))
    identity['plans']=plans;identity['units']=len(candidates)
    with approved_reuse(manifest,source_commit=p['source_commit']),CheckpointStore(directory,identity) as checkpoint:
        if checkpoint.state['complete']:return checkpoint.state['progress']
        progress=dict(checkpoint.state['progress'] or dict(imported=0))
        for index,(seed,op,ordinal,selection,contract,base) in enumerate(candidates,1):
            if index<=progress['imported']:continue
            # Invoke the same exact contract construction as the ordinary worker;
            # all three approved stores must be complete, so no physics reruns.
            for stage in ('generation','decoded','structural'):
                state=json.loads((base/stage/'checkpoint.json').read_text())
                if not state['complete']:raise ValueError('REUSE_QUEUE_INCOMPLETE_STAGE')
            generation=generate_unit(op,selection,base/'generation',contract,budget=budget)
            decoded=map_records(output_paths(base/'generation',generation),base/'decoded',contract,
                decode_record,algorithm='decoded-validation-v2',budget=budget)
            reduce_resumable([artifact_path(base/'decoded',decoded)],base/'structural',contract,budget=budget)
            identifier=f'{op}/seed-{seed}/generation/{ordinal:08d}'
            import_unit(queue,identifier,dict(operator=op,unit=ordinal,stage='local-reduction'),
                dict(output=str(base.parent.parent),stage='local-reduction',unit=ordinal,
                     validated_reuse=identity['manifest'],validator_sha256=digest_file(__file__)))
            progress['imported']=index
            budget.boundary(lambda:checkpoint.save(progress),progress=dict(stage='import-certified-reuse',**progress))
        checkpoint.save(progress,complete=True);return progress


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('config',type=Path);parser.add_argument('checkpoint',type=Path);args=parser.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):parser.error('Artifact validation requires Slurm')
    budget=WorkBudget(3300)
    try:
        with budget.signals():result=import_queue(args.config,args.checkpoint,budget=budget)
    except BudgetExpired:raise SystemExit(75)
    print(json.dumps(result))
