"""Monitor the admitted repaired census through finalisation and comparison.

Admission and verified queue import must already be complete. Start with one
worker; expand to four only after a completed worker has published new work and
its runtime, memory and scratch evidence passes the existing resource gate.
"""
import argparse,fcntl,json,time
from pathlib import Path
from erratum_submit import reconcile,tick
from neutrinomass.database.campaign import CampaignLedger,CampaignBudgetError
from neutrinomass.database.checkpoints import atomic_json,digest_file
from neutrinomass.database.work_queue import WorkQueue
from scripts.run_erratum_campaign import external,queue_tick,verified
from scripts.submit_erratum_fault import worker_limit
from scripts.validate_71p_gate import resource_gate


def validate_entry(chain,config,ledger):
    gate=json.loads(verified(chain['gate']).read_text())
    if not gate['passed'] or gate['producer_commit']!=config['source_commit'] or ledger['production_gate']!=dict(chain['gate'],producer_commit=config['source_commit']):
        raise ValueError('REPAIRED_CAMPAIGN_GATE_CHANGED')
    imported=json.loads(verified(chain['import']).read_text())
    if not imported['complete'] or imported['contract']['source_commit']!=config['source_commit']:
        raise ValueError('REPAIRED_CAMPAIGN_IMPORT_INCOMPLETE')
    manifest=json.loads(verified(chain['execution']).read_text())
    if manifest['producer_commit']!=config['source_commit'] or manifest['operator_count']!=243 or manifest['seeds']!=[0,1]:
        raise ValueError('REPAIRED_CAMPAIGN_INVENTORY_CHANGED')
    if len(manifest['entries'])!=243 or set(config['operators'])!=set(manifest['entries']) or any(set(seeds)!={'0','1'} for seeds in manifest['entries'].values()):
        raise ValueError('REPAIRED_CAMPAIGN_INVENTORY_CHANGED')
    if {k:v for k,v in config.items() if k!='worker_limit'}!={k:v for k,v in manifest['production_config'].items() if k!='worker_limit'}:
        raise ValueError('REPAIRED_CAMPAIGN_CONFIGURATION_CHANGED')
    if config.get('reuse_manifest')!=imported['contract']['manifest']['path']:
        raise ValueError('REPAIRED_CAMPAIGN_REUSE_CHANGED')
    verified(imported['contract']['manifest'])
    return imported['progress']['imported']


def maybe_scale(config_path,config,ledger,imported,root):
    proof=root/'scaling.json'
    if proof.exists():
        data=json.loads(proof.read_text())
        if config['worker_limit']!=4 or data['source_commit']!=config['source_commit']:
            raise ValueError('REPAIRED_CAMPAIGN_SCALING_CHANGED')
        return
    jobs=[job for job in ledger['jobs'].values() if job.get('queue_config')==str(config_path) and job.get('command')=='work']
    if not jobs:
        if config['worker_limit']!=1:raise ValueError('REPAIRED_CAMPAIGN_MUST_START_WITH_ONE_WORKER')
        return
    if any('allocated_core_seconds' not in job for job in jobs):return
    if any(job.get('failure_class') or job['status'] not in {'COMPLETED','CONTINUED'} for job in jobs):
        raise ValueError('REPAIRED_CAMPAIGN_FIRST_BATCH_FAILED')
    summary=WorkQueue(config['queue']).summary()
    completed=sum(row['units'] for row in summary['counts'] if row['status']=='complete')
    if completed<=imported:return
    resources=resource_gate(Path(config['root']),ledger,config_path)
    worker_limit(config_path,4)
    atomic_json(proof,dict(source_commit=config['source_commit'],completed_units=completed,imported_units=imported,
        first_worker_jobs=[job['job_id'] for job in jobs],resources=resources,worker_limit=4))


def step(chain):
    for ref in chain['orchestrator_sources']:verified(ref)
    meta=Path(chain['metadata_config']).resolve();metadata=json.loads(meta.read_text())
    ledger=CampaignLedger(metadata['ledger']);reconcile(ledger,WorkQueue(metadata['queue']),meta)
    if ledger.summary().get('submission_block'):raise ValueError('REPAIRED_CAMPAIGN_SUBMISSION_BLOCKED')
    production_path=Path(chain['production_config']).resolve();config=json.loads(production_path.read_text())
    reconcile(ledger,WorkQueue(config['queue']),production_path)
    imported=validate_entry(chain,config,ledger.summary());root=Path(chain['root']);production=Path(config['root'])
    maybe_scale(production_path,config,ledger.summary(),imported,root)
    result=tick(production_path)
    if result['status']!='complete':return dict(result,phase='production')
    if any(j.get('queue_config')==str(production_path) and 'allocated_core_seconds' not in j for j in ledger.summary()['jobs'].values()):
        return dict(status='awaiting-accounting',phase='production')
    scripts=Path(chain['scripts']);source=config['source'];manifest=production/'finalisation-inputs.json'
    status=external(ledger,meta,chain,'seal',dict(phase='finalisation',source=source,
        argv=[str(scripts/'prepare_erratum_campaign.py'),'seal',chain['execution']['path'],str(manifest)],progress=[],evidence=[str(manifest)]))
    if status!='complete':return dict(status=status,phase='seal')
    final=Path(chain['finalisation_root']);final_config=final/'config.json'
    desired=dict(root=str(final),queue=str(final/'queue.sqlite3'),ledger=config['ledger'],campaign_id=chain['id']+'-finalisation',
        source=source,source_commit=config['source_commit'],worker_driver=str(Path(source)/'erratum_finalise_worker.py'),
        interpreter=config['interpreter'],phase='finalisation',seeds=[0],worker_limit=4,manifest=str(manifest),manifest_sha256=digest_file(manifest))
    if final_config.exists():
        if json.loads(final_config.read_text())!=desired:raise ValueError('REPAIRED_FINALISATION_CONFIG_CHANGED')
    else:atomic_json(final_config,desired)
    result=queue_tick(final_config)
    if result['status']!='complete':return dict(result,phase='finalisation')
    report=final/'report.json';data=json.loads(report.read_text())
    if not data['complete_census'] or data['operator_count']!=243 or data['seeds']!=[0,1]:
        raise ValueError('REPAIRED_CENSUS_INCOMPLETE')
    comparison=Path(chain['comparison_root'])
    status=external(ledger,meta,chain,'global-model-comparison',dict(phase='finalisation',source=source,
        argv=[str(scripts/'compare_global_models.py'),str(report),str(manifest),str(comparison)],
        progress=[str(comparison)],evidence=[str(comparison/'report.json')]))
    if status!='complete':return dict(status=status,phase='global-comparison')
    if any('allocated_core_seconds' not in j for j in ledger.summary()['jobs'].values()):return dict(status='awaiting-final-accounting')
    atomic_json(root/'complete-accounting.json',ledger.summary())
    return dict(status='complete',report=dict(path=str(report),sha256=digest_file(report)),
        comparison=dict(path=str(comparison/'report.json'),sha256=digest_file(comparison/'report.json')))


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('config',type=Path);a=parser.parse_args();chain=json.loads(a.config.read_text())
    root=Path(chain['root']);root.mkdir(parents=True,exist_ok=True)
    with (root/'driver.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);previous=None
        while True:
            try:result=step(chain)
            except BlockingIOError:time.sleep(1);continue
            except CampaignBudgetError as error:result=dict(status='budget-stop',reason=str(error))
            except Exception as error:result=dict(status='blocked',error_type=type(error).__name__,reason=str(error))
            config=json.loads(Path(chain['metadata_config']).read_text());accounting=CampaignLedger(config['ledger']).summary()
            result={k:v for k,v in result.items() if k!='accounting'}
            result.update(updated_unix=time.time(),config_sha256=digest_file(a.config),driver_sha256=digest_file(__file__),
                charged_core_hours=accounting['charged_core_hours'],remaining_core_hours=accounting['remaining_core_hours'])
            atomic_json(root/'status.json',result);event=(result['status'],result.get('phase'))
            if event!=previous:print(json.dumps(result),flush=True);previous=event
            if result['status'] in {'complete','blocked','budget-stop'}:return 0 if result['status']=='complete' else 2
            time.sleep(30)


if __name__=='__main__':raise SystemExit(main())
