"""Run a fixed sequence of bounded repair validations; metadata only on login.

The original scientific submission block stays in force. Only validation jobs
may proceed while that exact recorded block is unchanged. A different failure,
ambiguous reservation, exhausted budget or repeated lack of progress stops the
sequence through the shared campaign accounting and submission machinery.
"""
import argparse,fcntl,json,time
from pathlib import Path
from erratum_submit import accounting,reconcile,ACTIVE
from neutrinomass.database.campaign import CampaignLedger,CampaignBudgetError
from neutrinomass.database.checkpoints import atomic_json,digest_file
from neutrinomass.database.work_queue import WorkQueue
from scripts.run_erratum_campaign import external,verified


def ready(requirements):
    for requirement in requirements:
        path=Path(requirement['path'])
        if not path.exists():return False
        data=json.loads(path.read_text())
        for key,value in requirement['values'].items():
            if data.get(key)==value:continue
            if key=='complete' and data.get(key) is False:return False
            raise ValueError('REPAIR_REQUIRED_EVIDENCE_FAILED: '+str(path))
    return True


def step(chain):
    for ref in chain['orchestrator_sources']:verified(ref)
    metadata=Path(chain['metadata_config']).resolve();config=json.loads(metadata.read_text())
    ledger=CampaignLedger(config['ledger']);queue=WorkQueue(config['queue']);reconcile(ledger,queue,metadata)
    block=ledger.summary().get('submission_block')
    if block and block!=chain['repair_submission_block']:raise ValueError('REPAIR_NEW_SUBMISSION_BLOCK')
    fresh=WorkQueue(chain['fresh_queue']).summary()
    if fresh['blocked']:raise ValueError('REPAIR_FRESH_CALCULATION_BLOCKED')
    for work in chain.get('adopt',[]):
        job=ledger.summary()['jobs'][work]
        if 'allocated_core_seconds' not in job:
            if not job.get('job_id'):raise ValueError('REPAIR_AMBIGUOUS_ADOPTED_JOB')
            observed=accounting([job['job_id']]).get(job['job_id'])
            if observed is None or observed['status'] in ACTIVE:return dict(status='awaiting-existing-validation',work=work)
            failure=None if observed['status']=='COMPLETED' and observed['exit_code']=='0:0' else 'scientific'
            ledger.finished(work,elapsed_seconds=observed['elapsed'],allocated_cpus=observed['cpus'],status=observed['status'],failure_class=failure)
            job=ledger.summary()['jobs'][work]
        if job['status']!='COMPLETED' or job.get('failure_class'):raise ValueError('REPAIR_ADOPTED_JOB_REQUIRES_DIAGNOSIS')
    for action in chain['actions']:
        for ref in action.get('sources',[]):verified(ref)
        if not ready(action.get('requires',[])):return dict(status='awaiting-required-evidence',stage=action['id'])
        status=external(ledger,metadata,chain,action['id'],action['specification'])
        if status!='complete':return dict(status=status,stage=action['id'])
    return dict(status='complete')


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('config',type=Path);a=parser.parse_args()
    chain=json.loads(a.config.read_text());root=Path(chain['root']);root.mkdir(parents=True,exist_ok=True)
    with (root/'driver.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB);previous=None
        while True:
            try:result=step(chain)
            except BlockingIOError:time.sleep(1);continue
            except CampaignBudgetError as error:result=dict(status='budget-stop',reason=str(error))
            except Exception as error:result=dict(status='blocked',error_type=type(error).__name__,reason=str(error))
            cfg=json.loads(Path(chain['metadata_config']).read_text());ledger=CampaignLedger(cfg['ledger']).summary()
            result.update(updated_unix=time.time(),driver_sha256=digest_file(__file__),config_sha256=digest_file(a.config),
                charged_core_hours=ledger['charged_core_hours'],validation_charged_core_hours=ledger['validation_charged_core_hours'])
            atomic_json(root/'status.json',result);event=(result['status'],result.get('stage'))
            if event!=previous:print(json.dumps(result),flush=True);previous=event
            if result['status'] in {'complete','blocked','budget-stop'}:return 0 if result['status']=='complete' else 2
            time.sleep(30)


if __name__=='__main__':raise SystemExit(main())
