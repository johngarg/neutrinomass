"""Copy certified complete stages to a new run without changing their producer.

Run only after an independently generated scientific approval has passed.
Every artifact is verified before it can be included in the reuse manifest.
The incomplete stages, summaries and publication are recomputed.
"""
import argparse
import fcntl
import json
import os
from pathlib import Path
import shutil

from neutrinomass.database.checkpoints import CheckpointStore,atomic_json,digest_file,identity_hash
from neutrinomass.database.planning import generation_plan
from neutrinomass.database.provenance import runtime_provenance
from neutrinomass.database.validated_reuse import verified,REASONS


def translate(value, old_root, new_root, new_commit):
    if isinstance(value,dict):
        return {translate(k,old_root,new_root,new_commit):
                new_commit if k=='source_commit' else translate(v,old_root,new_root,new_commit)
                for k,v in value.items() if k!='performance_backend'}
    if isinstance(value,list):return [translate(x,old_root,new_root,new_commit) for x in value]
    if isinstance(value,str) and (value==str(old_root) or value.startswith(str(old_root)+'/')):
        return str(new_root)+value[len(str(old_root)):]
    return value


def _prepare(approval_reference,destination,producer,boundary=None):
    approval_path=verified(approval_reference);approval=json.loads(approval_path.read_text())
    if approval.get('passed') is not True or approval['target_source_commit']!=producer['source_commit']:
        raise ValueError('REUSE_APPROVAL_TARGET_MISMATCH')
    destination=Path(destination).resolve();entries={};operators=[]
    for item in approval['operators']:
        old=Path(item['root']).resolve();name=item['operator'];seed=str(item['seed'])
        if item['reason'] not in REASONS:raise ValueError('REUSE_UNSUPPORTED_REASON')
        plan=json.loads(verified(item['plan']).read_text());new=destination/f'seed-{seed}'/name
        if Path(item['plan']['path']).resolve()!=old/'plan.json' or plan['contract'].get('operator')!=name:
            raise ValueError('REUSE_PLAN_IDENTITY_CHANGED')
        if plan['units']!=generation_plan(name,approval['assignment_size']):
            raise ValueError('REUSE_PLAN_CHANGED: '+name)
        new_plan=translate(plan,old,new,producer['source_commit'])
        # Older plans included the archive even for stages that never read it.
        # Change only the approved target. Original evidence stays immutable.
        new_plan['contract'].pop('historical_sha256',None)
        # Pins and all scientific-contract fields must agree, not merely source.
        for key,value in producer.items():
            if key!='hash_seed' and new_plan['contract'].get(key)!=value:
                raise ValueError('REUSE_ENVIRONMENT_CHANGED: '+key)
        if str(new_plan['contract']['hash_seed'])!=seed:raise ValueError('REUSE_SEED_CHANGED')
        new.mkdir(parents=True,exist_ok=True)
        if (new/'plan.json').exists() and json.loads((new/'plan.json').read_text())!=new_plan:
            raise ValueError('REUSE_DESTINATION_PLAN_CHANGED')
        atomic_json(new/'plan.json',new_plan)
        approved=set(item['stages'])
        for relative in sorted(approved):
            directory=old/relative
            if directory.resolve().parent!=old and old not in directory.resolve().parents:
                raise ValueError('REUSE_STAGE_ESCAPES_ROOT')
            if relative=='publication' or relative.startswith('summary-'):
                raise ValueError('REUSE_REQUIRES_NEW_PUBLICATION')
            source=directory/'checkpoint.json';state=json.loads(source.read_text())
            if not state['complete']:raise ValueError('REUSE_INCOMPLETE_STAGE')
            if any(state['contract'].get(k)!=v for k,v in plan['contract'].items()):
                raise ValueError('REUSE_STAGE_CONTRACT_CHANGED')
            reference=item['stages'][relative]
            if str(source)!=reference['path'] or digest_file(source)!=reference['sha256']:
                raise ValueError('REUSE_APPROVED_CHECKPOINT_CHANGED')
            target=new/relative;target.mkdir(parents=True,exist_ok=True)
            with CheckpointStore(directory,state['contract']) as store:
                for artifact in state['artifacts'].values():
                    source_artifact=store.verify(artifact);copied=target/source_artifact.name
                    if not copied.exists():os.link(source_artifact,copied)
                    if digest_file(copied)!=artifact['sha256']:raise ValueError('REUSE_COPY_CHANGED')
            copied_manifest=target/'checkpoint.json'
            if copied_manifest.exists() and digest_file(copied_manifest)!=reference['sha256']:
                raise ValueError('REUSE_DESTINATION_CHANGED')
            if not copied_manifest.exists():
                temporary=target/'.reuse-checkpoint.tmp';shutil.copyfile(source,temporary);os.replace(temporary,copied_manifest)
            target_contract=translate(state['contract'],old,new,producer['source_commit'])
            if Path(relative).parts[0] in {'units','structural','amplitudes','global-lagrangians'}:
                target_contract.pop('historical_sha256',None)
            entries[str(target)]=dict(checkpoint=reference,
                original_source_commit=state['contract']['source_commit'],
                target_contract=target_contract,
                reason=item['reason'])
            if boundary:boundary(dict(verified_stages=len(entries),operator=name,seed=seed,stage=relative))
        operators.append(dict(operator=name,seed=seed,stages=len(approved)))
    certificate=destination/'reuse-certificate.json'
    cert=dict(passed=True,target_source_commit=producer['source_commit'],
              approved_entries_sha256=identity_hash(entries),scientific_approval=approval_reference,
              operators=operators)
    manifest=destination/'validated-reuse.json'
    data=dict(schema_version=1,target_source_commit=producer['source_commit'],
              certificate=dict(path=str(certificate),sha256=''),entries=entries)
    if certificate.exists() and json.loads(certificate.read_text())!=cert:raise ValueError('REUSE_CERTIFICATE_CHANGED')
    atomic_json(certificate,cert);data['certificate']['sha256']=digest_file(certificate)
    if manifest.exists() and json.loads(manifest.read_text())!=data:raise ValueError('REUSE_MANIFEST_CHANGED')
    atomic_json(manifest,data)
    return dict(path=str(manifest),sha256=digest_file(manifest),stages=len(entries))


def prepare(approval_reference,destination,producer,*,budget=None):
    destination=Path(destination).resolve();destination.mkdir(parents=True,exist_ok=True)
    with (destination/'reuse-preparation.lock').open('a+') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if budget is None:return _prepare(approval_reference,destination,producer)
        identity=dict(algorithm='certified-reuse-preparation-v1',producer=producer,
            approval=approval_reference,destination=str(destination),validator_sha256=digest_file(__file__))
        with CheckpointStore(destination/'reuse-preparation-progress',identity) as store:
            if store.state['complete']:
                from neutrinomass.database.validated_reuse import approved_reuse
                result=store.state['progress']['result'];verified(result)
                with approved_reuse(result['path'],source_commit=producer['source_commit']):pass
                return result
            def boundary(progress):
                budget.boundary(lambda:store.save(progress),progress=dict(phase='prepare-certified-reuse',**progress))
            result=_prepare(approval_reference,destination,producer,boundary)
            store.save(dict(result=result),complete=True);return result


if __name__=='__main__':
    from neutrinomass.database.provenance import scientific_contract
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('approval',type=Path);p.add_argument('destination',type=Path);a=p.parse_args()
    print(json.dumps(prepare(dict(path=str(a.approval.resolve()),sha256=digest_file(a.approval)),a.destination,
                             scientific_contract(runtime_provenance()))))
