"""Resumable artifact audit for the non-derivative index-allocation repair.

The scientific argument is documented in docs/index-allocation-repair.md.
This audits its preconditions, every approved checkpoint and every referenced
artifact. Derivative operators are deliberately excluded from this approval.
"""
import argparse,gzip,json,re,time
from collections import Counter
from pathlib import Path
from neutrinomass.database.checkpoints import CheckpointStore,WorkBudget,BudgetExpired,atomic_json,digest_file
from neutrinomass.database.rebuild import operator_registry,operator_kind,DERIVATIVE_KIND
from neutrinomass.database.validated_reuse import verified


def amplitude_names_safe(record):
    """True only if an old simultaneous renaming cannot capture an internal pair."""
    for term in record['terms']:
        for tensor in term:
            labels=[index.lstrip('-').lower() for index in tensor['indices']]
            names=Counter(label[1:]+'_' if label.startswith('_') else label for label in labels)
            if any(count>1 and re.fullmatch(r'[ucdi][0-9]+_',name) for name,count in names.items()):
                return False
    return True


def audit(roots,destination,*,old_commit,budget):
    destination=Path(destination);destination.mkdir(parents=True,exist_ok=True)
    candidates=[];registry=operator_registry()
    for root in map(Path,roots):
        for plan in sorted(root.glob('seed-*/*/plan.json')):
            op=plan.parent.name
            if op not in registry or operator_kind(op)==DERIVATIVE_KIND:
                continue
            data=json.loads(plan.read_text())
            if data['contract']['source_commit']!=old_commit:raise ValueError('AUDIT_SOURCE_CHANGED')
            candidates.append(dict(root=str(plan.parent.resolve()),operator=op,seed=int(plan.parent.parent.name.split('-')[1]),
                                   plan=dict(path=str(plan.resolve()),sha256=digest_file(plan))))
    identity=dict(algorithm='index-reuse-audit-v1',source_commit=old_commit,operators=candidates)
    with CheckpointStore(destination/'checkpoint',identity) as store:
        if store.state['complete']:return json.loads(store.verify(store.state['artifacts']['audit']).read_text())
        with store.database() as db:
            db.execute('create table if not exists checked(path text primary key, manifest text)')
            processed=store.state.get('progress',{}).get('processed',0)
            def save():store.snapshot(db,dict(processed=processed))
            for candidate in candidates:
                root=Path(candidate['root']);plan=json.loads(verified(candidate['plan']).read_text())
                for checkpoint in sorted(root.rglob('checkpoint.json')):
                    relative=str(checkpoint.parent.relative_to(root))
                    if relative=='publication' or relative.startswith('summary-'):continue
                    row=db.execute('select manifest from checked where path=?',(str(checkpoint),)).fetchone()
                    if row:
                        if digest_file(checkpoint)!=row[0]:raise ValueError('AUDIT_PREVIOUS_CHECKPOINT_CHANGED')
                        continue
                    state=json.loads(checkpoint.read_text())
                    if not state['complete']:continue
                    if any(state['contract'].get(k)!=v for k,v in plan['contract'].items()):raise ValueError('AUDIT_STAGE_CONTRACT_CHANGED')
                    with CheckpointStore(checkpoint.parent,state['contract']) as stage:
                        if relative=='structural':
                            artifact=stage.verify(state['artifacts']['output'])
                            with gzip.open(artifact,'rt') as stream:
                                for line in stream:
                                    if not amplitude_names_safe(json.loads(line)):raise ValueError('AUDIT_INTERNAL_INDEX_CAPTURE_NOT_EXCLUDED')
                    db.execute('insert into checked values (?,?)',(str(checkpoint),digest_file(checkpoint)));processed+=1
                    budget.boundary(save,progress=dict(stage='repair-reuse-audit',processed=processed,operator=candidate['operator']))
            result=dict(passed=True,source_commit=old_commit,operators=[])
            for candidate in candidates:
                root=Path(candidate['root']);stages={}
                for path,sha in db.execute('select path,manifest from checked where path like ?',(str(root)+'/%',)):
                    stages[str(Path(path).parent.relative_to(root))]=dict(path=path,sha256=sha)
                if any(stage.startswith('amplitudes') for stage in stages) and 'structural' not in stages:
                    raise ValueError('AUDIT_AMPLITUDE_PRECONDITION_MISSING')
                result['operators'].append(dict(candidate,stages=stages,reason='PROVED_ALPHA_RENAMING'))
            # publish_lines is gzip; save a normal JSON sidecar for downstream approval assembly.
            atomic_json(destination/'audit.json',result)
            ref=store.publish_file(destination/'audit.json',suffix='.json')
            store.snapshot(db,dict(processed=processed))
            store.save(dict(processed=processed),artifacts={'audit':ref},complete=True)
            return result


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('destination');p.add_argument('roots',nargs='+');p.add_argument('--old-commit',required=True);p.add_argument('--time-budget',type=float,default=3300);a=p.parse_args();budget=WorkBudget(a.time_budget)
    try:
        with budget.signals():result=audit(a.roots,a.destination,old_commit=a.old_commit,budget=budget)
        print(json.dumps(dict(passed=True,operators=len(result['operators']))))
    except BudgetExpired:raise SystemExit(75)
