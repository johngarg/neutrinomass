"""Atomically resolve the original block after the renewed gate has passed."""
import argparse,json,os
from pathlib import Path
from neutrinomass.database.campaign import CampaignLedger
from neutrinomass.database.checkpoints import atomic_json,digest_file
from neutrinomass.database.validated_reuse import approved_reuse,verified


def admit(spec):
    gate=json.loads(verified(spec['gate']).read_text());acceptance=json.loads(verified(spec['acceptance']).read_text())
    producer=spec['producer_commit']
    if (not gate['passed'] or gate['producer_commit']!=producer or not acceptance['passed'] or
        acceptance['target_source_commit']!=producer or gate['repair_acceptance']!=spec['acceptance'] or
        gate['original_gate']!=spec['original_gate'] or gate['reuse_manifest']!=spec['reuse_manifest']):
        raise ValueError('REPAIR_ADMISSION_PROOF_MISMATCH')
    if gate['validator_sha256']!=digest_file(Path(__file__).with_name('validate_index_repair.py')):
        raise ValueError('REPAIR_ADMISSION_VALIDATOR_CHANGED')
    verified(spec['original_gate'])
    for ref in acceptance['evidence']:verified(ref)
    with approved_reuse(verified(spec['reuse_manifest']),source_commit=producer):pass
    ledger=CampaignLedger(spec['ledger']);new_gate=dict(spec['gate'],producer_commit=producer)
    with ledger.transaction() as state:
        existing=[r for r in state.get('resolved_submission_blocks',[]) if r['gate']==new_gate]
        if existing:
            if state.get('submission_block') or state['production_gate']!=new_gate:raise ValueError('REPAIR_ADMISSION_STATE_CHANGED')
            resolution=existing[0]
        else:
            if state.get('submission_block')!=spec['original_block']:raise ValueError('REPAIR_ADMISSION_BLOCK_CHANGED')
            old=state['production_gate']
            if {k:old[k] for k in ('path','sha256')}!=spec['original_gate']:raise ValueError('REPAIR_ADMISSION_ORIGINAL_GATE_CHANGED')
            if state.get('accounting_anomaly'):raise ValueError('REPAIR_ADMISSION_ACCOUNTING_ANOMALY')
            if any(j['phase']!='validation' and 'allocated_core_seconds' not in j for j in state['jobs'].values()):
                raise ValueError('REPAIR_ADMISSION_OLD_PRODUCTION_STILL_LIVE')
            if (CampaignLedger.charged(state)>state['limit_core_seconds'] or state['limit_core_seconds']!=3000*3600 or
                CampaignLedger.charged(state,'validation')>state['pilot_limit_core_seconds'] or state['pilot_limit_core_seconds']>225*3600):
                raise ValueError('REPAIR_ADMISSION_BUDGET_EXHAUSTED')
            resolution=dict(original_block=state['submission_block'],original_gate=old,gate=new_gate,
                acceptance=spec['acceptance'],reuse_manifest=spec['reuse_manifest'],
                reason='Accepted allocator repair and renewed pilot; original failed queue and artifacts remain preserved.')
            state.setdefault('resolved_submission_blocks',[]).append(resolution)
            state['production_gate']=new_gate;state.pop('submission_block')
    atomic_json(spec['output'],dict(passed=True,**resolution));return resolution


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('spec',type=Path);a=parser.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):parser.error('Run admission with the bounded validation sequence')
    result=admit(json.loads(a.spec.read_text()));print(json.dumps(dict(admitted=True,producer_commit=result['gate']['producer_commit'])))
