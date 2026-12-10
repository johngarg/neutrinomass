"""Explicit read-only reuse of complete stages from certified older producers.

This does not relax ordinary checkpoint identity checks. A scoped manifest
binds every legacy checkpoint to one exact new contract, with independent
scientific approval and preserved original producer provenance.
"""
from contextlib import contextmanager
from contextvars import ContextVar
import json
from pathlib import Path

from neutrinomass.database.checkpoints import digest_file, identity_hash

_active = ContextVar('validated_stage_reuse', default=None)
REASONS = {'UNAFFECTED_ALGORITHM', 'EXACT_REPLAY', 'PROVED_ALPHA_RENAMING'}


def verified(reference):
    path = Path(reference['path'])
    if digest_file(path) != reference['sha256']:
        raise ValueError('REUSE_REFERENCE_CHANGED: '+str(path))
    return path


@contextmanager
def approved_reuse(path, *, source_commit):
    if path is None:
        yield
        return
    path = Path(path).resolve()
    manifest = json.loads(path.read_text())
    if manifest.get('schema_version') != 1 or manifest['target_source_commit'] != source_commit:
        raise ValueError('REUSE_TARGET_PRODUCER_MISMATCH')
    certificate = json.loads(verified(manifest['certificate']).read_text())
    entries = manifest['entries']
    if (certificate.get('passed') is not True
            or certificate['target_source_commit'] != source_commit
            or certificate['approved_entries_sha256'] != identity_hash(entries)):
        raise ValueError('REUSE_SCIENTIFIC_APPROVAL_MISSING')
    approval = json.loads(verified(certificate['scientific_approval']).read_text())
    if approval.get('passed') is not True or approval.get('target_source_commit') != source_commit:
        raise ValueError('REUSE_SCIENTIFIC_APPROVAL_MISSING')
    if any(entry.get('reason') not in REASONS for entry in entries.values()):
        raise ValueError('REUSE_UNSUPPORTED_APPROVAL')
    token = _active.set(dict(manifest=manifest, reference=dict(path=str(path), sha256=digest_file(path))))
    try:
        yield
    finally:
        _active.reset(token)


def reference():
    active = _active.get()
    return active['reference'] if active else None


def approve_checkpoint(directory, requested_contract, state):
    active = _active.get()
    if active is None:
        return False
    entry = active['manifest']['entries'].get(str(Path(directory).resolve()))
    if entry is None:
        return False
    if not state.get('complete'):
        raise ValueError('REUSE_INCOMPLETE_STAGE')
    if entry['target_contract'] != requested_contract:
        raise ValueError('REUSE_TARGET_CONTRACT_CHANGED')
    source = verified(entry['checkpoint'])
    # The copied manifest retains the exact original contract and producer.
    if digest_file(Path(directory)/'checkpoint.json') != entry['checkpoint']['sha256']:
        raise ValueError('REUSE_LOCAL_CHECKPOINT_CHANGED')
    original = json.loads(source.read_text())
    if original != state or state['contract'].get('source_commit') != entry['original_source_commit']:
        raise ValueError('REUSE_ORIGINAL_PRODUCER_CHANGED')
    return True
