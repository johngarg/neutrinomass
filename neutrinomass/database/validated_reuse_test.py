import json
import shutil
import pytest
from neutrinomass.database.checkpoints import CheckpointStore,atomic_json,digest_file,identity_hash
from neutrinomass.database.validated_reuse import approved_reuse,reference


def fixture(tmp_path,complete=True):
    old=tmp_path/'old';new=tmp_path/'new'
    old_contract={'source_commit':'old','input_hash':'same','algorithm':'a'}
    target=dict(old_contract,source_commit='new')
    with CheckpointStore(old,old_contract) as s:
        a=s.publish_lines(['payload']);s.save({'cursor':1},artifacts={'output':a},complete=complete)
    shutil.copytree(old,new)
    ref={'path':str(old/'checkpoint.json'),'sha256':digest_file(old/'checkpoint.json')}
    entries={str(new.resolve()):dict(checkpoint=ref,target_contract=target,original_source_commit='old',reason='EXACT_REPLAY')}
    approval=tmp_path/'scientific-approval.json';atomic_json(approval,dict(passed=True,target_source_commit='new'))
    cert=tmp_path/'certificate.json';atomic_json(cert,dict(passed=True,target_source_commit='new',approved_entries_sha256=identity_hash(entries),scientific_approval=dict(path=str(approval),sha256=digest_file(approval))))
    manifest=tmp_path/'reuse.json';atomic_json(manifest,dict(schema_version=1,target_source_commit='new',certificate=dict(path=str(cert),sha256=digest_file(cert)),entries=entries))
    return old,new,target,manifest,a


def test_cross_revision_requires_explicit_scoped_approval(tmp_path):
    old,new,target,manifest,_=fixture(tmp_path)
    before=(old/'checkpoint.json').read_bytes()
    with pytest.raises(ValueError,match='Incompatible'):
        with CheckpointStore(new,target):pass
    with approved_reuse(manifest,source_commit='new'):
        assert reference()['sha256']==digest_file(manifest)
        with CheckpointStore(new,target) as s:
            assert s.read_only and s.state['contract']['source_commit']=='old'
            with pytest.raises(ValueError,match='immutable'):s.save({})
    assert reference() is None
    assert (old/'checkpoint.json').read_bytes()==before==(new/'checkpoint.json').read_bytes()
    with pytest.raises(ValueError,match='Incompatible'):
        with CheckpointStore(new,target):pass


def test_changed_target_and_partial_stage_rejected(tmp_path):
    _,new,target,manifest,_=fixture(tmp_path,complete=False)
    with approved_reuse(manifest,source_commit='new'):
        with pytest.raises(ValueError,match='INCOMPLETE'):
            with CheckpointStore(new,target):pass


def test_approval_binds_dependencies_and_producer(tmp_path):
    _,new,target,manifest,_=fixture(tmp_path)
    with pytest.raises(ValueError,match='PRODUCER'):
        with approved_reuse(manifest,source_commit='different'):pass
    with approved_reuse(manifest,source_commit='new'):
        with pytest.raises(ValueError,match='CONTRACT_CHANGED'):
            with CheckpointStore(new,dict(target,input_hash='changed')):pass


def test_edited_manifest_and_corrupt_artifact_rejected(tmp_path):
    _,new,target,manifest,a=fixture(tmp_path)
    (new/a['path']).write_bytes(b'truncated')
    with approved_reuse(manifest,source_commit='new'):
        with pytest.raises(ValueError,match='Damaged'):
            with CheckpointStore(new,target):pass
    m=json.loads(manifest.read_text());m['entries'][str(new)]['target_contract']['input_hash']='changed';atomic_json(manifest,m)
    with pytest.raises(ValueError,match='APPROVAL'):
        with approved_reuse(manifest,source_commit='new'):pass


def test_parallel_reuse_readers_cannot_publish(tmp_path):
    _,new,target,manifest,_=fixture(tmp_path)
    with approved_reuse(manifest,source_commit='new'):
        with CheckpointStore(new,target) as a,CheckpointStore(new,target) as b:
            assert a.state==b.state
            with pytest.raises(ValueError,match='immutable'):b.publish_lines(['new'])


def test_scientific_evidence_is_still_required_at_use_time(tmp_path):
    _,_,_,manifest,_=fixture(tmp_path)
    (tmp_path/'scientific-approval.json').write_text('{}')
    with pytest.raises(ValueError,match='REFERENCE_CHANGED'):
        with approved_reuse(manifest,source_commit='new'):pass
