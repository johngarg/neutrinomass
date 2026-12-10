import pytest
from neutrinomass.database.work_queue import WorkQueue
from scripts.import_reused_queue import import_unit


def test_import_is_idempotent_but_cannot_change_owned_or_completed_work(tmp_path):
    queue=WorkQueue(tmp_path/'queue.sqlite3');payload=dict(operator='1',unit=0,stage='local-reduction');result=dict(verified='proof')
    queue.add('unit',payload,phase='production',seed=0)
    queue.add('finalise',{'stage':'all'},phase='production',seed=0,dependencies=['unit'])
    import_unit(queue,'unit',payload,result);import_unit(queue,'unit',payload,result)
    assert queue.claim('worker',phase='production',seed=0)['id']=='finalise'
    with pytest.raises(ValueError,match='RESULT_CHANGED'):import_unit(queue,'unit',payload,{'verified':'different'})
    with pytest.raises(ValueError,match='ALREADY_OWNED'):import_unit(queue,'finalise',{'stage':'all'},result)
    with pytest.raises(ValueError,match='PAYLOAD_CHANGED'):import_unit(queue,'unit',{},result)
