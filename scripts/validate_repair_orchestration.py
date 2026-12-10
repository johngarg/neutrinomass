"""Run the repair-driver regression suite under both seeds in pinned Slurm."""
import argparse,json,os,subprocess,sys,xml.etree.ElementTree as ET
from pathlib import Path
from neutrinomass.database.provenance import runtime_provenance
from neutrinomass.database.checkpoints import atomic_json,digest_file


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('output',type=Path);a=parser.parse_args()
    if not os.environ.get('SLURM_JOB_ID'):parser.error('Spartan validation requires Slurm')
    p=runtime_provenance();root=Path(p['source_directory']);a.output.mkdir(parents=True,exist_ok=True)
    assert p['python_version']=='3.11.3'
    tests=['index_repair_driver_test.py','erratum_campaign_chain_test.py','erratum_execution_manifest_test.py',
           'import_reused_queue_test.py','index_repair_gate_test.py','erratum_gate_test.py','erratum_recovery_test.py',
           'prepare_index_reuse_test.py','repaired_campaign_test.py','index_repair_admission_test.py','index_repair_actions_test.py']
    for seed in (0,1):
        xml=a.output/f'seed-{seed}.xml';env=dict(os.environ,PYTHONHASHSEED=str(seed),PYTHONPATH=str(root))
        with xml.with_suffix('.log').open('w') as log:
            subprocess.run([sys.executable,'-m','pytest','-q','--junitxml='+str(xml),*tests],cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        suites=ET.parse(xml).getroot().findall('testsuite');count=sum(int(s.attrib['tests']) for s in suites)
        assert count>=30 and all(not any(int(s.attrib[k]) for k in ('errors','failures','skipped')) for s in suites)
        atomic_json(xml.with_suffix('.json'),dict(passed=True,tests=count,environment=dict(p,hash_seed=str(seed)),
            junit_sha256=digest_file(xml),validator_sha256=digest_file(__file__)))
    atomic_json(a.output/'complete.json',dict(passed=True,source_commit=p['source_commit'],seeds=[0,1],tests_each_seed=count))


if __name__=='__main__':main()
