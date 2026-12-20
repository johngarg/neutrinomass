#!/usr/bin/env python3
"""Persistent census queue workers. Every command requires a Slurm allocation."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import time
import traceback

from neutrinomass.database.checkpoints import WorkBudget,BudgetExpired,atomic_json,digest_file
from neutrinomass.database.provenance import runtime_provenance,scientific_contract
from neutrinomass.database.planning import generation_plan, save_plan, load_prepared_plan
from neutrinomass.database.pipeline import run_operator
from neutrinomass.database.work_queue import WorkQueue,progress_signature


def prepare(config,provenance):
    queue=WorkQueue(config["queue"])
    root=Path(config["root"])
    contract=scientific_contract(provenance)
    plan_hashes={str(seed):{} for seed in config["seeds"]}
    for operator in config["operators"]:
        plan=generation_plan(operator,config["assignment_size"])
        for seed in config["seeds"]:
            # One preparation job queues both seeds. Each plan must name the
            # seed of its consumer, regardless of the preparation process's seed.
            path=root/f"seed-{seed}"/operator/"plan.json"
            target=dict(contract,operator=operator,hash_seed=str(seed))
            plan_hashes[str(seed)][operator]=save_plan(path,target,plan)
            identifiers=[]
            for ordinal in range(len(plan)):
                identifier=f"{operator}/seed-{seed}/generation/{ordinal:08d}"
                queue.add(identifier,dict(operator=operator,unit=ordinal,stage="local-reduction"),
                    phase=config["phase"],seed=seed)
                identifiers.append(identifier)
            # Explicitly runnable finalisation; no ephemeral afterok chain.
            queue.add(f"{operator}/seed-{seed}/finalise",dict(operator=operator,unit=None,stage="all"),
                phase=config["phase"],seed=seed,dependencies=identifiers)
    atomic_json(root/"prepared.json",dict(
        source_commit=provenance["source_commit"],config_sha256=config["_sha256"],
        assignment_size=config["assignment_size"],plan_sha256=plan_hashes,
        operators=config["operators"],seeds=config["seeds"],queue=queue.summary()))


def work(config,provenance,*,seconds=5400):
    queue=WorkQueue(config["queue"])
    worker=os.environ["SLURM_JOB_ID"]
    seed=int(os.environ["PYTHONHASHSEED"])
    deadline=time.monotonic()+seconds
    contract=scientific_contract(provenance)
    root=Path(config["root"])
    prepared=json.loads((root/"prepared.json").read_text())
    if (prepared["config_sha256"] != config["_sha256"]
            or prepared["source_commit"] != contract["source_commit"]
            or prepared.get("assignment_size") != config["assignment_size"]
            or contract["hash_seed"] != str(seed)):
        raise ValueError("Incompatible queue preparation")
    plan_hashes=prepared["plan_sha256"][str(seed)]
    plans={}
    scratch=Path(os.environ.get("SLURM_TMPDIR",os.environ.get("TMPDIR","/tmp")))/f"erratum-{worker}"
    scratch.mkdir(parents=True,exist_ok=True)
    while deadline-time.monotonic()>300:
        selected=queue.claim(worker,phase=config["phase"],seed=seed)
        if selected is None:
            break
        payload=selected["payload"]
        operator=payload["operator"]
        output=root/f"seed-{seed}"/operator
        budget=WorkBudget(min(3300,deadline-time.monotonic()))
        budget.scratch_root=scratch
        try:
            with budget.signals():
                if operator not in plans:
                    plans[operator]=load_prepared_plan(output/"plan.json",plan_hashes[operator])
                historical = expected = None
                if payload["unit"] is None:
                    historical = Path(config["historical"])/f"op_{operator}.dat"
                    expected = config["historical_hashes"][operator]
                    if not expected:
                        raise ValueError(f"MISSING_HISTORICAL_HASH: {operator}")
                result=run_operator(operator,historical,
                    output,contract,unit=payload["unit"],stage=payload["stage"],
                    resume=True,prepared_plan=plans[operator],
                    budget=budget,scratch=scratch,expected_historical_sha256=expected)
        except BudgetExpired:
            owned=(output if payload["unit"] is None else
                   output/"units"/f"{payload['unit']:08d}")
            status=queue.continuation(selected["id"],worker,progress_signature(owned))
            print(json.dumps(dict(event="saved_continuation",unit=selected["id"],status=status)),flush=True)
            return 75 if status=="pending" else 2
        except BaseException as error:
            queue.fail(selected["id"],worker,dict(code="WORKER_FAILURE",type=type(error).__name__,
                message=str(error),traceback=traceback.format_exc()))
            raise
        queue.finish(selected["id"],worker,dict(output=str(output),stage=payload["stage"],
            unit=payload["unit"],report_sha256=digest_file(output/"report.json")
            if payload["stage"]=="all" else None))
        print(json.dumps(dict(event="unit_complete",unit=selected["id"],
            elapsed_seconds=time.monotonic()-budget.started)),flush=True)
    return 0


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command",choices=("prepare","work"))
    parser.add_argument("config",type=Path)
    args=parser.parse_args()
    if not os.environ.get("SLURM_JOB_ID"):
        parser.error("Spartan computations require Slurm")
    provenance=runtime_provenance()
    provenance["worker_driver_sha256"]=digest_file(__file__)
    provenance["worker_driver_path"]=str(Path(__file__).resolve())
    branch=subprocess.run(["git","symbolic-ref","-q","HEAD"],capture_output=True,text=True)
    if branch.returncode==0:
        parser.error("Worker checkout must be detached")
    config=json.loads(args.config.read_text())
    config["_sha256"]=digest_file(args.config)
    if config["source_commit"] != provenance["source_commit"]:
        parser.error("Config and tested source commit differ")
    if config["phase"] not in {"validation","production"}:
        parser.error("Unknown execution phase")
    if os.environ.get("SLURM_JOB_PARTITION")!="sapphire" or os.environ.get("SLURM_JOB_ACCOUNT")!="punim0011":
        parser.error("Workers require sapphire and account punim0011")
    if int(os.environ.get("SLURM_CPUS_PER_TASK","1"))!=1:
        parser.error("Workers require one allocated CPU")
    atomic_json(Path(config["root"])/"environments"/(os.environ["SLURM_JOB_ID"]+".json"),provenance)
    if args.command=="prepare":
        prepare(config,provenance)
        return 0
    from neutrinomass.database.validated_reuse import approved_reuse
    with approved_reuse(config.get("reuse_manifest"), source_commit=provenance["source_commit"]):
        return work(config,provenance)


if __name__=="__main__":
    raise SystemExit(main())
