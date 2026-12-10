# Collision-free index allocation and certified stage reuse

The 52a failure came from `colour_singlets(..., overcomplete=True)` drawing a
counter-generated colour name already present in the loaded operator. SymPy's
counter records allocations in the current process, not names imported from
serialized expressions. The failed unit is topology `2s6f_12`, colour 2,
assignments [768,1024), ordinal 213. Its old successful cold run contains 54
records. The repaired run at counter 9346 reproduces those ordered records under
exact equivalence in both directions under both hash seeds.

## Allocation changes

`Index.fresh(type_, avoid=...)` excludes canonical names by tensor-index type,
independently of variance. `Index.indices_in` traverses complete tensor factors,
including contracted indices. Batch field allocation reserves all newly chosen
names. Existing call syntax remains supported for isolated new expressions.

The call-site audit covers:

- Colour epsilon pairs: reserve the whole input operator and delta factors.
- `contract_su2`: an unindexed operand reserves the indexed opposite operand.
- Slashed fermion differentiation: reserve every field in the current vertex.
- One-derivative closure/restoration: reserve the entire explicit contraction.
- One- and two-momentum ambient extensions: reserve the existing operator and
  earlier momentum factors; use the same rule for denominator momentum squares.
- Stripped occurrence keys: the fresh Lorentz field is isolated from other
  Lorentz factors; retained gauge indices have different types. Reserve those
  retained indices explicitly anyway.
- Reconstructed derivative operators: reserve the retained epsilon factors and
  gauge indices and all previously constructed Lorentz factors.
- Amplitude freshening: reserve all input vertices, external leaf fields and
  previously allocated replacements. Rename both variances consistently with
  simultaneous substitutions. Generation indices are intentionally retained.

Counter resets are validation fixtures only. Production does not reset counters,
randomize names, or suppress allocation exceptions.

## Conditions for reuse of non-derivative results

This argument does **not** approve arbitrary artifacts merely because a run
finished. `audit_index_reuse.py` verifies each original stage contract and all
its artifacts and excludes derivative operators. An independent validation
certificate is still required before creating a reuse manifest.

For the non-derivative generation path, the only changed allocation executed by
completion generation is the extra colour epsilon's dummy index. The original
operator's external labels, field occurrences, colour-family ordering, topology
selection and assignment ranges are unchanged. A collision with an existing
external colour label repeats that label inside one of the two epsilon tensors
and raises before partition enumeration. A collision with an already contracted
pair repeats a contraction when the product is assembled and also raises; it is
not converted to a failed/vanishing completion by this entry point. Thus a
successfully published generation unit has not silently skipped this case.
The repair changes a bound dummy name, preserving the tensor identity and all
contraction multiplicities; it does not discard any partition.

The decoded validation, physical equivalence, serialization and historical
non-derivative normalization algorithms are unchanged. The global comparator
already deployed as backend `6cea14b` is incorporated unchanged in the repaired
source. Its prior certified full 71p replay remains separate evidence.

The previous amplitude freshener uses a one-to-one mapping of all non-generation
free index names, with distinct target names across vertices. The pinned SymPy
1.2 `fun_eval` substitutes from an immutable mapping into the original index
list, so an overlap between a target and another source name is not a cascading
substitution. Vertex inputs do not remain as additional factors in the induced
amplitude. Generation indices are a separate type and deliberately unchanged.
The possible exception is capture of a tensor-local contracted pair, which
`fun_eval` does not rename. The artifact audit therefore checks every structural
input record to completed amplitude work and rejects approval if such a pair
has a name in the counter-generated namespace (`cN_`, `iN_`, `uN_`, `dN_`).
Canonical contracted names such as `c_0` are outside that namespace. When this
precondition holds, both old and new constructions are the same contraction
under a bijective renaming, preserving coefficients and identical-field
symmetrisation. Unknown shapes or failed preconditions require recomputation.

Derivative controls are recomputed rather than approved by this argument.
Derivative insertion may combine old and new Lorentz ports; successful old
execution alone is insufficient to certify those paths. Exact scientific
comparisons and historical accounting for D3, D5b and D20 are mandatory.

## Manifest and publication rules

A reuse manifest binds each destination to the hash of an original complete
checkpoint, its original producer, one exact target contract and a scientific
approval reason. Its certificate binds the full entry set. The destination
retains the original checkpoint bytes and immutable artifacts; it never claims
that the new producer generated old data. Ordinary checkpoints retain exact
contract equality. Explicit reuse is scoped to a worker/CLI invocation and
cannot publish new data through an approved legacy stage.

The preparation command verifies plans and environment fields, copies immutable
artifacts using hard links, and serializes publication with a lock. Partial
stages are not imported. Summaries and publication run under the repaired
producer and reports reference the reuse manifest. No scientific submission
block is cleared until complete 52a, repaired controls, two-seed regression,
artifact audit and the renewed 71p gate have passed.

## Repair acceptance and restart

The scientific producer is frozen independently from the acceptance driver.
`validate_index_repair.py` checks complete local and Spartan JUnit evidence for
both seeds, fresh controls against the old controls, all 630 generation ranges
of 52a under both seeds, exact ordered raw/class comparisons, the 476 saved old
52a generation units, recovery replicas and measured resource headroom. The
source bridge to the fresh 52a producer compares actual scientific module
bytes; only the reviewed reuse and admission hooks may differ.

The old 71p gate is renewed only after the repair acceptance certificate exists.
Every copied stage is checked through its explicit reuse approval. All required
unit checkpoints and assignments, all 264 topologies, all 758,208 generated
records, complete historical accounting and unchanged scientific reports are
required. Every old/new published artifact must be byte-identical. The old
recovery evidence is revalidated with its original producer; the new 52a fault
replicas separately exercise the repaired producer. The renewed gate is written
without changing the campaign ledger or clearing a submission block.

`import_reused_queue.py` imports only complete non-derivative generation,
decoding and local-reduction triples into a fresh queue. It calls the same
contract checks as the native pipeline and retains an explicit reuse-manifest
reference in each queue result. Partial stages remain pending. Finalisation is
always runnable, and new publication is required under the new producer. The
import has its own sealed progress checkpoint and rejects changes to the plan,
config, approval, existing results or work already owned by a worker.

The repair driver can submit validation while preserving one explicitly
recorded original submission block. It cannot use that exception for production,
and a different failure stops the sequence. Its immutable action specifications,
Slurm accounting, retry cap, no-progress detection and budget reservations use
the same campaign controller as production. The new execution manifest starts
with one worker, records partial stage reuse as `resume`, and still requires an
owning queue worker to publish each final operator report before sealing.

`prepare_index_campaign.py` selects audited non-derivative stages from the old
census and pilot, plus the accepted fresh controls and complete 52a runs. Its
approval binds each historical input and accepted report. Preparation checkpoints
between stages and can safely repeat verification after interruption. It does
not copy partial stages, summary checkpoints or publication checkpoints.

`index_repair_actions.py` binds the now-complete evidence into immutable action
specifications. The validation sequence is acceptance, stage preparation,
independent 71p republication under both seeds, renewed gate, and admission.
`admit_index_campaign.py` atomically archives the original submission block and
replaces the old gate only if that exact block remains unchanged, all old
production allocations are reconciled, and both budgets remain within their
limits. Repeated admission is idempotent; a new failure cannot be cleared by it.

After admission, execution preparation creates a fresh full-inventory queue,
imports verified complete units, and publishes the controller configuration.
`run_repaired_campaign.py` starts at one worker. Only a completed worker with new
published work and verified resource headroom permits expansion to four. It
monitors both seeds, explicitly seals the finished execution manifest, runs the
resumable finaliser and global model comparison, and records final accounting.
Any scientific failure, incompatible artifact or exhausted allocation stops
submission. No old failed queue is reset or reused as the new execution queue.

The driver and scientific producer may be different clean Git commits. Workers
always import the frozen producer through the recorded `PYTHONPATH`; companion
validators are loaded from their recorded driver paths. Full scientific tests
validate the producer, and both-seed orchestration tests validate the final
driver. Hash-bound settings and action specifications record the distinction.
For a deployed sequence, run the following metadata commands after loading
`GCCcore/11.3.0` and `Python/3.11.3` and setting `PYTHONPATH` to its driver checkout:

```sh
python scripts/run_index_repair.py /persistent/repair/validation-sequence/config.json
python scripts/run_repaired_campaign.py /persistent/repair/production-controller/config.json
```

The second command requires completed admission and import; the deployment
wrapper runs it only after successful completion of the first. All scientific
actions are submitted to Slurm with the shared reservation ledger. Validation
uses the explicitly approved 225-core-hour ceiling; the complete campaign,
including failed attempts and finalisation, remains capped at 3,000 core-hours.
