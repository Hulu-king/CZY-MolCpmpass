# Legacy crop operation validation — proposal 1

R2 proposal only. No implementation or integration permission. This is the
existing M02/M11 archive/source consistency obligation, not another work item.
Baseline: uncommitted tree `e7c9d20a8010c0d804ef2bf21a3edb09dc2085cf`;
formal product remains `a052d0f337f5b94dd99b353d931f72f3f9de83fc`.
Save/export API specification 1 is unchanged. Its separate implementation
review gate and the old crop HOLD remain in force.

## Problem and required behavior

The ordinary archive route checks embedded source hashes using
`_check_crop_context`, then requests `model_info` without the provenance.
It copies the original provenance into the accepted graph after parsing.
The portable-history route additionally reconstructs receipt-bound crops.
These routes therefore do not currently establish the same relationship
between a recorded source, crop controls and historical candidate.

Required behavior for a recognized `cartesian_crop` record: the recorded
source and operation must reproduce that record's own historical candidate.
Current source bytes or a mutually consistent set of JSON hashes alone do
not establish this relationship. Do not equate it with external source
authentication. Do not require the current document's QM mask or electronic
draft to equal the historical crop checkpoint: both may be edited later.

Two counterexample shapes must be distinguished:

1. Change a stored preview bound, preserving source and preview hashes.
2. Replace the cached historical candidate with a chemically valid different
   geometry, and recompute candidate/preview hashes consistently while
   retaining the recorded source and crop controls.

Successful ordinary parsing is insufficient for either relationship check.
Keep original and negative-copy files intact; do not repair or rewrite them
silently, mark them as validated, or discard provenance to make them load.

## Bounded implementation in existing owners

Only three production owners are proposed. No new controller, module,
registry, background service, document schema, operation enum or writer.
The schema1 document, history envelopes1/2,50-state,32 MiB history and16 MiB
file limits remain unchanged.

1. **molecular_fragments.py**: extract the existing receipt replay proof into
   a private `_check_crop_operations(provenance, *, checked=None) -> None`.
   Walk the same `geometry_source` and embedded-source provenance links as
   the existing context guard. For each recognized crop node, retain source
   hash and optional quantum-context validation, then reconstruct the
   submitted `model_geometry` crop request from its recorded source and
   preview controls. Reuse `crop_structure`; do not implement another crop
   algorithm or molecular parser. Require a real non-no-op crop, full preview
   equality, historical candidate equality, and consistency of the recorded
   change/observations with the reconstructed result. Check required known
   record fields; do not ban unrelated passive extension keys by accident.

   Use a request-local set of validated canonical node digests. Validate
   content before cache admission, bind the complete node rather than just
   caller-supplied digest strings, and retain no full reconstructed graphs
   in the cache. No global state, cross-document reuse or persistent cache.

   `read_document` should use the same proof for provenance nodes, including
   nodes whose undo predecessor was evicted. Keep every existing receipt,
   predecessor/source, current-position, graph/atom and quantum invariant.
   Replace duplicated replay only where the extracted helper proves the
   same full existing invariant; do not weaken portable-history checks.

2. **molecular_backend.py**: the existing `model_info` path validates an
   explicitly supplied `coordinate_provenance` through that helper before
   returning a candidate. Requests without provenance retain their current
   behavior. Unknown provenance kinds remain passive as before; this proposal
   concerns recognized crop nodes. Run molecular parsing/replay only in the
   existing chemical worker, with no optimization, embedding, force field,
   quantum calculation, input mutation or file write.

3. **molecular_ui.py**: ordinary `open_document.calculate` passes the already
   captured provenance with its existing `model_info` request. Keep the
   existing asynchronous candidate/owner guards and error channel. A worker
   refusal cannot adopt the target, replace structure/draft/history/source,
   acknowledge a saved baseline or claim successful completion. Existing
   lifecycle tokens remain monotonic; do not roll tokens back to revive
   stale workers. The current lightweight `_check_crop_context` stays in GUI
   preflight; do not execute chemical replay on the Qt thread.

Do not merge ordinary loading into the stricter portable-history document
header parser in this change. Preserve existing supported optional/partial
legacy quantum drafts and unfinished text; do not turn draft persistence
into calculation admission. Preserve ordinary header/default handling,
current-file source attribution, label/mask/constraint/center restoration,
Cancel behavior and all current owner consistency guards. The helper checks
historical operation records, not a claim that every later edit was a crop.

## Compatibility and failure contract

Use the retained source commit `77ad760f7475f244e632b75adbc128ffcaebe74d`
(tree `394694c1986b4d30d8f4273bc3c1c9f7de333600`) to generate a real legacy
archive without optional source_quantum_context or portable crop_history.
It must still open through current actual Qt/chemical-worker owners, with
ordered IDs, exact coordinates, labels, masks, constraints, layout,
provenance and supported unfinished electronic draft preserved.

That is one historical source version with retained dependencies, not a
recreated historical installation or every-version compatibility proof.
If dependency/model changes prevent exact replay of a supported record,
retain the original and report a specific compatibility failure. Do not
invent tolerances, rewrite old version fields or silently weaken an existing
portable replay check. Broader version migration needs separate evidence
and a reviewed policy, not an implicit fallback in this increment.

Recognized malformed records must fail with a useful reason. Original input
files stay byte-identical. For an asynchronous read failure, assert no target
adoption or document/draft/history/saved-source replacement, with the existing
monotonic load-attempt lifecycle preserved. A dispatched `open_document`
return value is not proof that asynchronous loading succeeded.

Preserve valid post-crop QM edits, later ordinary geometry operations whose
provenance wraps the old crop, missing optional historical quantum contexts,
and explicitly evicted undo predecessors. No invented origin Undo state.
Source authenticity, every historical version and full research acceptance
remain separate gates.

## Executable acceptance and resource plan

1. Add durable cases to existing `test_selection_transform.py`: actual valid
   old representation, both counterexamples above, nested records, optional
   context, post-crop live QM changes, and no mutation. Exercise the full
   chemical worker, not only copied validators or monkeypatched success.
2. Keep one canonical synthetic legacy fixture in the existing
   `tests/workbench/fixtures` directory, with producer commit/tree, complete
   SHA and a small provenance description. It must have a measured actual
   historical writer; do not label a current hand-built dict historical.
3. Extend the existing native acceptance driver with a bounded legacy input
   route. Test genuine positive load and both negative records, source/draft/
   history/saved-state custody and actual asynchronous completion. Retain the
   two original accepted-negative R0 outputs as counterexamples.
4. Run existing portable-history tests and affected crop owner/history/native
   workflows, including interleaved reorder/crop and pruned origins. Run full
   units on the final frozen source; bind each actual run to its own version.
   Do not relabel prior e7 or historical execution as a new-source result.
5. Measure wall time and peak RSS for the existing500-atom retained-history
   case and repeated crops before/after. Prove repeated identical nodes do
   not trigger repeated chemical replay within one request. Preserve limits
   and retain at least8 GiB available memory and10 GiB disk. Default one local
   CPU worker,2threads; no Gaussian, paid service, remote/HPC or GPU production.

Both independent non-author reviewers must cover the same proposal and
source dependencies before this admission-policy change is implemented.
Code review and actual owner runtime qualification remain separate after
implementation. Existing e7 review opinions are not approval of this new
legacy-operation policy. All16domains/56features/65Ester points/30original
workflows/48requirements/24work items remain unchanged and unaccepted where
their scientific, platform, independent or experimental evidence is missing.
