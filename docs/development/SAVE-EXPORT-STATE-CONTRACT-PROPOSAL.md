# Molecular save/export state contract — proposal 4

R2 design only: zero independent approvals, no implementation. This is the
existing molecular save/export chain, including coordinate/index binding.
The original 16 domains, 56 features, 65 Ester points, 30 workflows, 48
requirements and 24 work items remain in scope; their recorded completion
states and original acceptance criteria are unchanged.

## Pinned source and R0 evidence

Original R0 baseline: `3e8ff9d77419316c21165cb393f49c8008fd62ab`.
Current guarded source: `b480569f392eba250b6aa7b1a976e375563fa691`, tree
`f657c5d3a89e405be37d114f3d4e06733653875e`: an R1 delta reuses existing
parent-context validation on ordinary archive reads.650units and all seven
native workflows pass; independent review remains pending. This source
qualification changes none of the proposed R2 A/B contract below. Earlier
R0 runs remain pinned in their own source/receipt packages.

Evidence root:
`exports/continuous_development_20261105/M02-M11-coordinate-transforms/graph-order-crop/cartesian-crop/native-ui/`.
Each directory pins source, execution, commit and raw failed evidence.

| Directory | Actual evidence and limits |
| --- | --- |
| save-export-contract | Frozen/basis edits across three formats:31 prerequisites, dirty invariant fails;12 real archive reopens distinguish saved states.633 blobs verified. |
| save-snapshot | Four prerequisites, snapshot invariant fails: queued geometry adoption leaves0.12 Å unsaved but clean. Settings-only control is consistent.633 blobs verified. Qt chooser substitution, not physical modal/engine concurrency. |
| persistence-boundaries |16 prerequisites, index invariant fails. Original carbon maps to1; reorder emits8, source hydrogen. Actual archive reopen binds another index to non-coordinate JSON.634 blobs verified. |

The third run also loads real XYZ8/PDB501/CRYST1-PDB8 inputs. Unparsed and
501-atom complete save refuse without changing state but say “open a
molecule” despite a loaded structure. Explicit periodic graph metadata is
injected only to test its existing refusal guard. The simple CRYST1 route
has no molecular graph; exported geometry contains no CRYST1. No periodic
perception, force field, trajectory or QM/MM calculation is claimed.
Native runs use real owners, serializers, writes and reopen, with filename
substitution. Analytic graph/PDB pairing is not PDB chemical perception.
Original files are byte-identical. Live inventory shows no Ctrl+S owner;
physical shortcut/platform acceptance remains open.

## Single state contract

Only successful consistent complete saves and validated load/reset establish
the complete molecular baseline. Geometry, index, quantum-input and image
exports never acknowledge that baseline. A clean document stays clean;
a dirty document stays dirty after export, including pure coordinate edits.
Undo/Redo compares against the unchanged saved baseline. Sidecar provenance
is not a complete restore document.

Use existing history/page/workspace/core owners. No per-field switches,
second controller/history, global source registry or project format. Keep
numerical geometry_signature separate from QM/electronic state; untracked
metadata are not implied persisted.

## Proposed bounded implementation, after two non-author reviews

A. Complete save and geometry export:

1. Restore StructureHistory.mark_saved() as a complete acknowledgement;
   remove partial include_qm after removing its only product caller. Keep
   existing saved fields/dirty comparisons; no history/schema rewrite.
2. StructurePage.save retains existing validation, exclusive destinations
   and serializers but never changes saved fields. Show geometry-export
   success and, when dirty, unsaved work-document changes. Preserve specific
   geometric-center warnings. Use the existing live Chinese/English path.
3. Freeze the intended request, QM assignment, quantum draft and source,
   bound by existing source/draft stamps, before the destination chooser.
   If that binding or a coordinate draft changes, refuse before writing or
   acknowledging and request a fresh save. This conservative contract also
   refuses an in-dialog settings-only change; the R0 positive control shows
   that such a change alone need not corrupt today's file. A normal unchanged
   complete-save control must continue to succeed.
4. Retain exclusive Save As (`open('x')`), no overwrite or new active-save
   path. A write/serializer failure never acknowledges state. Do not remove
   partial failed files automatically. Do not promise crash durability from
   a successful high-level write without testing the actual failure boundary.
5. Rename the existing Ctrl+Shift+S action to geometry export. Propose an
   additional Ctrl+S alias for the complete Save As action, retaining
   Ctrl+Alt+S. All remain structure-scoped WidgetWithChildrenShortcut;
   no global Save or materials-owner change. The replacement dialog must
   identify work-document changes, retain default Cancel and explicit
   Discard, and give only an actually supported persistence path.

B. QM selection and matched coordinates:

6. Replace the UI's assumption that page.source is a coordinate source.
   Opening a work archive legitimately sets page.source to JSON; reordering
   preserves that source while changing current positions. Neither an
   existing file nor the same atom count proves coordinate/index identity.
7. Proposed UI default: export the current selection together with a new
   matching coordinate file, from one immutable current atom/QM snapshot.
   The existing destination chooser previews both derived output names,
   e.g. selection.ndx and selection-coordinate.pdb, with no overwrites.
   Freeze/check the same source/draft binding before any write. Reuse
   core.export_structure and core.export_qm_index, not another exporter.
   Keep page.source, historical origins and complete saved state unchanged.
8. Emit one-based positions in that snapshot's coordinate order, never PDB
   serials or unverified old-source indices. Validate the full position
   range and selection, read back the newly serialized coordinates, and
   verify ordered elements and format-projected coordinates before declaring
   a pair complete. Use actual serializer precision and units; do not apply
   a broad tolerance to hide a row permutation. Bind mapping.json to the
   exact coordinate and index hashes, output ordering and artifact scope;
   retain the original document/origin separately from the new coordinate
   source. Reuse existing sidecars with reviewed compatible additions,
   rather than inventing a second bundle manifest/controller.
9. Preflight all destination names and format boundaries. Enforce exclusive
   creation in the existing artifact writers, not check-then-overwrite;
   pre-existing sidecars must also be preserved. Until periodic
   cell preservation and very-large-system formats are implemented and
   verified, refuse a paired export that would drop those data or overflow
   existing PDB limits. Do not silently treat PDB/XYZ as a universal MD save.
   Existing single-index core callers must require a readable coordinate
   source and verified ordered correspondence; a work archive or mismatched
   source must not produce a successful index. Coordinate edits/order changes
   can use the matched-current-coordinate path, rather than permanently
   disabling a valid selection workflow.
10. A partial coordinate/index/sidecar failure is not a completed pair; retain
    artifacts/error evidence and do not claim success or alter working state.
    Do not silently set only the QM/MM index field, or replace its coordinate
    while retaining an incompatible existing topology. Export is an artifact
    operation. Explicit later handoff must validate its coordinate/index and
    topology correspondence together; this proposal does not certify a force
    field, QM boundary, charge, topology, MD run or complete QM/MM workflow.

Implement A then B as small reviewed deltas using these existing owners.
The exact low-level API/sidecar additions need both reviewers' assessment
before integration; this document authorizes no early implementation.
Do not count source-visible rejection alone as feature/scientific completion.

## Format, source and retained-history boundaries

- Complete molecular save/load acknowledges only the currently supported
  work-document state and retained bounded history. Geometry import/reset
  establishes its loaded-state baseline, not missing scientific settings.
- SDF can carry chemistry supported by its serializer, PDB rounds coordinates,
  and XYZ lacks connectivity. None persists the complete scientific draft.
  Quantum-input, viewer and image exports also leave document dirty unchanged.
- Unparsed structures, >500-nucleus MD and periodic metadata must have truthful
  save guidance. Current molecular archive reading stops at500 nuclei and has
  additional graph/periodicity constraints. This change raises no limits and
  adds no universal MD/QM/MM project persistence. Those original requirements
  remain pending; incomplete pathways must stay visible and accurately named.
- Keep page.source behavior in A and B; do not rewrite historical sources or
  crop provenance. Separate active document versus scientific origin, compact
  provenance and eviction remain independent R2 design obligations. Keep the
  current50-state/32 MiB history and16 MiB complete-file limits. No unlimited
  Undo or full-origin restoration promise follows from retained history.
- Unsubmitted SMILES, camera and selection/filter state are not automatically
  chemical truth. Do not tighten cached-graph equality against live atom
  metadata blindly. A future field-fidelity audit must compare actual encoder
  and reader coverage, not label every present field “losslessly saved”.

## Required acceptance

- Six existing frozen/basis R0 cases become green without weakening their
  prerequisites; add QM, coordinates, constraints, layout, centers and
  combined edits. Exports preserve original files, all saved fields and
  history position. Full save and actual reopen restore exact supported data.
- Preserve the snapshot-race failure and demonstrate refusal before write
  under the agreed freeze contract; normal unchanged save succeeds. Cancelled
  chooser, existing target, malformed/oversize data, queued geometry/settings
  changes and serializer/write failures never falsely acknowledge data.
- Real default Cancel/Discard on open/new/close after exports; Cancel preserves
  state. Verify Undo/Redo relative to a real prior saved file, not a fabricated
  saved baseline. Exercise live Chinese/English status/dialogs and physical
  Ctrl+S/Ctrl+Alt+S/Ctrl+Shift+S from canvas, table and electronic controls;
  no ambiguity or structure action on materials controls.
- Repeat the three unsupported-persistence controls with truthful guidance,
  unchanged source/current state and unchanged limits. Explicitly retain the
  simple CRYST1 reader versus injected-graph distinction and501-atom scope.
- Original-coordinate positive control, homoelement/heteroelement reorder,
  changed geometry, archive reopen, stale/tampered source, PDB serial mismatch,
  empty/out-of-range selection and incomplete-pair failures. Verify emitted
  selections against actual matched coordinate positions and exact sidecar
  hashes. No successful index bound to JSON or the demonstrated carbon→H row.
  Preserve any existing QM/MM coordinate/topology/index context during export.
- Test format precision/units and boundary refusal on paired output. A pair
  passing I/O checks is not topology, scientific or experimental acceptance.
- Run focused tests, full units and affected existing native canvas/crop/
  history/order/transform workflows on the exact implemented source, verify
  all frozen blobs and preserve four incoming files/hunks. Two non-author
  reviewers (central Codex and Gemini) assess this exact pinned revision
  independently before implementation and disclose prior exposure.
