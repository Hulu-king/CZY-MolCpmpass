# Save/export API and sidecars — proposed specification 1

R2 specification only. No implementation or integration permission. Parent:
contract4, SHA256 `0ff8a8adc9bfb30454a63b5eeaa92977f33ce1c9c8a53938252419eaadf2c6c0`.
Source baseline is tree `f657c5d3a89e405be37d114f3d4e06733653875e`, product
`b480569f392eba250b6aa7b1a976e375563fa691`. Subsequent test-only commit 6c7834b
leaves every production blob identical. Both reviewers must assess the same
specification and dependency parts before implementation. Eight GAP items
are specification obligations, not eight reproduced product defects.

## A. Complete document snapshot and geometry export

Existing owners remain StructureHistory, MolecularWorkspace, StructurePage
and core. No new controller, project format, source registry or background
service. Model schema1, history envelopes1/2,50states,32 MiB history and
16 MiB complete files are unchanged. Ordinary history without crop receipts
is not newly made portable. Volatile previews/results remain outside this
molecular archive; original run files retain energies and wavefunctions.

Proposed signatures (not implemented):

- `StructureHistory.mark_saved()` acknowledges all existing saved fields;
  remove include_qm and its geometry-export caller. Reset/validated load keep
  their existing loaded-state baseline role. Numerical geometry_signature
  remains unchanged and distinct from document operation binding.
- `StructureHistory.save_binding() -> dict` returns owned values: document
  token, signature(capture()), deep quantum_draft orNone, coordinate_generation
  orNone, and pending-coordinate boolean. Pending means either the studio
  coordinate_draft exists or model.coordinate_draft is nonempty. No saved
  fields, history entries, widgets or live atom references are modified.
- `MolecularWorkspace._document_save_snapshot() -> dict` and
  `_require_document_save_current(snapshot) -> None` prepare and verify the
  data below. `save_document(name=None) -> Path|None` retains its public API.

Preparation occurs BEFORE the chooser. Refuse empty models, pending
coordinates, unsupported >500 nuclei, represented periodic data, unparsed
coordinates, invalid existing quantum-draft types, or encode limits before
asking for a filename. Use specific reasons, not “open a molecule” when atoms
are loaded. For simple PDB/XYZ/GRO inputs, represented cell information must
also inform the reason. Do not add chemical perception during saving.

Freeze with deepcopy: current_request('model_info'), quantum_draft(), ordered
live QM IDs, page.source and history.export_crop_history(frozen_quantum).
Freeze the binding both before and after preparation; they must match. Assert
IDs/atom lengths and that live QM IDs equal request.protected_ids. Encode
once with the existing encode_document; retain that exact UTF-8 text. Current
request.layout2d can alias graph data, so keeping its original dict is
insufficient. Quantum drafts may contain supported unfinished text; retain
existing validation semantics, not calculation admission rules.

After chooser return, verify binding, source path, request, ordered live QM
IDs, quantum draft AND the exported crop history against the frozen values.
A stamp alone misses history-only changes. Use fresh read-only derivations,
not reserialization to replace the intended payload. Recheck binding after
those reads. Read current live AtomModel flags, not cached graph atom flags.
Do not compare derived cached QM/labels blindly against current authority.

On cancellation, refusal or existing target: no write or baseline change.
Create a different destination exclusively; never reuse the source pathname,
even if that source has disappeared. Write the frozen text. Recheck the same
payload/binding after write, before mark_saved. If now stale, keep the written
snapshot, returnNone and explain that current changes remain unsaved; no
mark_saved or successful-current-save claim. On success alone: mark_saved,
remember the file and returnPath. Do not change page.source. A source string
in schema1 is descriptive origin; this increment does not turn it into a
trusted load-time raw-file digest or archive every external dependency.

confirm_replace remains defaultCancel/explicitDiscard. It may call the same
read-only preparation to determine whether complete persistence is actually
available. If supported, name “保存分子工作档案”. If preparation refuses,
explain the actual reason and that geometry/selection exports preserve only
their supported subset. Never recommend geometry export as a complete save.
Do not write, calculate, clear dirty or open another save dialog merely to
choose wording. Preserve legacy valid draft/load behavior.

StructurePage.save freezes binding, source, molblock and owned atoms before
its chooser. Existing empty/pending/coordination checks remain. All three
formats are geometry exports and NEVER call mark_saved. Dirty and geometric-
center omission notices are independent and both appear when applicable.
Use live Chinese/English presentation. Add structure-scoped Ctrl+S alias to
complete SaveAs, retain Ctrl+Alt+S, label Ctrl+Shift+S as geometry export;
no global or materials-page Save action. Test actual focused controls.

## B. Concrete core APIs and coordinate correspondence

Public APIs proposed:

- `export_structure(path, atoms, source=None, *, molblock=None,
  source_binding=None) -> Path`: source is optional ORIGIN. Preserve PDB/ENT
  and XYZ; move the existing SDF serialize call/lease into this same export
  path, using frozen molblock/coordinates. Preserve its ProjectLock acquisition/
  release and backend errors. Format-dependent serialization may happen after
  filename choice, but only from the frozen snapshot, before reservation;
  recheck the caller binding after serialization. Refuse unsupported suffixes. All
  formats use the exclusive artifact protocol below, including SDF sidecar.
- `export_qm_index(path, atoms, source, *, atom_ids=None,
  source_binding=None) -> list[int]`: source MUST be an existing readable
  PDB/ENT/GRO/XYZ coordinate file. JSON/SDF are not this API's coordinate
  source. Freeze at entry if no binding is supplied; otherwise check the
  caller's captured source binding before any output and before completion.
- `export_qm_bundle(index_path, atoms, source=None, *, atom_ids=None,
  coordinate_format='pdb', periodic_metadata, source_binding=None) -> dict`:
  source is optional document/ORIGIN, not the index coordinate source.
  coordinate_format is pdb orxyz. Return coordinate/index/mapping/provenance
  Paths and selected_positions only after verification. Reuse the same
  serializers, index encoder and readers as the two existing wrappers.

Core copies input Atom values; never changes caller index, serial, labels,
coordinates or qm. Masks must be boolean; coordinates finite; selection must
be nonempty. Optional atom_ids is a unique nonempty-string sequence matching
all snapshot rows; absence is allowed for unparsed coordinates. Output NDx
uses enumerate(snapshot_atoms,1) for System and selected QMatoms. Do NOT
require a.index==position or equate PDB/GRO serials with positions.

load_simple_atoms is factored through a private text reader with the same
existing parsing body. That one reader handles planned bytes and disk
readback; no second parser. Validate declared XYZ/GRO counts, complete GRO
box syntax, and the existing first-model PDB raw-record/altloc mismatch rule
for verified index sources. Display parsing need not be silently tightened.

For an EXISTING source prove the full ordered vector, not counts/selected
rows alone: compare encoded record attributes and normalized coordinates
against the owned current rows. Exclude qm and model index; they are not
coordinate identity fields. Raw decode equality accepts unmodified sources
at their actual precision. PDB/XYZ may alternatively use the canonical
projection produced by their existing serializer, then decoded by the same
reader. No canonical GRO writer is invented: use exact decoded GRO values
(in Angstrom, from source nm). Raw PDB keys are serial,name,element,residue,chain,resid,x,y,z; GRO omits
chain; XYZ uses only element,x,y,z. Canonical PDB/XYZ keys use exactly those
format-specific decoded fields after projection, including rounded coordinates
and canonical PDB row serials. Compare the entire ordered key list. Duplicate
indistinguishable keys make existing-source inference ambiguous: refuse it
and require a matched-current export. Never compare synthetic XYZ names. Never hide homoelement
permutations behind a broad tolerance or a synthesized row label.

For a NEW pair, coordinate order is constructed from the same owned snapshot.
Read back every row; compare element and independently projected original
snapshot coordinates in the original order. Do not derive expected order
from the possibly faulty output. The position-to-snapshot-ID declaration is
by construction, not inferred topology identity. Existing core.validate_qm_group
must read the real NDx: require exactly the expected ordered QMatoms and
complete System group. Verify actual bytes against both planned hashes.

PDB precision/limits come from current writer fields (5d row number,4d
residue,8.3f coordinates), not copied magic bounds. Validate formatted
field widths AFTER rounding and ASCII fixed-column record bytes before
creation; test carries across each boundary. Keep public viewer formatting
behavior outside this export delta. XYZ uses the existing8-decimal serializer;
source XYZ at other precision can use the raw equality route. No general
Angstrom tolerance is substituted for these representation rules.

## C. Source binding, periodicity and GUI

`core.source_snapshot(source) -> dict` is a read-only owned descriptor:
normalized path orNone, status readable/missing/unreadable/none, exact SHA256
orNone, recognized format orNone, and periodic-record presence true/false/
unknown. Existing-coordinate mode requires readable supported coordinates.
Pairing permits an unavailable origin only when current nonperiodic model
metadata is known; its unavailable origin is explicitly recorded. Capture
before the export dialog and compare again before writes/completion. Do not
call a path's current hash a verified historical load-time identity.

periodic_metadata is a required declaration for the bundle API: empty dict
means inspected current model has no periodic fields, nonempty means fields
would need preservation and pairing refuses, None means unknown. GUI derives
this from the existing _has_periodic_metadata semantics, including bond image
annotations. Independently check coordinate origins for CRYST1, GRO box
records and structured XYZ Lattice=/pbc= metadata, including simple routes
with no graph. Known or unresolved represented cell data cannot be dropped
by paired PDB/XYZ. No PDB count/column limit is raised.

Existing-coordinate index-only mode may retain a verified original periodic
or large coordinate file unchanged, including the existing GRO71/80-serial
positive control. It writes no new coordinates or box. This preserves that
workflow without pretending a new periodic writer exists. Edited/reordered
sources that cannot prove correspondence refuse; current paired nonperiodic
output is available within supported formats. Remaining periodic/large full
persistence duties stay open, not completed by refusal.

StructurePage.save_qm uses a small view-only Qt dialog in the existing ui.py
owner, not another controller: index path/browse, paired(default) versus
existing-coordinate mode, PDB/XYZ choice, QM count and derived output names.
Use public QLineEdit signals for live preview, not QFileDialog private child
names. The existing file_field helper may add a keyword-only save=False;
its existing positional directory argument/default behavior stays intact.
No extra “are you sure” wizard is needed. Source eligibility reasons are
visible, including JSON not being coordinates and XYZ not being GROMACS
joint-coordinate support. Both output names are visible BEFORE acceptance.

Freeze source/binding/atoms/IDs before the dialog, validate again before any
write. Cancel/refusal never alters current data. If model changes only after
a frozen export starts, files still describe that snapshot; report it as an
earlier snapshot, never acknowledge current dirty. Artifact export changes
NO page.source, saved fields or QM/MM coordinate/topology/index/mdp/editor
context. Remove unconditional qmmm.index.setText. Explicit later handoff
still needs coordinate/index/topology correspondence and QM boundary review.

## D. Exclusive output and exact sidecar additions

For selection.ndx, paired names are selection-coordinate.pdb(or.xyz), its
existing .provenance.json, selection.ndx, and selection.ndx.mapping.json.
Use one existing destination directory. Preflight normalized paths against
all frozen sources and each other; reject existing files, directories and
symlinks, including dangling links. Reserve every destination with xb before
writing content. A proposed small private core context manager owns these
handles; it closes them on every exit and never deletes failure artifacts.
No new export framework or overwrite-based atomic_json for these outputs.

Write geometry/provenance and index, close/flush, verify real decoded rows,
NDx groups, source versions and exact bytes, then write mapping last and read
it back. Geometry-only writes its provenance last; index-only writes mapping
last. This is NOT an atomic multi-file transaction or power-loss guarantee.
No status='complete' bit is treated as admission. On any reservation/write/
readback error return no success, preserve all created/partial files, and
leave application state unchanged; do not automatically retry or overwrite.
Consumers must verify files/hashes, not infer completion from existence.

Use existing UTF-8 JSON convention (ensure_ascii=False,indent=2,
allow_nan=False); actual emitted bytes, not reconstructed JSON, are hashed.
Binary exclusive writes keep planned LF bytes across platforms. Keep all
legacy sidecar keys/meaning; no migration/rewrite of previous files:

- Geometry PDB/XYZ retains kind,source,source_sha256,output_sha256,atoms,scope.
  SDF retains source,sha256,scope and adds output_sha256 as the same digest.
  New geometry keys: schema_version=1,coordinate_format,origin_source_status.
  source remains origin; no force-field/full-document claim is added.
- Selection mapping retains source,source_sha256,atom_numbering,atoms,scope.
  source now always means the actual verified coordinate file. atoms is the
  selected INPUT metadata verbatim, including original index and serial;
  do not rewrite them. New normative selected_positions_1based is the emitted
  ordered integer list, independent of that legacy metadata. Keep serial80
  in the existing GRO unit test; never reinterpret it as row80.
- Exact mapping additions: schema_version=1,kind='molcpmpass_coordinate_index',
  index_sha256(64lower-hex),selected_positions_1based(unique integers1..N),
  selected_atom_ids(list[str]orNone),coordinate_format(pdb/ent/gro/xyz),
  coordinate_unit='angstrom'(normalized metadata),source_coordinate_unit
  ('nm'forGRO,else'angstrom'),mode(paired/existing_coordinate),coordinate_file
  (same-directory basename forpaired,elseNone),origin_source(pathorNone),
  origin_source_sha256(hexorNone),origin_source_status.
  Legacy source/source_sha256 remain exact absolute coordinate path/hash;
  portable paired readers resolve coordinate_file beside mapping and verify
  it, without silent fallback to a stale absolute path.
- Unversioned previous mappings remain untouched. Repository consumer search
  found this writer and the serial80 test; czy_analysis_support writes a
  different naming-map family and is not changed. External consumer behavior
  is unknown; new consumers use selected_positions_1based, not atoms.index.

## E. Joint acceptance and deferred boundaries

Parts A/B share this exact specification/source tuple; both independent
reviewers must cover the joint parts before code. Implementation review and
owner exact-version tests remain separate. Keep original contract4 and all
failed R0 evidence unchanged. Required cases include:

1. Original six frozen/basis three-format failures, QM/pure coordinates,
   centers+dirty, canceled chooser, queued geometry/quantum/history/pending
   coordinate changes, byte limits and post-write stale state. No false ack.
2. Actual defaultCancel/Discard, Undo/Redo and save/reopen; live Chinese/
   English Ctrl+S/Ctrl+Alt+S/Ctrl+Shift+S on promised focused controls.
3. Unparsed8/MD501/CRYST1 plus graph/XYZ/GRO periodic records, field-width
   rounding, source units, non-contiguous serials, stale input index,
   homoelement/heteroelement reorder, changed geometry, JSON source and
   source changes. Unchanged periodic GRO index-only remains valid.
4. All four destination/sidecar collisions; race after preflight; failure at
   each reserve/write/readback/close boundary; partial files preserved and
   no success/context mutation. Tests parse actual output independently.
5. Mapping old keys/serial/index preserved, new positions/hashes correct,
   input atoms unmodified; preload QM/MM context and prove all fields remain.
   Run full units and affected native workflows on exact implemented bytes.

R1 absent-source_quantum_context legacy consistency is a separate original
M02 persistence question: neither this spec nor the narrow guard reviews
prove full legacy-origin validation/authenticity or release old crop HOLD.
No scientific/model/experimental/platform gate or unsupported MD/materials
workflow is accepted here. No Gaussian, paid/remote production, new uploader,
automation, format cap change or shared czy_science/AIDD mutation is proposed.
