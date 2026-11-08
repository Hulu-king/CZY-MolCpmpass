# CZY MolCpmpass 0.12.0.dev2

Manual construction now starts on a blank canvas: place atoms, draw bonds and branches, close rings, place ring templates, replace elements and erase. 3D additions supply hydrogens. No typed SMILES or project directory is required for drawing or structure export. Expert Mode has been renamed Advanced Mode. See MANUAL-BUILDING-0.12.txt and exports/manual_builder_20261104/.

## Retained 0.12.0.dev1 feature record

The 0.12.0.dev1 build introduced shared 2D/3D editing, fragment grafting, frozen-atom force fields, conformer comparison, Gaussian/ORCA input preparation, real CP2K molecular optimization and geometry readback, output reading and MD ligand handoff. Portable molecular documents retain atom identities, constraints and input settings. See MOLECULAR-FUSION-0.12.txt and exports/molecular_fusion_20261104/ for that version's scope and evidence.

This is a verified core workflow, not complete Ester or Gaussian feature parity. xTB, advanced reaction-path task builders, orbital/ESP/NTO analysis, full vibration animation and interactive periodic modeling remain incomplete. Historical 0.11.1 evidence is retained.

## Retained 0.11.0 baseline

# CZY MolCpmpass 0.11.0

The historical 0.11.0 engineering update is documented in RELEASE-0.11.0.md, PLAN-ACCEPTANCE-0.11.0.json and FEATURE-MATRIX-0.11.0.json/CSV. The previous claim that 0.10.0 completed the entire original plan was retracted; historical evidence and corrections remain available.

The default launcher is independent of AIDD. Shared services have an actual version handshake; the optional legacy bridge is pinned by code hash and falls back visibly when incompatible. Project settings use read-only migration and preserve extensions. Both execution paths validate per-step outputs. Local calculations share a user/project lease. PLUMED reconstruction, diagnostics and explicitly scoped human review have append-only evidence; changed evidence invalidates reviews. Project packages include explicit dependency checks and retain view-only import restrictions.

Engineering acceptance, teaching executions, numerical reference checks and research applicability are separate. No universal reaction support, production scientific certification or GPU speedup is claimed. Website, payments, GPT API and new HPC submission work are outside this release. See ROLLBACK.md and INTERFACES-0.11.0.md for maintenance.
