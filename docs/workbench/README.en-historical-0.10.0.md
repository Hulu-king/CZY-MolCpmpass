Correction 2026-10-31: v0.10.0 does not fully complete the original plan. The final-release claim is retracted; see ORIGINAL-PLAN-AUDIT-0.10.0.json. Existing test evidence remains valid within its coverage.

Current release: 0.10.0. Independent local shared services, structured execution, guarded GROMACS checkpoint continuation, method checks, statistical diagnostics and editable reports are implemented. See RELEASE-0.10.0.md and PLAN-ACCEPTANCE-0.10.0.json for exact evidence and limits. Teaching acceptance does not certify production research; external-state continuation is explicitly unsupported.

Current release: 0.9.0. See RELEASE-0.9.0.md for changes and limitations; the 0.8.1 baseline guide follows.

# CZY MolCpmpass v0.8.1

Updated on 2026-10-29. Launch **CZY MolCpmpass** from the application menu, or run `~/.local/bin/czy-molcpmpass`. Finish any running calculations normally before restarting an older window.

The installation is `/home/rog/.local/opt/czy-molcpmpass`. The former `/opt/czy-gromacs-view` directory and `/media/Project/Ubuntu/Python/CZY Gromacs View` path retain compatibility links required by embedded runtime paths and existing integrations. These links point to the current installation and contain no duplicate runtime files.

## CP2K GPU backend

On the QM/MM and CP2K page, select **GPU (CP2K CUDA; GROMACS CPU)** under **Compute backend** for standalone CP2K or joint GROMACS–CP2K calculations. Select **CPU (existing backend)** to use the original installation. Restart an older window to load the new controls. Ordinary CUDA GROMACS is unchanged.

The joint backend retains double-precision CPU GROMACS and offloads supported CP2K kernels to CUDA. Its GROMACS `GPU support: disabled` line therefore remains correct. Environment detection reports QM GPU capability and historical teaching-water validation separately. This local build targets the RTX 5070 Ti Laptop (sm_120), uses isolated CUDA 13.0, and retains the existing driver and other CUDA installations. GEEP and some algorithms remain on the CPU. Choose a backend using actual task timings; small jobs can favor CPU. Validation records are in `exports/qmmm_gpu_validation_20261029/` and do not validate enzyme research claims.

## Water models and language

Select the force field first in Project Setup or Docking→MD. Water choices are read from the selected force field's installed `watermodels.dat` and ITP files. This installation supplies OPC and OPC3 for `amber14sb` and `amber19sb`; force fields without these definitions do not offer them. Protein, ligand and solvent parameters must remain consistent.

OPC solvation uses four-site initial packing coordinates with geometry from the selected force field's OPC parameters. OPC3 uses three sites. These initial configurations still require minimization and NVT/NPT equilibration. Selecting a different water model does not convert an existing trajectory.

Use **Language** to select English or Simplified Chinese. The sidebar, page captions, buttons, settings and this guide follow the selected language. Scientific values such as `opc`, force-field identifiers, commands, original logs, user files and file paths retain their original values.

## Navigation

- Project: overview and project setup.
- Structure & Modeling: structure workbench and the existing molecular tools.
- Calculation: Docking→MD, MD parameters, QM/MM · CP2K and PLUMED.
- Results: analysis, reports, trajectories, tasks and logs.
- Settings: executable paths, backend capabilities and licenses.

The shared project input remains at the top and can be collapsed. Existing MD, analysis, reporting and trajectory preprocessing remain available. CUDA GROMACS is used for ordinary MD. QM/MM uses a separate CPU/MPI double-precision GROMACS–CP2K build.

## Structure workbench

Open PDB, GRO, XYZ, SDF, MOL or standard MOL2. PDB loading uses the first model and primary alternate conformation. GRO coordinates are converted from nm to Å for display. Rotate and zoom the 3D view; clicking an atom locates its table row. Filter atoms by name, element, chain or residue. Select two atoms to measure a distance, or three to measure an angle. Double-click a coordinate to edit it.

Build small molecules from explicit SMILES; use `@`/`@@` to specify stereochemistry. Molecules with connectivity support element, formal-charge and bond edits, hydrogen addition and MMFF94/UFF optimization. The optimizer reports its method and return code. Geometry optimization is not a reaction calculation.

Mark QM atoms in the table or add selected rows. Exported indices contain System, QMatoms and a source mapping. Indices follow file atom order starting at 1, not PDB serial numbers. After changing connectivity, save and reload coordinates before exporting indices. The topology must match the edited structure; this editor does not assign a protein force field.

External Avogadro and open-source PyMOL open a copy in their own windows. Small molecules use SDF to retain bond orders and formal charges; other structures use PDB. Save external edits and reopen them in the workbench. PyMOL rendering exports PNG. Structure exports include provenance; original input files are preserved.

## CP2K standalone

Select a project or set a default output location. In QM/MM · CP2K choose the standalone task. The water energy example tests backend operation and is not a production convergence study.

For a project, load a complete CP2K input and add all referenced supporting files/directories. The coordinate field only stages the selected file; it does not rewrite COORD_FILE_NAME. Relative references must match the supporting-file layout. Directory staging preserves its name and internal paths. Built-in basis and potential data come from the configured CP2K data directory.

Export Run Package prepares inputs; Check and Run executes them. Follow the log or stop the task. Open a CP2K output file to inspect Total FORCE_EVAL energy records.

## GROMACS–CP2K

Supply prepared coordinates, a complete topology, base MDP and index. Include referenced ITP files and force-field directories. Specify the QM group, total charge and spin multiplicity. The index must contain a valid QM group and a System group covering every atom. Matching atom counts alone do not establish matching chemical identities.

With built-in PBE, GROMACS creates CP2K input. The original MDP is preserved and workbench settings are written into a new MDP. Check timestep, constraints, boundaries and sampling settings. INPUT mode requires a complete CP2K interface input with ENERGY_FORCE, CHARGE, MULTIPLICITY, PDB coordinates and CHARGE_EXTENDED. @INCLUDE is not supported in this mode. Charge and multiplicity must agree with the interface settings.

An optional PLUMED input links collective variables or biases to the same QM/MM task. The software runs grompp before mdrun and stops if preprocessing fails. The two-water example performs an energy/force evaluation to check the interface. An enzyme project needs its own QM region, protonation, boundary, reaction-coordinate and convergence design.

## PLUMED

Trajectory Postprocessing runs `plumed driver` on XYZ/XTC/TRR with the chosen coordinate units. GROMACS Coupling runs `mdrun -plumed` with a prepared TPR. Free Energy Reconstruction runs `plumed sum_hills` on HILLS.

Distance, angle and torsion helpers create CV and PRINT statements. Atom indices start at 1. Other actions supported by the installed PLUMED can be entered directly, with supporting resources staged alongside them.

XYZ input defaults to Å; GROMACS trajectories use nm. PLUMED UNITS controls parameter/output units separately from driver coordinate units. XYZ must include the box information required by the driver. NOPBC on a CV does not change the trajectory format requirements.

Open COLVAR or FES files with FIELDS headers, choose plot axes and export PNG/PDF/SVG. Reconstruction does not automatically establish convergence, correct reweighting or uncertainty.

## Tasks and records

Each task has a unique directory under `project/workbench_runs`. Inputs are staged with their relative references. Records include SHA-256 hashes, generated inputs, environment, parameters, logs and exit codes. Processes use argument arrays rather than executing user-built shell command strings. Original input files remain in place.

`prepared` means inputs are ready; `process_succeeded` means the process returned zero; `output_checks_failed` means output validation found a problem. CP2K checks also inspect energies, completion and SCF failure. A successful process is not automatic scientific validation. Existing run-record directories can be imported.

Wait for or stop a running workbench task before starting another calculation. Finish a task before closing the window. Stopping does not delete output files.

## Installed backends

CP2K 2026.2, PLUMED 2.10.2 and RDKit 2026.09.1 run in `runtime/workbench-env`, separately from the GUI's Python 3.14. The GROMACS–CP2K build is GROMACS 2026.1, double precision, CPU/MPI, linked to libcp2k and supporting PLUMED. The existing CUDA GROMACS remains available. Avogadro and open-source PyMOL use the installed programs; paths can be changed in Settings.

See runtime-inventory.json, THIRD_PARTY_NOTICES.md and packaging/workbench/environment-explicit.txt for dependency and license records. Historical validation and rollback records remain available.

- GROMACS–CP2K: https://manual.gromacs.org/documentation/2026.1/reference-manual/special/qmmm.html
- CP2K: https://manual.cp2k.org/
- PLUMED: https://www.plumed.org/doc-v2.10/user-doc/html/index.html
