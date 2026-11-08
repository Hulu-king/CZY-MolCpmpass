# Third-party components and licenses

This is a local integration. Avogadro has open-source releases; PyMOL has both open-source and commercial products. CZY supplies its own interface and execution adapter, reuses the existing NGL viewer, and calls scientific tools as external processes. Proprietary PyMOL features, commercial installers and trademark artwork were not copied.

|Component|Integration|Recorded license/source|
|---|---|---|
|CP2K 2026.2|Original conda-forge CPU binaries; separate CUDA libcp2k built from official v2026.2 source|GPL-2.0-or-later; https://github.com/cp2k/cp2k|
|DBCSR 2.10.0 (GPU)|Official source plus local sm_120 code-generation selection patch; H100 kernel tuning table retained|GPL-2.0-or-later; https://github.com/cp2k/dbcsr|
|CUDA 13.0 toolchain and math libraries|Isolated local installation under runtime/cuda-qmmm|NVIDIA component licenses copied to licenses/gpu-backend; CUDA is not a GPL open-source component|
|GROMACS 2026.1|Locally built CPU/MPI double-precision interface linked with libcp2k|Source LGPL-2.1-or-later; linked binaries also depend on CP2K and other linked-component licenses|
|PLUMED 2.10.2|External executable and dynamically loaded libplumedKernel|LGPL-3.0-only in local package records; https://www.plumed.org/|
|RDKit 2026.09.1|Separate process for molecule construction and optimization|BSD-3-Clause; https://github.com/rdkit/rdkit|
|NGL|Existing offline JavaScript viewer|MIT; https://github.com/nglviewer/ngl|
|pymatgen ChemEnv geometry data|20 radial-normalized direction datasets only; no pymatgen runtime dependency|MIT; pinned commit aa6fda20ee6e81b631f07febf4ffbb662e337572; per-entry provenance in czy_workbench/coordination_geometries.json and full notice in licenses/pymatgen-ChemEnv-LICENSE|
|Avogadro|Existing /usr/bin/avogadro2 with its own window|Local license copy and BSD-3-Clause upstream; https://github.com/OpenChemistry/avogadroapp/blob/master/LICENSE|
|Open-source PyMOL|Existing extension environment|Original copyright, license and trademark conditions retained; https://github.com/schrodinger/pymol-open-source/blob/master/LICENSE|
|PySide6/Qt, Matplotlib and other existing dependencies|Existing application environment|Their original licenses continue to apply|

runtime-inventory.json records package versions, builds, license identifiers and download SHA-256 hashes. Full license copies are in licenses/. The existing Avogadro and PyMOL license records are retained.

Learning from or reimplementing features does not remove license obligations when source code is copied. Redistribution must retain notices and satisfy applicable GPL/LGPL source or relinking obligations. The GROMACS–CP2K linked binary cannot be assessed from GROMACS's license alone. Indirect dependencies must also be considered. This local integration is not a completed commercial redistribution license audit.

The GROMACS source archive is retained at packaging/workbench/gromacs-2026.1.tar.gz, with build configuration and logs. Locked package records trace the CP2K, PLUMED and RDKit binaries; recipes and licenses remain in the dedicated package cache. These records do not establish compliance for every future distribution combination.
