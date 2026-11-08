"""
Drop-in docking-PDB workflow backend for CZY Gromacs View.

This module is intentionally split into:
1) pure backend helpers (safe to import without Qt)
2) optional Qt wizard classes (loaded only if a supported Qt binding exists)

Supported GUI bindings (auto-detected):
- PySide6
- PyQt6
- PyQt5

This is a scaffold + working backend for:
- docking PDB scanning
- ligand candidate detection
- protein/ligand extraction
- common residue atom-name fixes
- topology [molecules] repair
- command-plan generation for AmberTools/GROMACS
- workflow state persistence

It does NOT assume a specific existing MainWindow implementation.
Use the integration notes in the companion markdown file.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict, field
from pathlib import Path
from typing import List, Dict, Optional, Tuple, Iterable
import json
import os
import re
import shutil
import subprocess
import traceback

# -----------------------------------------------------------------------------
# Constants and classification tables
# -----------------------------------------------------------------------------
WATER_NAMES = {"HOH", "WAT", "SOL"}
ION_NAMES = {
    "NA", "K", "CL", "CA", "MG", "ZN", "MN", "FE", "CU", "CO", "NI",
    "BR", "IOD", "LI", "CS", "RB", "SR", "BA", "AL"
}
COMMON_JUNK = {
    "SO4", "PO4", "GOL", "EDO", "PEG", "PG4", "PGE", "MPD", "DMS", "MES",
    "TRS", "ACT", "FMT", "ACE", "BME", "MSE", "EOH", "IPA", "CAC"
}
COMMON_COFATORS = {
    "NAD", "NAP", "FAD", "FMN", "HEM", "HEME", "SAM", "SAH", "ATP", "ADP",
    "AMP", "GDP", "GTP", "PLP", "COA", "NDP", "UDP", "CMP", "TPP"
}
STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLU", "GLN", "GLY", "HIS", "HID",
    "HIE", "HIP", "ILE", "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR",
    "TRP", "TYR", "VAL"
}

HEAVY_ATOM_TEMPLATES: Dict[str, set[str]] = {
    "ALA": {"N", "CA", "C", "O", "CB"},
    "ARG": {"N", "CA", "C", "O", "CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"},
    "ASN": {"N", "CA", "C", "O", "CB", "CG", "OD1", "ND2"},
    "ASP": {"N", "CA", "C", "O", "CB", "CG", "OD1", "OD2"},
    "CYS": {"N", "CA", "C", "O", "CB", "SG"},
    "GLU": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "OE2"},
    "GLN": {"N", "CA", "C", "O", "CB", "CG", "CD", "OE1", "NE2"},
    "GLY": {"N", "CA", "C", "O"},
    "HIS": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "HID": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "HIE": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "HIP": {"N", "CA", "C", "O", "CB", "CG", "ND1", "CD2", "CE1", "NE2"},
    "ILE": {"N", "CA", "C", "O", "CB", "CG1", "CG2", "CD1"},
    "LEU": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2"},
    "LYS": {"N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"},
    "MET": {"N", "CA", "C", "O", "CB", "CG", "SD", "CE"},
    "PHE": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"},
    "PRO": {"N", "CA", "C", "O", "CB", "CG", "CD"},
    "SER": {"N", "CA", "C", "O", "CB", "OG"},
    "THR": {"N", "CA", "C", "O", "CB", "OG1", "CG2"},
    "TRP": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"},
    "TYR": {"N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"},
    "VAL": {"N", "CA", "C", "O", "CB", "CG1", "CG2"},
}

# Residue names are hints, not chemical identities. Unknown groups require review.
POLYMER_NAMES = STANDARD_AA | {"NLN", "CYX", "CYM", "ASH", "GLH", "LYN", "HSD", "HSE", "HSP", "MSE", "SEC", "PYL", "ACE", "NME", "NHE", "A", "C", "G", "U", "DA", "DC", "DG", "DT"}
LIPID_NAMES = {"POPC", "POPE", "POPS", "POPG", "PPC", "PPE", "PPS", "PC", "PE", "PS", "PA", "OL", "SA", "SPM", "DPPC", "DPPE", "DOPC", "DOPE", "DOPS", "PSM", "SM", "SAPI", "CHL", "CHOL", "CLR", "CHL1"}
GLYCAN_NAMES = {"NAG", "BMA", "MAN", "FUC", "GAL", "GLC", "SIA", "NAN", "0YA", "0YB", "4YB", "4YA", "0LB", "0MA", "4GA", "3LB", "6LB"}
HEAVY_ATOM_TEMPLATES["NLN"] = set(HEAVY_ATOM_TEMPLATES["ASN"])

def validate_oneclick_components(pdb_path, ligand):
    """The simple GAFF2 workflow must not silently discard covalent glycans or cofactors."""
    report = DockingPDBScanner().scan(str(pdb_path))
    selected = (ligand['resname'], ligand['resid'], ligand['chain'])
    unsupported = set()
    for group in report.het_groups:
        if (group.resname, group.resid, group.chain) == selected:
            continue
        category = residue_category(group.resname, group.atom_names)
        if category not in {'water', 'junk'} and not (category == 'ion' and group.resname in {'NA', 'K', 'CL'}):
            unsupported.add(group.resname)
    supported = STANDARD_AA | {'CYX', 'CYM', 'ASH', 'GLH', 'LYN', 'HSD', 'HSE', 'HSP', 'ACE', 'NME'}
    for line in Path(pdb_path).read_text(errors='replace').splitlines():
        if line.startswith('ENDMDL'): break
        if line[:6].strip() not in {'ATOM', 'HETATM'}: continue
        name = line[17:20].strip().upper()
        if residue_category(name, [line[12:16].strip()]) == 'polymer' and name not in supported:
            unsupported.add(name)
    if unsupported:
        raise ValueError('普通一键新建流程不能可靠保留以下糖链、金属或其他组分：' + ', '.join(sorted(unsupported)) + '。请使用专门参数化流程，或通过“打开已有 GROMACS 结果”导入配套体系；不能在提取蛋白时静默删除这些组分。')

def residue_category(resname, atoms=()):
    name = resname.strip().upper()
    if name in POLYMER_NAMES: return "polymer"
    if name in WATER_NAMES | {"TIP3", "TIP4", "SPC", "TP3"}: return "water"
    # A single atom supports an ion identity; an organic residue named CA is ambiguous.
    if name in ION_NAMES and len(atoms) <= 2: return "ion"
    if name in LIPID_NAMES: return "lipid"
    if name in GLYCAN_NAMES: return "glycan"
    if name in COMMON_JUNK: return "junk"
    if name in COMMON_COFATORS: return "cofactor"
    return "unknown"

# -----------------------------------------------------------------------------
# Dataclasses
# -----------------------------------------------------------------------------
@dataclass
class HetGroup:
    resname: str
    resid: str
    chain: str
    atom_count: int
    atom_names: List[str] = field(default_factory=list)
    classification: str = "unknown"
    ligand_score: int = 0
    note: str = ""
    record_types: List[str] = field(default_factory=list)


@dataclass
class ScanReport:
    pdb_path: str
    protein_chains: List[str] = field(default_factory=list)
    total_atom_records: int = 0
    total_hetatm_records: int = 0
    het_groups: List[HetGroup] = field(default_factory=list)
    candidate_ligands: List[HetGroup] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)

    def to_json_dict(self) -> Dict:
        return {
            "pdb_path": self.pdb_path,
            "protein_chains": self.protein_chains,
            "total_atom_records": self.total_atom_records,
            "total_hetatm_records": self.total_hetatm_records,
            "het_groups": [asdict(h) for h in self.het_groups],
            "candidate_ligands": [asdict(h) for h in self.candidate_ligands],
            "warnings": self.warnings,
        }


@dataclass
class CleaningAction:
    line_index: int
    description: str


@dataclass
class CleaningReport:
    input_pdb: str
    output_pdb: str
    removed_hydrogens: int = 0
    renamed_atoms: int = 0
    duplicate_atoms_removed: int = 0
    warnings: List[str] = field(default_factory=list)
    actions: List[str] = field(default_factory=list)

    def to_json_dict(self) -> Dict:
        return asdict(self)


@dataclass
class IntegrityIssue:
    chain: str
    resname: str
    resid: str
    missing_atoms: List[str] = field(default_factory=list)


@dataclass
class IntegrityReport:
    input_pdb: str
    checked_residue_count: int = 0
    issues: List[IntegrityIssue] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)

    @property
    def passed(self) -> bool:
        return not self.issues

    def to_json_dict(self) -> Dict:
        return {
            "input_pdb": self.input_pdb,
            "checked_residue_count": self.checked_residue_count,
            "passed": self.passed,
            "issues": [asdict(i) for i in self.issues],
            "warnings": self.warnings,
        }

    def format_failure_message(self, limit: int = 8) -> str:
        if self.passed:
            return "蛋白完整性检查通过"
        lines = [f"蛋白完整性检查失败：发现 {len(self.issues)} 个标准残基存在缺失重原子。"]
        for issue in self.issues[:limit]:
            chain = issue.chain or "_"
            lines.append(f"- 链 {chain} / {issue.resname} {issue.resid} 缺失: {', '.join(issue.missing_atoms)}")
        if len(self.issues) > limit:
            lines.append(f"- 其余 {len(self.issues) - limit} 个问题已省略")
        return "\n".join(lines)


@dataclass
class WorkflowPaths:
    project_dir: str
    complex_pdb: str
    ligand_aux: Optional[str] = None
    protein_only_pdb: str = "protein_only.pdb"
    ligand_only_pdb: str = "ligand_only.pdb"
    protein_cleaned_pdb: str = "protein_cleaned.pdb"
    protein_processed_gro: str = "protein_processed.gro"
    protein_top: str = "protein.top"
    ligand_bcc_mol2: str = "ligand_bcc.mol2"
    ligand_frcmod: str = "ligand.frcmod"
    ligand_prmtop: str = "ligand.prmtop"
    ligand_inpcrd: str = "ligand.inpcrd"
    ligand_gmx_top: str = "ligand_gmx.top"
    ligand_gmx_gro: str = "ligand_gmx.gro"
    ligand_itp: str = "ligand.itp"
    ligand_posre_itp: str = "posre_LIG.itp"
    complex_gro: str = "complex.gro"
    topol_top: str = "topol.top"

    def abs(self, name: str) -> str:
        p = getattr(self, name)
        return str(Path(self.project_dir) / p)


@dataclass
class WorkflowConfig:
    strict_mode: bool = True
    auto_fix_names: bool = True
    remove_input_hydrogens: bool = True
    forcefield: str = "amber99sb-ildn"
    water_model: str = "tip3p"
    ligand_resname: str = "LIG"
    ligand_charge: Optional[int] = None
    ligand_forcefield: str = "gaff2"
    box_type: str = "cubic"
    box_distance_nm: float = 1.0
    neutralize: bool = True
    positive_ion: str = "NA"
    negative_ion: str = "CL"


@dataclass
class CommandStep:
    key: str
    title: str
    command: List[str]
    cwd: str
    shell: bool = False
    description: str = ""


@dataclass
class WorkflowState:
    current_stage: str = "idle"
    last_ok_stage: str = "idle"
    selected_ligand: Optional[Dict] = None
    files: Dict[str, str] = field(default_factory=dict)
    notes: List[str] = field(default_factory=list)
    failed_command: Optional[List[str]] = None
    error_message: Optional[str] = None

    def save(self, path: str) -> None:
        Path(path).write_text(json.dumps(asdict(self), indent=2, ensure_ascii=False), encoding="utf-8")

    @classmethod
    def load(cls, path: str) -> "WorkflowState":
        return cls(**json.loads(Path(path).read_text(encoding="utf-8")))


# -----------------------------------------------------------------------------
# Utility helpers
# -----------------------------------------------------------------------------
def _pdb_resname(line: str) -> str:
    return line[17:20].strip()


def _pdb_chain(line: str) -> str:
    return line[21].strip() or "_"


def _pdb_resid(line: str) -> str:
    return line[22:26].strip()


def _pdb_atomname(line: str) -> str:
    return line[12:16].strip()


def _is_hydrogen_atom(line: str) -> bool:
    atom = _pdb_atomname(line)
    element = line[76:78].strip()
    return atom.startswith("H") or element == "H"


def write_json(path: str, payload: Dict) -> None:
    Path(path).write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")


def run_subprocess(step: CommandStep) -> Tuple[int, str, str]:
    from czy_workbench.execution import compile_legacy, ExecutionSpec, run_capture
    specs=compile_legacy(step.command) if step.shell or isinstance(step.command,str) else [ExecutionSpec(str(step.command[0]),list(map(str,step.command[1:])))]
    out,err=[],[];code=0
    for spec in specs:
        proc=run_capture(spec,cwd=step.cwd);out.append(proc.stdout);err.append(proc.stderr);code=proc.returncode
        if code:break
    return code,''.join(out),''.join(err)


# -----------------------------------------------------------------------------
# PDB scanning and classification
# -----------------------------------------------------------------------------
class DockingPDBScanner:
    def scan(self, pdb_path: str) -> ScanReport:
        pdb = Path(pdb_path)
        report = ScanReport(pdb_path=str(pdb))
        groups: Dict[Tuple[str, str, str], List[str]] = {}

        record_types = {}
        # Read only the first MODEL, avoiding duplicate atoms in multi-model PDBs.
        for line in pdb.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("ENDMDL"): break
            rec = line[:6].strip()
            if rec not in {"ATOM", "HETATM"}: continue
            if rec == "ATOM": report.total_atom_records += 1
            else: report.total_hetatm_records += 1
            key = (_pdb_resname(line).upper(), line[22:27].strip(), _pdb_chain(line))
            groups.setdefault(key, []).append(_pdb_atomname(line))
            record_types.setdefault(key, set()).add(rec)

        for (resname, resid, chain), atoms in groups.items():
            if residue_category(resname, atoms) == "polymer":
                if chain not in report.protein_chains: report.protein_chains.append(chain)
                continue
            classification, score, note = self.classify_het_group(resname, atoms)
            g = HetGroup(
                resname=resname,
                resid=resid,
                chain=chain,
                atom_count=len(atoms),
                atom_names=atoms,
                classification=classification,
                ligand_score=score,
                note=note,
                record_types=sorted(record_types[(resname, resid, chain)]),
            )
            report.het_groups.append(g)

        report.het_groups.sort(key=lambda x: (x.classification != "candidate_ligand", -x.ligand_score, -x.atom_count))
        report.candidate_ligands = [g for g in report.het_groups if g.classification == "candidate_ligand"]

        if not report.candidate_ligands:
            report.warnings.append("No automatic ligand candidate. Existing MD viewing and analysis use topology/index selections; peptide or unusual ligands require explicit selection.")
        if len(report.candidate_ligands) > 1:
            report.warnings.append("Multiple ligand candidates detected; user confirmation required.")

        return report

    def classify_het_group(self, resname: str, atoms: List[str]) -> Tuple[str, int, str]:
        category = residue_category(resname, atoms)
        if category != "unknown":
            return category, (20 if category == "cofactor" else -80), "Residue-name classification; review chemistry and topology before selection"
        if len(atoms) <= 2:
            return "junk", -30, "Too small to be a typical organic ligand"
        score = 0
        hetero = sum(1 for a in atoms if a[:1] in {"N", "O", "S", "P", "F", "C", "B"})
        carbon = sum(1 for a in atoms if a[:1] == "C")
        if len(atoms) >= 6:
            score += 30
        if carbon >= 2:
            score += 20
        if hetero >= 1:
            score += 10
        if resname == "UNK":
            score += 15
        return "candidate_ligand", score, "Organic-like candidate from ATOM/HETATM; chemistry requires confirmation"


# -----------------------------------------------------------------------------
# Extraction helpers
# -----------------------------------------------------------------------------
class StructureExtractor:
    def extract_protein_and_ligand(self, pdb_path: str, protein_out: str, ligand_out: str,
                                   ligand_resname: str, ligand_resid: str, ligand_chain: str) -> None:
        protein_lines: List[str] = []
        ligand_lines: List[str] = []

        for line in Path(pdb_path).read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith(("HEADER", "TITLE ", "COMPND", "SOURCE", "KEYWDS", "EXPDTA", "AUTHOR", "REMARK", "CRYST1")):
                protein_lines.append(line)
                continue
            if line.startswith("ENDMDL"): break
            if line.startswith(("HETATM", "ATOM")):
                # Test the explicit ligand before the protein branch, independent of record type.
                if (_pdb_resname(line) == ligand_resname and line[22:27].strip() == ligand_resid
                        and _pdb_chain(line) == ligand_chain):
                    ligand_lines.append(line)
                elif residue_category(_pdb_resname(line), [_pdb_atomname(line)]) == "polymer":
                    protein_lines.append(line)
        if not ligand_lines:
            raise ValueError("Selected ligand has no atoms in this structure; review residue/chain selection")

        protein_lines.append("END")
        ligand_lines.append("END")

        Path(protein_out).write_text("\n".join(protein_lines) + "\n", encoding="utf-8")
        Path(ligand_out).write_text("\n".join(ligand_lines) + "\n", encoding="utf-8")


# -----------------------------------------------------------------------------
# Protein cleaning and common name fixes
# -----------------------------------------------------------------------------
class ProteinCleaner:
    def clean(self, input_pdb: str, output_pdb: str, remove_h: bool = True, auto_fix_names: bool = True) -> CleaningReport:
        lines = Path(input_pdb).read_text(encoding="utf-8", errors="ignore").splitlines()
        out: List[str] = []
        report = CleaningReport(input_pdb=input_pdb, output_pdb=output_pdb)
        seen = set()

        residue_atoms: Dict[Tuple[str, str, str], set[str]] = {}
        for line in lines:
            if line.startswith(("ATOM", "HETATM")):
                if remove_h and _is_hydrogen_atom(line):
                    continue
                key = (_pdb_chain(line), _pdb_resid(line), _pdb_resname(line))
                residue_atoms.setdefault(key, set()).add(_pdb_atomname(line))

        for idx, line in enumerate(lines):
            if line.startswith(("ATOM", "HETATM")):
                if remove_h and _is_hydrogen_atom(line):
                    report.removed_hydrogens += 1
                    report.actions.append(f"Removed hydrogen at line {idx + 1}: {_pdb_atomname(line)}")
                    continue

                if auto_fix_names:
                    residue_key = (_pdb_chain(line), _pdb_resid(line), _pdb_resname(line))
                    line, changed = self._fix_common_atom_names(line, residue_atoms.get(residue_key, set()))
                    if changed:
                        report.renamed_atoms += 1
                        report.actions.append(f"Renamed atom at line {idx + 1}")

                key = (line[0:6], line[12:16], line[17:20], line[21], line[22:26])
                if key in seen:
                    report.duplicate_atoms_removed += 1
                    report.actions.append(f"Removed duplicate atom at line {idx + 1}")
                    continue
                seen.add(key)

            out.append(line)

        if not out or out[-1].strip() != "END":
            out.append("END")

        Path(output_pdb).write_text("\n".join(out) + "\n", encoding="utf-8")
        return report

    def _fix_common_atom_names(self, line: str, residue_atoms: set[str]) -> Tuple[str, bool]:
        if not line.startswith(("ATOM", "HETATM")):
            return line, False

        atom = _pdb_atomname(line)
        resn = _pdb_resname(line)
        changed = False

        if resn == "ASP" and atom in {"O1", "O2"}:
            if "OD1" in residue_atoms and "OD2" not in residue_atoms:
                target = "OD2"
            elif "OD2" in residue_atoms and "OD1" not in residue_atoms:
                target = "OD1"
            else:
                target = "OD1" if atom == "O1" else "OD2"
            line = line[:12] + f" {target:>3}" + line[16:]
            changed = True
        elif resn == "GLU" and atom in {"O1", "O2"}:
            if "OE1" in residue_atoms and "OE2" not in residue_atoms:
                target = "OE2"
            elif "OE2" in residue_atoms and "OE1" not in residue_atoms:
                target = "OE1"
            else:
                target = "OE1" if atom == "O1" else "OE2"
            line = line[:12] + f" {target:>3}" + line[16:]
            changed = True

        return line, changed


class ProteinIntegrityChecker:
    def validate(self, input_pdb: str) -> IntegrityReport:
        report = IntegrityReport(input_pdb=input_pdb)
        residues: Dict[Tuple[str, str, str], set[str]] = {}

        for line in Path(input_pdb).read_text(encoding="utf-8", errors="ignore").splitlines():
            if not line.startswith("ATOM"):
                continue
            if _is_hydrogen_atom(line):
                continue
            resn = _pdb_resname(line)
            chain = _pdb_chain(line)
            resid = _pdb_resid(line)
            atom = _pdb_atomname(line)
            key = (chain, resid, resn)
            residues.setdefault(key, set()).add(atom)

        for (chain, resid, resn), atoms in residues.items():
            expected = HEAVY_ATOM_TEMPLATES.get(resn)
            if expected is None:
                continue
            report.checked_residue_count += 1
            missing = sorted(expected - atoms)
            if missing:
                report.issues.append(IntegrityIssue(chain=chain, resname=resn, resid=resid, missing_atoms=missing))

        return report


# -----------------------------------------------------------------------------
# Topology repair helpers
# -----------------------------------------------------------------------------
def make_ligand_itp_from_gmx_top(src_top: str, dst_itp: str, posre_name: str = "posre_LIG.itp") -> None:
    skip_sections = {"defaults", "system", "molecules"}
    bonded_sections = {
        "bonds", "pairs", "angles", "dihedrals", "constraints",
        "settles", "virtual_sites2", "virtual_sites3", "virtual_sites4",
        "virtual_sitesn", "exclusions"
    }
    lines = Path(src_top).read_text(encoding="utf-8").splitlines()
    out: List[str] = []
    current = None
    keep = True
    posre_inserted = False

    for line in lines:
        s = line.strip()
        if s.startswith("[") and s.endswith("]"):
            current = s.strip("[]").strip().lower()
            keep = current not in skip_sections
            if keep and current in bonded_sections and not posre_inserted:
                out += ["", "#ifdef POSRES", f'#include "{posre_name}"', "#endif", ""]
                posre_inserted = True
        if keep:
            out.append(line)

    if not posre_inserted:
        out += ["", "#ifdef POSRES", f'#include "{posre_name}"', "#endif"]

    Path(dst_itp).write_text("\n".join(out) + "\n", encoding="utf-8")


def merge_protein_and_ligand_gro(protein_gro: str, ligand_gro: str, output_gro: str) -> None:
    prot = Path(protein_gro).read_text().splitlines()
    lig = Path(ligand_gro).read_text().splitlines()

    pn = int(prot[1].strip())
    p_atoms = prot[2:2 + pn]
    p_box = prot[2 + pn]

    ln = int(lig[1].strip())
    l_atoms = lig[2:2 + ln]

    def parse_gro_atom(line: str):
        resid = int(line[0:5])
        resname = line[5:10]
        atomname = line[10:15]
        atomid = int(line[15:20])
        rest = line[20:]
        return resid, resname, atomname, atomid, rest

    max_resid = 0
    max_atomid = 0
    for line in p_atoms:
        resid, _, _, atomid, _ = parse_gro_atom(line)
        max_resid = max(max_resid, resid)
        max_atomid = max(max_atomid, atomid)

    out = ["Protein-Ligand complex", str(pn + ln)]
    out.extend(p_atoms)

    new_resid = max_resid + 1
    for idx, line in enumerate(l_atoms, start=1):
        _, resname, atomname, _, rest = parse_gro_atom(line)
        new_atomid = max_atomid + idx
        out.append(f"{new_resid:5d}{resname:<5s}{atomname:>5s}{new_atomid:5d}{rest}")

    out.append(p_box)
    Path(output_gro).write_text("\n".join(out) + "\n", encoding="utf-8")


def build_combined_topology(protein_top: str, ligand_itp: str, output_top: str, ligand_mol_name: str = "LIG") -> None:
    lines = Path(protein_top).read_text(encoding="utf-8").splitlines()
    out: List[str] = []
    include_inserted = False
    molecules_section_seen = False
    ligand_present = False

    for line in lines:
        out.append(line)
        if not include_inserted and "forcefield.itp" in line:
            out.append(f'#include "{Path(ligand_itp).name}"')
            include_inserted = True

        if line.strip().lower() == "[ molecules ]":
            molecules_section_seen = True
            continue
        if molecules_section_seen:
            s = line.strip()
            if s and not s.startswith(";") and s.split()[0] == ligand_mol_name:
                ligand_present = True

    if molecules_section_seen and not ligand_present:
        out.append(f"{ligand_mol_name:<15s} 1")

    Path(output_top).write_text("\n".join(out) + "\n", encoding="utf-8")


def repair_solvent_count(topol_path: str, solvent_count: int) -> None:
    lines = Path(topol_path).read_text(encoding="utf-8").splitlines()
    out: List[str] = []
    in_molecules = False

    for line in lines:
        s = line.strip()
        if s.lower() == "[ molecules ]":
            in_molecules = True
            out.append(line)
            continue
        if in_molecules and s and not s.startswith(";"):
            if s.split()[0] == "SOL":
                continue
        out.append(line)

    out.append(f"SOL            {solvent_count}")
    Path(topol_path).write_text("\n".join(out) + "\n", encoding="utf-8")


# -----------------------------------------------------------------------------
# Command plan generation
# -----------------------------------------------------------------------------
class DockingWorkflowPlanner:
    def __init__(self, ext_root: str):
        self.ext_root = ext_root

    def build_ligand_parameterization_steps(self, paths: WorkflowPaths, cfg: WorkflowConfig, ligand_input: str) -> List[CommandStep]:
        project = paths.project_dir
        ext = self.ext_root
        charge = cfg.ligand_charge if cfg.ligand_charge is not None else 0

        return [
            CommandStep(
                key="antechamber",
                title="Ligand parameterization: antechamber",
                command=[
                    "micromamba", "run", "-p", os.path.join(ext, "conda_env"), "antechamber",
                    "-i", ligand_input, "-fi", ligand_input.split(".")[-1].lower(),
                    "-o", paths.abs("ligand_bcc_mol2"), "-fo", "mol2",
                    "-c", "bcc", "-at", cfg.ligand_forcefield,
                    "-nc", str(charge), "-rn", cfg.ligand_resname, "-s", "2"
                ],
                cwd=project,
            ),
            CommandStep(
                key="parmchk2",
                title="Ligand parameterization: parmchk2",
                command=[
                    "micromamba", "run", "-p", os.path.join(ext, "conda_env"), "parmchk2",
                    "-i", paths.abs("ligand_bcc_mol2"), "-f", "mol2",
                    "-o", paths.abs("ligand_frcmod"), "-s", cfg.ligand_forcefield,
                ],
                cwd=project,
            ),
        ]

    def write_tleap_input(self, paths: WorkflowPaths, cfg: WorkflowConfig) -> str:
        tleap = Path(paths.project_dir) / "tleap_ligand.in"
        tleap.write_text(
            f"source leaprc.{cfg.ligand_forcefield}\n"
            f"{cfg.ligand_resname} = loadmol2 {paths.ligand_bcc_mol2}\n"
            f"loadamberparams {paths.ligand_frcmod}\n"
            f"check {cfg.ligand_resname}\n"
            f"saveamberparm {cfg.ligand_resname} {paths.ligand_prmtop} {paths.ligand_inpcrd}\n"
            f"savepdb {cfg.ligand_resname} ligand_leap.pdb\n"
            f"quit\n",
            encoding="utf-8",
        )
        return str(tleap)

    def build_tleap_and_parmed_steps(self, paths: WorkflowPaths, cfg: WorkflowConfig) -> List[CommandStep]:
        tleap_in = self.write_tleap_input(paths, cfg)
        ext = self.ext_root
        return [
            CommandStep(
                key="tleap",
                title="Ligand parameterization: tleap",
                command=["micromamba", "run", "-p", os.path.join(ext, "conda_env"), "tleap", "-f", Path(tleap_in).name],
                cwd=paths.project_dir,
            ),
            CommandStep(
                key="parmed_convert",
                title="Ligand parameterization: ParmEd → GROMACS",
                command=[
                    "micromamba", "run", "-p", os.path.join(ext, "conda_env"), "python", "-c",
                    (
                        "import parmed as pmd;"
                        f"lig=pmd.load_file(r'{paths.ligand_prmtop}', r'{paths.ligand_inpcrd}');"
                        f"lig.save(r'{paths.ligand_gmx_top}', format='gromacs');"
                        f"lig.save(r'{paths.ligand_gmx_gro}', format='gro');"
                        "print('ParmEd conversion done')"
                    )
                ],
                cwd=paths.project_dir,
            ),
        ]

    def build_gromacs_steps(self, paths: WorkflowPaths, cfg: WorkflowConfig) -> List[CommandStep]:
        from czy_workbench.water import solvent_source
        water_source=solvent_source(os.environ.get('CZY_GROMACS_GMX','gmx'),cfg.forcefield,cfg.water_model,paths.project_dir)
        return [
            CommandStep(
                key="editconf",
                title="Build box",
                command=["gmx", "editconf", "-f", paths.complex_gro, "-o", "boxed.gro", "-c", "-d", str(cfg.box_distance_nm), "-bt", cfg.box_type],
                cwd=paths.project_dir,
            ),
            CommandStep(
                key="solvate",
                title="Solvate system",
                command=["gmx", "solvate", "-cp", "boxed.gro", "-cs", water_source, "-o", "solv.gro", "-p", paths.topol_top],
                cwd=paths.project_dir,
            ),
        ]


# -----------------------------------------------------------------------------
# Optional Qt layer
# -----------------------------------------------------------------------------
QT_BINDING = None
QtWidgets = QtCore = QtGui = None
for _candidate in ("PySide6", "PyQt6", "PyQt5"):
    try:
        if _candidate == "PySide6":
            from PySide6 import QtWidgets as _QtWidgets, QtCore as _QtCore, QtGui as _QtGui
        elif _candidate == "PyQt6":
            from PyQt6 import QtWidgets as _QtWidgets, QtCore as _QtCore, QtGui as _QtGui
        else:
            from PyQt5 import QtWidgets as _QtWidgets, QtCore as _QtCore, QtGui as _QtGui
        QtWidgets, QtCore, QtGui = _QtWidgets, _QtCore, _QtGui
        QT_BINDING = _candidate
        break
    except Exception:
        continue

if QT_BINDING:
    class DockingPipelineWizard(QtWidgets.QWizard):
        """Minimal, integratable Qt wizard scaffold."""
        def __init__(self, parent=None):
            super().__init__(parent)
            self.setWindowTitle("Docking PDB → MD 向导")
            self.setWizardStyle(QtWidgets.QWizard.WizardStyle.ModernStyle)
            self.resize(1000, 700)

            self.page_import = self._build_import_page()
            self.page_scan = self._build_scan_page()
            self.page_clean = self._build_clean_page()
            self.page_ligand = self._build_ligand_page()
            self.page_build = self._build_build_page()
            self.page_run = self._build_run_page()

            for page in [self.page_import, self.page_scan, self.page_clean, self.page_ligand, self.page_build, self.page_run]:
                self.addPage(page)

        def _build_import_page(self):
            page = QtWidgets.QWizardPage()
            page.setTitle("导入 Docking 复合物")
            layout = QtWidgets.QFormLayout(page)
            self.project_edit = QtWidgets.QLineEdit()
            self.complex_edit = QtWidgets.QLineEdit()
            self.ligand_aux_edit = QtWidgets.QLineEdit()
            self.strict_check = QtWidgets.QCheckBox("严格模式")
            self.strict_check.setChecked(True)
            self.auto_fix_check = QtWidgets.QCheckBox("自动修正常见问题")
            self.auto_fix_check.setChecked(True)
            layout.addRow("项目目录", self.project_edit)
            layout.addRow("复合物 PDB", self.complex_edit)
            layout.addRow("可选 ligand sdf/mol2", self.ligand_aux_edit)
            layout.addRow(self.strict_check)
            layout.addRow(self.auto_fix_check)
            return page

        def _build_scan_page(self):
            page = QtWidgets.QWizardPage()
            page.setTitle("候选 Ligand 识别")
            v = QtWidgets.QVBoxLayout(page)
            self.scan_table = QtWidgets.QTableWidget(0, 7)
            self.scan_table.setHorizontalHeaderLabels(["选择", "类型", "残基名", "残基号", "链", "原子数", "备注"])
            self.scan_table.horizontalHeader().setStretchLastSection(True)
            v.addWidget(self.scan_table)
            self.scan_summary = QtWidgets.QPlainTextEdit()
            self.scan_summary.setReadOnly(True)
            v.addWidget(self.scan_summary)
            return page

        def _build_clean_page(self):
            page = QtWidgets.QWizardPage()
            page.setTitle("蛋白清洗")
            v = QtWidgets.QVBoxLayout(page)
            self.clean_log = QtWidgets.QPlainTextEdit()
            self.clean_log.setReadOnly(True)
            v.addWidget(self.clean_log)
            return page

        def _build_ligand_page(self):
            page = QtWidgets.QWizardPage()
            page.setTitle("配体参数化")
            form = QtWidgets.QFormLayout(page)
            self.ligand_charge_spin = QtWidgets.QSpinBox()
            self.ligand_charge_spin.setRange(-20, 20)
            self.ligand_charge_spin.setValue(0)
            self.ligand_ff_combo = QtWidgets.QComboBox()
            self.ligand_ff_combo.addItems(["gaff2", "gaff"])
            self.ligand_resname_edit = QtWidgets.QLineEdit("LIG")
            form.addRow("配体净电荷", self.ligand_charge_spin)
            form.addRow("配体力场", self.ligand_ff_combo)
            form.addRow("配体残基名", self.ligand_resname_edit)
            return page

        def _build_build_page(self):
            page = QtWidgets.QWizardPage()
            page.setTitle("复合物组装与体系搭建")
            form = QtWidgets.QFormLayout(page)
            self.box_type_combo = QtWidgets.QComboBox()
            self.box_type_combo.addItems(["cubic", "dodecahedron"])
            self.box_dist_spin = QtWidgets.QDoubleSpinBox()
            self.box_dist_spin.setRange(0.5, 5.0)
            self.box_dist_spin.setDecimals(2)
            self.box_dist_spin.setValue(1.0)
            self.water_combo = QtWidgets.QComboBox()
            from czy_workbench.water import supported_models
            parent=self.parent()
            forcefield=parent.forcefield_combo.currentText() if hasattr(parent,'forcefield_combo') else 'amber99sb-ildn'
            gmx=parent.gmx_path_input.text() if hasattr(parent,'gmx_path_input') else os.environ.get('CZY_GROMACS_GMX','gmx')
            self.water_combo.addItems(supported_models(gmx,forcefield))
            form.addRow("盒型", self.box_type_combo)
            form.addRow("边距 (nm)", self.box_dist_spin)
            form.addRow("水模型", self.water_combo)
            return page

        def _build_run_page(self):
            page = QtWidgets.QWizardPage()
            page.setTitle("运行与监控")
            v = QtWidgets.QVBoxLayout(page)
            self.run_log = QtWidgets.QPlainTextEdit()
            self.run_log.setReadOnly(True)
            v.addWidget(self.run_log)
            return page


__all__ = [
    "DockingPDBScanner",
    "StructureExtractor",
    "ProteinCleaner",
    "make_ligand_itp_from_gmx_top",
    "merge_protein_and_ligand_gro",
    "build_combined_topology",
    "repair_solvent_count",
    "DockingWorkflowPlanner",
    "WorkflowPaths",
    "WorkflowConfig",
    "WorkflowState",
    "ScanReport",
    "CleaningReport",
    "HetGroup",
    "CommandStep",
    "DockingPipelineWizard",
    "QT_BINDING",
]
