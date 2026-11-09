"""Evaluate existing force-field owners against pinned public references.

This driver does not change molecules on disk, force-field parameters, or the
application. Protocol and input fingerprints are fixed before evaluation.
Numerical reference agreement is distinct from experimental model accuracy.
"""
import argparse
import gzip
from datetime import datetime, timezone
from decimal import Decimal
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import re
import sys
import time


TERMS = {
    'bond': 'SetMMFFBondTerm',
    'angle': 'SetMMFFAngleTerm',
    'stretch_bend': 'SetMMFFStretchBendTerm',
    'oop': 'SetMMFFOopTerm',
    'torsion': 'SetMMFFTorsionTerm',
    'vdw': 'SetMMFFVdWTerm',
    'electrostatic': 'SetMMFFEleTerm',
}


def digest(path):
    value = hashlib.sha256()
    with path.open('rb') as stream:
        for part in iter(lambda: stream.read(1024 * 1024), b''):
            value.update(part)
    return value.hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, ensure_ascii=False, allow_nan=False,
                               indent=2) + '\n', encoding='utf-8')


def coordinates(molecule):
    conformer = molecule.GetConformer()
    return [[float(value) for value in conformer.GetAtomPosition(index)]
            for index in range(molecule.GetNumAtoms())]


def graph_signature(molecule):
    return {
        'atoms': [(atom.GetAtomicNum(), atom.GetIsotope(), atom.GetFormalCharge(),
                   int(atom.GetChiralTag())) for atom in molecule.GetAtoms()],
        'bonds': [(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(),
                   str(bond.GetBondType()), int(bond.GetStereo()))
                  for bond in molecule.GetBonds()],
    }


def component_energies(molecule, variant, chemistry):
    """Decompose the same potential; do not minimize a component by itself."""
    properties = chemistry.MMFFGetMoleculeProperties(molecule, mmffVariant=variant)
    if properties is None:
        raise ValueError('Component decomposition has no MMFF properties')
    values = {}
    for active in TERMS:
        for name, setter in TERMS.items():
            getattr(properties, setter)(name == active)
        field = chemistry.MMFFGetMoleculeForceField(
            molecule, properties, nonBondedThresh=100.0,
            ignoreInterfragInteractions=False)
        if field is None:
            raise ValueError('Component force field was not constructed: ' + active)
        field.Initialize()
        value = float(field.CalcEnergy())
        if not math.isfinite(value):
            raise ValueError('Non-finite component energy: ' + active)
        values[active] = value
    return values


def comparison(total, components, reference, tolerance, total_tolerance):
    expected = reference['energies_kcal_mol_decimal_strings']
    errors = {name: abs(value - float(expected[name]))
              for name, value in components.items() if expected[name] is not None}
    total_error = abs(total - float(expected['total']))
    return {
        'total_absolute_error_kcal_mol': total_error,
        'component_absolute_errors_kcal_mol': errors,
        'unavailable_reference_components': [name for name in TERMS
                                             if expected[name] is None],
        'available_components_within_tolerance': all(value <= tolerance
                                                    for value in errors.values()),
        'total_within_additional_declared_tolerance': total_error <= total_tolerance,
    }


PARAMETER_TABLES = {
    'bond': ('B O N D   S T R E T C H I N G', 4, 2, 12),
    'angle': ('A N G L E   B E N D I N G', 4, 3, 13),
    'stretch_bend': ('S T R E T C H   B E N D I N G', 4, 3, 13),
    'oop': ('O U T - O F - P L A N E    B E N D I N G', 5, 4, 12),
    'torsion': ('T O R S I O N A L', 6, 4, 16),
}


def reference_parameters(path):
    """Resolve original reference names and explicit #indices before any query."""
    records = {}
    line_base = 1
    for block in path.read_text(encoding='utf-8').split('****'):
        lines = block.splitlines()
        nonblank = [line.strip() for line in lines if line.strip()]
        if not nonblank:
            line_base += block.count('\n')
            continue
        name = nonblank[0]
        if name in records:
            raise ValueError('Duplicate reference molecule: ' + name)
        sections = {}
        names = {}
        atom_types = {}
        for kind, (header, prefix, arity, width) in PARAMETER_TABLES.items():
            hits = [i for i, line in enumerate(lines) if line.strip() == header]
            sections[kind] = None
            if not hits:
                continue
            if len(hits) != 1:
                raise ValueError('Duplicate parameter section: ' + name + '/' + kind)
            position = hits[0] + 1
            while position < len(lines) and set(lines[position].strip()) != {'-'}:
                position += 1
            if position == len(lines):
                raise ValueError('Missing parameter table boundary: ' + name)
            rows = []
            position += 1
            while position < len(lines) and lines[position].strip():
                tokens = lines[position].split()
                if len(tokens) != width:
                    raise ValueError('Parameter row width: ' + name + '/' + kind)
                labels = []
                for token in tokens[:prefix]:
                    if token.startswith('#'):
                        if not labels or not re.fullmatch(r'#[1-9][0-9]*', token):
                            raise ValueError('Invalid atom index annotation: ' + name)
                        index = int(token[1:]) - 1
                        label = labels[-1]
                        if kind == 'bond':
                            if label in names and names[label] != index:
                                raise ValueError('Ambiguous reference atom label: ' + name)
                            if any(other != label and old == index
                                   for other, old in names.items()):
                                raise ValueError('Ambiguous reference atom index: ' + name)
                            names[label] = index
                        elif names.get(label) != index:
                            raise ValueError('Reference atom annotation changed: ' + name)
                    else:
                        labels.append(token)
                if len(labels) != arity or any(label not in names for label in labels):
                    raise ValueError('Unresolved parameter atoms: ' + name + '/' + kind)
                types = [int(value) for value in tokens[prefix:prefix + arity]]
                if not all(value > 0 for value in types):
                    raise ValueError('Invalid reference atom type: ' + name)
                indices = [names[label] for label in labels]
                for index, atom_type in zip(indices, types):
                    if index in atom_types and atom_types[index] != atom_type:
                        raise ValueError('Inconsistent reference atom type: ' + name)
                    atom_types[index] = atom_type
                ff_class = None if kind == 'oop' else int(tokens[prefix + arity])
                if ff_class is not None and ff_class < 0:
                    raise ValueError('Negative reference interaction class: ' + name)
                constants = tokens[-3:] if kind == 'torsion' else tokens[-1:]
                numeric = [Decimal(value) for value in constants]
                if not all(value.is_finite() for value in numeric):
                    raise ValueError('Non-finite reference constant: ' + name)
                omitted = (kind == 'torsion' and all(value == 0 for value in numeric)
                           and Decimal(tokens[-4]) == 0)
                rows.append({'line_1based': line_base + position, 'indices': indices,
                             'types': types, 'class': ff_class, 'constants': constants,
                             'upstream_zero_torsion_omitted': omitted})
                position += 1
            sections[kind] = rows
        if not names or set(names.values()) != set(range(len(names))):
            raise ValueError('Incomplete reference atom numbering: ' + name)
        records[name] = {'name_to_index': names, 'atom_types': atom_types,
                         'sections': sections}
        line_base += block.count('\n')
    return records


def interaction_key(kind, indices):
    values = tuple(indices)
    if kind in ('bond', 'angle', 'torsion'):
        return min(values, values[::-1])
    if kind == 'oop':
        return (min(values[0], values[2]), values[1],
                max(values[0], values[2]), values[3])
    return values


def parameter_inventory(molecule, properties, chemistry, torsion_query):
    """Enumerate the pinned builder's bonded terms using native properties."""
    inventory = {kind: {} for kind in PARAMETER_TABLES}
    attempts = {kind: 0 for kind in PARAMETER_TABLES}

    def query(kind, indices):
        attempts[kind] += 1
        method = {'bond': 'GetMMFFBondStretchParams', 'angle': 'GetMMFFAngleBendParams',
                  'stretch_bend': 'GetMMFFStretchBendParams', 'oop': 'GetMMFFOopBendParams',
                  'torsion': 'GetMMFFTorsionParams'}[kind]
        return getattr(properties, method)(molecule, *indices)

    def add(kind, indices, params, constant_index=None):
        if params is None:
            return
        if kind == 'oop':
            ff_class, constants = None, [float(params)]
        else:
            ff_class = int(params[0])
            constants = ([float(value) for value in params[1:4]] if kind == 'torsion'
                         else [float(params[constant_index or 1])])
        if not all(math.isfinite(value) for value in constants):
            raise ValueError('Non-finite native force constant')
        key = interaction_key(kind, indices)
        if key in inventory[kind]:
            raise ValueError('Duplicated enumerated interaction: ' + kind)
        inventory[kind][key] = {'indices': list(indices), 'class': ff_class,
                                'constants': constants}

    for bond in molecule.GetBonds():
        indices = (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
        add('bond', indices, query('bond', indices))
    for atom in molecule.GetAtoms():
        center = atom.GetIdx()
        neighbors = [neighbor.GetIdx() for neighbor in atom.GetNeighbors()]
        for left, right in combinations(neighbors, 2):
            indices = (left, center, right)
            add('angle', indices, query('angle', indices))
            params = query('stretch_bend', indices)
            if params is not None:
                if abs(params[1]) >= 1e-10:
                    add('stretch_bend', indices, params, 1)
                if abs(params[2]) >= 1e-10:
                    add('stretch_bend', indices[::-1], params, 2)
        if len(neighbors) == 3:
            left, middle, right = neighbors
            indices = (left, center, middle, right)
            params = query('oop', indices)
            for values in (indices, (left, center, right, middle),
                           (middle, center, right, left)):
                add('oop', values, params)
    hybridizations = (chemistry.HybridizationType.SP2, chemistry.HybridizationType.SP3)
    for center1, center2 in molecule.GetSubstructMatches(torsion_query, uniquify=True):
        atom1, atom2 = molecule.GetAtomWithIdx(center1), molecule.GetAtomWithIdx(center2)
        if atom1.GetHybridization() not in hybridizations or atom2.GetHybridization() not in hybridizations:
            continue
        for left in atom1.GetNeighbors():
            if left.GetIdx() == center2:
                continue
            for right in atom2.GetNeighbors():
                if right.GetIdx() in (center1, left.GetIdx()):
                    continue
                indices = (left.GetIdx(), center1, center2, right.GetIdx())
                add('torsion', indices, query('torsion', indices))
    return inventory, attempts


def parameter_evaluation(args):
    root = args.application_root.resolve()
    reference_root = args.reference_root.resolve()
    protocol_path = args.parameter_protocol.resolve()
    protocol = json.loads(protocol_path.read_text(encoding='utf-8'))
    if (protocol['schema_version'] != 1 or protocol['force_constant_tolerance'] != 0.05
            or protocol['native_zero_epsilon'] != 1e-10
            or protocol['torsion_bond_smarts'] != '[!$(*#*)&!D1]~[!$(*#*)&!D1]'):
        raise ValueError('Pinned parameter comparison protocol changed')
    for name, expected in protocol['reference_input_sha256'].items():
        if digest(reference_root / name) != expected:
            raise ValueError('Reference input changed: ' + name)
    for name, expected in protocol['local_input_sha256'].items():
        if digest(protocol_path.parent / name) != expected:
            raise ValueError('Parameter protocol source changed: ' + name)
    for name, expected in protocol['application_source_sha256'].items():
        if digest(root / name) != expected:
            raise ValueError('Application source changed: ' + name)
    references = {variant: reference_parameters(reference_root / 'reference' / (variant + '_reference.log'))
                  for variant in ('MMFF94', 'MMFF94s')}
    inputs = json.loads((reference_root / 'INPUT-IDENTITIES.json').read_text(encoding='utf-8'))
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(root))
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem
    from czy_workbench.molecular_backend import _forcefield
    helper = Path(_forcefield.__code__.co_filename).resolve()
    if helper != (root / 'czy_workbench/molecular_backend.py').resolve():
        raise ValueError('Imported owner is outside frozen application root')
    torsion_query = Chem.MolFromSmarts(protocol['torsion_bond_smarts'])
    summary = {'started_utc': datetime.now(timezone.utc).isoformat(), 'status': 'running',
               'application_tree': protocol['application_tree'], 'driver_sha256': digest(Path(__file__)),
               'protocol_sha256': digest(protocol_path), 'rdkit_version': rdBase.rdkitVersion,
               'expected_records': sum(item['records'] for item in inputs), 'processed_records': 0,
               'errors': 0, 'records_with_mismatches': 0, 'reference_rows': 0,
               'eligible_reference_rows': 0, 'upstream_zero_torsion_omissions': 0,
               'atom_type_comparisons': 0, 'atom_types_without_published_reference': 0,
               'available_force_constant_comparisons': 0,
               'force_constant_comparisons_by_kind': {kind: 0 for kind in PARAMETER_TABLES},
               'maximum_force_constant_difference_by_kind': {kind: 0.0 for kind in PARAMETER_TABLES},
               'missing_reference_sections': {kind: 0 for kind in PARAMETER_TABLES},
               'actual_terms_without_reference_section': {kind: 0 for kind in PARAMETER_TABLES},
               'scientific_acceptance': False, 'experimental_accuracy_accepted': False,
               'all_domains_accepted': False}
    write_json(output / 'progress.json', summary)
    with gzip.open(output / 'parameters.jsonl.gz', 'xt', encoding='utf-8') as raw, \
            (output / 'molecules.jsonl').open('x', encoding='utf-8') as observations:
        for cohort in inputs:
            supplier = Chem.SDMolSupplier(str(reference_root / 'inputs' / cohort['file']),
                                         sanitize=False, removeHs=False, strictParsing=True)
            if len(supplier) != cohort['records']:
                raise ValueError('Supplier count changed')
            for position, original in enumerate(supplier):
                row = {'file': cohort['file'], 'variant': cohort['variant'],
                       'name': cohort['ordered_names'][position], 'record_index_1based': position + 1}
                try:
                    if original is None or original.GetProp('_Name') != row['name']:
                        raise ValueError('SDF parsing/identity mismatch')
                    molecule = Chem.Mol(original)
                    before = (graph_signature(original), coordinates(original))
                    if AllChem.MMFFSanitizeMolecule(molecule) != 0:
                        raise ValueError('MMFF sanitization failed')
                    field, actual = _forcefield(molecule, cohort['variant'])
                    if field is None or actual != cohort['variant']:
                        raise ValueError('Requested production field unavailable or substituted')
                    properties = AllChem.MMFFGetMoleculeProperties(molecule, mmffVariant=actual)
                    if properties is None:
                        raise ValueError('Requested properties unavailable')
                    prepared = (graph_signature(molecule), coordinates(molecule))
                    types = [int(properties.GetMMFFAtomType(i)) for i in range(molecule.GetNumAtoms())]
                    reference = references[actual][row['name']]
                    mapped = set(reference['name_to_index'].values())
                    if not mapped <= set(range(len(types))):
                        raise ValueError('Reference atom index outside SDF nuclei')
                    unreferenced = sorted(set(range(len(types))) - mapped)
                    if any(molecule.GetAtomWithIdx(i).GetDegree() != 0 for i in unreferenced):
                        raise ValueError('Bonded SDF atom lacks a published reference type')
                    inventory, attempts = parameter_inventory(molecule, properties, Chem, torsion_query)
                    failures = []
                    for index, expected in reference['atom_types'].items():
                        if types[index] != expected:
                            failures.append({'atom_index': index, 'expected_type': expected, 'actual_type': types[index]})
                    row.update(nuclei=len(types), parameter_query_attempts=attempts,
                               counts={}, maximum_force_constant_difference_by_kind={
                                   kind: 0.0 for kind in PARAMETER_TABLES})
                    row['atom_indices_without_published_reference_type'] = unreferenced
                    summary['atom_type_comparisons'] += len(reference['atom_types'])
                    summary['atom_types_without_published_reference'] += len(unreferenced)
                    for kind, table in reference['sections'].items():
                        if table is None:
                            summary['missing_reference_sections'][kind] += 1
                            summary['actual_terms_without_reference_section'][kind] += len(inventory[kind])
                            row['counts'][kind] = {'reference': None, 'actual': len(inventory[kind])}
                            continue
                        expected_keys = set()
                        for expected in table:
                            summary['reference_rows'] += 1
                            indices = expected['indices']
                            actual_types = [types[i] for i in indices]
                            if actual_types != expected['types']:
                                failures.append({'kind': kind, 'line_1based': expected['line_1based'], 'atom_types_differ': True})
                            if expected['upstream_zero_torsion_omitted']:
                                summary['upstream_zero_torsion_omissions'] += 1
                                continue
                            summary['eligible_reference_rows'] += 1
                            key = interaction_key(kind, indices)
                            if key in expected_keys:
                                raise ValueError('Duplicate reference interaction key: ' + kind)
                            expected_keys.add(key)
                            measured = inventory[kind].get(key)
                            if measured is None:
                                failures.append({'kind': kind, 'line_1based': expected['line_1based'], 'missing_actual_term': True})
                                continue
                            differences = [abs(a - float(b)) for a, b in zip(measured['constants'], expected['constants'])]
                            if len(measured['constants']) != len(expected['constants']):
                                raise ValueError('Native/reference constant arity differs')
                            summary['available_force_constant_comparisons'] += len(differences)
                            summary['force_constant_comparisons_by_kind'][kind] += len(differences)
                            maximum = max(differences)
                            row['maximum_force_constant_difference_by_kind'][kind] = max(
                                row['maximum_force_constant_difference_by_kind'][kind], maximum)
                            if measured['class'] != expected['class'] or maximum > protocol['force_constant_tolerance']:
                                failures.append({'kind': kind, 'line_1based': expected['line_1based'],
                                                 'expected': expected, 'actual': measured, 'absolute_differences': differences})
                        extra = sorted(set(inventory[kind]) - expected_keys)
                        if extra:
                            failures.append({'kind': kind, 'extra_actual_interactions': extra})
                        row['counts'][kind] = {'reference': len(table), 'eligible_reference': len(expected_keys),
                                               'actual': len(inventory[kind])}
                    if prepared != (graph_signature(molecule), coordinates(molecule)) or before != (graph_signature(original), coordinates(original)):
                        raise ValueError('Parameter queries changed graph/coordinates')
                    row['failures'] = failures
                    row['graph_coordinates_and_original_preserved'] = True
                    summary['records_with_mismatches'] += bool(failures)
                    for kind, maximum in row['maximum_force_constant_difference_by_kind'].items():
                        summary['maximum_force_constant_difference_by_kind'][kind] = max(
                            summary['maximum_force_constant_difference_by_kind'][kind], maximum)
                    raw.write(json.dumps({**row, 'atom_types': types, 'inventory': {
                        kind: list(entries.values()) for kind, entries in inventory.items()}}, allow_nan=False) + '\n')
                except Exception as exc:
                    row['error'] = type(exc).__name__ + ': ' + str(exc)
                    summary['errors'] += 1
                    raw.write(json.dumps(row, allow_nan=False) + '\n')
                observations.write(json.dumps(row, allow_nan=False) + '\n')
                summary['processed_records'] += 1
                if summary['processed_records'] % 100 == 0:
                    write_json(output / 'progress.json', summary)
    summary['all_input_and_source_fingerprints_preserved'] = all(
        digest(reference_root / name) == expected for name, expected in protocol['reference_input_sha256'].items()) and all(
        digest(protocol_path.parent / name) == expected for name, expected in protocol['local_input_sha256'].items()) and all(
        digest(root / name) == expected for name, expected in protocol['application_source_sha256'].items())
    summary['reference_protocol_passed'] = (summary['processed_records'] == summary['expected_records']
        and summary['reference_rows'] == protocol['expected_reference_rows']
        and summary['upstream_zero_torsion_omissions'] == protocol['expected_zero_torsion_omissions']
        and summary['atom_types_without_published_reference'] == protocol['expected_unreferenced_isolated_atom_types']
        and summary['actual_terms_without_reference_section'] == protocol['expected_actual_terms_without_reference_section']
        and not summary['errors'] and not summary['records_with_mismatches']
        and summary['all_input_and_source_fingerprints_preserved'])
    summary['completed_utc'] = datetime.now(timezone.utc).isoformat()
    summary['status'] = 'terminal_parameter_reference_' + ('passed' if summary['reference_protocol_passed'] else 'not_passed')
    write_json(output / 'result.json', summary)
    write_json(output / 'progress.json', summary)
    print(json.dumps(summary, allow_nan=False), flush=True)
    return 0 if summary['reference_protocol_passed'] else 2


def finite_difference_samples(energy, positions, step):
    """Retain every scalar energy used by both central-difference stencils."""
    if not math.isfinite(step) or step <= 0 or not positions:
        raise ValueError('Invalid finite-difference step or position vector')
    samples = {name: [] for name in ('plus_h', 'minus_h', 'plus_half_h', 'minus_half_h')}
    offsets = {'plus_h': step, 'minus_h': -step,
               'plus_half_h': step / 2, 'minus_half_h': -step / 2}
    for index in range(len(positions)):
        for name, offset in offsets.items():
            point = list(positions)
            point[index] += offset
            value = float(energy(tuple(point)))
            if not math.isfinite(value):
                raise ValueError('Non-finite displaced-point energy')
            samples[name].append(value)
    return samples


def gradient_comparison(gradient, samples, step, tolerance):
    if (not gradient or any(len(values) != len(gradient) for values in samples.values())
            or set(samples) != {'plus_h', 'minus_h', 'plus_half_h', 'minus_half_h'}):
        raise ValueError('Gradient/stencil dimension mismatch')
    estimates = {'central_h': [], 'central_half_h': [], 'richardson': []}
    truncation = []
    for i in range(len(gradient)):
        coarse = (samples['plus_h'][i] - samples['minus_h'][i]) / (2 * step)
        fine = (samples['plus_half_h'][i] - samples['minus_half_h'][i]) / step
        estimates['central_h'].append(coarse)
        estimates['central_half_h'].append(fine)
        estimates['richardson'].append((4 * fine - coarse) / 3)
        truncation.append(abs(fine - coarse) / 3)
    errors = {name: [abs(actual - expected) for actual, expected in zip(gradient, values)]
              for name, values in estimates.items()}
    if not all(math.isfinite(value) for values in errors.values() for value in values):
        raise ValueError('Non-finite gradient comparison')
    failing = [i for i in range(len(gradient))
               if any(values[i] > tolerance for values in errors.values())
               or truncation[i] > tolerance]
    return {'maximum_absolute_errors': {name: max(values) for name, values in errors.items()},
            'maximum_paired_truncation_estimate': max(truncation),
            'failing_coordinate_indices_0based': failing,
            'all_components_within_absolute_tolerance': not failing}


def gradient_evaluation(args):
    root = args.application_root.resolve()
    reference_root = args.reference_root.resolve()
    protocol_path = args.gradient_protocol.resolve()
    protocol = json.loads(protocol_path.read_text(encoding='utf-8'))
    if (protocol['schema_version'] != 1 or protocol['step_angstrom'] != 1e-5
            or protocol['absolute_gradient_tolerance_kcal_mol_angstrom'] != 1e-5
            or protocol['private_displacement_amplitude_angstrom'] != 0.02):
        raise ValueError('Locked independent gradient protocol changed')
    for name, expected in protocol['reference_input_sha256'].items():
        if digest(reference_root / name) != expected:
            raise ValueError('Reference input changed: ' + name)
    for name, expected in protocol['local_input_sha256'].items():
        if digest(protocol_path.parent / name) != expected:
            raise ValueError('Gradient protocol input changed: ' + name)
    for name, expected in protocol['application_source_sha256'].items():
        if digest(root / name) != expected:
            raise ValueError('Application source changed: ' + name)
    baseline = {}
    for line in (reference_root / 'evaluation-1/records.jsonl').read_text(encoding='utf-8').splitlines():
        row = json.loads(line)
        baseline[(row['file'], row['name'])] = row['input_geometry']['total_energy_kcal_mol']
    inputs = json.loads((reference_root / 'INPUT-IDENTITIES.json').read_text(encoding='utf-8'))
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(root))
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem
    from czy_workbench.molecular_backend import _forcefield
    if Path(_forcefield.__code__.co_filename).resolve() != (root / 'czy_workbench/molecular_backend.py').resolve():
        raise ValueError('Imported owner is outside frozen application root')
    summary = {'started_utc': datetime.now(timezone.utc).isoformat(), 'status': 'running',
               'application_tree': protocol['application_tree'], 'driver_sha256': digest(Path(__file__)),
               'protocol_sha256': digest(protocol_path), 'rdkit_version': rdBase.rdkitVersion,
               'expected_records': 2052, 'processed_records': 0, 'processed_poses': 0,
               'compared_gradient_components': 0, 'finite_difference_energy_calls': 0,
               'errors': 0, 'poses_with_gradient_mismatches': 0, 'poses_with_invariance_failures': 0,
               'nonstationary_witness_failures': 0, 'input_energy_binding_failures': 0,
               'maximum_absolute_errors': {key: 0.0 for key in ('central_h', 'central_half_h', 'richardson')},
               'maximum_paired_truncation_estimate': 0.0, 'maximum_sum_gradient_component': 0.0,
               'maximum_centroid_torque_component': 0.0,
               'scientific_acceptance': False, 'experimental_accuracy_accepted': False,
               'all_domains_accepted': False}
    write_json(output / 'progress.json', summary)
    with gzip.open(output / 'gradients.jsonl.gz', 'xt', encoding='utf-8', compresslevel=6) as raw, \
            (output / 'poses.jsonl').open('x', encoding='utf-8') as observations:
        for cohort in inputs:
            supplier = Chem.SDMolSupplier(str(reference_root / 'inputs' / cohort['file']),
                                         sanitize=False, removeHs=False, strictParsing=True)
            if len(supplier) != cohort['records']:
                raise ValueError('Supplier count changed')
            for index, original in enumerate(supplier):
                identity = {'file': cohort['file'], 'variant': cohort['variant'],
                            'name': cohort['ordered_names'][index], 'record_index_1based': index + 1}
                try:
                    if original is None or original.GetProp('_Name') != identity['name']:
                        raise ValueError('SDF parsing or identity mismatch')
                    original_signature = (graph_signature(original), coordinates(original))
                    molecule = Chem.Mol(original)
                    if AllChem.MMFFSanitizeMolecule(molecule) != 0:
                        raise ValueError('MMFF sanitization failed')
                    field, actual = _forcefield(molecule, cohort['variant'])
                    if actual != cohort['variant'] or field.NumPoints() != molecule.GetNumAtoms():
                        raise ValueError('Requested complete field unavailable or substituted')
                    field.Initialize()
                    prepared_signature = (graph_signature(molecule), coordinates(molecule))
                    initial = [value for point in coordinates(molecule) for value in point]
                except Exception as exc:
                    row = {**identity, 'stage': 'molecule_preparation',
                           'error': type(exc).__name__ + ': ' + str(exc)}
                    raw.write(json.dumps(row, allow_nan=False) + '\n')
                    observations.write(json.dumps(row, allow_nan=False) + '\n')
                    summary['errors'] += 1
                    summary['processed_records'] += 1
                    continue
                displaced = [value + 0.02 * (((i + 1) * 37) % 23 - 11) / 11
                             for i, value in enumerate(initial)]
                for label, positions in (('input', initial), ('private_displacement', displaced)):
                    row = {**identity, 'pose': label, 'nuclei': molecule.GetNumAtoms()}
                    try:
                        # The native distance cache must correspond to this exact point.
                        energy = float(field.CalcEnergy(tuple(positions)))
                        gradient = [float(value) for value in field.CalcGrad(tuple(positions))]
                        if len(gradient) != len(positions) or not all(math.isfinite(value) for value in [energy] + gradient):
                            raise ValueError('Non-finite or incomplete analytic gradient')
                        samples = finite_difference_samples(field.CalcEnergy, positions, protocol['step_angstrom'])
                        comparison_result = gradient_comparison(gradient, samples,
                            protocol['step_angstrom'], protocol['absolute_gradient_tolerance_kcal_mol_angstrom'])
                        # Restore the same cache point before checking reproducibility.
                        energy_return = float(field.CalcEnergy(tuple(positions)))
                        gradient_return = [float(value) for value in field.CalcGrad(tuple(positions))]
                        if energy_return != energy or gradient_return != gradient:
                            raise ValueError('Same-point energy/gradient not reproducible after stencil')
                        nuclei = len(positions) // 3
                        sums = [math.fsum(gradient[axis::3]) for axis in range(3)]
                        center = [math.fsum(positions[axis::3]) / nuclei for axis in range(3)]
                        torque = [math.fsum(
                            (positions[3 * i + (axis + 1) % 3] - center[(axis + 1) % 3]) * gradient[3 * i + (axis + 2) % 3]
                            - (positions[3 * i + (axis + 2) % 3] - center[(axis + 2) % 3]) * gradient[3 * i + (axis + 1) % 3]
                            for i in range(nuclei)) for axis in range(3)]
                        invariants = (max(map(abs, sums)) <= protocol['sum_gradient_tolerance_kcal_mol_angstrom']
                                      and max(map(abs, torque)) <= protocol['centroid_torque_tolerance_kcal_mol'])
                        witness = label == 'input' or max(map(abs, gradient)) >= protocol['minimum_displaced_gradient_witness_kcal_mol_angstrom']
                        energy_bound = (label != 'input' or abs(energy - baseline[(cohort['file'], identity['name'])])
                                        <= protocol['existing_input_energy_tolerance_kcal_mol'])
                        if (prepared_signature != (graph_signature(molecule), coordinates(molecule))
                                or original_signature != (graph_signature(original), coordinates(original))):
                            raise ValueError('Read-only coordinate queries changed molecule/original')
                        row.update(energy_kcal_mol=energy, comparison=comparison_result,
                                   sum_gradient=sums, centroid_torque=torque,
                                   force_and_torque_invariants_passed=invariants,
                                   nonstationary_witness_passed=witness, original_input_energy_bound=energy_bound,
                                   maximum_absolute_gradient=max(map(abs, gradient)),
                                   cache_roundtrip_exact=True, molecule_and_original_unchanged=True)
                        summary['poses_with_gradient_mismatches'] += not comparison_result['all_components_within_absolute_tolerance']
                        summary['poses_with_invariance_failures'] += not invariants
                        summary['nonstationary_witness_failures'] += not witness
                        summary['input_energy_binding_failures'] += not energy_bound
                        summary['compared_gradient_components'] += len(positions)
                        summary['finite_difference_energy_calls'] += 4 * len(positions)
                        for name, value in comparison_result['maximum_absolute_errors'].items():
                            summary['maximum_absolute_errors'][name] = max(summary['maximum_absolute_errors'][name], value)
                        summary['maximum_paired_truncation_estimate'] = max(summary['maximum_paired_truncation_estimate'], comparison_result['maximum_paired_truncation_estimate'])
                        summary['maximum_sum_gradient_component'] = max(summary['maximum_sum_gradient_component'], max(map(abs, sums)))
                        summary['maximum_centroid_torque_component'] = max(summary['maximum_centroid_torque_component'], max(map(abs, torque)))
                        raw.write(json.dumps({**row, 'coordinates_flat_angstrom': positions,
                                             'analytic_gradient_kcal_mol_angstrom': gradient,
                                             'finite_difference_energy_samples_kcal_mol': samples}, allow_nan=False) + '\n')
                    except Exception as exc:
                        row['error'] = type(exc).__name__ + ': ' + str(exc)
                        summary['errors'] += 1
                        raw.write(json.dumps(row, allow_nan=False) + '\n')
                    observations.write(json.dumps(row, allow_nan=False) + '\n')
                    summary['processed_poses'] += 1
                summary['processed_records'] += 1
                if summary['processed_records'] % 100 == 0:
                    write_json(output / 'progress.json', summary)
    summary['all_input_and_source_fingerprints_preserved'] = all(
        digest(reference_root / name) == expected for name, expected in protocol['reference_input_sha256'].items()) and all(
        digest(protocol_path.parent / name) == expected for name, expected in protocol['local_input_sha256'].items()) and all(
        digest(root / name) == expected for name, expected in protocol['application_source_sha256'].items())
    summary['reference_protocol_passed'] = (summary['processed_records'] == protocol['expected_records']
        and summary['processed_poses'] == protocol['expected_poses']
        and summary['compared_gradient_components'] == protocol['expected_gradient_components']
        and summary['finite_difference_energy_calls'] == protocol['expected_finite_difference_energy_calls']
        and not any(summary[name] for name in ('errors', 'poses_with_gradient_mismatches',
            'poses_with_invariance_failures', 'nonstationary_witness_failures', 'input_energy_binding_failures'))
        and summary['all_input_and_source_fingerprints_preserved'])
    summary['completed_utc'] = datetime.now(timezone.utc).isoformat()
    summary['status'] = 'terminal_gradient_reference_' + ('passed' if summary['reference_protocol_passed'] else 'not_passed')
    write_json(output / 'result.json', summary)
    write_json(output / 'progress.json', summary)
    print(json.dumps(summary, allow_nan=False), flush=True)
    return 0 if summary['reference_protocol_passed'] else 2


def uff_evaluation(args):
    root = args.application_root.resolve()
    reference_root = args.reference_root.resolve()
    protocol_path = args.uff_protocol.resolve()
    protocol = json.loads(protocol_path.read_text(encoding='utf-8'))
    if (protocol['schema_version'] != 1 or protocol['golden_energy_tolerance_kcal_mol'] != 1.0
            or protocol['scan_energy_tolerance_kcal_mol'] != 0.2
            or protocol['scan_angle_tolerance_degrees'] != 1.0
            or protocol['PF3_gradient_tolerance_kcal_mol_angstrom'] != 1e-6):
        raise ValueError('Pinned UFF numerical reference criteria changed')
    for name, expected in protocol['reference_input_sha256'].items():
        if digest(reference_root / name) != expected:
            raise ValueError('UFF reference input changed: ' + name)
    for name, expected in protocol['application_source_sha256'].items():
        if digest(root / name) != expected:
            raise ValueError('Application source changed: ' + name)
    bundle = json.loads((reference_root / 'REFERENCE-BUNDLE.json').read_text(encoding='utf-8'))
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(root))
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem, rdMolTransforms
    from czy_workbench.molecular_backend import _forcefield
    if Path(_forcefield.__code__.co_filename).resolve() != (root / 'czy_workbench/molecular_backend.py').resolve():
        raise ValueError('Imported owner is outside frozen application root')
    summary = {'started_utc': datetime.now(timezone.utc).isoformat(), 'status': 'running',
               'application_tree': protocol['application_tree'], 'driver_sha256': digest(Path(__file__)),
               'protocol_sha256': digest(protocol_path), 'rdkit_version': rdBase.rdkitVersion,
               'records_processed': 0, 'records_failed': 0, 'errors': 0,
               'case_counts': {}, 'quantized_parameter_scalars_checked': 0,
               'invalid_parameter_index_cases_checked': 0,
               'scientific_acceptance': False, 'experimental_accuracy_accepted': False,
               'all_domains_accepted': False}
    write_json(output / 'progress.json', summary)

    def production_field(molecule):
        field, actual = _forcefield(molecule, 'UFF')
        if actual != 'UFF' or field is None or field.NumPoints() != molecule.GetNumAtoms():
            raise ValueError('Complete requested UFF field unavailable or substituted')
        field.Initialize()
        return field

    with (output / 'records.jsonl').open('x', encoding='utf-8') as records:
        def run_case(category, identity, operation):
            row = {'category': category, **identity}
            try:
                row.update(operation())
            except Exception as exc:
                row.update(passed=False, error=type(exc).__name__ + ': ' + str(exc))
                summary['errors'] += 1
            summary['records_processed'] += 1
            summary['records_failed'] += not row['passed']
            summary['case_counts'][category] = summary['case_counts'].get(category, 0) + 1
            records.write(json.dumps(row, allow_nan=False) + '\n')
            records.flush()
            write_json(output / 'progress.json', summary)
            return row

        parameter_molecule = Chem.AddHs(Chem.MolFromSmiles(bundle['parameter_getter_smiles']))
        for case in bundle['parameter_cases']:
            def getter_case():
                method = getattr(AllChem, case['function'])
                value = method(parameter_molecule, *case['indices'])
                if value is None:
                    raise ValueError('Published positive parameter case has no parameters')
                values = [float(value)] if isinstance(value, (float, int)) else list(map(float, value))
                if len(values) != len(case['scaled_expected']) or not all(map(math.isfinite, values)):
                    raise ValueError('UFF parameter dimensions or finite values differ')
                scaled = [int(math.copysign(math.floor(abs(v * 1000) + 0.5), v)) for v in values]
                summary['quantized_parameter_scalars_checked'] += len(values)
                negative = None
                if case['negative_indices'] is not None:
                    negative = method(parameter_molecule, *case['negative_indices'])
                    summary['invalid_parameter_index_cases_checked'] += 1
                return {'indices_0based': case['indices'], 'native_values': values,
                        'scaled_native_round_away_from_zero': scaled,
                        'expected_scaled': case['scaled_expected'],
                        'negative_indices_0based': case['negative_indices'],
                        'negative_native_result': negative,
                        'passed': scaled == case['scaled_expected'] and negative is None}
            run_case('parameter_getter', {'name': case['kind']}, getter_case)

        def missing_parameter_case():
            molecule = Chem.AddHs(Chem.MolFromSmiles(bundle['missing_parameters_copper_CXSMILES']), addCoords=True)
            complete = bool(AllChem.UFFHasAllMoleculeParams(molecule))
            try:
                _forcefield(molecule, 'UFF')
            except ValueError as exc:
                return {'native_complete_parameters': complete, 'application_refused': True,
                        'application_error': str(exc), 'partial_field_optimization_performed': False,
                        'passed': not complete}
            return {'native_complete_parameters': complete, 'application_refused': False, 'passed': False}
        run_case('missing_parameters', {'name': 'published_incomplete_Cu'}, missing_parameter_case)

        supplier = Chem.SDMolSupplier(str(reference_root / 'inputs/Issue62_dg.sdf'),
                                     sanitize=True, removeHs=False, strictParsing=True)
        if len(supplier) != len(bundle['Issue62_records']):
            raise ValueError('UFF golden supplier/reference count differs')
        for expected in bundle['Issue62_records']:
            def golden_case():
                original = supplier[expected['index_0based']]
                if original is None or original.GetProp('_Name') != expected['name']:
                    raise ValueError('Golden input parsing or name differs')
                original_state = (graph_signature(original), coordinates(original))
                molecule = Chem.Mol(original)
                graph = graph_signature(molecule)
                field = production_field(molecule)
                before = float(field.CalcEnergy())
                status = int(field.Minimize(**protocol['golden_minimization']))
                energy = float(field.CalcEnergy())
                gradient = tuple(float(value) for value in field.CalcGrad())
                if not all(math.isfinite(value) for value in (before, energy, *gradient)):
                    raise ValueError('Non-finite golden optimization result')
                if original_state != (graph_signature(original), coordinates(original)):
                    raise ValueError('Original golden input was changed')
                unchanged = graph_signature(molecule) == graph
                difference = abs(energy - expected['reference_energy_kcal_mol'])
                return {'reference_energy_kcal_mol': expected['reference_energy_kcal_mol'],
                        'input_energy_kcal_mol': before, 'final_energy_kcal_mol': energy,
                        'absolute_energy_difference_kcal_mol': difference, 'minimization_returncode': status,
                        'maximum_final_gradient_kcal_mol_angstrom': max(map(abs, gradient)),
                        'final_coordinates_angstrom': coordinates(molecule), 'graph_unchanged': unchanged,
                        'original_molecule_unchanged': True,
                        'passed': status == 0 and unchanged and difference < protocol['golden_energy_tolerance_kcal_mol']}
            run_case('golden_minimization', {'name': expected['name'], 'index_0based': expected['index_0based']}, golden_case)

        original_butane = Chem.MolFromMolBlock((reference_root / 'inputs/butane-scan.mol').read_text(),
                                               sanitize=True, removeHs=False, strictParsing=True)
        if original_butane is None:
            raise ValueError('Published butane input could not be parsed')
        original_butane_state = (graph_signature(original_butane), coordinates(original_butane))
        bare_field = production_field(original_butane)
        molecule = Chem.Mol(original_butane)
        rdMolTransforms.SetDihedralDeg(molecule.GetConformer(), 0, 1, 2, 3, -180.0)
        sequence_intact = True
        for index, expected in enumerate(bundle['butane_scan']):
            def scan_case():
                field = production_field(molecule)
                target = expected['input_degrees']
                field.UFFAddTorsionConstraint(0, 1, 2, 3, False,
                    target - protocol['scan_half_width_degrees'], target + protocol['scan_half_width_degrees'],
                    protocol['scan_constraint_force_constant'])
                status = int(field.Minimize(**protocol['scan_minimization']))
                positions = [value for point in coordinates(molecule) for value in point]
                energy = float(bare_field.CalcEnergy(tuple(positions)))
                constrained_energy = float(field.CalcEnergy(tuple(positions)))
                angle = float(rdMolTransforms.GetDihedralDeg(molecule.GetConformer(), 0, 1, 2, 3))
                if not all(map(math.isfinite, [energy, constrained_energy, angle])):
                    raise ValueError('Non-finite torsion scan result')
                if original_butane_state != (graph_signature(original_butane), coordinates(original_butane)):
                    raise ValueError('Original butane or bare-field coordinates changed')
                if graph_signature(molecule) != original_butane_state[0]:
                    raise ValueError('Torsion scan changed molecular graph')
                energy_error = abs(energy - expected['reference_energy_kcal_mol'])
                angle_error = abs(angle - expected['reference_output_degrees'])
                return {'input_degrees': target, 'output_degrees': angle,
                        'reference_degrees': expected['reference_output_degrees'],
                        'bare_energy_kcal_mol': energy, 'constrained_energy_kcal_mol': constrained_energy,
                        'reference_bare_energy_kcal_mol': expected['reference_energy_kcal_mol'],
                        'absolute_energy_difference_kcal_mol': energy_error,
                        'raw_angle_difference_degrees': angle_error,
                        'wrapped_angle_difference_degrees': abs((angle - expected['reference_output_degrees'] + 180) % 360 - 180),
                        'minimization_returncode': status, 'prior_sequence_intact': sequence_intact,
                        'final_coordinates_angstrom': coordinates(molecule), 'original_input_unchanged': True,
                        'passed': sequence_intact and status == 0
                            and energy_error <= protocol['scan_energy_tolerance_kcal_mol']
                            and angle_error <= protocol['scan_angle_tolerance_degrees']}
            observed = run_case('butane_scan', {'index_0based': index}, scan_case)
            # No restart or replacement starting pose after a sequence failure.
            if observed.get('error') or observed.get('minimization_returncode') != 0:
                sequence_intact = False

        def pf3_gradient_case():
            molecule = Chem.MolFromMolBlock((reference_root / 'inputs/PF3-gradient.mol').read_text(),
                                          sanitize=False, removeHs=False, strictParsing=True)
            if molecule is None:
                raise ValueError('Published unsanitized PF3 input could not be parsed')
            original_state = (graph_signature(molecule), coordinates(molecule))
            field = production_field(molecule)
            positions = [value for point in coordinates(molecule) for value in point]
            energy = float(field.CalcEnergy(tuple(positions)))
            gradient = [float(value) for value in field.CalcGrad(tuple(positions))]
            if len(gradient) != len(positions) or not all(math.isfinite(v) for v in [energy] + gradient):
                raise ValueError('PF3 energy/gradient is non-finite or incomplete')
            samples = finite_difference_samples(field.CalcEnergy, positions, protocol['gradient_step_angstrom'])
            comparison = gradient_comparison(gradient, samples, protocol['gradient_step_angstrom'],
                                            protocol['PF3_gradient_tolerance_kcal_mol_angstrom'])
            strict_source_check = (comparison['maximum_absolute_errors']['central_h']
                                   < protocol['PF3_gradient_tolerance_kcal_mol_angstrom'])
            if original_state != (graph_signature(molecule), coordinates(molecule)):
                raise ValueError('Read-only PF3 energy/gradient queries changed the molecule')
            return {'energy_kcal_mol': energy, 'coordinates_flat_angstrom': positions,
                    'analytic_gradient_kcal_mol_angstrom': gradient,
                    'scalar_stencil_energy_samples_kcal_mol': samples, 'comparison': comparison,
                    'published_strict_central_check_passed': strict_source_check,
                    'published_unsanitized_input_unchanged': True,
                    'passed': energy > 1.0 and strict_source_check
                        and comparison['all_components_within_absolute_tolerance']}
        run_case('PF3_gradient', {'name': 'published_nonplanar_PF3'}, pf3_gradient_case)

    summary['all_input_and_source_fingerprints_preserved'] = all(
        digest(reference_root / name) == expected for name, expected in protocol['reference_input_sha256'].items()) and all(
        digest(root / name) == expected for name, expected in protocol['application_source_sha256'].items())
    summary['reference_protocol_passed'] = (not summary['errors'] and not summary['records_failed']
        and summary['case_counts'] == protocol['expected_case_counts']
        and summary['quantized_parameter_scalars_checked'] == 8
        and summary['invalid_parameter_index_cases_checked'] == 4
        and summary['all_input_and_source_fingerprints_preserved'])
    summary['completed_utc'] = datetime.now(timezone.utc).isoformat()
    summary['status'] = 'terminal_UFF_reference_' + ('passed' if summary['reference_protocol_passed'] else 'not_passed')
    write_json(output / 'result.json', summary)
    write_json(output / 'progress.json', summary)
    print(json.dumps(summary, allow_nan=False), flush=True)
    return 0 if summary['reference_protocol_passed'] else 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--application-root', required=True, type=Path)
    parser.add_argument('--reference-root', required=True, type=Path)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--mode', choices=('energy', 'parameters', 'gradients', 'uff'), default='energy')
    parser.add_argument('--parameter-protocol', type=Path)
    parser.add_argument('--gradient-protocol', type=Path)
    parser.add_argument('--uff-protocol', type=Path)
    args = parser.parse_args()
    if args.mode == 'parameters':
        if args.parameter_protocol is None:
            parser.error('--parameter-protocol is required in parameters mode')
        return parameter_evaluation(args)
    if args.mode == 'gradients':
        if args.gradient_protocol is None:
            parser.error('--gradient-protocol is required in gradients mode')
        return gradient_evaluation(args)
    if args.mode == 'uff':
        if args.uff_protocol is None:
            parser.error('--uff-protocol is required in uff mode')
        return uff_evaluation(args)
    root = args.application_root.resolve()
    reference_root = args.reference_root.resolve()
    protocol_path = reference_root / 'EVALUATION-PROTOCOL.json'
    protocol = json.loads(protocol_path.read_text(encoding='utf-8'))
    if protocol['schema_version'] != 1:
        raise ValueError('Unsupported reference evaluation protocol')
    for name, expected in protocol['input_sha256'].items():
        if digest(reference_root / name) != expected:
            raise ValueError('Reference/input bytes changed: ' + name)
    for name, expected in protocol['application_source_sha256'].items():
        if digest(root / name) != expected:
            raise ValueError('Application source changed: ' + name)
    if protocol['component_tolerance_kcal_mol'] != 0.025:
        raise ValueError('Pinned upstream component tolerance changed')
    if protocol['minimization'] != {
            'maxIts': 200, 'forceTol': 0.0001, 'energyTol': 0.000001}:
        raise ValueError('Pinned native minimization protocol changed')
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(root))
    from rdkit import Chem, rdBase
    from rdkit.Chem import AllChem
    from czy_workbench.molecular_backend import _forcefield

    helper_file = Path(_forcefield.__code__.co_filename).resolve()
    if helper_file != (root / 'czy_workbench/molecular_backend.py').resolve():
        raise ValueError('Imported force-field owner is outside the frozen application root')

    references = json.loads((reference_root / 'REFERENCE-ENERGIES.json').read_text(encoding='utf-8'))
    inputs = json.loads((reference_root / 'INPUT-IDENTITIES.json').read_text(encoding='utf-8'))
    summary = {
        'started_utc': datetime.now(timezone.utc).isoformat(),
        'status': 'running',
        'application_tree': protocol['application_tree'],
        'production_forcefield_owner': str(helper_file),
        'production_forcefield_owner_sha256': digest(helper_file),
        'driver_sha256': digest(Path(__file__)),
        'protocol_sha256': digest(protocol_path),
        'rdkit_version': rdBase.rdkitVersion,
        'upstream_commit': protocol['upstream_commit'],
        'expected_records': sum(item['records'] for item in inputs),
        'processed_records': 0,
        'errors': 0,
        'energy_reference_mismatches': 0,
        'nonconverged_optimizations': 0,
        'topology_changes': 0,
        'cohorts': [],
        'scientific_acceptance': False,
        'experimental_accuracy_accepted': False,
        'all_domains_accepted': False,
    }
    write_json(output / 'progress.json', summary)
    with (output / 'records.jsonl').open('x', encoding='utf-8') as records:
        for entry in inputs:
            cohort = {'file': entry['file'], 'variant': entry['variant'],
                      'expected': entry['records'], 'processed': 0, 'errors': 0,
                      'energy_mismatches': 0, 'nonconverged': 0,
                      'maximum_total_error_kcal_mol': 0.0,
                      'maximum_component_error_kcal_mol': 0.0}
            summary['cohorts'].append(cohort)
            supplier = Chem.SDMolSupplier(
                str(reference_root / 'inputs' / entry['file']),
                sanitize=False, removeHs=False, strictParsing=True)
            if len(supplier) != entry['records']:
                raise ValueError('Supplier/identity preflight count mismatch')
            for index, original in enumerate(supplier):
                started = time.monotonic()
                row = {'file': entry['file'], 'variant': entry['variant'],
                       'record_index_1based': index + 1,
                       'name': entry['ordered_names'][index], 'stage': 'parse'}
                try:
                    if original is None:
                        raise ValueError('Original SDF record could not be parsed')
                    if original.GetProp('_Name') != row['name']:
                        raise ValueError('Molecule identity differs from preflight')
                    molecule = Chem.Mol(original)
                    original_coordinates = coordinates(original)
                    original_signature = graph_signature(original)
                    row['nuclei'] = molecule.GetNumAtoms()
                    row['stage'] = 'MMFF sanitization'
                    row['MMFF_sanitize_status'] = int(AllChem.MMFFSanitizeMolecule(molecule))
                    if row['MMFF_sanitize_status'] != 0:
                        raise ValueError('Official MMFF sanitization did not succeed')
                    row['stage'] = 'production force-field construction'
                    field, actual = _forcefield(molecule, entry['variant'])
                    if actual != entry['variant']:
                        raise ValueError('Requested force field was substituted')
                    field.Initialize()
                    prepared_signature = graph_signature(molecule)
                    initial = float(field.CalcEnergy())
                    if not math.isfinite(initial):
                        raise ValueError('Non-finite initial energy')
                    before_components = component_energies(
                        Chem.Mol(molecule), actual, AllChem)
                    row['input_geometry'] = {
                        'total_energy_kcal_mol': initial,
                        'components_kcal_mol': before_components,
                        'comparison': comparison(initial, before_components,
                            references[actual][row['name']],
                            protocol['component_tolerance_kcal_mol'],
                            protocol['additional_total_tolerance_kcal_mol']),
                        'decomposition_sum_minus_total_kcal_mol':
                            math.fsum(before_components.values()) - initial,
                    }
                    row['stage'] = 'existing native minimization'
                    status = int(field.Minimize(**protocol['minimization']))
                    energy = float(field.CalcEnergy())
                    gradient = tuple(float(v) for v in field.CalcGrad())
                    final_coordinates = coordinates(molecule)
                    if (not math.isfinite(energy)
                            or not all(math.isfinite(v) for v in gradient)
                            or not all(math.isfinite(v) for point in final_coordinates
                                       for v in point)):
                        raise ValueError('Non-finite final energy, gradient or coordinates')
                    after_components = component_energies(
                        Chem.Mol(molecule), actual, AllChem)
                    measured = comparison(energy, after_components,
                        references[actual][row['name']],
                        protocol['component_tolerance_kcal_mol'],
                        protocol['additional_total_tolerance_kcal_mol'])
                    unchanged = graph_signature(molecule) == prepared_signature
                    original_intact = (coordinates(original) == original_coordinates
                                       and graph_signature(original) == original_signature)
                    if not unchanged:
                        summary['topology_changes'] += 1
                    if not original_intact:
                        raise ValueError('In-memory original SDF molecule was modified')
                    row.update(stage='complete', minimization_returncode=status,
                        topology_unchanged=unchanged, original_molecule_unchanged=original_intact,
                        total_energy_kcal_mol=energy, components_kcal_mol=after_components,
                        gradient_max_abs_kcal_mol_angstrom=max(map(abs, gradient), default=0.0),
                        final_coordinates_angstrom=final_coordinates,
                        decomposition_sum_minus_total_kcal_mol=
                            math.fsum(after_components.values()) - energy,
                        comparison=measured)
                    energy_matches = (measured['available_components_within_tolerance']
                                      and measured['total_within_additional_declared_tolerance'])
                    if not energy_matches:
                        summary['energy_reference_mismatches'] += 1
                        cohort['energy_mismatches'] += 1
                    if status != 0:
                        summary['nonconverged_optimizations'] += 1
                        cohort['nonconverged'] += 1
                    cohort['maximum_total_error_kcal_mol'] = max(
                        cohort['maximum_total_error_kcal_mol'],
                        measured['total_absolute_error_kcal_mol'])
                    cohort['maximum_component_error_kcal_mol'] = max(
                        [cohort['maximum_component_error_kcal_mol']]
                        + list(measured['component_absolute_errors_kcal_mol'].values()))
                except Exception as exc:
                    row['error'] = type(exc).__name__ + ': ' + str(exc)
                    summary['errors'] += 1
                    cohort['errors'] += 1
                row['wall_seconds'] = time.monotonic() - started
                records.write(json.dumps(row, ensure_ascii=False, allow_nan=False) + '\n')
                records.flush()
                summary['processed_records'] += 1
                cohort['processed'] += 1
                if summary['processed_records'] % 100 == 0:
                    write_json(output / 'progress.json', summary)
            write_json(output / 'progress.json', summary)
    complete = summary['processed_records'] == summary['expected_records']
    summary['all_input_and_source_fingerprints_preserved'] = all(
        digest(reference_root / name) == expected
        for name, expected in protocol['input_sha256'].items()) and all(
        digest(root / name) == expected
        for name, expected in protocol['application_source_sha256'].items())
    summary['reference_protocol_passed'] = (complete and not summary['errors']
        and not summary['energy_reference_mismatches']
        and not summary['nonconverged_optimizations'] and not summary['topology_changes']
        and summary['all_input_and_source_fingerprints_preserved'])
    summary['status'] = ('terminal_reference_protocol_passed'
                         if summary['reference_protocol_passed']
                         else 'terminal_reference_protocol_not_passed')
    summary['completed_utc'] = datetime.now(timezone.utc).isoformat()
    write_json(output / 'result.json', summary)
    write_json(output / 'progress.json', summary)
    print(json.dumps(summary, ensure_ascii=False, allow_nan=False), flush=True)
    return 0 if summary['reference_protocol_passed'] else 2


if __name__ == '__main__':
    raise SystemExit(main())
