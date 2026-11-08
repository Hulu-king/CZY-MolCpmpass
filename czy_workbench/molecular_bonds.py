"""Typed molecular connections. Numeric bond order is reserved for covalency."""


def sanitize_connections(mol):
    from rdkit import Chem
    # RDKit's optional organometallic cleanup can turn a user-specified
    # hypervalent single bond into a dative bond. Explicit connections must
    # either validate as supplied or fail, not acquire a different type.
    flags=Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_CLEANUP_ORGANOMETALLICS
    Chem.SanitizeMol(mol,sanitizeOps=flags)


def is_covalent_single(record):
    return record.get('kind', 'covalent') == 'covalent' and str(record.get('order')) in {'1', '1.0'}


def bond_records(mol):
    result = []
    for bond in mol.GetBonds():
        name = str(bond.GetBondType())
        kind = {'SINGLE': 'covalent', 'DOUBLE': 'covalent', 'TRIPLE': 'covalent',
                'AROMATIC': 'aromatic', 'DATIVE': 'dative', 'ZERO': 'zero'}.get(name, 'other')
        order = str(bond.GetBondTypeAsDouble()).removesuffix('.0') if kind in {'covalent', 'aromatic'} else None
        row = dict(a=bond.GetBeginAtomIdx()+1, b=bond.GetEndAtomIdx()+1,
                   order=order, kind=kind, rdkit_type=name)
        if kind == 'dative':
            row['direction'] = 'donor_to_acceptor'
        result.append(row)
    return result


def table_order(record):
    kind = record.get('kind', 'covalent')
    if kind == 'dative':
        return '->'
    if kind == 'zero':
        return 'zero'
    return str(record.get('order')) if kind in {'covalent', 'aromatic'} else record['rdkit_type']


def input_bond_type(record):
    """Accept old numeric covalent rows and explicit directed/zero rows."""
    from rdkit import Chem
    kind = record.get('kind')
    order = record.get('order')
    if order is not None and type(order) not in {str,int,float}:
        raise ValueError('键级字段无效')
    def checked(bond_type):
        if record.get('rdkit_type',str(bond_type))!=str(bond_type):
            raise ValueError('连接类型字段互相矛盾')
        direction=record.get('direction')
        if direction is not None and (bond_type!=Chem.BondType.DATIVE or direction!='donor_to_acceptor'):
            raise ValueError('配位键方向字段与供体、受体顺序不一致')
        return bond_type
    if kind == 'dative' or str(order) in {'->', 'dative'}:
        if kind not in {None, 'dative'} or order not in {None, '->', 'dative'}:
            raise ValueError('配位键须明确使用供体到受体的箭头，不能作为普通单键读取')
        return checked(Chem.BondType.DATIVE)
    if kind == 'zero' or order == 'zero':
        if kind not in {None, 'zero'} or order not in {None, 'zero'}:
            raise ValueError('零阶连接不能作为普通共价键读取')
        return checked(Chem.BondType.ZERO)
    types = {'1': Chem.BondType.SINGLE, '2': Chem.BondType.DOUBLE,
             '3': Chem.BondType.TRIPLE, '1.5': Chem.BondType.AROMATIC}
    value = str(order).removesuffix('.0')
    if kind not in {None, 'covalent', 'aromatic'} or value not in types:
        raise ValueError('键类型无效：接受 1、2、3、1.5、-> 或 zero')
    if kind == 'aromatic' and value != '1.5' or kind == 'covalent' and value == '1.5':
        raise ValueError('共价/芳香键类型与键级不一致')
    return checked(types[value])


def viewer_projection(mol):
    """V2000 display copy with covalent edges only; never a chemical export.

    The bundled NGL reads V2000. Canonical V3000 remains authoritative and
    typed noncovalent links are drawn separately by the native viewer.
    """
    from rdkit import Chem
    links = [row for row in bond_records(mol) if row['kind'] not in {'covalent', 'aromatic'}]
    if not links:
        return None
    copy = Chem.RWMol(mol)
    for row in links:
        copy.RemoveBond(row['a']-1, row['b']-1)
    Chem.RemoveStereochemistry(copy)
    block = Chem.MolToMolBlock(copy, kekulize=False)
    if 'V2000' not in block.splitlines()[3]:
        raise ValueError('当前查看器无法无损显示此结构；未将配位连接转换为普通单键')
    return block


def require_covalent_model(mol):
    if any(row['kind'] not in {'covalent', 'aromatic'} for row in bond_records(mol)):
        raise ValueError('当前自动构象/分子力场尚未核验此配位或零阶连接模型；请保留已定义几何，不能自动按普通共价键处理')
