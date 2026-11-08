"""Explicit orbital-Hessian stability of an unchanged converged SCF reference."""
import hashlib,json
from pathlib import Path

def analyze(mf,options):
    import numpy as np
    import pyscf
    mode=options['mode'];external=mode=='internal_external'
    if not mf.converged:raise ValueError('稳定性检查需要已收敛的 SCF 参考态')
    before=[np.asarray(mf.mo_coeff).copy(),np.asarray(mf.mo_occ).copy(),np.asarray(mf.mo_energy).copy()];energy=float(mf.e_tot)
    occupation=before[1]
    if occupation.ndim!=1:raise ValueError('此稳定性路线当前只接受闭壳层 RHF/RKS；开壳层稳定性需另行核验')
    rotations=int(np.count_nonzero(occupation>0)*np.count_nonzero(occupation==0))
    if not rotations:raise ValueError('当前有限基组没有占据–空轨道旋转空间；不能据此宣称已完成有意义的稳定性检查')
    _,_,internal_status,external_status=mf.stability(internal=True,external=external,return_status=True,tol=options['tolerance'],nroots=options['nroots'])
    if not isinstance(internal_status,(bool,np.bool_)) or external and not isinstance(external_status,(bool,np.bool_)):raise ValueError('稳定性求解器未提供所请求的明确状态')
    unchanged=energy==float(mf.e_tot) and all(np.array_equal(old,np.asarray(new)) for old,new in zip(before,[mf.mo_coeff,mf.mo_occ,mf.mo_energy]))
    if not unchanged:raise ValueError('稳定性检查改变了源参考态；未采用该结果')
    return dict(kind='molcpmpass_scf_stability',schema_version=1,requested_mode=mode,reference_type=type(mf).__name__,
        internal_stable=bool(internal_status),external_stable=bool(external_status) if external else None,
        external_channels=['restricted to unrestricted','real to complex'] if external else [],
        requested_checks_passed=bool(internal_status) and (bool(external_status) if external else True),
        reference_unchanged=True,reference_energy_hartree=energy,occupied_virtual_dimension=rotations,
        settings=dict(options),pyscf_version=pyscf.__version__,implementation_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        scope='Local orbital-Hessian stability in the requested finite RHF/RKS spaces. No orbital repair, global minimum, complete-basis, spin-pure correlated or general physical accuracy claim.')

def validate(value,energy_hartree=None):
    import math
    if not isinstance(value,dict) or value.get('kind')!='molcpmpass_scf_stability' or value.get('schema_version')!=1:raise ValueError('SCF 稳定性记录格式无效')
    mode=value.get('requested_mode')
    if mode not in {'internal','internal_external'}:raise ValueError('SCF 稳定性模式无效')
    if type(value.get('internal_stable'))is not bool or type(value.get('requested_checks_passed'))is not bool or value.get('reference_unchanged')is not True:raise ValueError('SCF 稳定性状态不完整')
    external=value.get('external_stable')
    if mode=='internal_external' and type(external)is not bool or mode=='internal' and external is not None:raise ValueError('未检查的外部稳定性不能当作通过')
    if value['requested_checks_passed']!=(value['internal_stable'] and (external if mode=='internal_external' else True)):raise ValueError('SCF 稳定性总状态与分项不一致')
    energy=value.get('reference_energy_hartree')
    if isinstance(energy,bool) or not isinstance(energy,(int,float)) or not math.isfinite(energy) or energy_hartree is not None and abs(energy-energy_hartree)>1e-8:raise ValueError('稳定性参考能量与源结果不一致')
    return value
