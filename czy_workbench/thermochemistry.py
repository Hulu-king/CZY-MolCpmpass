"""Explicit ideal-gas rigid-rotor/harmonic-oscillator postprocessing, in SI units."""
import math

KB=1.380649e-23
PLANCK=6.62607015e-34
NA=6.02214076e23
R=KB*NA
AMU=1.66053906892e-27
HARTREE_J=4.3597447222060e-18
C=299792458.

def number(value,name,lo,hi):
    if isinstance(value,bool) or not isinstance(value,(int,float)) or not math.isfinite(value) or not lo<=value<=hi:raise ValueError(name+'无效')
    return float(value)

def calculate(source,*,temperature_kelvin,pressure_pascal,symmetry_number):
    import numpy as np
    t=number(temperature_kelvin,'温度 / K',1.,5000.);p=number(pressure_pascal,'压力 / Pa',.001,1e9)
    if type(symmetry_number)is not int or not 1<=symmetry_number<=120:raise ValueError('请明确核对正整数转动对称数')
    if source.get('engine')!='PySCF' or source.get('normal')is not True or source.get('scf_converged')is not True or source.get('stationary_geometry')is not True:raise ValueError('热化学需要正常结束、SCF 收敛且完整梯度达标的来源几何')
    if source.get('scf_stability') is not None and source['scf_stability'].get('requested_checks_passed')is not True:raise ValueError('来源 SCF 稳定性检查未通过，不能把该参考态用于此热化学流程')
    calculation=source.get('calculation',{})
    if calculation.get('internal_constraints') or (source.get('optimization') or {}).get('frozen_atom_ids'):raise ValueError('完整理想气体 RRHO 不静默忽略约束')
    if source.get('solvent',{}).get('model','none')!='none':raise ValueError('当前 RRHO 路线核对气相分子；PCM 结果不能直接套为溶液标准自由能')
    atoms=source['atoms'];count=len(atoms);xyz=np.array([[a[k] for k in ('x','y','z')] for a in atoms],dtype=float);masses=np.asarray(source.get('masses_amu'),dtype=float)
    if not count or xyz.shape!=(count,3) or not np.isfinite(xyz).all() or masses.shape!=(count,) or not np.isfinite(masses).all() or (masses<=0).any():raise ValueError('来源几何或明确的原子质量不完整，请用当前版本重算')
    gradient=np.asarray(source.get('gradient_hartree_per_bohr'),dtype=float)
    if gradient.shape!=(count,3) or not np.isfinite(gradient).all() or np.max(np.abs(gradient))>4.5e-4*1.001:raise ValueError('来源完整梯度与驻点状态不一致')
    e=number(source.get('energy_hartree'),'电子能 / hartree',-1e8,1e8);multiplicity=source.get('multiplicity')
    if type(multiplicity)is not int or not 1<=multiplicity<=100:raise ValueError('来源电子自旋简并度未明确')
    # Principal moments are evaluated from source Cartesian positions and explicit masses.
    center=np.einsum('i,ij->j',masses,xyz)/masses.sum();positions=(xyz-center)*1e-10;kg=masses*AMU;inertia=np.einsum('i,ijk->jk',kg,np.array([np.eye(3)*np.dot(q,q)-np.outer(q,q) for q in positions]));moments=np.linalg.eigvalsh(inertia)
    if count==1:rotor='atom';expected=0;rotation_dof=0;lnqrot=0.
    elif moments[-1]>0 and abs(moments[0])/moments[-1]<1e-8:
        if abs(moments[1]-moments[2])/moments[-1]>1e-6:raise ValueError('近线性转子主惯量不一致')
        rotor='linear';expected=3*count-5;rotation_dof=2;theta=PLANCK**2/(8*math.pi**2*float(moments[1])*KB);lnqrot=math.log(t/theta)-math.log(symmetry_number)
    else:
        if min(moments)<=0:raise ValueError('转动主惯量退化')
        rotor='nonlinear';expected=3*count-6;rotation_dof=3;theta=PLANCK**2/(8*math.pi**2*moments*KB);lnqrot=.5*math.log(math.pi)-math.log(symmetry_number)+.5*sum(math.log(t/x) for x in theta)
    if rotor=='atom' and symmetry_number!=1:raise ValueError('原子不采用分子转动对称数')
    frequencies=source.get('frequencies')
    if not isinstance(frequencies,list) or len(frequencies)!=expected:raise ValueError('正常振动数与源几何的 3N−6 / 3N−5 不符；不能补零或忽略缺项')
    frequencies=[number(f,'实振动频率 / cm⁻¹',1e-8,1e7) for f in frequencies]
    zpe=uvib=svib=cvib=0.
    for f in frequencies:
        theta=PLANCK*C*100*f/KB;x=theta/t;y=math.exp(-x);den=-math.expm1(-x)
        zpe+=.5*R*theta;uvib+=R*theta*y/den;svib+=R*(x*y/den-math.log(den));cvib+=R*x*x*y/(den*den)
    lnqtrans=1.5*math.log(2*math.pi*float(kg.sum())*KB*t/PLANCK**2)+math.log(KB*t/p)
    entropy=dict(electronic=R*math.log(multiplicity),translation=R*(lnqtrans+2.5),rotation=R*(lnqrot+rotation_dof/2),vibration=svib)
    thermal_u=1.5*R*t+rotation_dof/2*R*t+uvib+zpe;hcorr=thermal_u+R*t;stotal=sum(entropy.values());gcorr=hcorr-t*stotal;cv=1.5*R+rotation_dof/2*R+cvib;cp=cv+R;eh_to_jmol=HARTREE_J*NA
    warnings=[]
    if any(f<100 for f in frequencies):warnings.append('存在 <100 cm⁻¹ 的软振动；RRHO 熵对其敏感，本路线未实施受阻转子或准谐修正。')
    if t<20:warnings.append('低温下经典刚性转子近似和单一电子态假设需要单独核对。')
    result=dict(kind='molcpmpass_thermochemistry',schema_version=1,model='Ideal-gas rigid rotor / quantum harmonic oscillator; one electronic energy with spin degeneracy; nuclear-spin factors omitted',temperature_kelvin=t,pressure_pascal=p,symmetry_number=symmetry_number,rotor=rotor,rotational_dof=rotation_dof,principal_moments_kg_m2=moments.tolist(),masses_amu=masses.tolist(),frequencies_cm1=frequencies,frequency_scale=1.,electronic_energy_hartree=e,
        zpe_kj_per_mol=zpe/1000,thermal_internal_energy_correction_kj_per_mol=thermal_u/1000,enthalpy_correction_kj_per_mol=hcorr/1000,gibbs_correction_kj_per_mol=gcorr/1000,entropy_j_per_mol_kelvin=stotal,entropy_contributions_j_per_mol_kelvin=entropy,cv_j_per_mol_kelvin=cv,cp_j_per_mol_kelvin=cp,enthalpy_electronic_plus_rrho_hartree=e+hcorr/eh_to_jmol,gibbs_electronic_plus_rrho_hartree=e+gcorr/eh_to_jmol,warnings=warnings,
        source_method=dict(engine='PySCF',method=source.get('method'),basis=source.get('basis'),charge=source.get('charge'),multiplicity=multiplicity,atom_ids=source.get('atom_ids')),scientifically_validated=False,
        limitations=['Electronic energy plus RRHO correction is not enthalpy/free energy of formation.','No solvent standard-state, hindered rotor, anharmonic, conformational ensemble, low-lying electronic states, nuclear-spin or reaction-path contribution is inferred.','Symmetry number is explicitly supplied; isotope substitution can change it.','Numerical implementation and project-specific method/model accuracy require separate validation.'],references=['https://cccbdb.nist.gov/thermox.asp','https://pyscf.org/_modules/pyscf/hessian/thermo.html'])
    return result
