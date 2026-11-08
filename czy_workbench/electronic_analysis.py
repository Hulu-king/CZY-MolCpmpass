"""Computed vertical excitations and real-space fields from the actual SCF state."""
from pathlib import Path
import csv,hashlib,json,math

def excitations(mf, settings, options):
    import numpy as np
    from pyscf.data import nist
    opts=options['excited'];nocc=int(np.count_nonzero(mf.mo_occ));nvir=len(mf.mo_occ)-nocc
    if opts['states']>nocc*nvir:raise ValueError('请求激发态数超过当前占据/空轨道空间')
    td=mf.TDA() if opts['method']=='TDA' else mf.TDHF() if settings['method'].upper()=='HF' else mf.TDDFT()
    td.nstates=opts['states'];td.singlet=opts['spin']=='singlet';td.conv_tol=opts['tolerance'];td.max_cycle=opts['max_cycles']
    if options['solvent']['model']!='none':
        td.with_solvent.equilibrium_solvation=False
        td.with_solvent.eps=options['solvent']['optical_epsilon']
        td.with_solvent.reset()
    try:from .electronic_response import solve
    except ImportError:from electronic_response import solve
    energies,solver=solve(td,mf,settings,options)
    oscillator=np.asarray(td.oscillator_strength(gauge='length'),dtype=float)
    dipoles=np.asarray(td.transition_dipole(),dtype=float)
    rows=[]
    for i,(energy,f,dipole) in enumerate(zip(energies,oscillator,dipoles)):
        energy=float(energy);f=float(f)
        if not math.isfinite(energy) or energy<=0 or not math.isfinite(f) or f < -1e-8 or not np.isfinite(dipole).all():raise ValueError('激发能或跃迁性质无效；参考态稳定性需要检查')
        ev=energy*nist.HARTREE2EV
        rows.append(dict(state=i+1,excitation_hartree=energy,energy_ev=ev,wavelength_nm=nist.PLANCK*nist.LIGHT_SPEED_SI/(ev*nist.E_CHARGE)*1e9,
            oscillator_strength_length=max(0.,f),transition_dipole_au=dipole.tolist(),spin=opts['spin'],converged=True))
    with Path('excitations.csv').open('x',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['state','energy_eV','wavelength_nm','oscillator_strength_length','spin'])
        writer.writerows([r['state'],r['energy_ev'],r['wavelength_nm'],r['oscillator_strength_length'],r['spin']] for r in rows)
    nto=None
    if opts['nto']:
        try:from .electronic_nto import compute
        except ImportError:from electronic_nto import compute
        nto=compute(td,options)
    return dict(method=opts['method'],reference=settings['method'].upper(),states=rows,solver=solver,nto=nto,energy_conversion_hartree_ev=nist.HARTREE2EV,photon_conversion_ev_nm=nist.PLANCK*nist.LIGHT_SPEED_SI/nist.E_CHARGE*1e9,
        solvent_response='non-equilibrium linear response; optical epsilon='+str(options['solvent']['optical_epsilon']) if options['solvent']['model']!='none' else 'vacuum',
        scope='Vertical linear-response excitation at the supplied ground-state geometry; no excited-state optimization, vibronic broadening or photochemistry kinetics.')

def fields(mf, options,additional=()):
    import numpy as np
    from pyscf.tools import cubegen
    opts=options['fields'];n=opts['grid'];margin=opts['margin_bohr'];records=list(additional)
    if not opts['kinds'] and not additional:return records
    dm=np.asarray(mf.make_rdm1());dm=dm.sum(axis=0) if dm.ndim==3 else dm
    coeff=np.asarray(mf.mo_coeff);occ=np.asarray(mf.mo_occ)
    if coeff.ndim==3:
        channel=0 if opts['spin']=='alpha' else 1;coeff=coeff[channel];occ=occ[channel];spin=opts['spin']
    else:spin='restricted'
    orbitals=[]
    if 'homo' in opts['kinds']:
        indices=np.flatnonzero(occ>1e-8)
        if not len(indices):raise ValueError('此自旋通道没有占据轨道')
        orbitals.append((int(indices[-1]),'HOMO'))
    if 'lumo' in opts['kinds']:
        indices=np.flatnonzero(occ<=1e-8)
        if not len(indices):raise ValueError('当前基组没有空轨道')
        orbitals.append((int(indices[0]),'LUMO'))
    if 'orbital' in opts['kinds']:orbitals.extend((i-1,'MO '+str(i)) for i in opts['orbital_indices'])
    jobs=[]
    if 'density' in opts['kinds']:jobs.append(('density.cube','电子密度','density',None))
    if 'esp' in opts['kinds']:jobs.append(('esp.cube','分子静电势','esp',None))
    for i,label in dict(orbitals).items():
        if not 0<=i<coeff.shape[1]:raise ValueError('轨道序号超过当前波函数范围')
        jobs.append((f'mo_{spin}_{i+1}.cube',label+' · '+spin,'orbital',i))
    for filename,label,kind,index in jobs:
        if Path(filename).exists():raise ValueError('体数据目标已存在')
        kwargs=dict(nx=n,ny=n,nz=n,resolution=None,margin=margin)
        if kind=='density':data=cubegen.density(mf.mol,filename,dm,**kwargs)
        elif kind=='esp':data=cubegen.mep(mf.mol,filename,dm,**kwargs)
        else:data=cubegen.orbital(mf.mol,filename,coeff[:,index],**kwargs)
        if not np.isfinite(data).all():raise ValueError('体数据含非有限数值')
        header=Path(filename).read_text().splitlines();axes=np.asarray([[float(v) for v in row.split()[1:4]] for row in header[3:6]])
        record=dict(path=filename,sha256=hashlib.sha256(Path(filename).read_bytes()).hexdigest(),label=label,kind=kind,orbital_index_one_based=None if index is None else index+1,
            spin=spin if kind=='orbital' else 'total',unit={'density':'electron/bohr^3','orbital':'bohr^-3/2','esp':'hartree/e'}[kind],
            grid_shape=list(data.shape),coordinate_unit='bohr',margin_bohr=margin,min_value=float(data.min()),max_value=float(data.max()),
            integral_grid_rectangle=float(data.sum()*abs(np.linalg.det(axes))),squared_integral_grid_rectangle=float((data**2).sum()*abs(np.linalg.det(axes))),
            integral_scope='Finite grid diagnostic, not a normalization proof; refine grid and box for integration.')
        records.append(record)
    with Path('fields.json').open('x') as stream:json.dump(dict(kind='molcpmpass_real_space_fields',schema_version=1,fields=records),stream,ensure_ascii=False,indent=2)
    return records
