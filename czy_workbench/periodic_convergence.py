"""Sequential, source-preserving periodic numerical convergence studies."""
import copy,csv,hashlib,json,math,os
from pathlib import Path

def specification(settings):
    axis=settings.get('convergence_axis','fft');levels=settings.get('convergence_levels')
    if axis not in {'fft','k'}:raise ValueError('收敛变量须为 FFT 或 k 网格')
    if not isinstance(levels,list) or not 3<=len(levels)<=8:raise ValueError('请提供 3–8 组逐步加密的网格')
    maximum=81 if axis=='fft' else 4
    for level in levels:
        if not isinstance(level,list) or len(level)!=3 or any(type(n)is not int or not (9 if axis=='fft' else 1)<=n<=maximum for n in level):raise ValueError('收敛网格尺寸无效')
        if axis=='k' and math.prod(level)>27:raise ValueError('单组 k 网格不能超过 27 点')
    for a,b in zip(levels,levels[1:]):
        if any(y<x for x,y in zip(a,b)) or a==b:raise ValueError('各轴网格必须不减，且每组须有加密')
    tolerance=settings.get('convergence_tolerance_mev_per_atom',1.)
    if isinstance(tolerance,bool) or not isinstance(tolerance,(float,int)) or not math.isfinite(tolerance) or not .0001<=tolerance<=100:raise ValueError('能量阈值须为 0.0001–100 meV/atom')
    return axis,levels,float(tolerance)

def summarize(rows,atom_count,tolerance):
    if type(atom_count)is not int or atom_count<1:raise ValueError('收敛检查缺少原子数')
    values=[row['energy_ev'] for row in rows]
    if len(values)<3 or not all(isinstance(x,(int,float)) and not isinstance(x,bool) and math.isfinite(x) for x in values):raise ValueError('收敛检查缺少有限的三组能量')
    differences=[abs(b-a)*1000/atom_count for a,b in zip(values,values[1:])]
    return dict(differences_mev_per_atom=differences,passed=all(x<=tolerance for x in differences[-2:]))

def execute(request):
    try:from .periodic_backend import execute as point
    except ImportError:from periodic_backend import execute as point
    settings=request['settings'];axis,levels,tolerance=specification(settings)
    if settings.get('engine')!='pyscf-pbc':raise ValueError('当前网格收敛检查使用周期 DFT')
    root=Path.cwd();rows=[];final=None
    source_hash=hashlib.sha256(json.dumps(request['document'],sort_keys=True).encode()).hexdigest()
    for index,level in enumerate(levels):
        directory=root/f'level-{index+1:02d}';directory.mkdir()
        child=copy.deepcopy(request);child['settings'].update(task='sp');child['settings'][{'fft':'fft_mesh','k':'k_mesh'}[axis]]=level
        with (directory/'request.json').open('x') as stream:json.dump(child,stream,ensure_ascii=False,indent=2)
        try:
            os.chdir(directory);final=point(child)
            with Path('result.json').open('x') as stream:json.dump(final,stream,ensure_ascii=False,allow_nan=False,indent=2)
        finally:os.chdir(root)
        rows.append(dict(index=index+1,mesh=level,energy_ev=final['energy_ev'],energy_hartree=final['energy_hartree'],result=str((directory/'result.json').relative_to(root)),sha256=hashlib.sha256((directory/'result.json').read_bytes()).hexdigest()))
        with (root/'convergence-progress.json').open('w') as stream:json.dump(dict(rows=rows,complete=False),stream,indent=2)
        print(json.dumps(dict(convergence_level=index+1,mesh=level,energy_ev=final['energy_ev'])),flush=True)
    summary=summarize(rows,len(request['document']['symbols']),tolerance)
    with (root/'convergence-progress.json').open('w') as stream:json.dump(dict(rows=rows,complete=True,**summary),stream,indent=2)
    final['settings']=settings;final['numerical_convergence']=dict(axis=axis,rows=rows,tolerance_mev_per_atom=tolerance,required_final_successive_differences=2,source_document_sha256=source_hash,**summary,
        scope='Only the specified mesh at the fixed geometry, method, basis and other mesh. No basis, pseudopotential, cell-size, model or observable convergence is inferred.')
    final['limitations'].insert(0,'Grid study requires the final two successive energy differences per atom to pass; a non-passing study is retained as an executed result.')
    with (root/'methods.json').open('x') as stream:json.dump(dict(settings=settings,engine_identity=final['engine_identity'],study=final['numerical_convergence']),stream,ensure_ascii=False,indent=2)
    with (root/'convergence.csv').open('x',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['level','mesh','energy_hartree','energy_eV_per_cell','successive_difference_meV_per_atom'])
        for i,row in enumerate(rows):writer.writerow([row['index'],'x'.join(map(str,row['mesh'])),row['energy_hartree'],row['energy_ev'],'' if i==0 else summary['differences_mev_per_atom'][i-1]])
    return final
