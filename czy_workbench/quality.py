"""Method-specific observations, kept distinct from scientific certification."""
from pathlib import Path
import re
import math


def cp2k_method(text,requested=None):
    requested=requested or {}
    match=re.search(r'GLOBAL\|\s*Run type\s+(\w+)',text,re.I)
    kind=(match[1] if match else requested.get('run_type','unknown')).upper()
    errors=[];notes=[]
    for line in text.splitlines():
        if re.match(r'\s*(?:\d+\s+\d+|(?:MD|ENERGY|FORCES|STRESS)\|)',line,re.I) and invalid_numeric_line(line):errors.append('Nonfinite/overflow numeric result row');break
    scf_pass=len(re.findall(r'SCF run converged',text,re.I))
    scf_fail=bool(re.search(r'SCF run (?:NOT|did NOT) converg',text,re.I))
    if scf_fail:errors.append('SCF explicitly did not converge')
    if ('SCF WAVEFUNCTION OPTIMIZATION' in text or '( QS ) energy' in text) and not scf_pass:errors.append('No successful SCF observation')
    state='not_configured'
    if kind in ('ENERGY','ENERGY_FORCE'):
        state='passed' if not errors else 'failed'
        notes.append('Single-point numerical completion; basis/grid/functional accuracy not assessed')
    elif kind in ('GEO_OPT','CELL_OPT'):
        converged=bool(re.search(r'(?:GEOMETRY|CELL) OPTIMIZATION COMPLETED',text,re.I))
        limit=bool(re.search(r'MAXIMUM NUMBER OF (?:OPTIMIZATION )?STEPS REACHED|OPTIMIZATION NOT CONVERGED',text,re.I))
        if not converged or limit:errors.append('Geometry/cell optimization lacks an explicit convergence result')
        state='passed' if not errors else 'failed'
        notes.append('Convergence marker only; local minimum and Hessian not certified')
    elif kind=='MD':
        steps=[int(x) for x in re.findall(r'MD\|\s*Step number\s+(\d+)',text,re.I)]
        if not steps:steps=[int(x) for x in re.findall(r'STEP NUMBER\s*=\s*(\d+)',text,re.I)]
        target=requested.get('md_steps')
        if target is not None and (not steps or max(steps)<target):errors.append('MD did not reach requested recorded step count')
        if not steps:errors.append('No MD step observations')
        state='passed' if not errors and target is not None else ('failed' if errors else 'not_configured')
        notes.append('Step coverage does not establish equilibrium, energy conservation or sampling convergence')
    else:notes.append('No automatic method acceptance for this run type')
    return {'run_type':kind,'status':state,'scf_converged_observations':scf_pass,'errors':errors,'limitations':notes,'scientifically_validated':False}


def cp2k_request(text):
    # Conservative metadata: ambiguous variables/includes stay unspecified.
    clean='\n'.join(l.split('!',1)[0].split('#',1)[0] for l in text.splitlines())
    kind=re.search(r'^\s*RUN_TYPE\s+(\w+)',clean,re.M|re.I)
    result={'run_type':kind[1].upper() if kind else 'unknown'}
    if result['run_type']=='MD':
        section=re.search(r'&MD\b(.*?)&END(?:\s+MD)?',clean,re.S|re.I)
        step=re.search(r'^\s*STEPS\s+(\d+)\s*$',section[1],re.M|re.I) if section else None
        if step:result['md_steps']=int(step[1])
    return result


def gromacs_method(text):
    errors=[]
    # Infinite reaction-field dielectric is a documented input setting, not a
    # nonfinite computed observable. Preserve it; inspect result tokens below.
    text=re.sub(r'^\s*epsilon-rf\s*=\s*inf\s*$','epsilon-rf = infinite dielectric',text,flags=re.M|re.I)
    if 'Finished mdrun' not in text:errors.append('No normal mdrun end marker')
    for pattern,label in [(r'\b(?:nan|[-+]?inf)\b','Nonfinite numeric token'),(r'LINCS WARNING|SHAKE did not converge','Constraint failure'),(r'Fatal error:','Fatal backend error')]:
        if re.search(pattern,text,re.I):errors.append(label)
    if any(invalid_numeric_line(line) for line in text.splitlines() if re.match(r'\s*(?:Potential Energy|Maximum force|Norm of force|[+\-0-9.*]+(?:[eEdD][+\-]?\d+)?\s)',line)):errors.append('Nonfinite/overflow numeric result row')
    em=bool(re.search(r'Steepest Descents|Conjugate Gradients|L-BFGS Minimizer',text,re.I))
    if em and not re.search(r'converged to Fmax\s*<',text,re.I):errors.append('Energy minimization did not report requested force convergence')
    return {'method':'energy_minimization' if em else 'mdrun','status':'failed' if errors else 'passed','errors':errors,
        'scope':'Execution/explicit numerical failure markers; thermodynamic and sampling convergence require analysis','scientifically_validated':False}


def invalid_numeric_line(line):
    if re.fullmatch(r'\s*(?:MD\|)?\s*\*+\s*',line):return False
    if re.search(r'(?<![A-Za-z])(?:nan|[+-]?inf(?:inity)?)(?![A-Za-z])|\*{5,}',line,re.I):return True
    for token in line.split():
        if re.fullmatch(r'[+-]?(?:\d+\.?\d*|\.\d+)(?:[eEdD][+-]?\d+)?',token):
            try:
                if not math.isfinite(float(token.replace('D','E').replace('d','e'))):return True
            except ValueError:return True
    return False
