"""Bounded G/O output previews with native job boundaries and explicit failures.

This is not a general wavefunction or all-format scientific parser. A new job
must never inherit a preceding job's geometry, convergence, energy or state.
"""
import math,re

def number(raw):
    value=float(raw.replace('D','E').replace('d','e'))
    if not math.isfinite(value):raise ValueError('量化输出含非有限数值')
    return value

def native_jobs(text,engine):
    if engine=='Gaussian':
        marker=r'^\s*(?:Entering Gaussian System\b|Link1:\s*Proceeding to internal job step number\b)'
        end=r'^.*Normal termination of Gaussian[^\n]*(?:\n|$)'
        data=r'SCF Done:|Frequencies\s+--|(?:Standard|Input) orientation:|Optimization completed\.|Normal termination|Error termination|Convergence failure'
    else:
        marker=r'^\s*(?:O\s+R\s+C\s+A\s*$|(?:COMPOUND\s+)?JOB\s+NUMBER\s*[:=]?\s*\d+\b)'
        end=r'^.*ORCA TERMINATED NORMALLY[^\n]*(?:\n|$)'
        data=r'FINAL SINGLE POINT ENERGY|CARTESIAN COORDINATES \(ANGSTROEM\)|cm\*\*-1|THE OPTIMIZATION|ORCA TERMINATED|SCF NOT CONVERGED|ORCA finished by error'
    cuts={0,len(text)}
    cuts.update(m.start() for m in re.finditer(marker,text,re.M|re.I))
    cuts.update(m.end() for m in re.finditer(end,text,re.M))
    ordered=sorted(cuts);pending='';pending_start=0;out=[]
    for begin,finish in zip(ordered,ordered[1:]):
        part=text[begin:finish]
        if not part.strip():continue
        if not pending:pending_start=begin
        pending+=part
        if re.search(data,part,re.I):
            out.append((pending_start,finish,pending));pending=''
    # A final native start marker with no result is an incomplete new job, not
    # an excuse to reuse the preceding successful calculation.
    if pending and re.search(marker,pending,re.M|re.I):out.append((pending_start,len(text),pending))
    if not out:out=[(0,len(text),text)]
    return out

def parse_job(text,engine,atomic_numbers):
    energies=[];frequencies=[];atoms=[];issues=[]
    if engine=='Gaussian':
        terminal=text.rfind('Normal termination of Gaussian');error=text.rfind('Error termination')
        normal=terminal>=0 and terminal>max(error,text.rfind('SCF Done:'))
        optimized='Optimization completed.' in text
        raw_energies=re.findall(r'SCF Done:[^\n]*?=\s*(\S+)',text)
        for line in re.findall(r'Frequencies\s+--\s*([^\n]+)',text):frequencies.extend(number(v) for v in line.split())
        blocks=re.findall(r'(?:Standard|Input) orientation:\s*\n\s*-+\s*\n.*?\n.*?\n\s*-+\s*\n(.*?)\n\s*-+',text,re.S)
        reverse={v:k for k,v in atomic_numbers.items()}
        if blocks:
            for line in blocks[-1].splitlines():
                v=line.split()
                if len(v)!=6 or int(v[1]) not in reverse:raise ValueError('Gaussian 坐标元素或行格式未支持')
                atoms.append(dict(element=reverse[int(v[1])],x=number(v[3]),y=number(v[4]),z=number(v[5])))
        failure=r'Convergence failure|SCF\s+(?:has\s+)?not\s+converged|SCF\s+failed\s+to\s+converge'
    else:
        terminal=text.rfind('ORCA TERMINATED NORMALLY');error=text.rfind('ORCA finished by error')
        normal=terminal>=0 and terminal>max(error,text.rfind('FINAL SINGLE POINT ENERGY'))
        optimized='THE OPTIMIZATION HAS CONVERGED' in text and 'THE OPTIMIZATION DID NOT CONVERGE' not in text
        raw_energies=re.findall(r'FINAL SINGLE POINT ENERGY\s+(\S+)',text)
        frequencies=[number(v) for v in re.findall(r'^\s*\d+:\s*(\S+)\s*cm\*\*-1',text,re.M)]
        blocks=re.findall(r'CARTESIAN COORDINATES \(ANGSTROEM\)\s*\n-+\s*\n(.*?)(?:\n\s*\n|\Z)',text,re.S)
        if blocks:
            for line in blocks[-1].splitlines():
                v=line.split()
                if len(v)!=4 or v[0] not in atomic_numbers:raise ValueError('ORCA 坐标行或元素未支持；未跳过未知原子')
                atoms.append(dict(element=v[0],x=number(v[1]),y=number(v[2]),z=number(v[3])))
        failure=r'SCF\s+NOT\s+CONVERGED|SCF\s+CONVERGENCE\s+FAILURE|SCF\s+failed\s+to\s+converge|SCF\s+did\s+not\s+converge'
    energies=[number(v) for v in raw_energies]
    scf_failed=bool(re.search(failure,text,re.I))
    if scf_failed:issues.append('此作业有明确 SCF 未收敛记录')
    if not normal:issues.append('未确认此作业正常结束')
    if not optimized:issues.append('未确认此作业几何优化完成')
    if not atoms:issues.append('此作业没有已支持的完整坐标块')
    return dict(engine=engine,energies=energies,raw_energy_tokens=raw_energies,energy_unit='hartree',
        frequencies=frequencies,frequency_unit='cm^-1',normal=normal,optimized=optimized,scf_failed=scf_failed,
        atoms=atoms,adoption_eligible=bool(normal and optimized and atoms and not scf_failed),diagnostics=issues)

def parse_output_jobs(text,engine,atomic_numbers):
    results=[]
    for index,(begin,end,part) in enumerate(native_jobs(text,engine)):
        result=parse_job(part,engine,atomic_numbers)
        result.update(job_index=index,source_line_start=text.count('\n',0,begin)+1,
            source_line_end=text.count('\n',0,end)+1)
        results.append(result)
    return results
