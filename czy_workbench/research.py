"""Ordinary chemistry bookkeeping, explicit units and descriptive trajectory statistics.

No reaction feasibility, kinetics, detonation or biological activity prediction.
"""
from fractions import Fraction
from functools import reduce
from pathlib import Path
import csv
import hashlib
import json
import math
import re
import statistics

ELEMENT_SYMBOLS = tuple('H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og'.split())
ELEMENTS = set(ELEMENT_SYMBOLS)


def composition(formula):
    """Formula grammar: elements, integer counts, nested ()/[], hydrate dots, ^2+ charges."""
    formula = formula.strip()
    charge = 0
    match = re.search(r'\^(\d*)([+-])$',formula)
    if match:
        charge = int(match[1] or 1)*(1 if match[2]=='+' else -1)
        formula = formula[:match.start()]
    if formula == 'e' and charge == -1: return {'__charge__':-1}
    if not formula or len(formula)>500: raise ValueError('分子式为空或过长')
    total = {}
    for part in formula.replace('·','.').split('.'):
        prefix = re.match(r'^(\d+)(?=[A-Z(\[])',part)
        factor = int(prefix[1]) if prefix else 1
        if prefix: part = part[prefix.end():]
        tokens = re.findall(r'[A-Z][a-z]?|\d+|[()\[\]]',part)
        if ''.join(tokens)!=part or not tokens: raise ValueError('无法解析分子式；电荷请写为 ^+ 或 ^2-')
        stack = [({},None)]
        i=0
        def add(target, values, n):
            if n<1 or n>1000000: raise ValueError('原子计数超出范围')
            for k,v in values.items(): target[k]=target.get(k,0)+v*n
        while i<len(tokens):
            token=tokens[i];i+=1
            if token in ('(','['):
                if len(stack)>20: raise ValueError('分组过深')
                stack.append(({},token));continue
            if token in (')',']'):
                if len(stack)==1 or stack[-1][1] != {')':'(',']':'['}[token]: raise ValueError('分组括号不匹配')
                group,_=stack.pop()
                if not group: raise ValueError('空分组')
            elif token in ELEMENTS: group={token:1}
            else: raise ValueError('未知元素或无效计数：'+token)
            count=int(tokens[i]) if i<len(tokens) and tokens[i].isdigit() else 1
            if i<len(tokens) and tokens[i].isdigit():i+=1
            add(stack[-1][0],group,count)
        if len(stack)!=1: raise ValueError('分组括号未闭合')
        add(total,stack[0][0],factor)
    if charge: total['__charge__']=charge
    return total


def balance(equation):
    sides = re.split(r'\s*(?:->|→|=)\s*',equation.strip())
    if len(sides)!=2: raise ValueError('请输入 A + B -> C，物种之间用空格加号空格')
    split=lambda side:re.split(r'\s+\+\s+',side.strip())
    left,right=split(sides[0]),split(sides[1]); species=left+right
    if not all(species) or len(species)>30: raise ValueError('反应物种为空或超过30种')
    if len(set(species))!=len(species): raise ValueError('重复物种会造成配平歧义，请先合并或消去')
    values=[composition(x) for x in species]; keys=sorted(set().union(*(v.keys() for v in values)))
    matrix=[[Fraction(v.get(k,0)*(1 if j<len(left) else -1)) for j,v in enumerate(values)] for k in keys]
    pivots=[];row=0;n=len(species)
    for col in range(n):
        pivot=next((i for i in range(row,len(matrix)) if matrix[i][col]),None)
        if pivot is None:continue
        matrix[row],matrix[pivot]=matrix[pivot],matrix[row]
        scale=matrix[row][col];matrix[row]=[v/scale for v in matrix[row]]
        for i in range(len(matrix)):
            if i!=row:
                scale=matrix[i][col];matrix[i]=[a-scale*b for a,b in zip(matrix[i],matrix[row])]
        pivots.append(col);row+=1
        if row==len(matrix):break
    free=[i for i in range(n) if i not in pivots]
    if len(free)!=1: raise ValueError('无唯一配平比例；请补充反应物种或约束')
    vector=[Fraction(0) for _ in species];vector[free[0]]=1
    for i,col in reversed(list(enumerate(pivots))):vector[col]=-sum(matrix[i][j]*vector[j] for j in free)
    multiple=math.lcm(*(v.denominator for v in vector));coeff=[int(v*multiple) for v in vector]
    if all(v<0 for v in coeff):coeff=[-v for v in coeff]
    if any(v<=0 for v in coeff):raise ValueError('给定反应方向不存在全部为正的配平系数')
    divisor=reduce(math.gcd,coeff);coeff=[v//divisor for v in coeff]
    if any(sum(v.get(k,0)*c*(1 if j<len(left) else -1) for j,(v,c) in enumerate(zip(values,coeff))) for k in keys):
        raise ValueError('守恒检查失败')
    fmt=lambda a,c:' + '.join((str(v)+' ' if v!=1 else '')+x for x,v in zip(a,c))
    return {'equation':fmt(left,coeff[:len(left)])+' -> '+fmt(right,coeff[len(left):]),
            'reactants':left,'products':right,'coefficients':coeff,'conservation':'elements and explicit charge balanced',
            'scope':'Stoichiometric bookkeeping only; no reaction feasibility or yield prediction'}


def material_balance(result, reactant_moles):
    if not isinstance(reactant_moles,dict):raise ValueError('物质的量必须为 JSON 对象')
    left=result['reactants'];coeff=result['coefficients']
    if set(reactant_moles)!=set(left): raise ValueError('必须提供每个反应物的物质的量，单位 mol')
    moles=[float(reactant_moles[x]) for x in left]
    if not all(math.isfinite(v) and v>=0 for v in moles):raise ValueError('物质的量必须为有限非负值')
    extents=[v/c for v,c in zip(moles,coeff)];extent=min(extents)
    return {'extent_mol':extent,'limiting_reactants':[x for x,v in zip(left,extents) if math.isclose(v,extent,rel_tol=1e-10,abs_tol=1e-14)],
            'remaining_mol':{x:max(0,v-c*extent) for x,v,c in zip(left,moles,coeff)},
            'theoretical_products_mol':{x:c*extent for x,c in zip(result['products'],coeff[len(left):])},
            'scope':'Complete-conversion theoretical upper bound; not actual equilibrium or experimental yield'}


UNITS={'nm':('length',1e-9,0),'Å':('length',1e-10,0),'pm':('length',1e-12,0),'m':('length',1,0),
       'fs':('time',1e-15,0),'ps':('time',1e-12,0),'ns':('time',1e-9,0),'s':('time',1,0),
       'kJ/mol':('molar_energy',1000,0),'kcal/mol':('molar_energy',4184,0),
       'J/mol':('molar_energy',1,0),'hartree/entity':('molar_energy',4.3597447222060e-18*6.02214076e23,0),
       'K':('temperature',1,0),'°C':('temperature',1,273.15)}


def convert(value,source,target):
    value=float(value)
    if not math.isfinite(value):raise ValueError('请输入有限数值')
    a,b=UNITS[source],UNITS[target]
    if a[0]!=b[0]:raise ValueError('不同量纲不能直接换算')
    base=value*a[1]+a[2]
    if a[0]=='temperature' and base<0:raise ValueError('温度低于绝对零度')
    result=(base-b[2])/b[1]
    if not math.isfinite(result):raise ValueError('换算结果溢出')
    return result


def load_series(path):
    path=Path(path)
    if path.stat().st_size>128*1024*1024:raise ValueError('数值文件超过128 MiB，请先分段分析')
    lines=path.read_text(encoding='utf-8').splitlines();rows=[];fields=None
    for line in lines:
        line=line.strip()
        if not line:continue
        if line.startswith('#! FIELDS'):fields=line.split()[2:];continue
        if line.startswith(('#','@')):continue
        if line=='&':raise ValueError('多段 XVG 请先分段分析')
        tokens=next(csv.reader([line])) if ',' in line else line.split()
        try:values=[float(v) for v in tokens]
        except ValueError:
            if not rows and fields is None:fields=tokens;continue
            raise ValueError('无法解析数值行')
        if not all(math.isfinite(v) for v in values):raise ValueError('数据含非有限数值')
        if len(values)>100 or len(rows)>=1000000:raise ValueError('数值数据超过100列或100万行，请先分段')
        rows.append(values)
    if not rows or len(rows[0])<2:raise ValueError('至少需要两列数值')
    if any(len(v)!=len(rows[0]) for v in rows):raise ValueError('数据列数不一致')
    fields=fields or ['column_'+str(i+1) for i in range(len(rows[0]))]
    if len(fields)!=len(rows[0]):raise ValueError('表头与数据不一致')
    return fields,rows


def summarize_series(rows,xcol=0,ycol=1,start=None,end=None,blocks=5):
    if xcol==ycol or min(xcol,ycol)<0 or max(xcol,ycol)>=len(rows[0]):raise ValueError('请选择不同且有效的横纵坐标列')
    for v in (start,end):
        if v is not None and not math.isfinite(v):raise ValueError('时间边界必须为有限值')
    if start is not None and end is not None and start>end:raise ValueError('起始值大于结束值')
    if any(b[xcol]<=a[xcol] for a,b in zip(rows,rows[1:])):raise ValueError('横坐标必须严格递增；重启或重复时间须先处理')
    selected=[r for r in rows if (start is None or r[xcol]>=start) and (end is None or r[xcol]<=end)]
    if len(selected)<2:raise ValueError('选定范围至少需要两个样本')
    y=[r[ycol] for r in selected];n=len(y)
    if not 2<=int(blocks)<=n:raise ValueError('分块数应在2与选定样本数之间')
    groups=[y[i*n//blocks:(i+1)*n//blocks] for i in range(blocks)]
    means=[statistics.mean(g) for g in groups]
    return {'n':n,'start':selected[0][xcol],'end':selected[-1][xcol],
            'mean':statistics.mean(y),'sample_sd':statistics.stdev(y),
            'min':min(y),'max':max(y),'block_means':means,
            'block_sizes':[len(g) for g in groups],
            'block_mean_sd':statistics.stdev(means),
            'diagnostics':correlation_diagnostics(selected,xcol,ycol),
            'scientifically_validated':False,
            'scope':'Descriptive statistics; block means do not prove independence, convergence or a confidence interval'}


def independent_replicates(summaries):
    if len(summaries)<2:raise ValueError('至少需要两次独立重复')
    values=[float(s['mean']) for s in summaries]
    if not all(math.isfinite(v) for v in values):raise ValueError('重复均值必须为有限值')
    average=statistics.mean(values);sd=statistics.stdev(values);sem=sd/math.sqrt(len(values));critical=t_critical_95(len(values)-1)
    return {'replicate_count':len(values),'mean_of_run_means':average,
            'between_run_sd':sd,'sem_of_run_means':sem,'confidence_level':.95,
            't_critical':critical,'confidence_interval_95':[average-critical*sem,average+critical*sem],
            'assumption':'User asserts independent comparable runs; Student t interval assumes normally distributed independent run means',
            'scope':'Equal weight per independent run; no automatic convergence conclusion'}


def compare_surfaces(first,second,tolerance=1e-10):
    if not math.isfinite(tolerance) or tolerance<0:raise ValueError('无效网格容差')
    for surface in (first,second):
        if any(not all(math.isfinite(v) for v in row) for row in surface):raise ValueError('自由能面含非有限值')
        if any(b[0]<=a[0] for a,b in zip(surface,surface[1:])):raise ValueError('一维网格必须严格递增')
    if len(first)!=len(second) or not first:raise ValueError('自由能网格数量不同，不能直接比较')
    if any(len(r)!=2 for r in first+second):raise ValueError('此诊断接受两列一维网格与自由能；先选择适当数据')
    if any(not math.isclose(a[0],b[0],rel_tol=0,abs_tol=tolerance) for a,b in zip(first,second)):
        raise ValueError('自由能网格不匹配，未自动插值')
    # Remove an arbitrary additive free-energy constant before comparison.
    delta=[a[1]-b[1] for a,b in zip(first,second)];offset=statistics.mean(delta)
    residual=[d-offset for d in delta]
    return {'points':len(delta),'removed_offset':offset,'rms_difference':math.sqrt(statistics.mean([d*d for d in residual])),
            'max_abs_difference':max(abs(d) for d in residual),
            'scope':'Same-unit same-grid surface difference; not a proof of sampling convergence or correct reweighting'}


def load_property_data(path):
    """No invented defaults or extrapolation: user provides source and domain."""
    records=json.loads(Path(path).read_text(encoding='utf-8'))
    if not isinstance(records,list) or not records:raise ValueError('物性文件须为非空 JSON 记录数组')
    required={'substance','property','value','unit','source','temperature_K','pressure_Pa','validity'}
    for record in records:
        if not isinstance(record,dict) or not required<=record.keys():raise ValueError('缺少物性值、来源、温压或适用范围')
        if any(not isinstance(record[k],str) or not record[k].strip() for k in ('substance','property','unit','source','validity')):raise ValueError('物性说明字段不能为空')
        for key in ('value','temperature_K','pressure_Pa'):
            if isinstance(record[key],bool) or not isinstance(record[key],(int,float)) or not math.isfinite(record[key]):raise ValueError('物性数值须为有限数')
        if record['temperature_K']<=0 or record['pressure_Pa']<0:raise ValueError('物性温压无效')
    return {'records':records,'source_sha256':hashlib.sha256(Path(path).read_bytes()).hexdigest(),
            'scope':'User-supplied property records; values not independently certified and no automatic extrapolation'}


def t_critical_95(degrees):
    """Two-sided Student t 95% quantile via adaptive integration of its density."""
    if type(degrees) is not int or degrees<1:raise ValueError('Invalid degrees of freedom')
    coefficient=math.exp(math.lgamma((degrees+1)/2)-math.lgamma(degrees/2))/math.sqrt(degrees*math.pi)
    density=lambda x:coefficient*math.exp(-(degrees+1)/2*math.log1p(x*x/degrees))
    def integral(end):
        def rec(a,b,fa,fm,fb,whole,tol,depth):
            m=(a+b)/2;l=(a+m)/2;r=(m+b)/2;fl,fr=density(l),density(r)
            left=(m-a)*(fa+4*fl+fm)/6;right=(b-m)*(fm+4*fr+fb)/6
            if depth==0 or abs(left+right-whole)<=15*tol:return left+right+(left+right-whole)/15
            return rec(a,m,fa,fl,fm,left,tol/2,depth-1)+rec(m,b,fm,fr,fb,right,tol/2,depth-1)
        fa,fm,fb=density(0),density(end/2),density(end)
        return rec(0,end,fa,fm,fb,end*(fa+4*fm+fb)/6,1e-10,18)
    low,high=0.,16.
    for _ in range(45):
        mid=(low+high)/2
        if integral(mid)<.475:low=mid
        else:high=mid
    return (low+high)/2


def correlation_diagnostics(rows,xcol,ycol):
    """Descriptive correlation/block/drift diagnostics, with no pass/fail threshold."""
    import numpy as np
    y=np.asarray([r[ycol] for r in rows],dtype=float);x=np.asarray([r[xcol] for r in rows],dtype=float)
    if len(y)<4:return {'status':'insufficient_data','minimum_samples':4}
    centered=y-y.mean();variance=float(np.mean(centered**2));n=len(y)
    result={'status':'descriptive','n':n,'first_half_mean':float(y[:n//2].mean()),'last_half_mean':float(y[n//2:].mean()),
        'half_mean_difference':float(y[n//2:].mean()-y[:n//2].mean()),'multiscale_blocks':[],
        'scope':'No automatic stationarity/convergence certification or frame-based confidence interval'}
    for size in sorted(set([max(1,n//b) for b in (2,4,8,16,32)])):
        count=n//size
        if count<2:continue
        values=y[:count*size].reshape(count,size).mean(axis=1)
        result['multiscale_blocks'].append({'block_size_samples':size,'block_count':count,'discarded_tail_samples':n-count*size,
            'sd_of_block_means':float(values.std(ddof=1)),'conditional_sem':float(values.std(ddof=1)/math.sqrt(count)),
            'assumption':'Only interpretable as SEM if block means are effectively independent'})
    delta=np.diff(x);regular=bool(np.allclose(delta,delta[0],rtol=1e-5,atol=max(abs(float(delta[0]))*1e-8,1e-12)))
    result['regular_sampling']=regular
    if not regular:result['correlation_status']='not_computed_irregular_sampling';return result
    if variance==0:result['correlation_status']='undefined_constant_series';return result
    size=1<<(2*n-1).bit_length();fourier=np.fft.rfft(centered,n=size)
    covariance=np.fft.irfft(fourier*fourier.conjugate(),n=size)[:min(n//2,10000)]/n
    acf=covariance/covariance[0];total=0.;last=0
    # Initial positive adjacent-pair sum, truncated at a conservative lag cap.
    for lag in range(1,len(acf)-1,2):
        pair=float(acf[lag]+acf[lag+1])
        if pair<=0:break
        total+=pair;last=lag+1
    factor=max(1.,1+2*total)
    result.update(correlation_status='estimated_initial_positive_pairs',lag1_autocorrelation=float(acf[1]) if len(acf)>1 else None,
        statistical_inefficiency_estimate=factor,effective_sample_count_estimate=n/factor,correlation_cutoff_lag=last,
        limitations='Exploratory estimate assumes stationarity; finite trajectories can severely underestimate long correlations')
    return result
