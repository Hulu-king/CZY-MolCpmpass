"""Reciprocal-path plotting preserves discontinuities and coincident special labels."""
import math

def band_plot_sections(path):
    axis=path['axis_inverse_angstrom'];points=path['scaled_kpoints'];ticks=path['tick_positions_inverse_angstrom'];labels=path['labels']
    if len(axis)!=len(points) or len(axis)<2 or len(ticks)!=len(labels):raise ValueError('能带坐标轴与路径维度不一致')
    if not all(math.isfinite(float(x)) for x in [*axis,*ticks]):raise ValueError('能带坐标轴非有限')
    starts=[0]
    for i in range(1,len(axis)):
        if axis[i]<axis[i-1]-1e-10:raise ValueError('能带路径距离不应倒退')
        if abs(axis[i]-axis[i-1])<1e-10 and any(abs(a-b)>1e-10 for a,b in zip(points[i],points[i-1])):starts.append(i)
    segments=list(zip(starts,starts[1:]+[len(axis)]));merged=[]
    for position,label in zip(ticks,labels):
        label='Γ' if label=='G' else label
        if merged and abs(position-merged[-1][0])<1e-10:
            if label not in merged[-1][1]:merged[-1][1].append(label)
        else:merged.append([position,[label]])
    return dict(segments=segments,ticks=[x for x,_ in merged],labels=['|'.join(values) for _,values in merged])
