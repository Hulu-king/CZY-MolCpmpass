"""Conservative structure-readiness audit. No coordinates are invented or repaired."""
from pathlib import Path
import hashlib
import json
import math
from czy_analysis_support import write_json
from czy_docking_pipeline_module import STANDARD_AA,HEAVY_ATOM_TEMPLATES,residue_category

AA=dict(zip('ALA ARG ASN ASP CYS GLU GLN GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))
AA.update({'HID':'H','HIE':'H','HIP':'H','HSD':'H','HSE':'H','HSP':'H','CYX':'C','CYM':'C','MSE':'M','ASH':'D','GLH':'E','LYN':'K'})
AA['NLN']='N'

def ranges(numbers):
    out=[]
    for n in sorted(set(numbers)):
        if out and n==out[-1][1]+1:out[-1][1]=n
        else:out.append([n,n])
    return out

def read_fasta(path):
    records={};name=None
    for raw in Path(path).read_text().splitlines():
        if raw.startswith('>'):
            name=raw[1:].split()[0]
            if not name or name in records:raise ValueError('FASTA 标题为空或重复')
            records[name]=''
        elif raw.strip():
            if name is None:raise ValueError('需要以 > 开始的 FASTA 文件')
            records[name]+=raw.strip().upper()
    if any(not seq or set(seq)-set('ARNDCQEGHILKMFPSTWYVXUO') for seq in records.values()):raise ValueError('FASTA 含不支持的字符；请提供无 gap 的蛋白全长序列')
    return records

def audit(pdb_path,fasta=None,tm_ranges=None,confidence='unknown'):
    path=Path(pdb_path);chains={};entities={};alternate=0;seen=set()
    for raw in path.read_text(errors='replace').splitlines():
        if raw.startswith('ENDMDL'):break
        if raw[:6].strip() not in {'ATOM','HETATM'}:continue
        if raw[16:17] not in {'',' ','A'}:alternate+=1;continue
        resname=raw[17:20].strip().upper();chain=raw[21:22].strip() or '_';resid=raw[22:26].strip();icode=raw[26:27].strip();atom=raw[12:16].strip()
        category=residue_category(resname,[atom]);entities[category]=entities.get(category,0)+1
        if resname not in AA:continue
        key=(chain,resid,icode,atom)
        if key in seen:continue
        seen.add(key)
        r=chains.setdefault(chain,{}).setdefault((resid,icode),{'name':resname,'atoms':{},'b':[]})
        try:r['atoms'][atom]=tuple(float(raw[i:i+8]) for i in [30,38,46]);r['b'].append(float(raw[60:66] or 0))
        except ValueError:raise ValueError('PDB 坐标或 B-factor 格式错误')
    if not chains:raise ValueError('未读取到常见蛋白残基；当前评估仅支持 PDB，请先将 mmCIF 转换并保留编号映射')
    seqs=read_fasta(fasta) if fasta else {};reports={}
    for chain,rs in chains.items():
        numeric=[int(k[0]) for k in rs if k[0].lstrip('-').isdigit()];missing_atoms=[];breaks=[]
        for key,r in rs.items():
            name=r['name'];template=HEAVY_ATOM_TEMPLATES.get(name)
            if template:
                absent=sorted(template-set(r['atoms']))
                if absent:missing_atoms.append({'residue':key[0]+key[1],'resname':name,'missing_atoms':absent})
        ordered=list(rs.items())
        for (ka,a),(kb,b) in zip(ordered,ordered[1:]):
            if 'C' in a['atoms'] and 'N' in b['atoms']:
                distance=math.dist(a['atoms']['C'],b['atoms']['N'])
                if distance>1.8:breaks.append({'left':ka,'right':kb,'C_N_distance_A':round(distance,3),'interpretation':'chain break or missing segment; numbering, TER/construct and sequence require review'})
        gaps=ranges(set(range(min(numeric),max(numeric)+1))-set(numeric)) if numeric else []
        item={'observed_residues':len(rs),'numbering_span':[min(numeric),max(numeric)] if numeric else None,'numbering_gaps':gaps,'missing_heavy_atoms':missing_atoms,'geometric_chain_breaks':breaks,'sequence_coverage':'unknown without matching full sequence','transmembrane_coverage':'unknown without verified TM annotations'}
        sequence=seqs.get(chain) or (next(iter(seqs.values())) if len(seqs)==1 else None)
        if sequence:
            # No silent alignment: mismatching numbering requires an explicit sequence-to-structure mapping.
            mismatches=[{'pdb_residue':k[0]+k[1],'resname':r['name']} for k,r in rs.items() if k[1] or not k[0].isdigit() or not 1<=int(k[0])<=len(sequence) or sequence[int(k[0])-1] not in {AA[r['name']],'X'}]
            if mismatches:item['mapping_error']='PDB 编号与 FASTA 位置不一致；需先完成序列比对并提供可靠映射，不能按编号自动补齐';item['mapping_mismatches']=mismatches[:30]
            else:
                present=set(numeric);missing=set(range(1,len(sequence)+1))-present
                item.update(full_sequence_length=len(sequence),sequence_coverage=len(present)/len(sequence),absent_reference_ranges=ranges(missing),coverage_basis='PDB residue number equals FASTA position; identities verified. Absence may reflect construct truncation or unresolved density.')
                if tm_ranges:
                    tm=set()
                    for a,b in tm_ranges:
                        if not 1<=a<=b<=len(sequence):raise ValueError('TM 注释范围超出全长序列')
                        tm.update(range(a,b+1))
                    item['transmembrane_coverage']={'annotated_residues':len(tm),'observed_residues':len(tm&present),'missing_ranges':ranges(tm-present)}
                    if tm-present:item['required_modeling']='缺失跨膜区域：需要覆盖该区域的模板/全长模型及结构域装配；普通 loop 补全不能证明跨膜区正确'
        if confidence=='plddt':
            item['low_plddt_residues']=[k[0]+k[1] for k,r in rs.items() if r['b'] and sum(r['b'])/len(r['b'])<70]
            item['confidence_note']='B column explicitly interpreted as pLDDT by user; domain arrangement still requires PAE/interface assessment'
        reports[chain]=item
    return {'schema':1,'source':str(path.resolve()),'sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'fasta_source':str(Path(fasta).resolve()) if fasta else None,'confidence_interpretation':confidence,'chains':reports,'entity_atom_counts':entities,'alternate_location_records_ignored':alternate,'limitations':['编号缺口不等于已知缺失序列；不默认称为 loop。','缺失原子、短内部片段、长无序末端和完整结构域需分别处理。','本工具只评估并记录，不产生补齐坐标；建模结果仍需来源、几何、冲突、口袋距离及多模型敏感性检查。']}

def show_audit(window):
    from PySide6.QtWidgets import QDialog,QVBoxLayout,QFormLayout,QLineEdit,QPushButton,QHBoxLayout,QFileDialog,QPlainTextEdit,QComboBox,QLabel,QMessageBox
    d=QDialog(window);d.setWindowTitle('结构覆盖与建模评估');d.resize(1000,800);layout=QVBoxLayout(d);label=QLabel('区分缺失原子、内部片段和缺失结构域。不会把胞外结构自动补成未经验证的全长膜蛋白。\nFASTA 若有多条序列，请用链名 A/B 等作为标题；编号必须与参考序列一致。');label.setWordWrap(True);layout.addWidget(label);form=QFormLayout();fields={}
    for key,label,default in [('pdb','输入 PDB',window.pdb_input.text()),('fasta','全长 FASTA（可选）','')]:
        row=QHBoxLayout();f=QLineEdit(default);b=QPushButton('选择…');row.addWidget(f);row.addWidget(b);form.addRow(label,row);fields[key]=f
        def browse(_=False,f=f):
            name,_=QFileDialog.getOpenFileName(d,'选择输入',f.text() or str(Path.home()))
            if name:f.setText(name)
        b.clicked.connect(browse)
    tm=QLineEdit();tm.setPlaceholderText('已验证的跨膜范围，例如 612-634,648-670；可留空');form.addRow('TM 注释（参考序列编号）',tm);confidence=QComboBox();confidence.addItem('不解释 B-factor 为模型置信度','unknown');confidence.addItem('明确为 AlphaFold pLDDT','plddt');form.addRow('置信度来源',confidence);layout.addLayout(form)
    run=QPushButton('运行评估并保存报告');layout.addWidget(run);output=QPlainTextEdit();output.setReadOnly(True);layout.addWidget(output);close=QPushButton('关闭');layout.addWidget(close)
    def execute():
        try:
            tm_ranges=[]
            for token in tm.text().split(','):
                if token.strip():a,b=token.strip().split('-');tm_ranges.append((int(a),int(b)))
            report=audit(fields['pdb'].text().strip(),fields['fasta'].text().strip() or None,tm_ranges,confidence.currentData())
            target=Path(window.project_path_input.text().strip())/'analysis/structure_audit.json';write_json(target,report);output.setPlainText('已保存：'+str(target)+'\n\n'+json.dumps(report,ensure_ascii=False,indent=2));window.append_log('[INFO] 结构覆盖评估：'+str(target)+'\n')
        except Exception as e:QMessageBox.warning(d,'评估失败',str(e))
    run.clicked.connect(execute);close.clicked.connect(d.accept);d.exec()
