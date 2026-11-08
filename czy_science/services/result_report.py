"""Portable dual-edition result galleries; files are read, never recalculated.

Standalone worker entry permits the legacy Qt client to use a scientific Python.
Passwords travel on stdin only. Protected downloads use chunked AES-256-GCM;
selective exports use independent analysis, media and download passwords.
"""
from __future__ import annotations
import base64
import csv
import datetime as dt
import hashlib
import html
from html.parser import HTMLParser
import json
import mimetypes
import os
from pathlib import Path
import re
import secrets
import shutil
import sys
import tempfile
from urllib.parse import quote

ASSETS = Path(__file__).with_name('result_report_assets')
ITERATIONS = 600_000
CHUNK_SIZE = 1024 * 1024
MEDIA = {'.png', '.jpg', '.jpeg', '.gif', '.mp4', '.webm'}
EXCLUDED = {'superseded_visual_QA', 'control', '__pycache__', '.git', '.venv',
            'node_modules', 'reports', 'report_exports', 'external_templates'}


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(CHUNK_SIZE), b''): h.update(block)
    return h.hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding='utf-8-sig'))


def write_json(path, value):
    Path(path).write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding='utf-8')


def within(root, name):
    # Manifest paths are relative; reject links outside the selected result root.
    rel = Path(name)
    if rel.is_absolute() or '..' in rel.parts: raise ValueError('结果文件必须位于结果目录内：' + str(name))
    p = (root / rel).resolve(strict=True)
    if not p.is_relative_to(root) or not p.is_file(): raise ValueError('文件越过结果目录或不是文件：' + str(name))
    return p


class HeaderReader(HTMLParser):
    """Read existing gallery prose as text, without executing its HTML/scripts."""
    def __init__(self):
        super().__init__(); self.tag = None; self.current = []; self.title = ''; self.paragraphs = []; self.header = False
    def handle_starttag(self, tag, attrs):
        if tag == 'header': self.header = True
        if self.header and tag in ('h1', 'p'): self.tag = tag; self.current = []
    def handle_data(self, data):
        if self.tag: self.current.append(data)
    def handle_endtag(self, tag):
        if self.tag == tag:
            text = ''.join(self.current).strip()
            if tag == 'h1': self.title = text
            if tag == 'p': self.paragraphs.append(text)
            self.tag = None
        if tag == 'header': self.header = False


def category(path):
    name = str(path).lower()
    for words, label in [(('operation', '操作', 'replay'), '操作回放'), (('mmpbsa', 'mmgbsa'), 'MMPBSA'),
                         (('landscape', 'freeenergy', 'fel'), '自由能景观'),
                         (('interaction', 'contact', 'hbond', 'pocket'), '相互作用'),
                         (('membrane', 'temperature', 'pressure', 'density', 'energy'), '膜与环境'),
                         (('trajectory', 'movie', 'playback'), '轨迹')]:
        if any(w in name for w in words): return label
    return 'MD 曲线'


def sensitive_result(card):
    """Conservative named-category defaults; raw trajectories are not animations."""
    name=' '.join(str(card.get(k,'')) for k in ('category','title','path','protection_topic')).lower()
    if Path(card.get('path','')).suffix.lower() in ('.mp4','.webm','.gif'):return True
    return bool(re.search(r'sasa|solvent.?access|溶剂可及|溶剂暴露|\bpca(?:\b|[0-9])|\bpc[1-9]\b|主成分|\bfel(?:\b|[0-9])|自由能|landscape|cluster|聚类|mm[\s_/-]*(?:gb|pb)sa|mmpbsa|mmgbsa|\b(?:gb|pb)\b.*\bdelta\b|残基分解|residue.?decomp|\b(?:tdc|sdc|bdc)\b',name.replace('_',' ')))


def security_flags(card):
    default=sensitive_result(card)
    return bool(card.get('protect_media',default)),bool(card.get('protect_links',default))


def selected_cards(spec, editions):
    return [card for card in spec['cards'] if 'academic' in editions or not (
        card.get('category') == '操作回放' or '软件窗口操作回放' in card.get('title', ''))]


def file_protected(spec, name, default=False):
    return spec.get('protection', {}).get('files', {}).get(name, default)


def attachment_choices(spec, editions=('academic', 'presentation')):
    """One choice per source path, including resources without preview cards."""
    choices = {}
    def add(label, name, default, required=False):
        entry = choices.setdefault(name, dict(path=name, label=label, default=False, required=False))
        entry['default'] |= bool(default)
        entry['required'] |= required
    for card in selected_cards(spec, editions):
        media, links = security_flags(card)
        add(card.get('title', '原文件'), card['path'], links, media)
        for label, name in card.get('links', []): add(label, name, links)
    for group in spec.get('resources', []):
        for label, name in group.get('links', []):
            add(label, name, sensitive_result(dict(title=group.get('title', '')+' '+label, path=name)))
    if 'academic' in editions:
        for label, name in spec.get('operations', []):
            add(label, name, sensitive_result(dict(title=label, path=name)))
    for entry in choices.values():
        entry['protected'] = file_protected(spec, entry['path'], entry['default'])
    return list(choices.values())


def export_settings(spec, password=None, editions=None, encrypt=None):
    options = spec.get('export_options', {})
    if editions is None: editions = options.get('editions', ['academic', 'presentation'])
    if not isinstance(editions, (list, tuple)) or not editions or len(set(editions)) != len(editions) or any(
            name not in ('academic', 'presentation') for name in editions):
        raise ValueError('至少选择学术版或演示版；版本不能重复')
    editions = [name for name in ('academic', 'presentation') if name in editions]
    if encrypt is None: encrypt = options.get('encrypt', password is not None)
    if not isinstance(encrypt, bool): raise ValueError('是否设置密码必须是布尔值')
    return editions, encrypt


def required_password_groups(root, spec, editions, encrypt):
    if not encrypt: return set()
    groups = set()
    if spec.get('protection', {}).get('analysis_text', True): groups.add('analysis')
    cards = selected_cards(spec, editions)
    if any(security_flags(card)[0] for card in cards): groups.add('media')
    choices = attachment_choices(spec, editions)
    if any(entry['protected'] for entry in choices): groups.add('links')
    # Protected previews cannot have a public full-size copy through another link.
    protected_sources = {within(root, c['path']) for c in cards if security_flags(c)[0]}
    for entry in choices:
        if within(root, entry['path']) in protected_sources and not entry['protected']:
            raise ValueError('受保护图像/视频的原文件链接也必须保护：'+entry['path'])
    exposed = {}
    for card in cards:
        media = security_flags(card)[0]
        previews = [(card['path'], media)]
        if card.get('poster') and not media: previews.append((card['poster'], False))
        for name, protected in previews:
            path = within(root, name)
            if path in exposed and exposed[path] != protected:
                raise ValueError('同一预览文件同时被设置为公开和加密：'+name)
            exposed[path] = protected
    for entry in choices:
        if within(root, entry['path']) in protected_sources and not entry['protected']:
            raise ValueError('同一文件同时被设置为公开和加密：'+entry['path'])
    return groups


def validate_passwords(passwords, groups):
    if not groups: return {}
    if not isinstance(passwords, dict) or set(passwords) - {'analysis', 'media', 'links'}:
        raise ValueError('请填写所选保护内容对应的密码')
    if any(not isinstance(passwords.get(group), str) or len(passwords[group]) < 10 for group in groups):
        raise ValueError('启用的密码组均须至少 10 个字符')
    if len({passwords[group] for group in groups}) != len(groups):
        raise ValueError('启用的密码组必须不同')
    return {group: passwords[group] for group in groups}


def discover(root):
    """Saved editable report_spec takes precedence; legacy galleries also import."""
    root = Path(root).expanduser().resolve(strict=True)
    if not root.is_dir(): raise ValueError('请选择结果目录')
    spec_file = root / 'report_spec.json'
    if spec_file.is_file():
        spec = read_json(spec_file)
    else:
        manifest = next((p for p in (root/'gallery_cards.json', root/'00_Operation_Record/gallery_cards.json') if p.is_file()), None)
        cards = read_json(manifest) if manifest else []
        if not manifest:
            for directory, dirs, files in os.walk(root, followlinks=False):
                dirs[:] = sorted(x for x in dirs if x not in EXCLUDED and not x.startswith('.') and not Path(directory,x).is_symlink())
                for name in sorted(files):
                    p = Path(directory, name)
                    if p.suffix.lower() not in MEDIA: continue
                    rel = p.relative_to(root).as_posix()
                    if p.is_symlink(): within(root, rel)
                    links = [(ext[1:].upper(), p.with_suffix(ext).relative_to(root).as_posix())
                             for ext in ('.pdf', '.svg', '.csv', '.xvg', '.json') if p.with_suffix(ext).is_file()]
                    cards.append(dict(category=category(rel), title=p.stem, path=rel, caption='', links=links))
        spec = dict(schema_version=1, title=root.name+' · 计算结果', subtitle='', notice='',
                    interpretation='', cards=cards, resources=[], operations=[], academic_notes='')
        old = root / '结果导览.html'
        if old.is_file():
            header = HeaderReader(); header.feed(old.read_text(encoding='utf-8'))
            spec['title'] = header.title or spec['title']
            spec['subtitle'] = header.paragraphs[0] if header.paragraphs else ''
        guide = root / '先读我_交付说明.txt'
        if guide.is_file():
            text = guide.read_text(encoding='utf-8')
            match = re.search(r'(?:四、图和数值如何解释|图和数值怎么解释)\s*\n(.*?)(?:\n五、|\Z)', text, re.S)
            if match: spec['interpretation'] = match.group(1).strip()
        op = root / '00_Operation_Record/操作步骤.txt'
        if op.is_file(): spec['operations'] = [('软件操作步骤', op.relative_to(root).as_posix())]
    if not spec_file.is_file() and (root/'workbench_runs').is_dir():
        # Common factual run adapter: no generated scientific interpretation.
        app_root=Path(__file__).resolve().parents[2]
        if str(app_root) not in sys.path:sys.path.insert(0,str(app_root))
        from czy_workbench.records import discover as discover_runs
        runs,issues=discover_runs(root/'workbench_runs');facts=[];links=[]
        for run in runs:
            facts.append(run['id']+' | '+run['kind']+' | '+run['status']+' | method: '+run.get('method_validation',{}).get('status','not_configured'))
            flow=run.get('scientific_workflow',{})
            if flow.get('events') or flow.get('errors'):facts.append('Reconstruction: '+flow.get('reconstruction','not_recorded')+' | diagnostics: '+flow.get('diagnostics','not_performed')+' | scientific review: '+flow.get('scientific_review','not_performed')+' | '+json.dumps(flow.get('review'),ensure_ascii=False))
            for observation in run.get('observations',[]):
                values=observation.get('energies_hartree',[])
                if values:facts.append('Final recorded FORCE_EVAL: '+str(values[-1])+' hartree; source '+observation.get('path',''))
            facts.extend('Check: '+v for v in run.get('output_validation',{}).get('errors',[]))
            relative=(Path(run['directory'])/'run.json').relative_to(root).as_posix()
            links.append([run['id']+' · method/input/quality evidence',relative])
        if facts:
            spec['interpretation']='Recorded execution facts (no automatic scientific certification):\n'+'\n'.join(facts)
            spec['resources'].append({'title':'计算方法、原始记录与质量检查','links':links})
        if issues:spec['notice']+='\nSome historical run records could not be read; original files retained.'
    validate_spec(root, spec)
    spec.setdefault('source_kind', 'saved_manifest' if spec_file.is_file() else 'directory_scan')
    return spec


def validate_spec(root, spec):
    if not isinstance(spec, dict) or not isinstance(spec.get('cards'), list): raise ValueError('报告索引缺少 cards 数组')
    if not spec['cards'] and not spec.get('resources') and not spec.get('interpretation'): raise ValueError('未找到图像、数值分析或运行证据。请先运行计算、导出结果图，或选择已有结果目录。')
    if len(spec['cards']) > 2000: raise ValueError('单份报告最多 2000 个结果卡片，请缩小结果目录')
    protection = spec.get('protection', {})
    if not isinstance(protection, dict) or not isinstance(protection.get('files', {}), dict):
        raise ValueError('附件保护设置必须是路径到勾选状态的映射')
    for name, protected in protection.get('files', {}).items():
        if not isinstance(protected, bool): raise ValueError('附件保护状态必须是布尔值')
        within(root, name)
    for card in spec['cards']:
        if not isinstance(card, dict): raise ValueError('卡片格式错误')
        p = within(root, card['path'])
        if p.suffix.lower() not in MEDIA: raise ValueError('仅使用 PNG/JPEG/GIF/MP4/WebM 作为预览')
        for key in ('category', 'title', 'caption'):
            if key in card and not isinstance(card[key], str): raise ValueError('卡片文字必须是字符串')
        for label, name in card.get('links', []): within(root, name)
        if card.get('poster'): within(root, card['poster'])
    for section in spec.get('resources', []):
        for label, name in section.get('links', []): within(root, name)
    for label, name in spec.get('operations', []): within(root, name)
    # Metadata is plain text. Escape it at render time, including edited captions.
    for key in ('title', 'subtitle', 'notice', 'interpretation', 'academic_notes'):
        if key in spec and not isinstance(spec[key], str): raise ValueError(key + ' 必须是文字')


def _b64(data): return base64.b64encode(data).decode('ascii')


class AttachmentStore:
    def __init__(self, root, password, progress=None, namespace='attachments',group='links'):
        from cryptography.hazmat.primitives.ciphers.aead import AESGCM
        self.AESGCM = AESGCM; self.root = root; self.password = password; self.entries = {}; self.sequence = 0; self.progress=progress;self.namespace=namespace;self.group=group

    def add(self, source, filename=None, display=None):
        source = Path(source); sha = digest(source); name = filename or source.name
        identity = (sha, name,display)
        if identity in self.entries: return self.entries[identity]['url']
        self.sequence += 1
        if self.progress:self.progress('加密附件 %d：%s'%(self.sequence,name))
        folder = self.root / self.namespace / ('a%05d' % self.sequence); folder.mkdir(parents=True)
        salt = secrets.token_bytes(16); prefix = secrets.token_bytes(8)
        key = hashlib.pbkdf2_hmac('sha256', self.password.encode('utf-8'), salt, ITERATIONS, dklen=32)
        size = source.stat().st_size
        meta = dict(version=1, filename=name, mime=mimetypes.guess_type(name)[0] or 'application/octet-stream',
                    size=size, sha256=sha, count=(size+CHUNK_SIZE-1)//CHUNK_SIZE,
                    iterations=ITERATIONS, salt=_b64(salt), prefix=_b64(prefix))
        meta['password_group']=self.group
        if display:meta['display']=display
        aad = json.dumps(meta, ensure_ascii=False, sort_keys=True, separators=(',', ':')).encode()
        cipher = self.AESGCM(key)
        token = cipher.encrypt(prefix + (0).to_bytes(4, 'big'), b'CZY attachment', aad+b'|0')
        meta.update(aad=_b64(aad), token=_b64(token))
        with source.open('rb') as f:
            for i, block in enumerate(iter(lambda:f.read(CHUNK_SIZE), b''), 1):
                encrypted = cipher.encrypt(prefix+i.to_bytes(4, 'big'), block, aad+b'|'+str(i).encode())
                (folder / ('chunk-%06d.js' % i)).write_text('CZYChunk('+str(i)+','+json.dumps(_b64(encrypted))+');', encoding='ascii')
        # Detect a source changing during export; never label such an attachment verified.
        if digest(source) != sha: raise ValueError('导出期间源文件发生变化：'+str(source))
        template = (ASSETS / 'unlock.html').read_text(encoding='utf-8')
        safe_json = json.dumps(meta, ensure_ascii=False).replace('<', '\\u003c').replace('>', '\\u003e').replace('&', '\\u0026')
        (folder/'open.html').write_text(template.replace('/*METADATA*/{}', safe_json), encoding='utf-8')
        entry = dict(url=folder.relative_to(self.root).as_posix()+'/open.html', filename=name, sha256=sha, size=size,password_group=self.group)
        self.entries[identity] = entry
        return entry['url']


def _preview(source, destination):
    """Images become public display derivatives; videos remain playable previews."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    if source.suffix.lower() in ('.png', '.jpg', '.jpeg'):
        from PIL import Image, ImageOps
        with Image.open(source) as image:
            image = ImageOps.exif_transpose(image); image.thumbnail((1400,1400))
            image.convert('RGB').save(destination, 'JPEG', quality=88)
    else: shutil.copyfile(source, destination)


def _text(text): return '<p>'+html.escape(text).replace('\n\n','</p><p>').replace('\n','<br>')+'</p>'


class SelectiveStores:
    def __init__(self,out,passwords,progress,private,enabled=True):
        self.out=out;self.private=private;self.public_entries={};self.enabled=enabled
        self.links=AttachmentStore(out,passwords['links'],progress) if 'links' in passwords else None
        self.media=AttachmentStore(out,passwords['media'],progress,'protected_media','media') if 'media' in passwords else None
        self.analysis=AttachmentStore(out,passwords['analysis'],progress,'protected_analysis','analysis') if 'analysis' in passwords else None

    def public(self,source,filename=None):
        source=Path(source);sha=digest(source);name=Path(filename or source.name).name
        rel='files/'+sha+'/'+name;target=self.out/rel
        if not target.exists():
            target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(source,target)
            if digest(target)!=sha or digest(source)!=sha:raise ValueError('公开附件复制校验失败：'+name)
        self.public_entries[rel]=dict(url=rel,filename=name,sha256=sha,size=target.stat().st_size,password_group='public')
        return rel

    def link(self,label,source,protected=False,group='links'):
        store=self.analysis if group=='analysis' else self.links
        protected=self.enabled and protected
        if protected and store is None:raise ValueError('缺少启用的密码组：'+group)
        url=store.add(source) if protected else self.public(source)
        css='protected' if protected else 'public'
        return '<a class="'+css+'" data-password-group="'+(group if protected else 'public')+'" target="_blank" rel="noopener" href="'+quote(url,safe='/')+'">'+html.escape(label)+(' 🔒' if protected else '')+'</a>'

    def text(self,text,name):
        if not text:return ''
        if self.analysis is None:return _text(text)
        source=self.private/name;source.write_text(text,encoding='utf-8')
        return self.frame(self.analysis.add(source,display='text'),'analysis')

    @staticmethod
    def frame(url,group):
        return '<iframe class="locked-content locked-'+group+'" data-password-group="'+group+'" title="'+('分析文字' if group=='analysis' else '受保护图像或视频')+'" loading="lazy" src="'+quote(url,safe='/')+'"></iframe>'

    def entries(self):
        return [*self.public_entries.values(),*(entry for store in (self.links,self.media,self.analysis) if store is not None for entry in store.entries.values())]


def _render_selective(root,spec,out,edition,stores,previews,private):
    demo=edition=='presentation';e=html.escape
    cards=[c for c in spec['cards'] if not(demo and(c.get('category')=='操作回放' or '软件窗口操作回放' in c.get('title','')))]
    files={entry['path']:entry['protected'] for entry in attachment_choices(spec,[edition])}
    title=spec.get('title',root.name)
    parts=['<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><meta name="referrer" content="no-referrer"><title>',e(title),
           ' · '+('演示版' if demo else '学术版')+'</title><link rel="stylesheet" href="report.css"></head><body><main><header><h1>'+e(title)+'</h1><p>'+e(spec.get('subtitle',''))+'</p><p class="edition">'+('演示版' if demo else '学术版')+'</p>']
    if demo:parts.append('<a href="#interpretation">关键提示</a>')
    else:
        guide=private/'学术说明.txt';guide.write_text(title+'\n\n'+spec.get('interpretation','')+'\n\n'+spec.get('academic_notes',''),encoding='utf-8')
        parts.append(stores.link('先读完整说明',guide,stores.analysis is not None,'analysis'))
        for label,name in spec.get('operations',[]):parts.append(' · '+stores.link(label,within(root,name),files[name]))
        listing=private/'文件清单.csv'
        with listing.open('w',encoding='utf-8-sig',newline='') as stream:
            writer=csv.writer(stream);writer.writerow(['类别','结果','相对路径'])
            for card in cards:
                for label,name in [('预览',card['path']),*card.get('links',[])]:writer.writerow([card.get('category','结果'),card.get('title','')+' / '+label,name])
        parts.append(' · '+stores.link('文件清单',listing))
    parts.append('</header>')
    if stores.analysis is not None or stores.media is not None:
        parts.append('<section class="unlock-groups">')
        for group,label,store in [('analysis','分析文字',stores.analysis),('media','图像 / 视频',stores.media)]:
            if store is not None:parts.append('<form data-unlock-group="'+group+'"><label>'+label+'密码 <input type="password" autocomplete="off" required></label><button>解锁本页'+label+'</button></form>')
        parts.append('<button id="lock-groups" type="button">重新锁定本页</button><p id="group-status" role="status"></p></section>')
    if spec.get('notice'):parts.append('<aside class="notice">'+stores.text(spec['notice'],'计算摘要.txt')+'</aside>')
    parts.append('<nav class="tools"><input id="search" placeholder="搜索结果…" aria-label="搜索结果"><button class="active" data-cat="全部">全部</button>')
    for cat in dict.fromkeys(c.get('category','结果') for c in cards):parts.append('<button data-cat="'+e(cat,quote=True)+'">'+e(cat)+'</button>')
    parts.append('</nav><div class="grid">')
    for index,card in enumerate(cards,1):
        rel=card['path'];name=card.get('title',Path(rel).stem);cat=card.get('category','结果');media_protected=stores.enabled and security_flags(card)[0];links_protected=stores.enabled and files[rel]
        if media_protected:visual=stores.frame(previews[rel],'media')
        elif Path(rel).suffix.lower() in ('.mp4','.webm'):
            poster=' poster="'+quote(previews[card['poster']],safe='/')+'"' if card.get('poster') else ''
            visual='<video class="media" controls preload="metadata"'+poster+' src="'+quote(previews[rel],safe='/')+'"></video>'
        else:visual='<img class="media" loading="lazy" src="'+quote(previews[rel],safe='/')+'" alt="'+e(name,quote=True)+'">'
        parts.append('<article class="card" data-cat="'+e(cat,quote=True)+'" data-name="'+e(name.lower(),quote=True)+'" data-media-protected="'+str(media_protected).lower()+'" data-links-protected="'+str(links_protected).lower()+'">'+visual+'<div class="copy"><span class="tag">'+e(cat)+'</span><h2>'+e(name)+'</h2>')
        parts.append(stores.text(card.get('caption',''),'图注-%04d.txt'%index))
        parts.append('<div class="links">')
        for label,path in [('原文件',rel),*card.get('links',[])]:parts.append(stores.link(label,within(root,path),files[path]))
        parts.append('</div></div></article>')
    parts.append('</div><section class="raw" id="interpretation"><h2>'+('关键提示' if demo else '图和数值怎么解释')+'</h2>'+stores.text(spec.get('interpretation',''),'结果解释.txt')+'</section>')
    if spec.get('resources') or(not demo and spec.get('academic_notes')):
        parts.append('<section class="raw"><h2>重新打开与原始数据</h2>')
        if not demo:parts.append(stores.text(spec.get('academic_notes',''),'学术操作说明.txt'))
        for group in spec.get('resources',[]):
            links=[]
            for label,name in group.get('links',[]):
                links.append(stores.link(label,within(root,name),files[name]))
            parts.append('<p>'+e(group.get('title','数据'))+'： '+' · '.join(links)+'</p>')
        parts.append('</section>')
    if not demo:
        check=private/'完整性检查.json';write_json(check,dict(attachments=stores.entries(),algorithm='SHA256'))
        parts.append('<section class="raw">'+stores.link('完整性检查 · SHA256 清单',check)+'</section>')
    parts.append('<footer>'+('公开内容可直接读取；仅勾选的内容需要对应密码。' if any((stores.links,stores.media,stores.analysis)) else '本报告未设置密码，文字、图像、视频和附件可直接读取。')+'</footer></main><div id="lightbox"><button>关闭 / Esc</button><img alt="放大图"></div><script src="report.js"></script></body></html>')
    (out/'index.html').write_text(''.join(parts),encoding='utf-8')
    return dict(edition=edition,cards=len(cards),path=out.name+'/index.html')


def _render(root, spec, out, edition, store, previews, private):
    demo = edition == 'presentation'
    cards = [c for c in spec['cards'] if not (demo and (c.get('category') == '操作回放' or '软件窗口操作回放' in c.get('title','')))]
    e = html.escape
    def link(label, source, filename=None):
        url = store.add(source, filename)
        # Every attachment opens its own authenticated decrypt page; no raw download href.
        return '<a class="protected" target="_blank" rel="noopener" href="'+quote(url,safe='/')+'">'+e(label)+' 🔒</a>'
    title = spec.get('title', root.name)
    parts = ['<!doctype html><html lang="zh-CN"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">',
             '<meta name="referrer" content="no-referrer"><title>'+e(title)+' · '+('演示版' if demo else '学术版')+'</title>',
             '<link rel="stylesheet" href="report.css"></head><body><main><header><h1>'+e(title)+'</h1>',
             '<p>'+e(spec.get('subtitle',''))+'</p><p class="edition">'+('演示版' if demo else '学术版')+'</p>']
    if demo: parts.append('<a href="#interpretation">关键提示</a>')
    else:
        guide = private/'学术说明.txt'
        guide.write_text(title+'\n\n'+spec.get('subtitle','')+'\n\n图和数值怎么解释\n'+spec.get('interpretation','')+'\n\n'+spec.get('academic_notes',''),encoding='utf-8')
        parts.append(link('先读完整说明', guide))
        for label,name in spec.get('operations',[]): parts.append(' · '+link(label, within(root,name)))
        listing = private/'文件清单.csv'
        with listing.open('w',encoding='utf-8-sig',newline='') as f:
            writer=csv.writer(f);writer.writerow(['类别','结果','相对路径'])
            for c in spec['cards']:
                for label,name in [('预览',c['path']),*c.get('links',[])]: writer.writerow([c.get('category','结果'),c.get('title','')+' / '+label,name])
        parts.append(' · '+link('文件清单', listing))
    parts.append('</header>')
    if spec.get('notice'): parts.append('<aside class="notice">'+_text(spec['notice'])+'</aside>')
    parts.append('<nav class="tools"><input id="search" placeholder="搜索结果…" aria-label="搜索结果"><button class="active" data-cat="全部">全部</button>')
    for cat in dict.fromkeys(c.get('category','结果') for c in cards):parts.append('<button data-cat="'+e(cat,quote=True)+'">'+e(cat)+'</button>')
    parts.append('</nav><div class="grid">')
    for c in cards:
        rel=c['path'];media=previews[rel];name=c.get('title',Path(rel).stem);cat=c.get('category','结果')
        url=quote(media,safe='/')
        if Path(rel).suffix.lower() in ('.mp4','.webm'):
            poster=' poster="'+quote(previews[c['poster']],safe='/')+'"' if c.get('poster') else ''
            visual='<video class="media" controls preload="metadata"'+poster+' src="'+url+'"></video>'
        else: visual='<img class="media" loading="lazy" src="'+url+'" alt="'+e(name,quote=True)+'">'
        parts.append('<article class="card" data-cat="'+e(cat,quote=True)+'" data-name="'+e(name.lower(),quote=True)+'">'+visual+'<div class="copy"><span class="tag">'+e(cat)+'</span><h2>'+e(name)+'</h2>'+_text(c.get('caption',''))+'<div class="links">')
        for label,path in [('原文件',rel),*c.get('links',[])]: parts.append(link(label,within(root,path)))
        parts.append('</div></div></article>')
    parts.append('</div><section class="raw" id="interpretation"><h2>'+('关键提示' if demo else '图和数值怎么解释')+'</h2>'+_text(spec.get('interpretation','图中单位及统计范围以对应计算记录为准。'))+'</section>')
    if spec.get('resources') or (not demo and spec.get('academic_notes')):
        parts.append('<section class="raw"><h2>重新打开与原始数据</h2>')
        if not demo: parts.append(_text(spec.get('academic_notes','')))
        for group in spec.get('resources',[]):
            parts.append('<p>'+e(group.get('title','数据'))+'： '+' · '.join(link(label,within(root,name)) for label,name in group.get('links',[]))+'</p>')
        parts.append('</section>')
    if not demo:
        checks=private/'完整性检查.json'
        write_json(checks,dict(scope='Included result attachments; source files are read only',
                             attachments=list(store.entries.values()),algorithm='SHA256'))
        parts.append('<section class="raw">'+link('完整性检查 · SHA256 清单',checks)+'</section>')
    parts.append('<footer>'+dt.datetime.now().astimezone().strftime('%Y-%m-%d %H:%M %Z')+' · CZY Aided Drug Design · '+('演示版' if demo else '学术版')+'<br>页面预览可直接观看；附件链接需输入密码。</footer></main><div id="lightbox"><button>关闭 / Esc</button><img alt="放大图"></div><script src="report.js"></script></body></html>')
    (out/'index.html').write_text(''.join(parts),encoding='utf-8')
    return dict(edition=edition, cards=len(cards), path=out.name+'/index.html')


def generate(root, destination, spec, password=None, progress=None, *, editions=None, encrypt=None):
    root=Path(root).resolve(strict=True);destination=Path(destination).expanduser().absolute()
    validate_spec(root,spec)
    editions_to_write,encrypt=export_settings(spec,password,editions,encrypt)
    selective=not encrypt or isinstance(password,dict) or password is None
    if encrypt and spec.get('protection',{}).get('mode')=='selective_v2' and not selective:raise ValueError('此模板使用分组密码，请从新版报告窗口生成')
    if selective:
        groups=required_password_groups(root,spec,editions_to_write,encrypt)
        passwords=validate_passwords(password,groups)
    elif not isinstance(password,str) or len(password)<10:raise ValueError('密码至少 10 个字符；可用自动生成按钮')
    if destination.exists(): raise ValueError('输出目录已存在，请选择新目录，避免覆盖已有报告')
    if root.is_relative_to(destination.resolve()): raise ValueError('输出目录不能包含源结果目录')
    destination.parent.mkdir(parents=True,exist_ok=True)
    staging=Path(tempfile.mkdtemp(prefix='.'+destination.name+'-building-',dir=destination.parent))
    private=Path(tempfile.mkdtemp(prefix='czy-report-owner-'))
    try:
        source_hashes={};editions=[];attachments=[]
        for name in editions_to_write:
            if progress:progress('生成'+('学术版' if name=='academic' else '演示版')+('，按勾选项处理密码保护' if encrypt else '，不设置密码'))
            edition_dir=staging/name;edition_dir.mkdir();previews={}
            store=SelectiveStores(edition_dir,passwords,progress,private,enabled=encrypt) if selective else AttachmentStore(edition_dir,password,progress)
            selected=[c for c in spec['cards'] if not (name=='presentation' and (c.get('category')=='操作回放' or '软件窗口操作回放' in c.get('title','')))]
            paths=list(dict.fromkeys(p for c in selected for p in [c['path'],*([c['poster']] if c.get('poster') and (not selective or not encrypt or not security_flags(c)[0]) else [])]))
            protected_paths={c['path'] for c in selected if selective and encrypt and security_flags(c)[0]}
            for i,rel in enumerate(paths):
                source=within(root,rel);sha=digest(source);source_hashes[rel]=sha
                ext='.jpg' if source.suffix.lower() in ('.png','.jpg','.jpeg') else source.suffix.lower()
                if rel in protected_paths:
                    encrypted_source=source
                    if ext=='.jpg':
                        encrypted_source=private/('preview-'+sha+ext)
                        if not encrypted_source.exists():_preview(source,encrypted_source)
                    previews[rel]=store.media.add(encrypted_source,filename=Path(rel).stem+ext,display='video' if ext in ('.mp4','.webm') else 'image')
                else:
                    target='previews/'+sha+ext
                    if not (edition_dir/target).exists():_preview(source,edition_dir/target)
                    previews[rel]=target
                if progress:progress('预览 %d/%d'%(i+1,len(paths)))
            for asset in ('report.css','report.js'):shutil.copyfile(ASSETS/asset,edition_dir/asset)
            editions.append((_render_selective if selective else _render)(root,spec,edition_dir,name,store,previews,private))
            attachments.extend(dict(x,edition=name) for x in (store.entries() if selective else store.entries.values()))
        for rel,sha in source_hashes.items():
            if digest(within(root,rel))!=sha:raise ValueError('源预览导出时发生变化：'+rel)
        # Owner metadata stays OUTSIDE the shareable report bundle, below.
        owner=dict(schema_version=1,source_root=str(root),spec=spec,source_previews_sha256=source_hashes,
                   created_utc=dt.datetime.now(dt.timezone.utc).isoformat(),editions=editions,
                   encryption=dict(algorithm='AES-256-GCM',kdf='PBKDF2-HMAC-SHA256',iterations=ITERATIONS,chunk_bytes=CHUNK_SIZE) if encrypt and (not selective or passwords) else None,
                   attachments=attachments,preview_policy='Only selected content requires passwords' if encrypt else 'All selected content is public; no password',password_stored=False,
                   protection_mode=('selective_v2' if selective else 'legacy_attachments') if encrypt else 'none',
                   export_options=dict(editions=editions_to_write,encrypt=encrypt))
        edition_links=['<a href="'+name+'/index.html">'+('学术版' if name=='academic' else '演示版')+'</a>' for name in editions_to_write]
        (staging/'index.html').write_text('<!doctype html><meta charset="utf-8"><title>CZY 计算报告</title><h1>'+html.escape(spec.get('title','计算报告'))+'</h1><p>'+' · '.join(edition_links)+'</p>',encoding='utf-8')
        # Each edition directory is independently portable; demonstration sharing
        # does not include academic operations, replay or the owner metadata.
        staging.rename(destination)
        receipt=destination.with_name(destination.name+'_owner.json')
        write_json(receipt,owner);receipt.chmod(0o600)
        return dict(status='complete',directory=str(destination),owner_receipt=str(receipt),editions=editions,attachments=len(attachments),encrypted=owner['encryption'] is not None)
    except BaseException:
        shutil.rmtree(staging,ignore_errors=True)
        raise
    finally:shutil.rmtree(private,ignore_errors=True)


def main():
    # No password in argv, process listing, project config, receipt or HTML.
    request=json.loads(sys.stdin.readline())
    try:
        if request.get('action')=='discover':result=discover(request['root'])
        else:result=generate(request['root'],request['destination'],request['spec'],request.get('password'),lambda s:print(json.dumps({'progress':s},ensure_ascii=False),flush=True),editions=request.get('editions'),encrypt=request.get('encrypt'))
        print(json.dumps({'result':result},ensure_ascii=False),flush=True)
    except Exception as exc:
        print(json.dumps({'error':str(exc)},ensure_ascii=False),flush=True);return 1
    return 0


if __name__=='__main__':sys.exit(main())
