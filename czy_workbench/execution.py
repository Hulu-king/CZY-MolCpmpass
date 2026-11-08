"""Versioned, shell-free execution contracts and a conservative legacy compiler."""
from dataclasses import asdict, dataclass, field
import os
from pathlib import Path
import re
import shlex
import signal
import subprocess

@dataclass
class ExecutionSpec:
    program: str
    arguments: list
    stdin: str = ''
    schema_version: int = 2
    legacy_shell: bool = False
    environment: dict = field(default_factory=dict)
    cwd: str = ''
    timeout_seconds: float = 0
    expected_outputs: list = field(default_factory=list)

    def validate(self):
        if not self.program or '\0' in self.program:raise ValueError('Empty or invalid program')
        if not isinstance(self.arguments,list) or any(not isinstance(v,str) or '\0' in v for v in self.arguments):raise ValueError('Arguments must be text without NUL')
        if self.legacy_shell:raise ValueError('Shell execution is no longer supported')
        import math
        if not math.isfinite(self.timeout_seconds) or self.timeout_seconds<0:raise ValueError('Invalid timeout')
        if any(not re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*',k) or not isinstance(v,str) or '\0' in v for k,v in self.environment.items()):raise ValueError('Invalid environment')
        from .outputs import contracts
        contracts(self.expected_outputs)
        return self


def _tokens(text):
    lex=shlex.shlex(text,posix=True,punctuation_chars=';&|<>');lex.whitespace_split=True;lex.commenters=''
    return list(lex)


def _printf(tokens):
    # Only the concrete printf forms emitted by the old command builders.
    if len(tokens)<2 or tokens[0]!='printf':raise ValueError('Only literal printf input pipes can be migrated')
    mode=tokens[1]
    if mode=='%b' and len(tokens)==3:
        text=tokens[2]
    elif mode in ('%s\\n','%s\n') and len(tokens)>=3:
        return ''.join(v+'\n' for v in tokens[2:])
    elif len(tokens)==2:text=mode
    else:raise ValueError('Unsupported printf form; use explicit stdin')
    # Reproduce only unambiguous backslash forms used by the builders.
    escapes={'n':'\n','t':'\t','r':'\r','\\':'\\'}
    def replace(m):
        if m[1] not in escapes:raise ValueError('Unsupported printf escape')
        return escapes[m[1]]
    return re.sub(r'\\(.)',replace,text)


def compile_legacy(command, environment=None):
    """Compile known generated syntax to argv/stdin/env; never invoke a shell.

    Arbitrary redirection, pipelines, substitutions and shell programs are not
    interpreted. Exported scripts remain readable artifacts, not execution APIs.
    """
    if isinstance(command,ExecutionSpec):return [command.validate()]
    if isinstance(command,dict):return [ExecutionSpec(**command).validate()]
    if not isinstance(command,str) or not command.strip():raise ValueError('Empty command')
    # Historical helper files were temporary. Execute the identical Python body
    # directly, without creating/removing a project file or evaluating a shell.
    pattern=r"(^|&&[ \t]*)cat > (.+?) <<'PYEOF'\n(.*?)PYEOF\n([^\n]+)\nstatus=\$\?\nrm -f (.+?)\nexit \$status"
    def helper(match):
        quoted_path=match[2];invocation=match[4]
        if shlex.split(quoted_path)!=shlex.split(match[5]) or not invocation.endswith(' '+quoted_path):raise ValueError('Mismatched legacy helper paths')
        prefix=invocation[:-len(quoted_path)-1]
        return match[1]+prefix+' -c '+shlex.quote(match[3])
    command=re.sub(pattern,helper,command,flags=re.S)
    tokens=_tokens(command);chunks=[];current=[]
    for token in tokens:
        if token=='&&':
            if not current:raise ValueError('Empty command group')
            chunks.append(current);current=[]
        else:current.append(token)
    if not current:raise ValueError('Empty final command')
    chunks.append(current);env=dict(environment or {});steps=[]
    for chunk in chunks:
        if chunk[0]=='export':
            if len(chunk)!=2 or '=' not in chunk[1]:raise ValueError('Unsupported export')
            key,value=chunk[1].split('=',1)
            if key!='PATH' or not value.endswith(':$PATH'):raise ValueError('Only generated PATH prefix export is supported')
            prefix=value[:-6].replace('${HOME}',str(Path.home())).replace('$HOME',str(Path.home()))
            if '$' in prefix or '`' in prefix:raise ValueError('Unsupported PATH variable or substitution')
            env[key]=prefix+':'+env.get('PATH',os.environ.get('PATH',''));continue
        local=dict(env)
        while chunk and re.match(r'^[A-Za-z_][A-Za-z_0-9]*=',chunk[0]):
            key,value=chunk.pop(0).split('=',1);local[key]=value
        stdin=''
        if '|' in chunk:
            if chunk.count('|')!=1:raise ValueError('Multiple pipes require an explicit execution plan')
            split=chunk.index('|');stdin=_printf(chunk[:split]);chunk=chunk[split+1:]
        if not chunk or any(t in (';','&','||','|','<','>','>>','<<',';&','|&') for t in chunk):raise ValueError('Unsupported shell operator; use explicit argv/stdin')
        # Quoted Python -c arguments may contain ordinary source characters.
        if any(('$(' in t or '`' in t) for t in chunk[:1]):raise ValueError('Command substitutions are unsupported')
        steps.append(ExecutionSpec(chunk[0],chunk[1:],stdin=stdin,environment=local).validate())
    if not steps:raise ValueError('No executable steps')
    return steps


def adapt_legacy(command):
    steps=compile_legacy(command)
    if len(steps)!=1:raise ValueError('Compound command requires compile_legacy execution plan')
    return steps[0]


def _group_exit_handles(group):
    """Pin Linux group members before signalling, without a PID-reuse race."""
    handles=[]
    if not hasattr(os,'pidfd_open'):return handles
    try:
        for path in Path('/proc').glob('[0-9]*/stat'):
            handle=None
            try:
                text=path.read_text();tail=text[text.rindex(')')+2:].split()
                if int(tail[2])!=group:continue
                handle=os.pidfd_open(int(path.parent.name))
                current=path.read_text();now=current[current.rindex(')')+2:].split()
                if now[19]==tail[19] and int(now[2])==group:
                    handles.append(handle);handle=None
            except (OSError,ValueError,IndexError):pass  # Already exited/unavailable.
            finally:
                if handle is not None:os.close(handle)
        return handles
    except BaseException:
        for handle in handles:os.close(handle)
        raise


def _await_group_exit(handles):
    """SIGKILL delivery is asynchronous; wait for kernel exit notifications."""
    import select,time
    pending=set(handles);poller=select.poll()
    for handle in pending:poller.register(handle,select.POLLIN)
    deadline=time.monotonic()+2.
    while pending:
        remaining=deadline-time.monotonic()
        if remaining<=0:raise RuntimeError('Timed-out process group has not finished exiting')
        for handle,event in poller.poll(max(1,int(remaining*1000))):
            if event & (select.POLLIN|select.POLLHUP):
                poller.unregister(handle);pending.remove(handle)
            elif event & (select.POLLERR|select.POLLNVAL):
                raise RuntimeError('Process exit notification is unavailable')


def run_capture(spec, cwd=None, timeout=None):
    """Synchronous service adapter with process-group cleanup on timeout/errors."""
    spec.validate();env=dict(os.environ);env.update(spec.environment)
    proc=subprocess.Popen([spec.program,*spec.arguments],cwd=spec.cwd or cwd,
        env=env,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,
        text=True,start_new_session=True)
    try:
        out,err=proc.communicate(spec.stdin,timeout=timeout or spec.timeout_seconds or None)
    except BaseException:
        handles=[]
        try:
            try:handles=_group_exit_handles(proc.pid)
            finally:
                try:os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                proc.communicate()
            _await_group_exit(handles)
        finally:
            for handle in handles:os.close(handle)
        raise
    return subprocess.CompletedProcess([spec.program,*spec.arguments],proc.returncode,out,err)


class ProjectLock:
    """One desktop calculation per user, plus a project lock across entry points.

    Kernel locks are released on crashes. Children do not inherit descriptors.
    An instance may reserve its own project twice; different owners cannot.
    This does not reserve resources on a remote scheduler.
    """
    def __init__(self):self.stream=None;self.directory=None;self.resource_stream=None
    def acquire(self,directory):
        import fcntl
        path=Path(directory).resolve()
        if self.stream is not None:
            if self.directory==path:return True
            raise ValueError('A different project already holds this runner')
        resource_root=Path(os.environ.get('CZY_MOLCPMPASS_LOCK_ROOT',str(Path.home()/'.local/state/czy-molcpmpass/resources')))
        resource_root.mkdir(parents=True,exist_ok=True)
        resource=(resource_root/'desktop.lock').open('a+')
        try:fcntl.flock(resource,fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:resource.close();return False
        try:
            path.mkdir(parents=True,exist_ok=True);stream=(path/'.molcpmpass.execution.lock').open('a+')
            try:fcntl.flock(stream,fcntl.LOCK_EX|fcntl.LOCK_NB)
            except BlockingIOError:stream.close();resource.close();return False
            self.stream,self.directory,self.resource_stream=stream,path,resource
            import json
            from datetime import datetime,timezone
            resource.seek(0);resource.truncate();json.dump({'pid':os.getpid(),'project':str(path),'acquired_utc':datetime.now(timezone.utc).isoformat()},resource);resource.flush()
            return True
        except BaseException:resource.close();raise
    def release(self):
        if self.stream is not None:
            import fcntl
            fcntl.flock(self.stream,fcntl.LOCK_UN);self.stream.close();self.stream=None;self.directory=None
        if self.resource_stream is not None:
            self.resource_stream.close();self.resource_stream=None
    def __enter__(self):return self
    def __exit__(self,*_):self.release()


def run_capture_checked(spec,cwd,project=None,timeout=None):
    """Synchronous desktop entry; nested backend probes use run_capture instead."""
    lease=ProjectLock()
    try:
        if not lease.acquire(project or cwd):raise ValueError('已有本地计算运行中')
        from .outputs import begin,finish
        observation=begin(asdict(spec),cwd)
        result=run_capture(spec,cwd,timeout)
        check=finish(observation) if result.returncode==0 else {'status':'not_checked','errors':[]}
        from .core import atomic_json
        import uuid
        atomic_json(Path(cwd)/('.step_check_'+uuid.uuid4().hex+'.json'),dict(returncode=result.returncode,output_validation=check,spec=asdict(spec)))
        if check['status']=='failed':raise ValueError('; '.join(check['errors']))
        return result
    finally:lease.release()
