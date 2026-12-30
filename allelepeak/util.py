"""Reproducible file handling and pipeline checkpoints."""
import hashlib, json, os, tempfile, time
from pathlib import Path

def log(message):
    print(time.strftime('[%Y-%m-%d %H:%M:%S] ')+str(message), flush=True)

def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for block in iter(lambda:f.read(8*1024*1024),b''): h.update(block)
    return h.hexdigest()

def identity(path, full=False):
    p=Path(path).resolve(); s=p.stat()
    out={'path':str(p),'size':s.st_size,'mtime_ns':s.st_mtime_ns}
    if full: out['sha256']=digest(p)
    return out

def fingerprint(obj):
    return hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest()

def save_json(path, obj):
    p=Path(path); p.parent.mkdir(parents=True,exist_ok=True)
    fd,tmp=tempfile.mkstemp(prefix=p.name+'.',suffix='.tmp',dir=str(p.parent))
    try:
        with os.fdopen(fd,'w',encoding='utf-8') as f:
            json.dump(obj,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')
        os.replace(tmp,p)
    finally:
        if os.path.exists(tmp): os.unlink(tmp)

def load_json(path):
    with open(path,encoding='utf-8') as f:return json.load(f)

def checkpoint(path, spec, outputs, action, force=False):
    p=Path(path); key=fingerprint(spec)
    if not force and p.exists():
        prev=load_json(p)
        if prev.get('fingerprint')==key and all(Path(o).is_file() for o in outputs):
            if all(identity(o)==prev.get('outputs',{}).get(str(o)) for o in outputs):
                log('Reusing checkpoint: '+p.stem); return False
    action()
    missing=[str(o) for o in outputs if not Path(o).is_file()]
    if missing:raise RuntimeError('Missing outputs: '+', '.join(missing))
    save_json(p,{'fingerprint':key,'spec':spec,'outputs':{str(o):identity(o) for o in outputs}})
    return True
