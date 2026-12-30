"""Versioned, fingerprinted EC caches with memory-mapped arrays."""
import os, tempfile, shutil
from pathlib import Path
import numpy as np
from .util import identity,digest,fingerprint,save_json,load_json
from .solver import ECData
SCHEMA=2
ARRAYS=('ptr','idx','weight','count','single','eff','nbu','candidate','primary')
def recipe(bam,features,settings,genome=None,full_hash=False):
    obj={'schema':SCHEMA,'bam':identity(bam,full_hash),'features':identity(features,True),'settings':settings}
    if genome:obj['genome']=identity(genome,full_hash)
    obj['collector_sha256']=digest(Path(__file__).with_name('collect.py'))
    obj['parsers']={p.name:digest(p) for p in (Path(__file__).resolve().parents[1]/'lib').glob('*.py')}
    return obj

def load(directory,key):
    p=Path(directory)/key
    if not (p/'manifest.json').is_file():return None
    m=load_json(p/'manifest.json')
    if m.get('key')!=key or m.get('schema')!=SCHEMA:return None
    try:
        arrays={n:np.load(p/(n+'.npy'),mmap_mode='r',allow_pickle=False) for n in ARRAYS}
        for n,a in arrays.items():
            if list(a.shape)!=m['arrays'][n]['shape'] or str(a.dtype)!=m['arrays'][n]['dtype']:raise ValueError('Cache array metadata mismatch.')
            if (p/(n+'.npy')).stat().st_size!=m['arrays'][n]['bytes']:raise ValueError('Cache array size mismatch.')
        data=ECData(*(arrays[n] for n in ARRAYS[:6]))
        return data,{n:arrays[n] for n in ARRAYS[6:]},m['accounting']
    except (OSError,ValueError,KeyError):return None

def store(directory,key,data,evidence,accounting,spec):
    base=Path(directory);base.mkdir(parents=True,exist_ok=True);target=base/key
    if target.exists():
        import uuid
        if target.resolve().parent!=base.resolve():raise ValueError('Cache path escaped its root.')
        os.rename(target,base/(key+'.invalid.'+uuid.uuid4().hex[:12]))
    tmp=Path(tempfile.mkdtemp(prefix='building_',dir=base))
    try:
        meta={}
        for n in ARRAYS:
            a=getattr(data,n) if n in ARRAYS[:6] else evidence[n]
            np.save(tmp/(n+'.npy'),a,allow_pickle=False)
            meta[n]={'shape':list(a.shape),'dtype':str(a.dtype),'bytes':(tmp/(n+'.npy')).stat().st_size}
        save_json(tmp/'manifest.json',{'schema':SCHEMA,'key':key,'recipe':spec,'arrays':meta,'accounting':accounting})
        try:
            os.rename(tmp,target)
        except (FileExistsError,PermissionError,OSError):
            if not (target/'manifest.json').is_file():raise
    finally:
        if tmp.exists():shutil.rmtree(tmp)
