#!/usr/bin/env python3
"""Build the optional C++17/OpenMP kernel. No network or privileged install."""
import argparse, json, os, platform, shutil, subprocess, sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent

def main():
    p=argparse.ArgumentParser();p.add_argument('--compiler',default=os.environ.get('CXX',''))
    p.add_argument('--no-openmp',action='store_true');a=p.parse_args()
    candidates=[a.compiler,shutil.which('g++'),shutil.which('clang++')]
    if os.name=='nt':
        candidates += [r'C:/rtools45/x86_64-w64-mingw32.static.posix/bin/g++.exe',r'C:/rtools44/x86_64-w64-mingw32.static.posix/bin/g++.exe']
    cxx=next((str(x) for x in candidates if x and (Path(x).is_file() or shutil.which(x))),None)
    if not cxx:raise SystemExit('C++ compiler not found. Install GCC or Clang, or use --backend numpy.')
    target=ROOT/'native';target.mkdir(exist_ok=True)
    suffix='.dll' if os.name=='nt' else ('.dylib' if sys.platform=='darwin' else '.so')
    out=target/('allelepeak_core'+suffix)
    cmd=[cxx,'-O3','-std=c++17','-shared',str(ROOT/'cpp/em_kernel.cpp'),'-o',str(out)]
    if os.name!='nt':cmd+=['-fPIC']
    else:cmd+=['-static','-static-libgcc','-static-libstdc++']
    if not a.no_openmp:cmd+=['-fopenmp']
    print('Building:',subprocess.list2cmdline(cmd),flush=True)
    env=os.environ.copy(); env['PATH']=str(Path(cxx).parent)+os.pathsep+env.get('PATH','')
    subprocess.run(cmd,check=True,env=env)
    (target/'build.json').write_text(json.dumps({'command':cmd,'platform':platform.platform(),'compiler':subprocess.check_output([cxx,'--version'],text=True).splitlines()[0]},indent=2)+'\n',encoding='utf-8')
    print('Built:',out)
if __name__=='__main__':main()
