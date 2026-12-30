#!/usr/bin/env python3
"""Numerical and workflow regression suite; optional end-to-end and benchmark."""
import argparse,os,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
def main():
    p=argparse.ArgumentParser();p.add_argument('--end-to-end',action='store_true');p.add_argument('--benchmark',action='store_true');a=p.parse_args()
    env=os.environ.copy();env.update(PYTHONUTF8='1',PYTHONIOENCODING='utf-8',PYTHONDONTWRITEBYTECODE='1',OPENBLAS_NUM_THREADS='1')
    for script in ['test_core.py','test_workflow.py','test_v12.py']:
        subprocess.run([sys.executable,'-B',str(ROOT/'tests'/script)],env=env,check=True)
    stamp=time.strftime('%Y%m%d_%H%M%S')
    if a.end_to_end:
        for backend in ['numpy','cpp']:
            subprocess.run([sys.executable,'-B',str(ROOT/'tests/end_to_end.py'),'--backend',backend,'--workdir',str(ROOT/'_validation'/('all_'+stamp+'_'+backend))],env=env,check=True)
    if a.benchmark:subprocess.run([sys.executable,'-B',str(ROOT/'tests/benchmark.py'),'--output',str(ROOT/'_validation'/('benchmark_'+stamp+'.json'))],env=env,check=True)
if __name__=='__main__':main()
