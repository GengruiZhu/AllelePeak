#!/usr/bin/env python3
"""End-to-end SAM-fixture validation. It does not exercise production HTSlib/BAM I/O."""
import argparse,csv,json,os,subprocess,sys,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT))
from allelepeak.util import digest,save_json

def main():
    p=argparse.ArgumentParser();p.add_argument('--backend',choices=['numpy','cpp'],default='cpp');p.add_argument('--workdir');p.add_argument('--quality',action='store_true');p.add_argument('--experimental',action='store_true');a=p.parse_args()
    work=Path(a.workdir).resolve() if a.workdir else ROOT/'_validation'/('e2e_'+time.strftime('%Y%m%d_%H%M%S'))
    if work.exists():raise SystemExit('Use a new work directory; existing results are preserved.')
    work.mkdir(parents=True);sim=work/'sim'
    env=os.environ.copy();env.update(PYTHONDONTWRITEBYTECODE='1',PYTHONUTF8='1',PYTHONIOENCODING='utf-8',OMP_NUM_THREADS='2',OPENBLAS_NUM_THREADS='1')
    def call(args,log):
        with (work/log).open('w',encoding='utf-8') as f:
            subprocess.run([sys.executable,'-B']+[str(x) for x in args],stdout=f,stderr=subprocess.STDOUT,env=env,check=True)
    call([ROOT/'tests/simulate_mini.py','-o',sim,'--loci','8','--depth','.5','--no-fastq'],'simulation.log')
    samples=work/'samples.tsv'
    with samples.open('w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['sample','role','tissue','replicate','bam','peaks','control'])
        w.writerow(['CONTROL','input','pooled','1',sim/'sim.sam','',''])
        # Identical fixtures test orchestration/caching, not biological repeat performance.
        for j in range(1,4):w.writerow(['IP'+str(j),'ip','TissueA',str(j),sim/'sim.sam',sim/'peaks.bed','CONTROL'])
    config=work/'test.ini';out=work/'out'
    config.write_text(f'''[project]
outdir={out}
threads=2
[inputs]
genome={sim/'genome.fa'}
gff={sim/'genes.gff3'}
clusters={sim/'clusters.tsv'}
ancestry={sim/'ancestry.tsv'}
samples={samples}
ploidy=allo
[map]
assay=chip
preset=sensitive
[features]
projection_check=back_projection_consistency
[quant]
backend={a.backend}
quantify_input=true
score={'quality' if a.quality else 'as'}
temperature={1 if a.quality else 2}
max_iterations=3000
bootstrap=3
bootstrap_max_iterations=3000
bootstrap_workers=2
spatial_strength={.25 if a.experimental else 0}
[joint]
strength={2 if a.experimental else 0}
passes=1
[run]
steps=peaks,features,quant,matrix,qc
''',encoding='utf-8')
    call([ROOT/'run_allelepeak.py','--config',config,'--check'],'check.log')
    assert not out.exists(),'--check created output files'
    call([ROOT/'run_allelepeak.py','--config',config],'run.log')
    stats=json.loads((out/'quant/IP1/IP1.quant_stats.json').read_text(encoding='utf-8'))
    assert abs(stats['mass_error'])<1e-6
    assert stats['main']['converged'],'Main fit did not converge'
    assert stats['backend']==a.backend
    features=list(csv.DictReader((out/'features/features.tsv').open(),delimiter='\t'))
    assert any(f['Type']=='projected' for f in features)
    assert stats['bootstrap']['all_converged'],'Bootstrap failed convergence'
    assert (out/'matrix/IP1.input_enrichment.tsv').is_file()
    assert (out/'matrix'/('group_conditional_sd.tsv' if a.experimental else 'group_sd.tsv')).is_file()
    assert stats['allocation_audit']['passed']
    assert (out/'features_audit/overlap_summary.json').is_file()
    assert (out/'resource_plan.json').is_file()
    assert 'MDD' not in (out/'quant/IP1/evidence.tsv').read_text(encoding='utf-8')
    # Independent fragment truth accounting, not just the internal conservation flag.
    truth=list(csv.DictReader((sim/'truth_fragments.tsv').open(),delimiter='\t'))
    expected=sum(r['IsDup']=='0' and r['Aligned']=='1' for r in truth)
    assert abs(stats['n_fragments']-expected)<1e-6,(stats['n_fragments'],expected)
    quant=list(csv.DictReader((out/'quant/IP1/IP1.quant.tsv').open(),delimiter='\t'))
    counts=np.array([float(q['EM_Count']) for q in quant]);true=np.zeros(len(features))
    by={}
    for i,f in enumerate(features):by.setdefault(f['Chrom'],[]).append((int(f['Start']),int(f['End']),i))
    for r in truth:
        if r['IsDup']=='1' or r['Aligned']=='0':continue
        s,e=int(r['Start']),int(r['End']);hits=[i for lo,hi,i in by.get(r['Chrom'],[]) if lo<e and hi>s]
        for i in hits:true[i]+=1/len(hits)
    corr=float(np.corrcoef(counts,true)[0,1]);mae=float(np.abs(counts-true).mean())
    assert corr>.8,('Low simulated-truth correlation',corr)
    first=digest(out/'quant/IP1/IP1.quant.tsv');call([ROOT/'run_allelepeak.py','--config',config],'resume.log')
    assert digest(out/'quant/IP1/IP1.quant.tsv')==first
    assert 'Reusing checkpoint' in (work/'resume.log').read_text(encoding='utf-8')
    if a.experimental:assert (out/'joint/manifest.json').is_file()
    report={'backend':a.backend,'quality_scoring':a.quality,'experimental_guidance':a.experimental,
        'n_features':len(features),'n_fragments':expected,'correlation_to_simulated_truth':corr,'mae':mae,
        'mass_error':stats['mass_error'],'mass_error_scope':'Post-normalization summary only; use allocation_audit.',
        'allocation_audit':stats['allocation_audit'],'all_bootstrap_converged':True,'cache_resume_verified':True,
        'limits':'Synthetic SAM fixtures only. No real BAM, external mapper/peak caller or real biological replicate accuracy validation.'}
    save_json(work/'report.json',report);print(json.dumps(report,indent=2));print('Artifacts:',work)
if __name__=='__main__':main()
