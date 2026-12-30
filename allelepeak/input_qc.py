"""Bounded preflight inspection and complete-library collection guards."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'lib'))

def inspect_alignment(path,max_records=100000):
    if str(path).endswith('.sam'):
        from mockbam import MockAlignmentFile
        b=MockAlignmentFile(str(path))
    else:
        import pysam
        b=pysam.AlignmentFile(str(path),'rb')
    stats={'records_examined':0,'mapped_records':0,'paired_mapped_records':0,'secondary_records':0,'primary_read1_records':0,'complete_scan':True}
    try:
        for r in b.fetch(until_eof=True):
            if stats['records_examined']>=max_records:stats['complete_scan']=False;break
            stats['records_examined']+=1
            if r.flag&0x804:continue
            stats['mapped_records']+=1
            stats['paired_mapped_records']+=bool(r.flag&1)
            stats['secondary_records']+=bool(r.flag&0x100)
            stats['primary_read1_records']+=bool(not r.flag&0x100 and r.flag&0x40)
    finally:b.close()
    return stats

def check_alignment_qc(stats,settings,complete=False):
    if stats.get('mapped_records',0)>0 and stats.get('paired_mapped_records',0)==0:
        raise ValueError('Single-end alignment input is unsupported. A paired-end BAM is required; fragment_length cannot override this guard.')
    if complete and stats.get('mapped_records',0)==0:raise ValueError('Alignment input has no usable mapped records.')
    if complete and stats.get('primary_read1_records',0)==0:raise ValueError('No primary read1 records found; secondary-only BAMs cannot be quantified.')
    if complete and stats.get('secondary_records',0)==0 and not settings.get('allow_primary_only',False):
        raise ValueError('No secondary alignments found in the complete input. Alternative mappings may have been removed. For an intentionally primary-only or genuinely unique library, explicitly set allow_primary_only=true; copy-resolution completeness will remain unverified.')
