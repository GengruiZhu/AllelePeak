#!/usr/bin/env python3
"""AllelePeak 1.2 helper: prepare a top-AS pooled concordant BAM for sensitive peak calling.

In high-ploidy genomes (e.g. 10-14x), primary-only BAMs dilute shared homoeolog fragments
across copies. This filter retains all non-duplicate proper-pair alignments whose pair AS
score is within --as-slack of the fragment's best AS score (up to --max-hits alignments per
fragment) and clears the secondary flag (0x100) so MACS2 -f BAMPE sees undiluted candidate
coverage. Downstream EM then allocates fragments exclusively to truly open copies.
Both IP and Input controls must use the same peak-mode so repetitive background stays calibrated.
"""
import argparse, itertools, subprocess, tempfile
from pathlib import Path


def _span(r):
    t = r.template_length
    if r.flag & 1 and t:
        s = r.reference_start if t > 0 else r.next_reference_start
        return s, s + abs(t)
    return r.reference_start, r.reference_end or r.reference_start + 1


def filter_records(records, as_slack=2.0, max_hits=20):
    """Yield retained AlignmentSegment/mock records with 0x100 cleared."""
    kept_frags = 0
    kept_pairs = 0
    for _, rr in itertools.groupby(records, key=lambda r: r.query_name):
        reads = [r for r in rr if not (r.flag & 0x804)]
        if not reads:
            continue
        prim = [r for r in reads if not (r.flag & 0x100) and (r.flag & 0x40)]
        if len(prim) != 1 or (prim[0].flag & 0x400) or not (prim[0].flag & 2):
            continue
        pairs = {}
        for r in reads:
            if not (r.flag & 1) or not (r.flag & 2):
                continue
            s, e = _span(r)
            if s < 0 or e <= s:
                continue
            key = (r.reference_name, s, e)
            ent = pairs.setdefault(key, {})
            mate = 1 if (r.flag & 0x40) else 2
            try:
                sc = float(r.get_tag("AS"))
            except KeyError:
                sc = 0.0
            prev = ent.get(mate)
            if prev is None or sc > prev[0]:
                ent[mate] = (sc, r)
        complete = []
        for pair in pairs.values():
            if 1 in pair and 2 in pair:
                complete.append((pair[1][0] + pair[2][0], pair[1][1], pair[2][1]))
        if not complete:
            continue
        best = max(x[0] for x in complete)
        top = [x for x in complete if (best - x[0]) <= as_slack]
        top.sort(key=lambda x: -x[0])
        if max_hits > 0:
            top = top[:max_hits]
        kept_frags += 1
        for idx, (_, r1, r2) in enumerate(top):
            kept_pairs += 1
            r1.flag &= ~0x100
            r2.flag &= ~0x100
            # Give each retained copy a unique query name so MACS2 BAMPE pairs mates cleanly
            if idx > 0:
                suffix = f"#ap{idx}"
                r1.query_name = r1.query_name + suffix
                r2.query_name = r2.query_name + suffix
            yield r1
            yield r2
    return kept_frags, kept_pairs


def main():
    p = argparse.ArgumentParser(description="Prepare pooled top-AS concordant BAM for MACS2.")
    p.add_argument("--bam", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--as-slack", type=float, default=2.0)
    p.add_argument("--max-hits", type=int, default=20)
    p.add_argument("--tmpdir", default=None)
    a = p.parse_args()

    import pysam
    with tempfile.TemporaryDirectory(prefix="ap_peakbam_", dir=a.tmpdir) as td:
        cmd = ["samtools", "collate", "-@", str(max(1, a.threads)), "-O", "-u", a.bam, str(Path(td) / "spill")]
        proc = subprocess.Popen(cmd, stdout=subprocess.PIPE)
        unsorted = str(Path(td) / "pooled.unsorted.bam")
        try:
            with pysam.AlignmentFile(proc.stdout, "rb") as inp:
                with pysam.AlignmentFile(unsorted, "wb", header=inp.header, threads=max(1, a.threads)) as out:
                    for rec in filter_records(inp.fetch(until_eof=True), a.as_slack, a.max_hits):
                        out.write(rec)
            proc.stdout.close()
            if proc.wait() != 0:
                raise RuntimeError("samtools collate failed in prepare_peak_bam.py")
        finally:
            if proc.poll() is None:
                proc.terminate()
                proc.wait()
        subprocess.run(["samtools", "sort", "-@", str(max(1, a.threads)), "-o", a.out, unsorted], check=True)
        subprocess.run(["samtools", "index", "-@", str(max(1, a.threads)), a.out], check=True)


if __name__ == "__main__":
    main()
