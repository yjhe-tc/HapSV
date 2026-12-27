"""Call germline insertions and deletions from a single-sample long-read BAM."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from itertools import islice
import os
from pathlib import Path
import re
import subprocess
import sys

import numpy as np
import pysam

from hapsv import __version__ as VERSION
from .refinement import need, log, refine, lines, info

HERE = Path(__file__).resolve().parent


def read(p):
    return json.loads(p.read_text())


def write(p, data):
    tmp = p.with_name(p.name+'.partial')
    tmp.write_text(json.dumps(data, indent=2, sort_keys=True)+'\n')
    tmp.replace(p)


def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for part in iter(lambda: f.read(1 << 20), b''):
            h.update(part)
    return h.hexdigest()


def sources():
    return {str(p.relative_to(HERE)): sha(p) for p in sorted(HERE.rglob("*.py"))}


def fingerprints(bam, ref):
    for path in (bam, ref, Path(str(ref)+'.fai')):
        need(path.is_file() and path.stat().st_size, f'Missing or empty input: {path}')
    indexes = [p for p in (Path(str(bam)+'.bai'), bam.with_suffix('.bai'),
                            Path(str(bam)+'.csi'), bam.with_suffix('.csi')) if p.is_file()]
    need(indexes, 'BAM index is missing')
    files = [bam, ref, Path(str(ref)+'.fai'), *indexes]
    return {str(p): [p.stat().st_size, p.stat().st_mtime_ns] for p in files}


def preflight(bam, ref, names):
    with pysam.FastaFile(str(ref)) as fa, pysam.AlignmentFile(str(bam), 'rb') as b:
        need(b.is_bam and b.has_index() and b.header.to_dict().get('HD', {}).get('SO') == 'coordinate',
             'Expected indexed coordinate-sorted BAM')
        sms = {x['SM'] for x in b.header.to_dict().get('RG', []) if x.get('SM')}
        need(len(sms) <= 1, 'Multiple samples in BAM')
        available = [x for x in b.references if re.fullmatch(r'(?:chr)?(?:[1-9]|1[0-9]|2[0-2])', x)]
        chs = [x.strip() for x in names.split(',')] if names is not None else available
        need(chs and len(chs) == len(set(chs)) and set(chs) <= set(available), 'Choose comma-separated human autosomes present in the BAM (e.g. chr22 or 22)')
        chs = sorted(chs, key=b.get_tid)
        lengths = {}
        mapped = {row.contig: row.mapped for row in b.get_index_statistics()}
        for ch in chs:
            need(ch in fa.references, 'Contig missing from reference: '+ch)
            lengths[ch] = fa.get_reference_length(ch)
            need(lengths[ch] == b.get_reference_length(ch), 'Reference length mismatch '+ch)
            need(mapped[ch] > 0, 'No mapped reads on '+ch)
            seeds = sum(
                r.has_tag("HP") and r.get_tag("HP") in (1, 2) and r.has_tag("PS")
                and isinstance(r.get_tag("PS"), int) and r.get_tag("PS") > 0
                for r in islice(b.fetch(ch), 1000)
            )
            if not seeds:
                log('WARNING', ch, 'no valid HP+PS tags in the first 1,000 alignments.'
                    ' Phased splits require tagged reads.')
            log(ch, 'mapped', mapped[ch], 'sampled HP+PS', seeds)
        if sms:
            log('BAM SM', next(iter(sms)))
    return lengths, next(iter(sms), "SAMPLE")


def worker(ch, bam, ref, sample, dest):
    from .call_arm import run
    raw = dest/'initial'
    run('B', ch, str(bam), str(ref), raw, sample)
    raw_meta = read(raw/'arm.json')
    if not sum(int(raw_meta['HP'].get(i, 0)) for i in ['1','2']):
        log('WARNING', ch, 'has no HP 1/2 tags. No phased splits possible.')
    reasons, new = refine(raw, ch, bam, ref, dest)
    details = []
    for parent, kids, ps, n, _ in new:
        details.append(dict(pos=int(parent[1]), parent=parent[2], PS=ps, eligible=n,
                            len1=len(kids[0][0][4])-1, len2=len(kids[1][0][4])-1,
                            n1=len(kids[0][1]), n2=len(kids[1][1])))
    rows = list(lines(dest/'refined.vcf.gz'))
    need(len(rows) == sum(read(raw/'arm.json')['calls'].values()) + len(new), 'Count mismatch')
    need(all(v[0] == ch and int(v[1]) > 0 for v in rows), 'Bad variant coordinates')
    tally = Counter(info(v)['SVTYPE'] for v in rows)
    with pysam.TabixFile(str(dest/'refined.vcf.gz')) as tb:
        if rows:
            need(sum(1 for _ in tb.fetch(ch)) == len(rows), 'Tabix count mismatch')
    write(dest/'summary.json', dict(chrom=ch, reasons=dict(reasons), calls=tally,
                                    records=len(rows), split=len(new), changes=details))


def merge(out, lengths, sample):
    # Preserve all variant fields except the chromosome-qualified ID and F_PARENT.
    result = out/'hapsv.vcf.gz'
    first = out/next(iter(lengths))/'refined.vcf.gz'
    total = 0
    with pysam.BGZFile(str(result),'wb') as g:
        def put(txt):
            g.write((txt+'\n').encode())
        with gzip.open(first,'rt') as src:
            for line in src:
                if line.startswith('#CHROM'):
                    break
                if line.startswith(('##contig=', '##CommandLine=', '##hapsv_paired_arm=', '##fileDate=', '##source=')):
                    continue
                put(line.rstrip())
        put('##source=HapSV-'+VERSION)
        for ch,ln in lengths.items():
            put(f'##contig=<ID={ch},length={ln}>')
        put('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+sample)
        for ch in lengths:
            ids = set()
            for v in lines(out/ch/'refined.vcf.gz'):
                need(v[2] not in ids and v[0]==ch and int(v[1])<=lengths[ch], 'Invalid VCF row')
                ids.add(v[2])
                v[2]=ch+'.'+v[2]
                v[7]=v[7].replace('F_PARENT=', 'F_PARENT='+ch+'.')
                put('\t'.join(v))
                total+=1
    pysam.tabix_index(str(result),preset='vcf')
    with pysam.VariantFile(str(result)) as f:
        need(list(f.header.samples)==[sample],'Unexpected VCF sample')
        for ch in lengths:
            expected=read(out/ch/'summary.json')['records']
            if expected:
                need(sum(1 for _ in f.fetch(ch))==expected, 'Index disagreement '+ch)
    return total


def parser():
    ap = argparse.ArgumentParser(prog="hapsv call", description=__doc__)
    ap.add_argument("--version", action="version", version="hapsv " + VERSION)
    ap.add_argument("bam", type=Path, help="Coordinate-sorted BAM with index and HP/PS tags")
    ap.add_argument("-r", "--reference", type=Path, required=True, help="FASTA with .fai index")
    ap.add_argument("-o", "--output", type=Path,
                    help="New output directory for hapsv.vcf.gz, index and per-chromosome evidence")
    ap.add_argument("-s", "--sample", help="VCF sample ID (default: BAM SM, then SAMPLE)")
    ap.add_argument("-c", "--chromosomes",
                    help="Comma-separated autosomes, e.g. chr1,chr22 (default: all present)")
    ap.add_argument("--check", action="store_true",
                    help="Validate inputs and sample tags without creating output (-o optional)")
    return ap


def run(args):
    need(__debug__, "Run without -O")
    bam, ref = args.bam.resolve(), args.reference.resolve()
    out = args.output.absolute() if args.output is not None else None
    if out is not None:
        need(not os.path.lexists(out), f"Output already exists, choose a new directory: {out}")
        out = out.resolve()
    stamp = fingerprints(bam, ref)
    lengths, default_sample = preflight(bam, ref, args.chromosomes)
    sample = default_sample if args.sample is None else args.sample
    need(re.fullmatch(r"[A-Za-z0-9_.][A-Za-z0-9_.-]*", sample) and sample not in (".", ".."),
         "Invalid sample ID, set -s to an alphanumeric ID with optional hyphens, dots or underscores")
    log("Sample", sample, "chromosomes", ",".join(lengths))
    if args.check:
        log("Preflight complete")
        return
    out.mkdir(parents=True, exist_ok=False)
    log("Output", out)
    doc = dict(status="running", mode="call", version=VERSION, sample=sample, source=sources(),
               pysam=pysam.__version__, numpy=np.__version__, python=sys.version.split()[0],
               inputs=stamp, chromosomes=list(lengths), counts={})
    write(out / "run.json", doc)
    # Process chromosomes independently to bound peak memory and isolate the legacy engine.
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", PYTHONHASHSEED="0",
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    try:
        for i, ch in enumerate(lengths, 1):
            log(i, "/", len(lengths), ch)
            dest = out / ch
            dest.mkdir()
            subprocess.run([sys.executable, "-B", "-u", "-m", "hapsv.calling._worker", ch,
                            str(bam), str(ref), sample, str(dest)], env=env, check=True)
            doc["counts"][ch] = read(dest / "summary.json")["records"]
            write(out / "run.json", doc)
        need(fingerprints(bam, ref) == stamp and sources() == doc["source"],
             "Inputs or software changed during run")
        doc["records"] = merge(out, lengths, sample)
        need(doc["records"] == sum(doc["counts"].values()), "Combined count mismatch")
    except (Exception, KeyboardInterrupt):
        doc["status"] = "failed"
        write(out / "run.json", doc)
        raise
    doc["status"] = "complete"
    write(out / "run.json", doc)
    log("DONE", doc["records"], out / "hapsv.vcf.gz")


def main(argv=None):
    ap = parser()
    args = ap.parse_args(argv)
    if args.output is None and not args.check:
        ap.error("-o/--output is required unless --check is used")
    try:
        run(args)
    except (OSError, ValueError, subprocess.CalledProcessError) as err:
        ap.exit(1, f"hapsv call: {err}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
