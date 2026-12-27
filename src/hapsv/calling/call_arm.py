"""Internal driver, adapted from the B arm of HapSV SV_AB 0.1.0."""
import tempfile, json, time, hashlib, os, pickle, csv, gzip
from collections import Counter
from pathlib import Path
import pysam
from ._cutehap import engine


def log(*a):
    print(time.strftime('[%H:%M:%S]'),*a,flush=True)


class CountedInput:
    def __init__(self, bam, arm):
        self.bam = bam
        self.arm = arm
        self.n=0
        self.hp=Counter()
        self.digest=hashlib.sha256()

    def fetch(self, chrom, lo, hi):
        start = time.monotonic()
        expected = next(x.mapped for x in self.bam.get_index_statistics() if x.contig==chrom)
        for r in self.bam.fetch(chrom,lo,hi):
            if r.is_unmapped:
                continue
            self.n+=1
            hp = r.get_tag('HP') if r.has_tag('HP') else 0
            if hp not in (0,1,2):
                raise ValueError(f'Unexpected HP at alignment {self.n}')
            self.hp[hp]+=1
            self.digest.update(f'{r.query_name}\t{r.flag}\t{r.reference_start}\t{r.mapping_quality}\t{hp}\n'.encode())
            if self.n%25000==0 or (self.n%2000==0 and time.monotonic()-start>=25):
                log(self.arm,chrom,'mapped',self.n,'/',expected)
                start=time.monotonic()
            yield r
        if not expected or self.n!=expected:
            raise ValueError(f'{chrom} index expected {expected} mapped, observed {self.n}')
        log(self.arm,chrom,'mapped',self.n,'/',expected,'HP',dict(self.hp))


def rows(path):
    with path.open('rb') as f:
        while f.peek(1):
            yield from pickle.load(f)


def write(c, mode, out, temp, chrom, length, args, cli, calls):
    # Keep pre-VCF support identities in a sidecar. Native RNAMES may be NULL.
    calls.sort(key=lambda row:int(row[2]))
    calls=[row for row in calls if args.max_size==-1 or abs(int(row[3]))<=args.max_size]
    c.generate_output(args,calls,args.reference,chrom,temp)
    serial=Counter()
    n=0
    with (out/'calls.vcf').open('w') as f, gzip.open(out/'support.tsv.gz','wt',newline='') as sf:
        w=csv.writer(sf,delimiter='\t',lineterminator='\n')
        w.writerow('id chrom pos type svlen filter GT DV n_names names_json'.split())
        c.Generation_VCF_header(f,[[chrom,length]],args.sample,cli)
        f.write(f'##hapsv_paired_arm={mode}\n')
        f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+args.sample+'\n')
        for typ,line in rows(Path(temp)/'results'/(chrom+'.pickle')):
            item=calls[n]
            line=line.replace('<SVID>',str(serial[typ]))
            serial[typ]+=1
            a=line.rstrip().split('\t')
            if len(a)!=10 or a[0]!=chrom or int(a[1])!=int(item[2]) or typ!=item[1]:
                raise ValueError('VCF row order mismatch')
            gt=dict(zip(a[8].split(':'),a[9].split(':')))
            if int(gt['DV'])!=int(item[4]) or gt['GT']!=item[8]:
                raise ValueError('VCF and pre-output genotype differ')
            support=item[12]
            names=set(support.split(',')) if isinstance(support,str) else set(support)
            if not names or names.intersection({'','NULL','FROMBAD'}):
                raise ValueError('No recoverable support IDs')
            w.writerow([a[2],chrom,a[1],typ,abs(int(item[3])),a[6],gt['GT'],gt['DV'],
                        len(names),json.dumps(sorted(names),separators=(',',':'))])
            f.write(line)
            n+=1
    if n!=len(calls):
        raise ValueError('VCF output incomplete')
    return dict(serial)


def run(mode,chrom,bam,ref,out,sample):
    t=time.monotonic()
    c=engine
    out.mkdir()
    with tempfile.TemporaryDirectory(dir=out,prefix='scratch_') as work:
        temp=work+'/'
        for name in ('signatures','results'):
            (Path(work)/name).mkdir()
        cli=[bam,ref,str(out/'calls.vcf'),work,'-S',sample,'-t','1','-q','20','-s','10',
             '-r','500','-l','50','-L','100000','-sl','30','-md','0','-mi','0','--genotype','--report_readid']
        a=c.parseArgs(cli)
        with pysam.AlignmentFile(bam,'rb',threads=2) as f:
            length=f.get_reference_length(chrom)
            stream=c.samfile=CountedInput(f,mode)
            log(mode,chrom,'signature extraction')
            c.single_pipe(bam,a.min_size,a.min_mapq,a.max_split_parts,a.min_read_len,temp,
                          [chrom,0,length],a.min_siglength,a.merge_del_threshold,a.merge_ins_threshold,a.max_size,None)
        idx={}
        for tag in ['reads','clip','DEL','INS']:
            _,idx[tag],counts=c.process_process_sigs_type((tag,temp,[os.getpid()],False))
            if tag=='reads':
                idx['reads_count']=counts
        calls=[]
        sigs={}
        for tag,fn in [('DEL',c.run_del),('INS',c.run_ins)]:
            sigs[tag]=0
            if chrom not in idx[tag]:
                continue
            with (Path(temp)/(tag+'.pickle')).open('rb') as f:
                f.seek(idx[tag][chrom])
                sigs[tag]=len(pickle.load(f))
            log(mode,chrom,tag,'signatures',sigs[tag])
            result=fn((temp,chrom,tag,a.min_support,getattr(a,'diff_ratio_merging_'+tag),
                       getattr(a,'max_cluster_bias_'+tag),min(a.min_support,5),True,a.min_size,
                       a.remain_reads_ratio,idx))
            if result[0]!=chrom:
                raise ValueError('Wrong chromosome')
            calls.extend(result[1])
            calls.extend(result[2])
        stats=write(c,mode,out,temp,chrom,length,a,cli,calls)
        meta=dict(mode=mode,chrom=chrom,mapped=stream.n,HP=stream.hp,targets_sha=stream.digest.hexdigest(),
                  signatures=sigs,calls=stats,seconds=round(time.monotonic()-t,2),
                  parameters={k:v for k,v in vars(a).items() if k not in ['work_dir','output']})
        (out/'arm.json').write_text(json.dumps(meta,indent=2)+'\n')
        log(mode,chrom,'finished',stats,meta['seconds'],'s')


