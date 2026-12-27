"""Frozen HapSV F 0.1.4 decision functions. Baseline and input paths are supplied by the caller."""
import csv, gzip, json, time
from collections import Counter, defaultdict
from itertools import zip_longest
from pathlib import Path
import pysam as psm

VER='0.1.4'
MIN_HP=5
MIN_COPIES=3
GUARD=100
RADIUS=50
MIN_LEN=50
MAX_LEN=50000
def log(*msg):print(time.strftime('[%H:%M:%S]'),*msg,flush=True)
def need(ok,why):
    if not ok:raise ValueError(why)
def lines(p):
    if not p.exists():p=Path(str(p)+'.gz')
    with (gzip.open(p,'rt') if p.suffix=='.gz' else p.open()) as f:
        for line in f:
            if line and not line.startswith('#') and line.strip():
                v=line.rstrip('\r\n').split('\t')
                need(len(v)==10,'Expected a single sample in '+str(p))
                yield v
def info(v):return dict(s.split('=',1) for s in v[7].split(';') if '=' in s)
def gt(v):return dict(zip(v[8].split(':'),v[9].split(':'))).get('GT','.')
def altseq(v):
    if len(v[3])!=1 or not v[4].upper().startswith(v[3].upper()):return ''
    return v[4][1:].upper()
def valid(seq):return MIN_LEN<=len(seq)<=MAX_LEN and set(seq)<=set('ACGT')
def sig(read,pos,length):
    # VCF insertion POS equals the number of reference bases consumed before I.
    p=read.reference_start;q=0;hits=[]
    for op,n in read.cigartuples or ():
        if op==1 and n>=30 and abs(pos-p)<=GUARD:hits.append((p,n,q))
        if op in (2,3) and n>=30 and p<=pos+GUARD and p+n>=pos-GUARD:return None
        if op in (0,2,3,7,8):p+=n
        if op in (0,1,4,7,8):q+=n
        if op not in range(9):return None
        if p>pos+GUARD:break
    if len(hits)!=1:return None
    p,n,q=hits[0]
    if abs(pos-p)>RADIUS or 5*min(n,length)<4*max(n,length):return None
    if read.reference_start>p-10 or (read.reference_end or 0)<p+10:return None
    seq=(read.query_sequence or '')[q:q+n].upper()
    if len(seq)!=n or not valid(seq):return None
    return p,seq

def decide(pool,query,fetch):
    # One primary alignment per name. No PS pooling, and ambiguous observations
    # never enter both child supports. Inputs (HP, PS, POS, insertion).
    groups=defaultdict(lambda:{1:[],2:[]})
    for name,(hp,ps,p,seq) in pool.items():
        if hp in (1,2) and ps>0:groups[ps][hp].append((name,p,seq))
    viable=[ps for ps,g in groups.items() if min(map(len,g.values()))>=MIN_HP]
    if len(viable)!=1:return 'no_unique_balanced_PS',None
    ps=viable[0];g=groups[ps]
    if 5*sum(map(len,g.values()))<4*len(pool):return 'weak_PS_coverage',None
    loc=[p for rows in g.values() for _,p,_ in rows]
    lo,hi=min(loc),max(loc)
    if hi-lo>RADIUS or lo<1:return 'wide_breakpoints',None
    ref=fetch(lo,hi).upper() if hi>lo else ''
    if len(ref)!=hi-lo or set(ref)-set('ACGT'):return 'ambiguous_reference',None
    # Pad each inserted sequence with reference within the shared POS span.
    # Rotated descriptions of the same repeat insertion collapse to one string.
    byhp=[]
    for hp in (1,2):
        votes=defaultdict(list)
        for name,p,seq in g[hp]:
            votes[ref[:p-lo]+seq+ref[p-lo:]].append((name,p,seq))
        template,reads=max(votes.items(),key=lambda kv:len(kv[1]))
        if len(reads)<MIN_COPIES or len(reads)*2<=len(g[hp]):return 'no_majority',None
        p,seq=min(((p,s) for _,p,s in reads),key=lambda z:(abs(z[0]-query),z))
        byhp.append((template,p,seq,{n for n,_,_ in reads},votes))
    if byhp[0][0]==byhp[1][0]:return 'same_allele',None
    # No reproducible cross-haplotype support for either modal template.
    for i,j in ((0,1),(1,0)):
        if len(byhp[i][4].get(byhp[j][0],[]))>=2:return 'cross_support',None
    children=[(p,s,names) for _,p,s,names,_ in byhp]
    need(children[0][2].isdisjoint(children[1][2]),'Shared name between F children')
    return 'split',(ps,children)

def sequence_pool(bam,ch,pos,L,support,masked):
    seen=set();pool={}
    for r in bam.fetch(ch,max(0,pos-GUARD-1),pos+GUARD):
        if r.flag&(4|256|2048) or r.query_name not in support:continue
        q=r.query_name
        if q in seen:
            pool.pop(q,None);continue
        seen.add(q)
        if q in masked or r.flag&(512|1024) or not 20<=r.mapping_quality<255:continue
        hp=r.get_tag('HP') if r.has_tag('HP') else 0
        ps=r.get_tag('PS') if r.has_tag('PS') else 0
        if hp not in (1,2) or not isinstance(ps,int) or ps<=0:continue
        v=sig(r,pos,L)
        if v:pool[q]=(hp,ps,*v)
    return pool

def make_rows(v,ps,children,fetch):
    result=[]
    for hp,(p,seq,names) in enumerate(children,1):
        anchor=fetch(p-1,p).upper()
        if len(anchor)!=1 or anchor not in 'ACGT':return []
        new_id=v[2]+'.F'+str(hp)
        tag=f'SVTYPE=INS;SVLEN={len(seq)};END={p};RE={len(names)};RNAMES=NULL;F_PARENT={v[2]}'
        # Do not inherit the parent's likelihoods, quality, uncertainty or read depth.
        call='1|0' if hp==1 else '0|1'
        result.append(([v[0],str(p),new_id,anchor,anchor+seq,'.','PASS',tag,
                        'GT:DR:DV:PL:GQ:PS',f'{call}:.:{len(names)}:.:.:{ps}'],names))
    return result

def refine(src,ch,bamfile,reference,out):
    header=[]
    with (src/'calls.vcf').open() as f:
        for line in f:
            if line.startswith('#CHROM'):columns=line;break
            header.append(line)
    old=list(lines(src/'calls.vcf'))
    calls={v[2]:v for v in old}
    need(len(old)==len(calls) and all(v[0]==ch for v in old),'Caller ID error')
    nearby=sorted((int(v[1]),v[2]) for v in old if v[6]=='PASS' and info(v).get('SVTYPE')=='INS')
    crowded=set()
    for (p,i),(q,j) in zip(nearby,nearby[1:]):
        if q-p<=GUARD:crowded.update((i,j))
    reasons=Counter(hom_PASS=0,split=0);candidates={};new=[]
    with gzip.open(src/'support.tsv.gz','rt') as f:
        for v,t in zip_longest(old,csv.DictReader(f,delimiter='\t')):
            need(v and t and v[2]==t['id'] and gt(v)==t['GT'] and v[1]==t['pos'] and v[6]==t['filter']
                 and t['chrom']==ch,'Support/VCF mismatch')
            if v[6]!='PASS' or t['type']!='INS' or gt(v) not in ('1|1','1/1'):continue
            reasons['hom_PASS']+=1
            seq=altseq(v)
            if v[2] in crowded:reasons['crowded']+=1;continue
            if not valid(seq):reasons['no_sequence']+=1;continue
            names=set(json.loads(t['names_json']))
            need(len(names)==int(t['DV'])==int(t['n_names']),'Support count error')
            if len(names)<2*MIN_HP:reasons['few_names']+=1;continue
            candidates[v[2]]=names
    with psm.FastaFile(str(reference)) as fa,psm.AlignmentFile(str(bamfile),'rb',threads=2) as bam:
        def fetch(i,j):return fa.fetch(ch,i,j)
        for i,(cid,support) in enumerate(candidates.items(),1):
            if i%100==0:log(ch,'reviewing',i,'/',len(candidates))
            v=calls[cid];p=int(v[1])
            pool=sequence_pool(bam,ch,p,len(altseq(v)),support,set())
            reason,proposal=decide(pool,p,fetch)
            if proposal:
                ps,kids=proposal
                children=make_rows(v,ps,kids,fetch)
                if not children:reason='ambiguous_reference'
                else:
                    del calls[cid]
                    for child,names in children:
                        need(child[2] not in calls and names<=support,'Bad replacement')
                        calls[child[2]]=child
                    new.append((v,children,ps,len(pool),0))
            reasons[reason]+=1
    need(len(calls)==len(old)+len(new),'Unexpected output count')
    need(all(v[6]=='PASS' and gt(v) in ('1|1','1/1') for v,_,_,_,_ in new),'Ineligible parent')
    need(2*reasons['hom_PASS']==sum(reasons.values()),'Candidate accounting mismatch')
    dst=out/'refined.vcf'
    # Stable sort retains original ordering among unchanged records.
    with dst.open('w') as f:
        f.writelines(header)
        if not any(x.startswith('##FORMAT=<ID=PS,') for x in header):
            f.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Local input BAM phase set">\n')
        f.write('##INFO=<ID=F_PARENT,Number=1,Type=String,Description="Original homozygous INS record ID">\n')
        f.write('##HapSV_refinement=F_'+VER+'\n'+columns)
        for v in sorted(calls.values(),key=lambda t:int(t[1])):f.write('\t'.join(v)+'\n')
    with gzip.open(out/'child_support.tsv.gz','wt') as f:
        f.write('parent\tchild\tnames_json\n')
        for v,kids,_,_,_ in new:
            for k,n in kids:f.write(v[2]+'\t'+k[2]+'\t'+json.dumps(sorted(n))+'\n')
    psm.tabix_index(str(dst),preset='vcf',force=False)
    log(ch,'eligible',len(candidates),'split',len(new))
    return reasons,new

def exact_strings(rows,fetch):
    lo=min(int(r[1])-1 for r in rows)
    hi=max(int(r[1])-1+len(r[3]) for r in rows)
    ref=fetch(lo,hi).upper()
    seq=[]
    for r in rows:
        p=int(r[1])-1-lo;rv,av=r[3].upper(),r[4].upper()
        need(ref[p:p+len(rv)]==rv,'REF mismatch')
        s=ref[:p]+av+ref[p+len(rv):]
        if len(av)<=len(rv) or set(s+rv)-set('ACGT'):return None
        seq.append(s)
    if len(rows)==2:return seq[0]!=seq[1]
    return sorted(seq[:2])==sorted(seq[2:])


def selftest():
    from types import SimpleNamespace as NS
    def fetch(i,j):return 'A'*(j-i)
    def observed(hp=2,pos=100,ps=1,alt='G'*52,limit=5):
        one={str(i):(1,1,100,'C'*50) for i in range(5)}
        one.update({str(i+5):(hp,ps,pos,alt) for i in range(limit)})
        return one
    def why(obs):return decide(obs,100,fetch)[0]
    x=observed()
    need(why(x)=='split','Expected two distinct sequences')
    need(why(observed(alt='C'*50))=='same_allele','Identical sequences split')
    need(why(observed(ps=2))=='no_unique_balanced_PS','Cross-PS split')
    need(why(observed(limit=4))=='no_unique_balanced_PS','Low count split')
    mixed=observed()
    for i in [5,6]:mixed[str(i)]=(2,1,100,'C'*50)
    need(why(mixed)=='cross_support','Cross-supported template split')
    x=observed(pos=101,alt='C'*49+'A')
    for i in range(5):x[str(i)]=(1,1,100,'A'+'C'*49)
    need(why(x)=='same_allele','Shifted equivalent insertion split')
    x=observed()
    for i in range(3):x[str(i)]=(1,1,100,'T'*(i+55))
    need(why(x)=='no_majority','Unstable sequence split')
    x=observed()
    v=['chr22','100','id','A','AC']
    ps,k=decide(x,100,fetch)[1];children=make_rows(v,ps,k,fetch)
    need([gt(r) for r,n in children]==['1|0','0|1'] and len(children[0][1]&children[1][1])==0,'Bad GT')
    need(exact_strings([c[0] for c in children]+[c[0] for c in reversed(children)],fetch),'Bad pair sequence')
    read0=NS(reference_start=30,reference_end=170,cigartuples=[(5,3),(4,4),(7,70),(1,50),(0,70)],
             query_sequence='G'*74+'C'*50+'A'*70)
    need(sig(read0,100,50)==(100,'C'*50),'CIGAR offsets')
    read0.cigartuples.insert(-1,(1,50))
    need(sig(read0,100,50) is None,'Multi-event read not rejected')
    log('PASS synthetic tests for signatures, PS, shifted alleles, modal sequences and child support')

