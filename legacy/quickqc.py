"""Reproduce frozen heterozygosity panels from an autosomal VCF or archived integer tables."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction
import hashlib
import json
import math
import os
from pathlib import Path
import bisect
import gzip
import re
import tempfile
import sys
import numpy as np

PANELS=('primary','paired','strict')
SEED=2272026


def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        yield from csv.DictReader(f,delimiter='\t')


def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1<<20),b''):h.update(block)
    return h.hexdigest()


def write(path,keys,items):
    with path.open('w',encoding='utf-8',newline='') as f:
        writer=csv.writer(f,delimiter='\t',lineterminator='\n')
        writer.writerow(keys)
        for item in items:
            writer.writerow(['NA' if isinstance(x,(float,np.floating)) and not np.isfinite(x) else x for x in item])


def ranks(values):
    _,inverse,counts=np.unique(values,return_inverse=True,return_counts=True)
    return (np.cumsum(counts)-.5*(counts-1))[inverse]


def correlation(a,b):
    valid=np.isfinite(a)&np.isfinite(b)
    a,b=a[valid],b[valid]
    if len(a)<2 or not np.ptp(a) or not np.ptp(b):return np.nan,len(a)
    return float(np.corrcoef(ranks(a),ranks(b))[0,1]),len(a)


def ratio(x,y):
    return np.divide(x,y,out=np.full(np.shape(x),np.nan,dtype=float),where=y>0)


def sample_map(path):
    result={}
    for row in rows(path):
        ident=row['sample']
        if not ident or ident in result:raise ValueError('empty or duplicate sample identifier')
        herd=row.get('herd',row.get('population',''))
        if not herd:raise ValueError('missing herd')
        text=row.get('depth','')
        depth=np.nan if text in ('','.','NA','nan') else float(text)
        if not np.isnan(depth) and (not np.isfinite(depth) or depth<0):raise ValueError('invalid sample depth')
        result[ident]=(herd,depth)
    if len({v[0] for v in result.values()})<2:raise ValueError('two or more herds required')
    return result


def regions(bed,chroms):
    selected=defaultdict(list)
    if bed is None:return selected
    with bed.open(encoding='utf-8-sig') as f:
        for line in f:
            if not line.strip() or line.startswith('#'):continue
            chrom,start,end=line.strip().split('\t')[:3];start,end=int(start),int(end)
            if chrom not in chroms or not 0<=start<end:raise ValueError('invalid BED or chromosome outside list')
            selected[chrom].append((start,end))
    if not selected:raise ValueError('empty BED')
    for intervals in selected.values():
        intervals.sort()
        if any(x[1]>y[0] for x,y in zip(intervals,intervals[1:])):raise ValueError('overlapping BED intervals')
    return selected


class Tallies:
    def __init__(self,chroms,metadata):
        self.chroms=chroms;self.ids=list(metadata);self.herds=list(dict.fromkeys(x[0] for x in metadata.values()))
        self.depth=np.array([x[1] for x in metadata.values()])
        self.ix={h:np.array([i for i,s in enumerate(self.ids) if metadata[s][0]==h]) for h in self.herds}
        self.hidx={h:j for j,h in enumerate(self.herds)}
        self.called=np.zeros((len(chroms),3,len(self.ids)),dtype=np.int64)
        self.het=np.zeros_like(self.called)
        self.n_sites=np.zeros((len(chroms),3,len(self.herds)),dtype=np.int64)
        self.sum_Ho=np.zeros_like(self.n_sites,dtype=float)
        self.sum_He=np.zeros_like(self.sum_Ho)
        self.examined=np.zeros(len(chroms),dtype=np.int64)

    def observe(self,chrom,rec):
        c=self.cindex[chrom]
        if (rec.ref not in ('A','C','G','T') or not rec.alts or len(rec.alts)!=1
            or rec.alts[0] not in ('A','C','G','T') or rec.alts[0]==rec.ref or set(rec.filter)-{'PASS','.'}):return
        self.examined[c]+=1
        n=len(self.ids)
        main=np.full(n,-1,dtype=np.int8);tight=main.copy()
        for i,s in enumerate(rec.samples.values()):
            gt=s.get('GT');dp=s.get('DP');gq=s.get('GQ')
            if not gt or len(gt)!=2 or any(x not in (0,1) for x in gt) or dp is None or gq is None or dp<5 or gq<20:continue
            main[i]=gt[0]+gt[1]
            if dp>=8 and gq>=30:tight[i]=main[i]
        self.observe_counts(c,main,tight)

    def observe_counts(self,c,main,tight):
        # Header order is used for fast decoding; reorder once per record if metadata order differs.
        m=main[self.order];s=tight[self.order]
        valid=m>=0;ac=int(m[valid].sum());an=2*int(valid.sum())
        if ac==0 or ac==an:return
        if any(100*valid[ii].sum()<95*len(ii) for ii in self.ix.values()):return
        strict=all(100*np.count_nonzero(s[ii]>=0)>=98*len(ii) for ii in self.ix.values())
        # Minimum CR>=98% in every herd implies max CR minus min CR <=2 percentage points.
        for j,g in enumerate((m,m,s) if strict else (m,)):
            self.called[c,j]+=g>=0;self.het[c,j]+=g==1
            for h,ii in self.ix.items():
                v=g[ii];v=v[v>=0];ng=len(v);p=v.sum()/(2*ng);k=self.hidx[h]
                self.n_sites[c,j,k]+=1
                self.sum_Ho[c,j,k]+=np.count_nonzero(v==1)/ng
                self.sum_He[c,j,k]+=2*p*(1-p)*(2*ng)/(2*ng-1)

    def scan(self,vcf,bed):
        self.cindex={c:i for i,c in enumerate(self.chroms)}
        subset=regions(bed,self.chroms)
        with vcf.open('rb') as source:
            header=source.read(18)
        gzipped=header.startswith(b'\x1f\x8b')
        bgzf=gzipped and len(header)>=18 and header[3]&4 and header[12:16]==b'BC\x02\x00'
        try:
            import pysam
        except ImportError:
            pysam=None
        if pysam is None or (gzipped and not bgzf):
            self.scan_text(vcf,subset,gzipped)
            reader='sequential text'
        else:
            self.scan_pysam(vcf,subset,pysam)
            reader='pysam '+pysam.__version__
        return {'vcf_path':str(vcf.resolve()),'vcf_bytes':vcf.stat().st_size,
                'vcf_mtime_ns':vcf.stat().st_mtime_ns,'vcf_reader':reader,
                'raw_snv_records_after_base_filter':dict(zip(self.chroms,self.examined.tolist())),
                'bed_sha256':digest(bed) if bed else None}

    def scan_text(self,vcf,subset,gzipped):
        starts={c:[a for a,_ in intervals] for c,intervals in subset.items()}
        declared={};formats=set();have_header=False
        with (gzip.open if gzipped else open)(vcf,'rt',encoding='utf-8') as handle:
            for line in handle:
                if line.startswith('##'):
                    tag=re.match(r'^##(contig|FORMAT)=<ID=([^,>]+)',line)
                    if tag and tag[1]=='contig':
                        length=re.search(r'[,<]length=(\d+)[,>]',line)
                        declared[tag[2]]=int(length[1]) if length else None
                    elif tag:
                        formats.add(tag[2])
                    continue
                fields=line.rstrip('\r\n').split('\t')
                if fields[0]=='#CHROM':
                    names=fields[9:]
                    if len(names)!=len(self.ids) or set(names)!=set(self.ids):raise ValueError('invalid VCF sample list')
                    if set(self.chroms)-set(declared) or {'GT','DP','GQ'}-formats:raise ValueError('VCF header missing contigs, GT, DP or GQ')
                    for c,intervals in subset.items():
                        if declared[c] is not None and any(b>declared[c] for _,b in intervals):raise ValueError('BED extends past contig length')
                    self.order=np.array([names.index(s) for s in self.ids])
                    have_header=True
                    continue
                if not have_header or len(fields)!=9+len(self.ids):raise ValueError('invalid VCF header or record')
                chrom,pos,_,ref,alt,_,filt,_,fmt=fields[:9]
                if chrom not in self.cindex or (subset and chrom not in starts):continue
                if subset:
                    coordinate=int(pos)-1
                    i=bisect.bisect_right(starts[chrom],coordinate)-1
                    if i<0 or coordinate>=subset[chrom][i][1]:continue
                if ref not in ('A','C','G','T') or alt not in ('A','C','G','T') or ref==alt or filt not in ('PASS','.'):continue
                c=self.cindex[chrom];self.examined[c]+=1
                columns=fmt.split(':')
                if not {'GT','DP','GQ'}<=set(columns):continue
                gt,dp,gq=[columns.index(k) for k in ('GT','DP','GQ')]
                main=np.full(len(self.ids),-1,dtype=np.int8);tight=main.copy()
                for i,token in enumerate(fields[9:]):
                    values=token.split(':')
                    if max(gt,dp,gq)>=len(values) or values[dp]=='.' or values[gq]=='.':continue
                    alleles=values[gt].replace('|','/').split('/')
                    if len(alleles)!=2 or any(a not in ('0','1') for a in alleles):continue
                    depth,quality=int(values[dp]),int(values[gq])
                    if depth>=5 and quality>=20:
                        main[i]=alleles.count('1')
                        if depth>=8 and quality>=30:tight[i]=main[i]
                self.observe_counts(c,main,tight)
        if not have_header:raise ValueError('missing #CHROM header')

    def scan_pysam(self,vcf,subset,pysam):
        with pysam.VariantFile(str(vcf)) as v:
            names=list(v.header.samples)
            if set(names)!=set(self.ids):raise ValueError('VCF sample identifiers differ from sample table')
            self.order=np.array([names.index(s) for s in self.ids])
            if set(self.chroms)-set(v.header.contigs):raise ValueError('chosen chromosome absent from VCF header')
            for c,regions_c in subset.items():
                length=v.header.contigs[c].length
                if length is not None and any(b>length for _,b in regions_c):raise ValueError('BED extends past contig length')
            missing={'GT','DP','GQ'}-set(v.header.formats)
            if missing:raise ValueError(f'Missing required FORMAT fields: {sorted(missing)}')
            if v.index is not None:
                for c in self.chroms:
                    for start,end in (subset[c] if subset else [(None,None)]):
                        for r in v.fetch(c,start,end):
                            if start is None or start<=r.pos-1<end:self.observe(c,r)
            else:
                starts={c:[a for a,_ in v] for c,v in subset.items()}
                for r in v:
                    if r.contig not in self.cindex:continue
                    if subset:
                        spans=subset[r.contig];i=bisect.bisect_right(starts.get(r.contig,[]),r.pos-1)-1
                        if i<0 or r.pos-1>=spans[i][1]:continue
                    self.observe(r.contig,r)

    def reuse(self,archive):
        if not (archive/'01_panel/chromosomes').is_dir():raise ValueError('expected the frozen diversity-run root')
        ids={s:i for i,s in enumerate(self.ids)}
        qual={'primary':0,'paired_primary_on_strict':1,'strict':2}
        # These two abbreviations are confined to the existing project archive adapter.
        names={'SX':'Shaanxi','ZJ':'Zhejiang'}
        if not set(self.herds)==set(names.values()):raise ValueError('archive adapter expects the original herd names')
        inputs={}
        for c,chrom in enumerate(self.chroms):
            base=archive/'01_panel/chromosomes'
            f=base/(chrom+'.diversity_samples.tsv');seen=set()
            for r in rows(f):
                j=qual[r['quality']];i=ids[r['sample']]
                if (j,i) in seen or i not in self.ix[names[r['population']]]:raise ValueError('inconsistent archived sample rows')
                seen.add((j,i));self.called[c,j,i]=int(r['called']);self.het[c,j,i]=int(r['het'])
            if len(seen)!=3*len(ids):raise ValueError('incomplete chromosome archive')
            inputs[f.name]=digest(f)
            f=base/(chrom+'.diversity_population_windows.tsv')
            for r in rows(f):
                j=qual[r['quality']];k=self.hidx[names[r['population']]]
                self.n_sites[c,j,k]+=int(r['n_sites']);self.sum_Ho[c,j,k]+=float(r['sum_Ho'])
                self.sum_He[c,j,k]+=float(r['sum_He_unbiased'])
            inputs[f.name]=digest(f)
        return {'archived_source':str(archive.resolve()),'inputs_sha256':inputs}

    def save(self,d):
        write(d/'per_chrom_animal.tsv',['chrom','herd','sample','panel','called','het'],
              ((chrom,h,self.ids[i],p,self.called[c,j,i],self.het[c,j,i]) for c,chrom in enumerate(self.chroms)
                for j,p in enumerate(PANELS) for h,ii in self.ix.items() for i in ii))
        write(d/'per_chrom_herd.tsv',['chrom','herd','panel','n_sites','sum_Ho','sum_He_corrected'],
              ((chrom,h,p,self.n_sites[c,j,k],self.sum_Ho[c,j,k],self.sum_He[c,j,k]) for c,chrom in enumerate(self.chroms)
                for k,h in enumerate(self.herds) for j,p in enumerate(PANELS)))
        called=self.called.sum(0);het=self.het.sum(0);ho=ratio(het,called)
        write(d/'per_animal.tsv',['herd','sample','depth','panel','called','het','Ho'],
              ((h,self.ids[i],self.depth[i],p,called[j,i],het[j,i],ho[j,i]) for h,ii in self.ix.items() for j,p in enumerate(PANELS) for i in ii))
        subsets=np.random.default_rng(SEED)
        splits=[subsets.permutation(len(self.chroms)) for _ in range(100)]
        write(d/'chromosome_partitions.tsv',['rep','left','right'],((r,','.join(self.chroms[i] for i in z[:len(z)//2]),
            ','.join(self.chroms[i] for i in z[len(z)//2:])) for r,z in enumerate(splits)))
        perherd=[];ranked=[];splitrows=[];pairs=[]
        for h,ii in self.ix.items():
            k=self.hidx[h];top={}
            for j,panel in enumerate(PANELS):
                rdepth,ndepth=correlation(ho[j,ii],self.depth[ii]);rs=[]
                for rep,z in enumerate(splits):
                    ix,iy=z[:len(z)//2],z[len(z)//2:]
                    a=ratio(self.het[ix,j].sum(0)[ii],self.called[ix,j].sum(0)[ii])
                    b=ratio(self.het[iy,j].sum(0)[ii],self.called[iy,j].sum(0)[ii])
                    r,n=correlation(a,b);splitrows.append((h,panel,rep,r,n))
                    if np.isfinite(r):rs.append(r)
                ns=self.n_sites[:,j,k].sum()
                obs=self.sum_Ho[:,j,k].sum()/ns if ns else np.nan
                exp=self.sum_He[:,j,k].sum()/ns if ns else np.nan
                perherd.append((h,panel,len(ii),ns,obs,exp,100*(obs-exp),rdepth,ndepth,np.median(rs) if rs else np.nan,len(rs)))
                scores={i:Fraction(int(het[j,i]),int(called[j,i])) for i in ii if called[j,i]}
                top[j]=set()
                if not scores:continue
                order=sorted(scores,key=lambda i:(-scores[i],self.ids[i]))
                nsel=math.ceil(len(order)/5);cut=scores[order[nsel-1]]
                flat=np.array([float(scores[i]) for i in order])
                rank=len(flat)+1-ranks(flat)
                for i,r in zip(order,rank):
                    if scores[i]<cut:break
                    top[j].add(i);ranked.append((h,panel,self.ids[i],float(scores[i]),r,float(cut),nsel))
            for a,b in [(0,2),(0,1),(1,2)]:
                r,n=correlation(ho[a,ii],ho[b,ii])
                pairs.append((h,PANELS[a],PANELS[b],r,n,len(top[a]),len(top[b]),len(top[a]&top[b])))
        write(d/'per_herd.tsv',['herd','panel','n_samples','n_sites','Ho_site_mean','He_corrected_mean','excess_pp','rho_Ho_depth','n_depth_pairs','split_median','n_splits_valid'],perherd)
        write(d/'top20.tsv',['herd','panel','sample','Ho','rank','cutoff_Ho','k'],ranked)
        write(d/'splits.tsv',['herd','panel','rep','rho','n_paired'],splitrows)
        write(d/'pairwise.tsv',['herd','left','right','rho','n_paired','n_top_left','n_top_right','n_top_shared'],pairs)


def main():
    parser=argparse.ArgumentParser(description='按冻结的主/配对/严格口径复算杂合度与场内排名')
    g=parser.add_mutually_exclusive_group(required=True)
    g.add_argument('--vcf',type=Path);g.add_argument('--reuse-project',type=Path)
    parser.add_argument('--samples',type=Path,required=True);parser.add_argument('--contigs',type=Path,required=True)
    parser.add_argument('--bed',type=Path);parser.add_argument('--out',type=Path,required=True)
    a=parser.parse_args()
    if a.out.exists():parser.error('输出目录已存在；请指定新目录')
    if a.reuse_project and a.bed:parser.error('归档模式仅支持按整条染色体读取')
    chroms=[s.strip() for s in a.contigs.read_text(encoding='utf-8-sig').splitlines() if s.strip() and not s.startswith('#')]
    if len(chroms)<2 or len(set(chroms))!=len(chroms):parser.error('需至少两条互异的常染色体')
    tallies=Tallies(chroms,sample_map(a.samples))
    info=tallies.scan(a.vcf,a.bed) if a.vcf else tallies.reuse(a.reuse_project)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=a.out.parent) as tmp:
        stage=Path(tmp)/'result';stage.mkdir()
        tallies.save(stage)
        info.update(numpy=np.__version__,python=sys.version.split()[0],script_sha256=digest(Path(__file__)),samples_sha256=digest(a.samples),
                    contigs=chroms,samples=len(tallies.ids),herds=tallies.herds,seed=SEED)
        (stage/'run.json').write_text(json.dumps(info,indent=2,ensure_ascii=False),encoding='utf-8')
        if a.out.exists():raise FileExistsError(a.out)
        stage.rename(a.out)
    print(str(a.out.resolve()))


if __name__=='__main__':main()

