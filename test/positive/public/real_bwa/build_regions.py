#!/usr/bin/env python3
"""Generate expected pairalign MSAs for the real BWA demo BAM with gofasta v1.2.3."""
import os, re, subprocess, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parents[2]))
from gofasta_cache import GofastaCacheError, run_gofasta_cached
ROOT=Path(__file__).resolve().parent
GOFASTA=os.environ.get('GOFASTA') or None

def span(cigar):
    return sum(int(n) for n,op in re.findall(r'(\d+)([MIDNSHP=X])',cigar) if op in 'MDN=X')

def overlap_ids(start,end):
    ids=set()
    for line in open(ROOT/'source.sam'):
        if line.startswith('@'): continue
        f=line.rstrip('\n').split('\t')
        if len(f)<11: continue
        flag=int(f[1]); pos=int(f[3]); s=span(f[5])
        if not (flag & (4|256|2048)) and pos<=end and pos+s-1>=start:
            ids.add(f[0])
    return ids

def filter_files(prefix, ids):
    tsv=Path(str(prefix)+'.tsv'); fa=Path(str(prefix)+'.fa')
    rows=[]
    for line in tsv.read_text().splitlines()[1:]:
        if not line: continue
        q,qs,rs=line.split('\t')
        if q in ids: rows.append((q,qs,rs))
    with open(tsv,'w') as o:
        o.write('query_id\tAligned_Sequence\tReference_Sequence\n')
        for q,qs,rs in rows: o.write(f'{q}\t{qs}\t{rs}\n')
    with open(fa,'w') as o:
        for q,qs,rs in rows:
            o.write('>ref\n'+rs+'\n>'+q+'\n'+qs+'\n')

def main():
    for line in (ROOT/'regions.tsv').read_text().splitlines()[1:]:
        if not line.strip(): continue
        start,end,small,note=line.split('\t')
        name=f'real_bwa_{start}_{end}'
        raw=ROOT/'expected'/f'{name}.fa'
        try:
            result=run_gofasta_cached(
                'positive/real_bwa', name,
                ['sam','toPairAlign','-s',str(ROOT/'source.sam'),'-r',str(ROOT/'ref/ref.fa'),'--start',start,'--end',end,'-o','stdout'],
                {'sam': ROOT/'source.sam', 'ref': ROOT/'ref/ref.fa'},
                {'subcommand':'sam_toPairAlign','start':start,'end':end},
                gofasta=GOFASTA,
            )
        except GofastaCacheError as exc:
            raise SystemExit(str(exc))
        raw.write_text(result.stdout)
        prefix=ROOT/'expected'/name
        subprocess.run([sys.executable,str(ROOT.parent/'gofasta/parse_gofasta.py'),str(raw),str(prefix)],check=True)
        filter_files(prefix, overlap_ids(int(start),int(end)))
        print('built',name)

if __name__=='__main__': main()
