"""Interface smoke tests only. All observations fabricated. No external accuracy claim."""
import subprocess as sub, random
from readlink_call import *

def cli(sp,root,*args,mode='auto',bad=False):
    out=tmp/'pred.tsv'
    run=sub.run([sys.executable,str(ROOT/'readlink_call.py'),'--species',sp,'--sample','toy',
                 '--db-root',str(root),'--mode',mode,'--out',str(out),*map(str,args)],
                capture_output=True,universal_newlines=True)
    if bad:
        assert run.returncode==2 and not out.exists(),run.stderr
        return
    assert run.returncode==0,run.stderr
    with out.open() as fh:rows=list(csv.DictReader(fh,delimiter='\t'))
    out.unlink()
    assert all(r['transfer']=='unvalidated_scheme' and r['requested_mode']==mode for r in rows)
    return rows

def fake(sp,root,bam,trim):
    sp,root=prepare(sp,root)
    loci,_=layout(sp,root)
    chrom=sorted(set(v[0] for v in loci))
    records=[]
    for j,(ch,l,r,ori,targets) in enumerate(loci):
        if j<trim:continue
        for rep in range(10):
            a=pysam.AlignedSegment()
            a.query_name='s%d_%d'%(j,rep)
            a.query_sequence=('A' if ori=='forward' else 'T')*(r-l)
            a.reference_id=chrom.index(ch);a.reference_start=l
            a.mapping_quality=60;a.cigar=[(0,r-l)]
            records.append(a)
    with pysam.AlignmentFile(str(bam),'wb',header={'SQ':[{'SN':v,'LN':10000000} for v in chrom]}) as fh:
        for a in sorted(records,key=lambda r:(r.reference_id,r.reference_start)):fh.write(a)
    pysam.index(str(bam))
    return len(loci)
def toy(root,reverse):
    d=root/'toy4';d.mkdir(parents=True)
    pos=[(i+20,i+40) for i in [100,500,900,1300]]
    (d/'gene_directions.tsv').write_text('contig\tstart\tend\tdirection\n'+''.join('c\t%d\t%d\t%s\n'%(l,r,'reverse' if reverse else 'forward') for l,r in pos))
    (d/'all_ST.pos').write_text(''.join('c\t%d\tA\n'%p for pair in pos for p in pair))
    (d/'final_matrix.tsv').write_text('ST'+''.join('\tc_%d_A'%p for pair in pos for p in pair)+'\nST_1'+'\t1'*8+'\nST_2'+'\t0'*8+'\n')
    rng=random.Random(34)
    seq=[rng.choice('ACGT') for i in range(1850)]
    for pair in pos:
        for p in pair:seq[p-1]='A'
    seq=''.join(seq)
    (d/'ref.fna').write_text('>c\n'+seq+'\n')
    if reverse:return
    sub.run(['bwa','index',str(d/'ref.fna')],check=True,stderr=sub.DEVNULL)
    with (root/'a.fq').open('w') as a,(root/'b.fq').open('w') as b:
        for idx in range(40):
            start=pos[idx%4][0]-50
            for out,s in [(a,seq[start:start+100]),(b,seq[start+170:start+270].translate(str.maketrans('ACGT','TGCA'))[::-1])]:
                print('@r%d'%idx,s,'+','I'*100,sep='\n',file=out)

if __name__=='__main__':
    dbroot=Path(sys.argv[1])
    with tempfile.TemporaryDirectory() as temp:
        tmp=Path(temp);bam=tmp/'toy.bam'
        for sp in ['salmonella','mitis','sepid','paer','kox','ecoli8']:
            for trim in (0,1):
                n=fake(sp,dbroot,bam,trim)
                rows=cli(sp,dbroot,'--bam',bam)
                assert rows[0]['scheme']==schemes.canonical(sp)
                assert int(rows[0]['covered_loci'])==n-trim
                assert abs(sum(float(r['relative_abundance']) for r in rows)-1)<1e-8
                if trim:assert rows[0]['gate_reason']=='missing_locus'
            print('PASS',sp,n,'full + partial indexed BAM')
        a,b=tmp/'a',tmp/'b'
        toy(a,False);toy(b,True)
        fake('toy4',a,bam,0)
        rows=cli('toy4',a,'--fastq',a/'a.fq',a/'b.fq')
        assert rows[0]['ranking_mode']=='linked' and rows[0]['covered_loci']=='4',rows
        print('PASS toy FASTQ',rows[0]['ranking_mode'])
        one=call_bam('toy4','toy',bam,a)
        two=call_bam('toy4','toy',bam,b)
        assert one[0]['reference_id']!=two[0]['reference_id'] and one[0]['ST']!=two[0]['ST']
        for mode in ('fixed','linked'):
            assert cli('toy4',a,'--bam',bam,mode=mode)[0]['ST']==one[0]['ST']
        fake('toy4',a,bam,4)
        assert cli('toy4',a,'--bam',bam)[0]['status']=='no_coverage'
        cli('../toy4',a,'--bam',bam,bad=True)
        cli('absent',a,'--bam',bam,bad=True)
        (tmp/'Salmonella_enterica').mkdir()
        (tmp/'Salmonella_enterica/all_ST.pos').write_text('wrong')
        cli('sen',tmp,'--bam',bam,bad=True)
        (a/'toy4/gene_directions.tsv').write_text('header\nc 120 140 bad\n')
        cli('toy4',a,'--bam',bam,bad=True)
        print('PASS root switch, forced modes, empty, bad scheme, checksum and invalid reference')
