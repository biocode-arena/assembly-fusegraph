#!/usr/bin/env python3
import csv,gzip,itertools,os,pathlib,struct,subprocess,sys,tempfile,time

def main():
    if len(sys.argv)!=4:
        sys.exit('usage: run.sh manifest.tsv output.fa threads')
    started=time.monotonic()
    manifest=pathlib.Path(sys.argv[1]).resolve(); output=pathlib.Path(sys.argv[2]).resolve()
    threads=max(1,int(sys.argv[3])); root=pathlib.Path(__file__).resolve().parent
    output.parent.mkdir(parents=True,exist_ok=True)
    rows=list(csv.DictReader(manifest.open(),delimiter='\t'))
    if not rows: raise RuntimeError('empty manifest')
    with tempfile.TemporaryDirectory(prefix='assembly-',dir=os.getcwd()) as td:
        products=[]
        for si,row in enumerate(rows):
            tech=row['tech'].strip().lower(); hp=tech=='ont'
            if tech not in ('illumina','ont','hifi'): raise ValueError('unsupported technology: '+tech)
            packed=pathlib.Path(td)/f'reads{si}.bin'; bases=n=0
            files=[manifest.parent/fn for fn in row['files'].split(',')]
            def records(path):
                op=gzip.open if str(path).endswith('.gz') else open
                with op(path,'rb') as f:
                    while True:
                        head=f.readline()
                        if not head: break
                        seq=f.readline().strip().upper(); f.readline(); qual=f.readline().strip()
                        if len(seq)!=len(qual): raise ValueError('invalid FASTQ quality length')
                        yield seq,qual
            if tech=='illumina' and len(files)==2 and os.environ.get('ASM_PAIR','1')=='1':
                pairraw=pathlib.Path(td)/f'pairs{si}.bin'
                with pairraw.open('wb',buffering=8*1024*1024) as out:
                    for pair in itertools.zip_longest(records(files[0]),records(files[1])):
                        if None in pair: raise ValueError('unequal paired FASTQ record counts')
                        for seq,qual in pair:
                            out.write(struct.pack('<I',len(seq)));out.write(seq);out.write(qual)
                            bases+=len(seq);n+=1
                subprocess.run([str(root/'preprocess'),str(pairraw),str(packed),str(threads)],check=True)
                pairraw.unlink()
            else:
                with packed.open('wb',buffering=8*1024*1024) as out:
                    for path in files:
                        for seq,qual in records(path):
                            if tech=='illumina':
                                end=len(seq)
                                while end>40 and qual[end-1]<43: end-=1
                                seq=seq[:end]
                            if len(seq)<31: continue
                            out.write(struct.pack('<I',len(seq)));out.write(seq)
                            bases+=len(seq);n+=1
            print(f'[{row["sample"]}] {n} reads, {bases} bases; technology={tech}',file=sys.stderr,flush=True)
            def native(k,source,dest,correct=False):
                if k<15 or k>63 or k%2==0: raise ValueError('k must be odd and between 15 and 63')
                binary='assembler_wide' if k>31 else 'assembler'
                minimum=os.environ.get('ASM_MIN','1' if tech=='illumina' else '2')
                command=[str(root/binary),str(source),str(dest),str(threads),str(k),str(int(hp)),minimum]
                if correct: command.append('correct')
                subprocess.run(command,check=True)
            def size_fasta(path):
                with path.open() as handle:
                    return sum(len(line.strip()) for line in handle if not line.startswith('>'))
            product=pathlib.Path(td)/f'contigs{si}.fa'
            corrected=pathlib.Path(str(packed)+'.corrected')
            correction=tech=='illumina' and os.environ.get('ASM_CORRECT','1')=='1'
            if 'ASM_K' in os.environ:
                native(int(os.environ['ASM_K']),packed,product,correction)
            else:
                p31=pathlib.Path(td)/f'k31_{si}.fa'
                native(31,packed,p31,correction)
                paths=[p31]
                if os.environ.get('ASM_MULTI','1')!='0':
                    source=corrected if corrected.exists() else packed
                    p63=pathlib.Path(td)/f'k63_{si}.fa'
                    native(63,source,p63)
                    paths.append(p63)
                if len(paths)>1:
                    subprocess.run([str(root/'fuse'),str(product),*map(str,paths)],check=True)
                else:
                    p31.rename(product)
            if corrected.exists(): corrected.unlink()
            products.append(product)
            packed.unlink()
        with output.open('w') as out:
            for si,p in enumerate(products):
                for line in p.open():
                    if line.startswith('>'): line='>sample'+str(si)+'_'+line[1:]
                    out.write(line)
    print(f'Assembly completed in {time.monotonic()-started:.2f} s',file=sys.stderr,flush=True)
if __name__=='__main__': main()
