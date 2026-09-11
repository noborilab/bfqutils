#!/usr/bin/env python3
from pathlib import Path
import argparse,gzip,random,subprocess,time,json,statistics,tempfile,hashlib

parser=argparse.ArgumentParser(description="Compare two bfqutils builds on deterministic quality-trimming workloads.")
parser.add_argument("baseline", type=Path)
parser.add_argument("candidate", type=Path)
parser.add_argument("--output", type=Path, required=True)
args=parser.parse_args()
binaries={"baseline":args.baseline.resolve(), "candidate":args.candidate.resolve()}
workspace=Path(__file__).resolve().parents[1]
temporary=tempfile.TemporaryDirectory(prefix="bfq-quality-bench-")
p=Path(temporary.name); rng=random.Random(197)
for mate in [1,2]:
    data=gzip.decompress((workspace/f'test/fixtures/testR{mate}.fq.gz').read_bytes())
    (p/f'fixture{mate}.fq').write_bytes(data*800)
adapter='AGATCGGAAGAGCACACGTCTGAACTCCAGTCA'; trans=str.maketrans('ACGT','TGCA')
with (p/'mixed1.fq').open('w') as f1,(p/'mixed2.fq').open('w') as f2:
    for i in range(100000):
        insert=''.join(rng.choices('ACGT',k=rng.randint(30,300)))
        for mate,f,seq in [(1,f1,insert),(2,f2,insert.translate(trans)[::-1])]:
            seq=(seq+adapter*5)[:150]
            q=''.join(chr(x+33) for x in rng.choices(range(25,41),k=150))
            tail=rng.randrange(1,51) if rng.random()<0.5 else 0
            if tail: q=q[:-tail]+''.join(chr(x+33) for x in rng.choices(range(2,16),k=tail))
            f.write(f'@read{i} {mate}:N:0:1\n{seq}\n+\n{q}\n')
for dataset in ['fixture','mixed']:
    for mate in [1,2]:
        f=p/f'{dataset}{mate}.fq'
        (p/(f.name+'.gz')).write_bytes(gzip.compress(f.read_bytes(),compresslevel=6))
results=[]
with open('/dev/null','wb') as sink:
    for dataset in ['fixture','mixed']:
        for cmd in ['merge','trimse','trimpe']:
            for gz in [False,True]:
                timings={v:[] for v in binaries}
                # Verify complete output before timing; use ordinary files for
                # paired outputs so this also works in restricted environments.
                signatures=[]
                for executable in binaries.values():
                    outputs=[p/'out.fq'] if cmd!='trimpe' else [p/'out1.fq',p/'out2.fq',p/'singletons.fq']
                    command=[str(executable),cmd]+(['-z'] if gz else [])
                    if cmd=='trimpe': command+=['-1',str(outputs[0]),'-2',str(outputs[1]),'-s',str(outputs[2])]
                    command+=[str(p/f'{dataset}1.fq.gz')]
                    if cmd!='trimse': command+=[str(p/f'{dataset}2.fq.gz')]
                    with (p/'out.fq').open('wb') as output:
                        completed=subprocess.run(command,stdout=output,stderr=subprocess.PIPE,check=True)
                    hashes=[]
                    for output in outputs:
                        data=output.read_bytes()
                        if gz: data=gzip.decompress(data)
                        hashes.append(hashlib.sha256(data).hexdigest())
                    signatures.append((hashes,completed.stderr))
                if signatures[0]!=signatures[1]:
                    raise RuntimeError(f"Output or summary differs for {dataset}/{cmd}/gzip={gz}")
                for trial in range(4):
                    variants=list(timings); rng.shuffle(variants)
                    for v in variants:
                        command=[str(binaries[v]),cmd,'-q']+(['-z'] if gz else [])
                        if cmd=='trimpe': command+=['-1','/dev/null','-2','/dev/null']
                        command += [str(p/f'{dataset}1.fq.gz')]
                        if cmd!='trimse': command += [str(p/f'{dataset}2.fq.gz')]
                        start=time.perf_counter(); subprocess.run(command,stdout=sink,stderr=subprocess.PIPE,check=True)
                        if trial: timings[v].append(time.perf_counter()-start)
                row={'dataset':dataset,'command':cmd,'gzip_input':True,'gzip_output':gz,'seconds':timings,'median':{v:statistics.median(t) for v,t in timings.items()},'output_and_summary_match':True}
                results.append(row); print(json.dumps(row),flush=True)
                args.output.write_text(json.dumps(results,indent=2)+'\n')
temporary.cleanup()
