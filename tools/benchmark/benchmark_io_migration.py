#!/usr/bin/env python3
"""Sequential SE/PE IO migration benchmark, exact output checks, owned-file cleanup.

1/32 threads on the existing first 10M pairs; only 32 threads on all human reads.
Every cell runs once. Full SAM multiset comparison uses compressed external sort,
never a Python list of records. Restarting reuses completed cells with identical
binaries. All timestamps, validation and cleanup are persisted in state.json.
"""
import argparse
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import time
from benchmark_se_sam import numeric_statistics


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def identity(path):
    st = path.stat()
    return {'path': str(path.resolve()), 'bytes': st.st_size, 'mtime_ns': st.st_mtime_ns}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ('root', 'work', 'baseline', 'candidate', 'nustar'):
        parser.add_argument('--'+key, type=Path, required=True)
    parser.add_argument('--phase', choices=['subset', 'full', 'all'], default='all')
    args = parser.parse_args()
    root, work = args.root.resolve(), args.work.resolve()
    work.mkdir(parents=True, exist_ok=True)
    sort_program=None
    for name in ('gnusort','gsort','sort'):
        executable=shutil.which(name)
        if executable and 'GNU coreutils' in subprocess.check_output([executable,'--version'],text=True):
            sort_program=executable;break
    if not sort_program:raise RuntimeError('GNU sort required for byte-bounded compressed external sorting')
    programs = {k: getattr(args,k).resolve() for k in ('baseline','candidate','nustar')}
    binaries = {k: {'path':str(p),'sha256':sha(p)} for k,p in programs.items()}
    index = {'baseline': root/'KrinonRefactored/build/krinon-port/human-native-index-v3',
             'candidate': root/'KrinonRefactored/build/krinon-port/human-native-index-v3',
             'nustar': root/'NuSTAR/build/defensive-check-cleanup/full-sam/human-after-index'}
    reads = {'subset':[root/f'KrinonRefactored/build/krinon-port/human-mate{m}-10m.fastq' for m in (1,2)],
             'full':[root/f'data/fastq/SRR21781765_{m}.fastq' for m in (1,2)]}
    manifest = {str(p): identity(p) for paths in reads.values() for p in paths}
    state_path = work/'state.json'
    if state_path.exists():
        state = json.loads(state_path.read_text())
        if state['binaries'] != binaries or state['inputs'] != manifest:
            raise RuntimeError('Inputs or binaries changed; use a new work directory')
    else:
        state = {'binaries':binaries, 'inputs':manifest, 'indices':{}, 'runs':[], 'checks':[], 'cleanup':[],
                 'rounds':1, 'affinity':sorted(os.sched_getaffinity(0)),
                 'machine':subprocess.check_output(['lscpu'],text=True),
                 'method':'One run per cell; serial, no cache eviction or CPU pinning. Subset input/index '
                          'pre-read before each run. Processing wall includes input preparation through '
                          'SAM close and SJ/statistics finalization; excludes index loading and teardown. '
                          'Full dataset is never measured with one thread. Validation/sorting is untimed.'}
        for name, directory in index.items():
            state['indices'][name] = {'path':str(directory), 'files':{p.name:identity(p) for p in directory.iterdir() if p.is_file()}}

    def save():
        state['updated_utc'] = time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime())
        temporary=work/'state.tmp.json';temporary.write_text(json.dumps(state,indent=2)+'\n');temporary.replace(state_path)
    def stage(name):
        state['current']=name;save();print(name,flush=True)
    def remove(path):
        if not path.exists():return
        if path.parent!=work or path.is_symlink():raise RuntimeError('Unsafe cleanup path: '+str(path))
        size=path.stat().st_size
        path.unlink();state['cleanup'].append({'path':str(path),'bytes':size,'deleted':True});save()
    def row_for(key):
        return next((r for r in state['runs'] if r['key']==key),None)
    def canonical(key):return work/(key+'.body.zst')
    def check_pair(left,right):
        if any(c['left']==left and c['right']==right and c['equal'] for c in state['checks']):return
        stage('compare '+left+' / '+right)
        h=lambda key:[x for x in (work/(key+'.header')).read_text().splitlines() if x.startswith('@SQ\t')]
        equal=h(left)==h(right); total=0; digest=hashlib.sha256(); mismatch=None
        procs=[subprocess.Popen(['zstd','-q','-dc',str(canonical(k))],stdout=subprocess.PIPE) for k in (left,right)]
        try:
            while True:
                a,b=[p.stdout.read(8<<20) for p in procs]
                if a!=b:
                    equal=False
                    if mismatch is None:
                        at=next((i for i,(x,y) in enumerate(zip(a,b)) if x!=y),min(len(a),len(b)))
                        mismatch={'offset':total+at,'left':a[max(0,at-200):at+200].decode(errors='replace'),'right':b[max(0,at-200):at+200].decode(errors='replace')}
                if not a and not b:break
                digest.update(a);total+=len(a)
            for p in procs:
                p.stdout.close()
                if p.wait()!=0:raise RuntimeError('zstd comparison failed')
        finally:
            for p in procs:
                if p.poll() is None:p.kill();p.wait()
        sj_equal=(work/(left+'.SJ.out.tab')).read_bytes()==(work/(right+'.SJ.out.tab')).read_bytes()
        sa=numeric_statistics(work/(left+'.Log.final.out'));sb=numeric_statistics(work/(right+'.Log.final.out'))
        differences={k:[sa.get(k),sb.get(k)] for k in sa.keys()|sb.keys() if sa.get(k)!=sb.get(k)}
        result={'left':left,'right':right,'sam_equal':equal,'sq_equal':h(left)==h(right),
                'sj_equal':sj_equal,'statistics_differences':differences,'compared_body_bytes':total,
                'canonical_sha256':digest.hexdigest(),'first_difference':mismatch,
                'equal':equal and sj_equal and not differences}
        state['checks'].append(result);save()
        if not result['equal']:raise RuntimeError('Output changed: '+left+' / '+right)

    def prepare_output(row, sorted_body=True):
        key=row['key'];sam=work/(key+'.Aligned.out.sam');body=canonical(key)
        if row.get('validated_structure'):return
        stage('validate/sort '+key)
        temp=work/(key+'.sort-tmp');temp.mkdir(exist_ok=True)
        log=work/(key+'.validation.stderr')
        processes=[]
        try:
            with log.open('wb') as err:
                extract=subprocess.Popen([str(work/'extract-sam'),str(sam),str(work/(key+'.header')),str(work/(key+'.body.json'))],stdout=subprocess.PIPE if sorted_body else subprocess.DEVNULL,stderr=err)
                processes.append(extract)
                if sorted_body:
                    sort=subprocess.Popen([sort_program,'--parallel=8','-S','4194304K','--compress-program='+str(work/'sort-compressor'),'-T',str(temp)],stdin=extract.stdout,stdout=subprocess.PIPE,stderr=err,env={**os.environ,'LC_ALL':'C'})
                    processes.append(sort);extract.stdout.close()
                    with body.open('wb') as output:
                        compress=subprocess.Popen(['zstd','-q','-1','-T4','-c'],stdin=sort.stdout,stdout=output,stderr=err)
                        processes.append(compress);sort.stdout.close()
                        statuses=[p.wait() for p in processes]
                else:statuses=[extract.wait()]
            if any(statuses):raise RuntimeError('SAM validation/sort failed: '+str(statuses))
            row['sam']=json.loads((work/(key+'.body.json')).read_text())
            if row['sam']['records']!=row['reported_records']:raise RuntimeError('SAM count differs from program report')
            row['validated_structure']=True;save();remove(sam)
        finally:
            for p in processes:
                if p.poll() is None:p.kill();p.wait()
            shutil.rmtree(temp,ignore_errors=True)

    def measure(size,layout,threads,engine):
        key=f'{size}-{layout}-t{threads}-{engine}'
        existing=row_for(key)
        if existing and existing.get('exit')==0:
            prepare_output(existing,not(size=='full' and engine=='nustar'));return key
        if existing:raise RuntimeError('Failed run exists; inspect before retry: '+key)
        stage('warmup '+key)
        selected=reads[size][:1 if layout=='se' else 2]
        if size=='subset':
            for p in [*selected,*sorted(index[engine].iterdir())]:
                if p.is_file():
                    with p.open('rb') as f:
                        while f.read(16<<20):pass
        if shutil.disk_usage(work).free < (600 if size=='full' else 25)*(1<<30):
            raise RuntimeError('Insufficient workspace free space')
        command=[str(programs[engine]),'--genomeDir',str(index[engine]),'--readFilesIn',*map(str,selected),
                 '--runThreadN',str(threads),'--outSAMtype','SAM','--outSAMunmapped','Within',
                 '--outSAMorder','Paired','--io-backend','mmap' if engine=='baseline' else 'pread',
                 '--profile-runtime','--outFileNamePrefix',str(work/(key+'.'))]
        if engine!='nustar':command+=['--seed-backend','krinon','--window-backend','krinon','--stitch-backend','krinon']
        stage('measure '+key)
        with (work/(key+'.stdout')).open('w') as out,(work/(key+'.stderr')).open('w') as err:
            start=time.monotonic();proc=subprocess.Popen(command,stdout=out,stderr=err)
            state['child_pid']=proc.pid;save()
            _,status,usage=os.wait4(proc.pid,0);proc.returncode=os.waitstatus_to_exitcode(status)
            wall=time.monotonic()-start
        state.pop('child_pid',None)
        row={'key':key,'size':size,'layout':layout,'threads':threads,'engine':engine,'command':command,
             'wall_seconds':wall,'exit':proc.returncode,'rss_kib':usage.ru_maxrss,
             'user_seconds':usage.ru_utime,'system_seconds':usage.ru_stime}
        state['runs'].append(row);save()
        if proc.returncode:raise RuntimeError('Aligner failed: '+key)
        text=(work/(key+'.stderr')).read_text()
        row['mapping_seconds']=float(re.search(r'mapping_wall_seconds=([\d.eE+-]+)',text)[1])
        row['reported_records']=int(re.search(r'sam_records=(\d+)',text)[1])
        row['reported_reads']=int(re.search(r'(?:reads|pairs)=(\d+)',text)[1])
        if row['reported_reads']!=(10000000 if size=='subset' else 535736296):raise RuntimeError('Wrong input count')
        save();print(key,row['mapping_seconds'],row['wall_seconds'],flush=True)
        prepare_output(row,not(size=='full' and engine=='nustar'))
        return key

    save()
    with (root/'GitHubAction/benchmark.lock').open('r+') as lock:
        stage('waiting for benchmark lock');fcntl.flock(lock,fcntl.LOCK_EX)
        subprocess.run(['c++','-O3','-std=c++20',str(Path(__file__).with_name('extract_sam_body.cpp')),'-o',str(work/'extract-sam')],check=True)
        wrapper=work/'sort-compressor';wrapper.write_text('#!/bin/sh\nexec zstd -q -1 -T1 -c "$@"\n');wrapper.chmod(0o700)
        state['tool_sha256']={p.name:sha(p) for p in (Path(__file__),Path(__file__).with_name('extract_sam_body.cpp'),work/'extract-sam')};save()
        try:
            for size in ('subset','full'):
                if args.phase not in ('all',size):continue
                for layout in ('se','pe'):
                    baseline=measure(size,layout,1 if size=='subset' else 32,'baseline')
                    if size=='subset':
                        other=measure(size,layout,32,'baseline');check_pair(baseline,other);remove(canonical(other))
                        other=measure(size,layout,1,'candidate');check_pair(baseline,other);remove(canonical(other))
                    other=measure(size,layout,32,'candidate');check_pair(baseline,other);remove(canonical(other));remove(canonical(baseline))
                    if size=='subset':
                        n=measure(size,layout,1,'nustar');other=measure(size,layout,32,'nustar');check_pair(n,other);remove(canonical(n));remove(canonical(other))
                    else:measure(size,layout,32,'nustar')
            state['scaling']={}
            for layout in ('se','pe'):
                values={}
                for engine in programs:
                    one=row_for(f'subset-{layout}-t1-{engine}');many=row_for(f'subset-{layout}-t32-{engine}')
                    if one and many:values[engine]=one['mapping_seconds']/many['mapping_seconds']
                if len(values)==3:state['scaling'][layout]={**values,'relative':values['candidate']/values['nustar'],'pass_95pct':values['candidate']/values['nustar']>=.95}
            state['status']='finished-'+args.phase;stage(state['status'])
        except BaseException as error:
            state['status']='failed';state['error']=repr(error);save();raise
        finally:
            # Only files generated by this runner; retain small failure evidence.
            for p in work.glob('*.Aligned.out.sam'):remove(p)
            if state.get('status')=='failed':
                for p in work.glob('*.body.zst'):remove(p)
            save()

if __name__=='__main__':main()
