#!/usr/bin/env python3
"""Audit completed measurements against the agreed IO migration acceptance gates."""
import argparse
import hashlib
import json
from pathlib import Path


def digest(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    parser.add_argument('--project',type=Path,required=True)
    args=parser.parse_args();work=args.work.resolve();root=args.project.resolve()
    state=json.loads((work/'measurements/state.json').read_text())
    errors=[];checks=[]
    def require(ok,description):
        checks.append({'check':description,'passed':bool(ok)})
        if not ok:errors.append(description)
    require(state.get('status')=='finished-full','Full benchmark finished successfully')
    expected={(size,layout,engine,threads) for size in ('subset','full') for layout in ('se','pe')
              for engine in ('baseline','candidate','nustar') for threads in ((1,32) if size=='subset' else (32,))}
    actual={(r['size'],r['layout'],r['engine'],r['threads']) for r in state['runs']}
    require(actual==expected and len(state['runs'])==len(expected),'Exactly the agreed 18 single-round cells; no full single-thread run')
    measurements={}
    deleted={Path(x['path']).name:x for x in state.get('cleanup',[]) if x['deleted']}
    for r in state['runs']:
        key=r['key'];measurements[(r['size'],r['layout'],r['engine'],r['threads'])]=r
        require(r['exit']==0 and r.get('validated_structure'),key+': successful run and complete SAM scan')
        require(r.get('reported_reads')==(10000000 if r['size']=='subset' else 535736296),key+': exact input count')
        require(r.get('mapping_seconds',0)>0 and r['wall_seconds']>=r.get('mapping_seconds',float('inf')),key+': positive processing time within process time')
        meta=work/'measurements'/f'{key}.body.json';header=work/'measurements'/f'{key}.header'
        if meta.exists() and header.exists():
            body=json.loads(meta.read_text())
            require(body==r.get('sam') and body['records']==r.get('reported_records'),key+': independently scanned record count')
            removal=deleted.get(key+'.Aligned.out.sam',{})
            require(removal.get('bytes')==body['body_bytes']+header.stat().st_size,key+': complete SAM removed after validation')
        else:require(False,key+': missing scanned evidence')
    comparisons={(x['left'],x['right']):x for x in state['checks']}
    require(len(comparisons)==10 and len(state['checks'])==10,'Exactly ten complete output comparisons')
    for layout in ('se','pe'):
        baseline=f'subset-{layout}-t1-baseline'
        pairs=[(baseline,f'subset-{layout}-t32-baseline'),(baseline,f'subset-{layout}-t1-candidate'),
               (baseline,f'subset-{layout}-t32-candidate'),(f'subset-{layout}-t1-nustar',f'subset-{layout}-t32-nustar'),
               (f'full-{layout}-t32-baseline',f'full-{layout}-t32-candidate')]
        for pair in pairs:
            c=comparisons.get(pair,{})
            require(c.get('equal') and c.get('sam_equal') and c.get('sq_equal') and c.get('sj_equal') and not c.get('statistics_differences'),str(pair)+': full exact SAM multiset, SQ, SJ and non-time statistics')
            if c:
                left=next((r for r in state['runs'] if r['key']==pair[0]),{})
                require(c.get('compared_body_bytes')==left.get('sam',{}).get('body_bytes'),str(pair)+': comparison covered entire body')
        speeds={}
        for engine in ('candidate','nustar'):
            a=measurements.get(('subset',layout,engine,1));b=measurements.get(('subset',layout,engine,32))
            if a and b and a.get('mapping_seconds') and b.get('mapping_seconds'):speeds[engine]=a['mapping_seconds']/b['mapping_seconds']
        require(len(speeds)==2 and speeds['candidate']/speeds['nustar']>=.95,layout+': measured scaling at least 95% of NuSTAR')
    before=json.loads((work/'source-before.json').read_text())
    protected=('annotation/','common/','index/','pipeline/','profiling/','reference/','sam/','seed_search/','selection/','splice_junction/','statistics/','stitching/','window/')
    original={name:h for name,h in before.items() if name.startswith(protected)}
    current={str(p.relative_to(root)):digest(p) for area in protected for p in (root/area).rglob('*') if p.is_file()}
    require(current==original,'All non-IO/thread modules remain byte-identical, with no additions or removals')
    preparation=('reads/prepare.hpp','reads/prepare_config.hpp','reads/model.hpp','reads/fastq_prepare.hpp','reads/fastq_prepare.cpp')
    require(all(digest(root/name)==before[name] for name in preparation),'Read preparation interfaces and implementation remain byte-identical')
    candidate=json.loads((work/'candidate-source.json').read_text())
    require(all((root/name).is_file() and digest(root/name)==h for name,h in candidate.items()),'Current IO/runtime/CLI source matches the measured candidate snapshot')
    nustar_original=json.loads((work/'nustar-source-original.json').read_text())
    require(all((root.parent/'NuSTAR'/name).is_file() and digest(root.parent/'NuSTAR'/name)==h
                for name,h in nustar_original.items()),'Original NuSTAR source remains unchanged')
    for name,b in state['binaries'].items():require(digest(Path(b['path']))==b['sha256'],name+': preserved measured executable hash')
    require(digest(root/'build/krinon-refactored')==state['binaries']['candidate']['sha256'],'Product executable equals measured candidate')
    for p,meta in state['inputs'].items():
        st=Path(p).stat();require(st.st_size==meta['bytes'] and st.st_mtime_ns==meta['mtime_ns'],p+': original input identity preserved')
    for name,index in state['indices'].items():
        for file,meta in index['files'].items():
            p=Path(index['path'])/file;st=p.stat()
            require(st.st_size==meta['bytes'] and st.st_mtime_ns==meta['mtime_ns'] and str(p.resolve())==meta['path'],name+'/'+file+': index identity preserved')
    follow=work/'followup-state.json'
    completed=json.loads(follow.read_text())['steps'] if follow.exists() else []
    for name in ('final-release-build','final-release-tests','final-asan-build','final-asan-tests','final-tsan-build','final-tsan-tests'):
        require(any(x['name']==name and x.get('exit')==0 for x in completed),name+': succeeded after strengthened tests')
        if name.endswith('-tests'):
            log=work/(name+'.log')
            require(log.exists() and '100% tests passed, 0 tests failed' in log.read_text(),name+': complete passing test log')
    for name in ('io-faults-asan','io-faults-tsan'):
        log=work/(name+'.log')
        require(log.exists() and '100% tests passed, 0 tests failed' in log.read_text() and
                'io_faults_test' in log.read_text(),name+': syscall fault paths checked under sanitizer')
    comparator_log=work/'sam-multiset-tests.log'
    require(comparator_log.exists() and 'Ran 6 tests' in comparator_log.read_text() and
            '2: OK' in comparator_log.read_text() and 'skipped' not in comparator_log.read_text(),
            'All six exact SAM comparator regressions executed without skips')
    remnants=[p for pattern in ('*.Aligned.out.sam','*.body.zst','*.sort-tmp') for p in (work/'measurements').glob(pattern)]
    require(not remnants,'No generated SAM, compressed comparison body or sort workspace remains')
    result={'complete':not errors,'checks':checks,'failures':errors}
    (work/'acceptance-audit.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'complete':not errors,'checks':len(checks),'failures':errors},indent=2))
    raise SystemExit(bool(errors))

if __name__=='__main__':main()
