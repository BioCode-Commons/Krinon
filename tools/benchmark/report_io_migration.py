#!/usr/bin/env python3
"""Report the measured I/O migration results for the recorded configurations."""
import argparse
import json
from pathlib import Path


def render(work):
    source=work/'measurements/state.json'
    state=json.loads(source.read_text())
    rows=state['runs']
    def find(size,layout,engine,threads):
        return next((r for r in rows if (r['size'],r['layout'],r['engine'],r['threads'])==(size,layout,engine,threads) and r.get('exit')==0),None)
    labels={'baseline':'Krinon before migration','candidate':'Krinon after migration','nustar':'NuSTAR control'}
    lines=['# NuSTAR I/O and threading migration results','',
           f"Status `{state.get('status','running')}`. Current step `{state['current']}`.",'',
           'The benchmark used GRCh38, GENCODE v50, SRR21781765 and an AMD EPYC 9634. '
           'Both Krinon builds used Krinon for seeding, window construction and stitching. NuSTAR used its own algorithms. '
           'Each configuration ran once, sequentially, without clearing the page cache or pinning CPUs. '
           'The input and index were read in advance for the subset runs.', '',
           'Processing time includes input preparation, reading, alignment, writing and closing SAM files, '
           'and finalizing splice junctions and statistics. It excludes loading and releasing the reference and index. '
           'The tables also show total elapsed time and peak resident memory (RSS). '
           'Sorting, comparison, preloading, builds and cleanup were timed separately or excluded.', '',
           'The NuSTAR control used a separate source copy. The patch fixes a dangling worker reference to '
           '`parallel_input` and stops the processing timer when the scheduler returns, before index release. '
           'The original NuSTAR repository is unchanged. See `nustar-measurement.patch`.', '',
           'A regression test caught the STAR-style CLI rejecting the `mmap` alias. '
           'The initial subset results in `before-cli-alias-fix/` are excluded from the threshold check. '
           'All configurations were measured again once after the fix passed regression testing.', '',
           '## Thread scaling on the 10 million read subset','',
           'Single-end (SE) runs used the first 10,000,000 R1 reads. Paired-end (PE) runs used the corresponding '
           '10,000,000 pairs. Both subsets matched the start of the input files byte for byte. '
           'See `subset-preflight.json` for SHA-256 checksums.', '',
           '| Input | Program | Threads | Processing (s) | Total (s) | Peak RSS (GiB) |',
           '| --- | --- | ---: | ---: | ---: | ---: |']
    for r in rows:
        if r['size']=='subset' and 'mapping_seconds' in r:
            lines.append(f"| {r['layout'].upper()} | {labels[r['engine']]} | {r['threads']} | {r['mapping_seconds']:.5f} | {r['wall_seconds']:.5f} | {r['rss_kib']/2**20:.3f} |")
    lines+=['','| Input | Before T1/T32 | After T1/T32 | NuSTAR T1/T32 | Relative to NuSTAR | At least 95% |','| --- | ---: | ---: | ---: | ---: | --- |']
    gates=[]
    for layout in ('se','pe'):
        values={}
        for engine in labels:
            one,many=find('subset',layout,engine,1),find('subset',layout,engine,32)
            if one and many:values[engine]=one['mapping_seconds']/many['mapping_seconds']
        if len(values)==3:
            ratio=values['candidate']/values['nustar'];gates.append(ratio>=.95)
            lines.append(f"| {layout.upper()} | {values['baseline']:.3f} | {values['candidate']:.3f} | {values['nustar']:.3f} | {100*ratio:.2f}% | {'Pass' if ratio>=.95 else 'Fail'} |")
    if len(gates)<2:lines+=['','SE or PE scaling results are incomplete. The performance threshold remains unverified.']
    lines+=['','All ratios use the same subset. Each configuration ran once, so the results do not establish statistical significance.', '',
            '## Full human dataset with 32 threads','',
            'The full input contained 535,736,296 R1 reads or read pairs. There was no full single-thread run.', '',
            '| Input | Program | Processing (s) | Total (s) | Peak RSS (GiB) | SAM records |',
            '| --- | --- | ---: | ---: | ---: | ---: |']
    full=[r for r in rows if r['size']=='full' and 'mapping_seconds' in r]
    for r in full:
        lines.append(f"| {r['layout'].upper()} | {labels[r['engine']]} | {r['mapping_seconds']:.5f} | {r['wall_seconds']:.5f} | {r['rss_kib']/2**20:.3f} | {r.get('reported_records','Pending verification')} |")
    if len(full)<6:lines+=['','Full runs are incomplete. No full-run times were extrapolated from the subset.']
    lines+=['','## Output and module checks','',
            'GNU sort performed a bounded external sort for the before and after comparison. '
            'The bytewise comparison of streamed SAM records preserved duplicates, fields and tags while ignoring read order. '
            'Reference headers (`@SQ`), splice junctions (SJ) and non-timing statistics were checked separately. '
            'The NuSTAR subset check compared its own 1-thread and 32-thread outputs. '
            'The full NuSTAR check covered only structure and record counts and did not establish equivalence with Krinon.', '',
            '| Baseline | Comparison | SAM and @SQ | SJ | Differences in non-timing statistics |',
            '| --- | --- | --- | --- | ---: |']
    for c in state['checks']:
        lines.append(f"| {c['left']} | {c['right']} | {'Match' if c['sam_equal'] and c['sq_equal'] else 'Differ'} | {'Match' if c['sj_equal'] else 'Differ'} | {len(c['statistics_differences'])} |")
    lines+=['', 'See `changed-source.json` and `source-before.json` for bytewise comparisons of algorithm modules. '
            '`candidate-source.json` records source hashes for I/O, scheduling and the CLI. '
            '`measurements/state.json` records executable hashes, input and index identities, commands, timings and exit codes.', '',
            'Regression tests cover SJ observation order, profiling across batches, I/O aliases, short transfers and injected system call failures. '
            'See `final-*-tests.log`, `io-faults-asan.log` and `io-faults-tsan.log` for results. '
            'LSan was disabled for ASan/UBSan checks. The six comparator tests are in `sam-multiset-tests.log`.']
    follow=work/'followup-state.json'
    if follow.exists():
        history=json.loads(follow.read_text())['steps']
        latest={x['name']:x for x in history}
        lines+=['']+[f"- `{x['name']}` last exit code was {x.get('exit','unavailable')}." for x in latest.values()]
        if len(latest)!=len(history):
            lines+=['','The list shows the final status for each step. See `followup-state.json` and `*.failed.log` for retries and failures.']
    remaining=list((work/'measurements').glob('*.Aligned.out.sam'))+list((work/'measurements').glob('*.body.zst'))+list((work/'measurements').glob('*.sort-tmp'))
    cleanup=state.get('cleanup',[])
    archived=work/'before-cli-alias-fix/measurements/state.json'
    archived_cleanup=json.loads(archived.read_text()).get('cleanup',[]) if archived.exists() else []
    lines+=['','## Large file cleanup','',
            f"Cleanup removed {len(cleanup)} generated files totaling {sum(x['bytes'] for x in cleanup)/2**30:.3f} GiB. "
            'Temporary sort directories were removed after each check. Cleanup preserved the original FASTQ files, '
            'existing subsets, references, indexes and earlier experiments.', '',
            f"{len(remaining)} SAM or sort artifacts remain in use or await verification."]
    if archived_cleanup:
        lines += ['',f"The archived run before the fix removed another {sum(x['bytes'] for x in archived_cleanup)/2**30:.3f} GiB. It retained no raw SAM files or compressed SAM bodies."]
    for p in remaining:lines.append(f'- `{p.relative_to(work)}`')
    artifacts=work/'artifact-cleanup.json'
    if artifacts.exists():
        cleanup_detail=json.loads(artifacts.read_text())
        removals=cleanup_detail['removed']
        lines+=['',f"Cleanup also removed {len(removals)} temporary build directories totaling {sum(x['bytes'] for x in removals)/2**20:.1f} MiB. "
                'Build settings, logs, source snapshots and measured executables were retained. See `artifact-cleanup.json`.']
        lines+=['',f"{len(cleanup_detail.get('compressed_evidence',[]))} full SJ tables were compressed as `.SJ.out.tab.gz`. "
                'Each decompressed file matched the original byte for byte before removal of the uncompressed copy. '
                'The cleanup log records the original SHA-256, byte counts and compressed sizes. No file over 10 MiB remains in this run directory.']
    else:
        lines+=['', 'The SAM cleanup totals exclude builds and source snapshots. Large files still need a final review.']
    lines+=['',
            'Run `benchmark_io_migration.py --phase subset`, then repeat with `--phase full` and the same remaining arguments. '
            'Use the directories and executables in the state file. This directory contains a snapshot of the test scripts.','']
    return '\n'.join(lines)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('work',type=Path)
    args=parser.parse_args()
    work=args.work.resolve()
    report=work/'report.md';temporary=work/'report.tmp.md';temporary.write_text(render(work));temporary.replace(report)
    print(report)

if __name__=='__main__':main()
