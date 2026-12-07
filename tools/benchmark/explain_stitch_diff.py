#!/usr/bin/env python3
"""Explain changed SAM fragments using explicit score/coverage witnesses.

This is a classifier of observable selection changes, not a replacement for the
STAR transfer and exhaustive-search oracles. Unexplained changes fail the gate.
"""
import argparse
from collections import Counter
import json
from pathlib import Path
import re


def candidates(rows):
    groups = {}
    for line in rows:
        row = line.split('\t')
        flag = int(row[1])
        if flag & 4:
            continue
        tags = {tag.split(':', 2)[0]: tag.split(':', 2)[2] for tag in row[11:]}
        identity = tags.get('HI', '1')
        group = groups.setdefault(identity, {'hi': identity, 'score': int(tags['AS']), 'blocks': [], 'records': []})
        if group['score'] != int(tags['AS']):
            raise ValueError('inconsistent paired AS values')
        # Exclude only fields changed by selection. All other fields, including
        # nM, mate coordinates, flags, sequence and quality, remain in identity.
        group['records'].append((str(flag & ~0x100), *row[2:4], *row[5:11],
            *sorted(tag for tag in row[11:] if tag.partition(':')[0] not in ('NH', 'HI'))))
        q, g = 0, int(row[3])
        for length, op in re.findall(r'(\d+)([MIDNSHP=X])', row[5]):
            length = int(length)
            if op in 'M=X':
                group['blocks'].append((flag & 192, flag & 16, row[2], q, g, length))
                q += length; g += length
            elif op in 'ISH':
                q += length
            elif op in 'DN':
                g += length
    for group in groups.values():
        group['blocks'].sort()
        group['records'].sort()
    return list(groups.values())


def identity(candidate):
    return tuple(candidate['records'])


def covered(a, b):
    for mate, strand, chrom, q, g, length in a['blocks']:
        intervals = sorted((max(q, qq), min(q + length, qq + size))
            for mm, ss, cc, qq, gg, size in b['blocks']
            if (mm, ss, cc, gg - qq) == (mate, strand, chrom, g - q))
        end = q
        for left, right in intervals:
            if left > end:
                break
            end = max(end, right)
        if end < q + length:
            return False
    return bool(a['blocks'])


def explain_policy(change, score_range=None):
    old, new = candidates(change['reference']), candidates(change['alternative'])
    old_ids, new_ids = {identity(c) for c in old}, {identity(c) for c in new}
    removed = [c for c in old if identity(c) not in new_ids]
    added = [c for c in new if identity(c) not in old_ids]
    result = {'name': change['reference_name'] or change['alternative_name'],
              'old_candidates': len(old), 'new_candidates': len(new), 'witnesses': []}
    if not removed and not added and old and new:
        result['reason'] = 'same_candidates_selection_order_or_annotations'
        return result
    if not old and not new:
        def without_mismatches(rows):
            return sorted(tuple(part for part in row.split('\t') if not part.startswith('nM:i:')) for row in rows)
        if without_mismatches(change['reference']) == without_mismatches(change['alternative']):
            result['reason'] = 'unmapped_equal_score_best_candidate_mismatch_changed'
            result['diagnostic_tags'] = {side: [[tag for tag in row.split('\t')[11:]
                if tag.startswith(('AS:', 'nM:', 'uT:'))] for row in change[side]]
                for side in ('reference', 'alternative')}
            return result
    if not old or not new:
        result['reason'] = 'unexplained_mapping_status'
        return result
    unmatched = []
    for candidate in removed:
        dominators = [c for c in new if c['score'] >= candidate['score'] and covered(candidate, c)]
        if not dominators:
            unmatched.append(candidate['hi'])
        else:
            witness = max(dominators, key=lambda c: c['score'])
            result['witnesses'].append({'removed_hi': candidate['hi'], 'retained_hi': witness['hi'],
                'removed_score': candidate['score'], 'retained_score': witness['score'],
                'removed_blocks': candidate['blocks'], 'retained_blocks': witness['blocks']})
    unexplained_added = []
    protected = False
    for c in added:
        if any(c['score'] >= a['score'] and covered(a, c) for a in removed):
            continue
        supersets = [a for a in old if c['score'] > a['score'] and covered(c, a)]
        if supersets:
            protected = True
            witness = max(supersets, key=lambda a: a['score'])
            result['witnesses'].append({'protected_hi': c['hi'], 'old_superset_hi': witness['hi'],
                'protected_score': c['score'], 'old_superset_score': witness['score'],
                'protected_blocks': c['blocks'], 'old_superset_blocks': witness['blocks']})
        else:
            unexplained_added.append(c['hi'])
    threshold_raised = False
    if unmatched and protected and not unexplained_added and score_range is not None and score_range >= 0:
        old_best, new_best = max(c['score'] for c in old), max(c['score'] for c in new)
        excluded = [c for c in removed if c['hi'] in unmatched]
        # The caller must supply the actual selection configuration. A stronger
        # retained subset can raise the score cutoff and remove a different locus.
        if new_best > old_best and all(old_best <= c['score'] + score_range < new_best for c in excluded):
            result['witnesses'].extend({'excluded_hi': c['hi'], 'excluded_score': c['score'],
                'old_best_score': old_best, 'new_best_score': new_best,
                'outFilterMultimapScoreRange': score_range, 'new_minimum_score': new_best - score_range}
                for c in excluded)
            unmatched = []
            threshold_raised = True
    if unmatched or unexplained_added:
        result.update(reason='unexplained_candidate_change', unmatched_removed=unmatched, unmatched_added=unexplained_added)
    else:
        result['reason'] = ('higher_score_subset_raises_score_threshold' if threshold_raised else
            'higher_score_subset_protected' if protected else
            'nonlower_score_cover_replaces_subset' if added else 'nonlower_score_cover_removes_subset')
    return result


def normalized(rows, include_unmapped):
    result = Counter()
    for row in rows:
        fields = row.split('\t')
        if not include_unmapped and int(fields[1]) & 4:
            continue
        result[tuple(fields[:11]) + tuple(sorted(fields[11:]))] += 1
    return result


def explain(change, ablation=None, replay=None, score_range=None):
    include_unmapped = any(int(row.split('\t')[1]) & 4
        for side in ('reference', 'alternative') for row in change[side])
    original = normalized(change['reference'], include_unmapped)
    current = normalized(change['alternative'], include_unmapped)
    if replay is not None:
        if original != normalized(replay['reference'], include_unmapped) or current != normalized(replay['alternative'], include_unmapped):
            raise ValueError('difference replay does not reproduce full-run records: ' + str(change['reference_name'] or change['alternative_name']))
    if ablation is not None:
        before = normalized(ablation['reference'], include_unmapped)
        after = normalized(ablation['alternative'], include_unmapped)
        if after != current:
            raise ValueError('ungapped ablation does not reproduce the final graph records')
        if before != after:
            return {'name': change['reference_name'] or change['alternative_name'],
                'reason': 'ungapped_merge_enabled' if original == before else 'ungapped_merge_and_candidate_retention',
                'counterfactual': {'without_ungapped': ablation['reference'], 'with_ungapped': ablation['alternative']},
                'evidence': 'frozen graph binaries differ only in the approved ungapped motif guard; final records reproduced exactly'}
    result = explain_policy(change, score_range)
    if result['reason'] == 'unexplained_mapping_status' and replay is not None:
        def tags(rows):
            return [[part for part in row.split('\t')[11:] if part.startswith(('AS:', 'nM:', 'NH:', 'uT:'))] for row in rows]
        codes = {part.split(':', 2)[2] for side in ('reference', 'alternative')
            for row in replay[side] if int(row.split('\t')[1]) & 4
            for part in row.split('\t')[11:] if part.startswith('uT:')}
        if codes and codes <= {'0', '1', '2', '3'}:
            result['reason'] = 'candidate_retention_changes_read_filter'
            result['filter_codes'] = sorted(codes)
            result['filter_code_meanings'] = {'0': 'no_good_window', '1': 'score_or_match_minimum',
                '2': 'mismatch_limit', '3': 'multimap_count_limit'}
            result['diagnostic_tags'] = {side: tags(replay[side]) for side in ('reference', 'alternative')}
    return result


def replay_index(path):
    if path is None:
        return {}
    result = {}
    with path.open() as source:
        for line in source:
            item = json.loads(line)
            name = item['reference_name'] or item['alternative_name']
            if name in result:
                raise ValueError('duplicate replay fragment: ' + name)
            result[name] = item
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('differences', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('--summary', type=Path, required=True)
    parser.add_argument('--ablation-differences', type=Path)
    parser.add_argument('--replay-differences', type=Path)
    parser.add_argument('--multimap-score-range', type=int, help='actual outFilterMultimapScoreRange used by the compared runs')
    args = parser.parse_args()
    if args.multimap_score_range is not None and args.multimap_score_range < 0:
        parser.error('--multimap-score-range must be nonnegative')
    ablations = replay_index(args.ablation_differences)
    replays = replay_index(args.replay_differences)
    counts = Counter()
    with args.differences.open() as source, args.output.open('w') as output:
        for line in source:
            change = json.loads(line)
            name = change['reference_name'] or change['alternative_name']
            if args.replay_differences and name not in replays:
                raise ValueError('full-run difference missing from replay: ' + name)
            result = explain(change, ablations.get(name), replays.get(name), args.multimap_score_range)
            counts[result['reason']] += 1
            output.write(json.dumps(result, ensure_ascii=False) + '\n')
    summary = {'fragments': sum(counts.values()), 'reasons': dict(counts),
               'outFilterMultimapScoreRange': args.multimap_score_range,
               'unexplained': sum(n for reason, n in counts.items() if reason.startswith('unexplained'))}
    args.summary.write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(summary))
    return int(summary['unexplained'] != 0)

if __name__ == '__main__':
    raise SystemExit(main())
