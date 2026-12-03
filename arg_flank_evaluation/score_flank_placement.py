#!/usr/bin/env python3
"""ARG-associated flank placement and nucleotide accuracy against CAMI truth.

Measures, separately, (1) recovered flank bases (from standardized KMA hits),
(2) correctly placed query bases in a reference-consistent continuous path,
(3) exactly matching bases within that path, and (4) competing-genome evidence.

Experimental scorer: split-alignment chaining is deliberately conservative and
requires local query/reference continuity. Test on real examples before use.
"""
from __future__ import annotations
import argparse
import csv
import re
import subprocess
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path


def read_table(path):
    with open(path, newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def write_table(path, rows, fields):
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        w.writeheader()
        w.writerows(rows)


def fasta(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    if name is not None:
        yield name, ''.join(parts).upper()


@dataclass
class Aln:
    target: str
    strand: str
    q0: int
    q1: int
    t0: int
    t1: int
    matches: int
    block: int
    cg: str
    # Maps each aligned QUERY base to (target coordinate, '=' or 'X' or 'I').
    # Insertions have reference coordinate None.
    positions: dict[int, tuple[int | None, str]]
    large_indel_edges: set[int]

    @property
    def identity(self):
        return self.matches / self.block if self.block else 0

    @property
    def orient(self):
        return 1 if self.strand == '+' else -1


def parse_cigar(cg, strand, q0, q1, t0, max_small_indel=10):
    """Translate minimap2 --eqx PAF CIGAR to forward query coordinates."""
    parts = re.findall(r'(\d+)([=XID])', cg)
    if ''.join(n + op for n, op in parts) != cg:
        raise ValueError('Unexpected minimap2 CIGAR: ' + cg)
    q = q0 if strand == '+' else q1 - 1
    dq = 1 if strand == '+' else -1
    t = t0
    positions, breaks = {}, set()
    for n_txt, op in parts:
        n = int(n_txt)
        if op == 'D':
            if n > max_small_indel:
                # Both adjacent query bases are on opposite sides of a large deletion.
                breaks.add(q)
            t += n
        else:
            if op == 'I' and n > max_small_indel:
                breaks.add(q)
                breaks.add(q + dq * n)
            for _ in range(n):
                positions[q] = (None if op == 'I' else t, op)
                q += dq
                if op != 'I':
                    t += 1
    return positions, breaks


def parse_paf(lines, max_small_indel=10):
    grouped = defaultdict(list)
    for line in lines:
        x = line.rstrip('\n').split('\t')
        if len(x) < 12:
            continue
        tags = {v[:2]: v[5:] for v in x[12:] if len(v) > 5 and v[2:5] == ':Z:'}
        if 'cg' not in tags:
            continue
        q0, q1, t0, t1 = int(x[2]), int(x[3]), int(x[7]), int(x[8])
        matches, block = int(x[9]), int(x[10])
        if block <= 0:
            continue
        p, breaks = parse_cigar(tags['cg'], x[4], q0, q1, t0, max_small_indel)
        grouped[x[0]].append(Aln(x[5], x[4], q0, q1, t0, t1,
                                matches, block, tags['cg'], p, breaks))
    return grouped


def candidate_loci(hit, alignments, loci_by_accession, min_query_cover=0.90):
    """Assign ARG to a truth locus, without looking at flank correctness.

    Retains the earlier scorer's locus ranking and strand/overlap requirements.
    """
    start, end = int(hit['contig_start']) - 1, int(hit['contig_end'])
    candidates = []
    competing = []
    for a in alignments:
        qpos = [(q, t, op) for q, (t, op) in a.positions.items()
                if start <= q < end and t is not None]
        if len(qpos) < min_query_cover * (end - start):
            continue
        competing.append(a)
        for loc in loci_by_accession[a.target]:
            ls, le = int(loc['start']) - 1, int(loc['end'])
            expected = loc['strand'] if a.strand == '+' else ('-' if loc['strand'] == '+' else '+')
            if hit['strand'] != expected:
                continue
            overlap = [(t, op) for _, t, op in qpos if ls <= t < le]
            if len(overlap) < min(100, le - ls):
                continue
            rank = (sum(op == '=' for _, op in overlap), len(overlap),
                    a.matches, a.q1 - a.q0)
            candidates.append((rank, loc['biological_locus'], loc['locus'], a))
    if not candidates:
        return [], competing, 'unmatched'
    top = max(x[0] for x in candidates)
    winners = [c for c in candidates if c[0] == top]
    # Distinct rotations of one circular molecule can have different reference
    # coordinates yet describe exactly the same biological ARG occurrence.
    if len({c[1] for c in winners}) != 1:
        return [], competing, 'ambiguous'
    # Keep all tied representations: the scorer later picks the ONE that
    # supports the longest continuous flank. Never sum across rotations.
    unique = {}
    for rank, bio, loc, a in winners:
        key = (a.target, a.strand, a.q0, a.q1, a.t0, a.t1, a.cg)
        unique[key] = (bio, loc, a)
    return list(unique.values()), competing, 'matched'


def compatible_link(prev_q, prev_t, next_q, next_t, direction, strand,
                    max_gap=10, max_delta=3):
    """Coordinate continuity across a short unaligned gap between segments."""
    q_gap = abs(next_q - prev_q) - 1
    if q_gap < 0 or q_gap > max_gap:
        return False
    # Increase in query bases as we move outward must correspond to movement
    # in the same direction along the reference (adjusted by strand).
    ref_step = direction * (1 if strand == '+' else -1)
    t_gap = (next_t - prev_t) * ref_step - 1
    return 0 <= t_gap <= max_gap and abs(t_gap - q_gap) <= max_delta


def measure_flank(alignments, anchor, boundary, direction, raw, seq,
                  max_split_gap=10, max_gap_delta=3):
    """Walk from ARG boundary along concordant alignments on ONE reference.

    All reported placed bases are contig query bases; exactly matching bases
    are ONLY '=' CIGAR operations, never tolerated mismatches.
    Short unresolved split gaps count toward placed LENGTH, but NOT exact bases,
    and are separately reported as unverified bp. Conservative: a broken path
    is not stitched through large gaps, inversions or different reference contigs.
    """
    if raw <= 0:
        return dict(placed=0, exact=0, mismatch=0, insertion=0, unverified=0,
                    stitched=0, status='no_flank')
    # Pick query base mappings for reference-contig/strand consistent segments.
    usable = [a for a in alignments if a.target == anchor.target and a.strand == anchor.strand]
    by_q = defaultdict(list)
    for a in usable:
        for q, (t, op) in a.positions.items():
            if t is not None:
                by_q[q].append((t, op, a))
            else:
                by_q[q].append((None, op, a))
    if boundary not in anchor.positions or anchor.positions[boundary][0] is None:
        return dict(placed=0, exact=0, mismatch=0, insertion=0, unverified=0,
                    stitched=0, status='boundary_unaligned')
    prev_q = boundary
    prev_t = anchor.positions[boundary][0]
    prev_a = anchor
    placed = exact = mismatch = insertion = unverified = stitched = 0
    end_limit = boundary + direction * raw
    q = boundary + direction
    while (q <= end_limit if direction == 1 else q >= end_limit):
        choices = by_q.get(q, [])
        # Prefer same segment then best matching placement; do not use a
        # discontinuous or opposite-location alignment merely to extend length.
        valid = []
        for t, op, a in choices:
            if a is prev_a:
                # Large deletion boundaries are always a break.
                if q in a.large_indel_edges:
                    continue
                if op == 'I':
                    valid.append((0, t, op, a))
                elif t is not None and prev_t is not None:
                    step = direction * a.orient
                    delta = (t - prev_t) * step
                    if 0 <= delta <= 11:  # up to 10 deleted reference bases
                        valid.append((0, t, op, a))
            elif t is not None and prev_t is not None:
                if compatible_link(prev_q, prev_t, q, t, direction, a.strand,
                                   max_gap=0, max_delta=max_gap_delta):
                    valid.append((1, t, op, a))
        if valid:
            valid.sort(key=lambda x: (x[0], x[2] != '=', -x[3].identity))
            different, t, op, a = valid[0]
            placed += 1
            exact += op == '='
            mismatch += op == 'X'
            insertion += op == 'I'
            if different:
                stitched += 1
            if t is not None:
                prev_t = t
            prev_q, prev_a = q, a
            q += direction
            continue
        # Short query gap before a compatible split alignment. Do not accept
        # the missing query bases as exact matches.
        bridge = []
        for ahead in range(1, max_split_gap + 2):
            nxt = q + direction * (ahead - 1)
            if (nxt > end_limit if direction == 1 else nxt < end_limit):
                break
            for t, op, a in by_q.get(nxt, []):
                if a is prev_a or t is None or prev_t is None:
                    continue
                if compatible_link(prev_q, prev_t, nxt, t, direction, a.strand,
                                   max_gap=max_split_gap, max_delta=max_gap_delta):
                    bridge.append((ahead - 1, -(op == '='), -a.identity, nxt, t, op, a))
            if bridge:
                break
        if not bridge:
            break
        bridge.sort()
        gap, _, _, nxt, t, op, a = bridge[0]
        placed += gap + 1
        unverified += gap
        exact += op == '='
        mismatch += op == 'X'
        insertion += op == 'I'
        stitched += 1
        q = nxt + direction
        prev_q, prev_t, prev_a = nxt, t, a
    assert 0 <= exact <= placed <= raw
    return dict(placed=placed, exact=exact, mismatch=mismatch, insertion=insertion,
                unverified=unverified, stitched=stitched, status='ok' if placed else 'no_extension')


def flank_boundaries(hit):
    s = int(hit['contig_start']) - 1
    e = int(hit['contig_end'])
    if hit['strand'] == '+':
        return (s, -1), (e - 1, 1)
    return (e - 1, 1), (s, -1)


def alternative_genome_flag(chosen, alignments, hit, margin=0.02, min_overlap=0.8, molecule_by_target=None):
    """Flag an alternate reference contig with substantially better identity.

    This is competing-reference evidence, NOT proof of wrong strain.
    The comparison is query-overlap restricted and genome assignment is unknown;
    returns a flag and the competing reference accession.
    """
    best = None
    for a in alignments:
        if a.target == chosen.target:
            continue
        if (molecule_by_target is not None and
                molecule_by_target.get(a.target) == molecule_by_target.get(chosen.target)):
            continue
        overlap = max(0, min(a.q1, chosen.q1) - max(a.q0, chosen.q0))
        denom = min(a.q1 - a.q0, chosen.q1 - chosen.q0)
        if denom <= 0 or overlap / denom < min_overlap:
            continue
        if best is None or a.identity > best.identity:
            best = a
    if best is None:
        return 'none', '', ''
    difference = best.identity - chosen.identity
    if difference > margin:
        return 'better_alternative_reference', best.target, round(difference, 5)
    if abs(difference) <= margin:
        return 'similar_alternative_reference', best.target, round(difference, 5)
    return 'source_better', best.target, round(difference, 5)


BASE_FIELDS = ['sample','strategy','contig','seed','class','seed_coverage',
               'strand','contig_start','contig_end','locus','biological_locus','assignment_status',
               'upstream_raw_bp','downstream_raw_bp','total_raw_bp',
               'upstream_placed_bp','downstream_placed_bp','total_placed_bp',
               'upstream_exact_bp','downstream_exact_bp','total_exact_bp',
               'upstream_mismatch_bp','downstream_mismatch_bp',
               'upstream_insertion_bp','downstream_insertion_bp',
               'upstream_unverified_bp','downstream_unverified_bp',
               'upstream_stitched','downstream_stitched',
               'identity_on_placed','alternative_reference_flag',
               'alternative_reference','alternative_identity_advantage']
SUMMARY_FIELDS = ['sample','strategy','accepted_hits','matched_hits','evaluated_loci',
                  'duplicate_assignments','unmatched_hits','ambiguous_hits',
                  'uncertain_hits','raw_bp_all_hits','raw_bp_assigned_loci',
                  'placed_bp_assigned_loci','exact_bp_assigned_loci',
                  'unverified_bp_assigned_loci','complete_loci','partial_loci',
                  'placed_bp_complete','placed_bp_partial',
                  'exact_bp_complete','exact_bp_partial',
                  'better_alternative_reference_loci','similar_alternative_reference_loci']


def score_run(sample, strategy, assembly, hits, ref, loci, threads,
              max_identity_advantage=0.05, min_overlap=0.80,
              max_split_gap=10, max_gap_delta=3, alt_margin=0.02,
              molecule_by_target=None):
    seqs = dict(fasta(assembly))
    if not {h['contig'] for h in hits} <= seqs.keys():
        raise ValueError('Some hit contigs are absent from ' + str(assembly))
    by_accession = defaultdict(list)
    for loc in loci:
        by_accession[loc['accession']].append(loc)
    cmd = ['minimap2','-x','asm5','-c','--eqx','-N','100','-p','0.5',
           '--secondary=yes','-t',str(threads),str(ref),str(assembly)]
    p = subprocess.run(cmd, text=True, stdout=subprocess.PIPE,
                       stderr=subprocess.PIPE, check=True)
    aln_by_contig = parse_paf(p.stdout.splitlines())
    all_rows = []
    for hit in hits:
        c = hit['contig']
        seq = seqs[c]
        s, e = int(hit['contig_start']) - 1, int(hit['contig_end'])
        if not 0 <= s < e <= len(seq):
            raise ValueError(f'Invalid ARG coordinate {sample}/{strategy}/{c}: {s+1}-{e}')
        u_raw, d_raw = int(hit['upstream_flank_bp']), int(hit['downstream_flank_bp'])
        if u_raw < 0 or d_raw < 0:
            raise ValueError('Negative raw flank')
        row = {k:'' for k in BASE_FIELDS}
        row.update(sample=sample,strategy=strategy,contig=c,seed=hit['seed'],
                   **{'class':hit['class']}, seed_coverage=hit['seed_coverage'],
                   strand=hit['strand'],contig_start=s+1,contig_end=e,
                   assignment_status='unmatched',upstream_raw_bp=u_raw,
                   downstream_raw_bp=d_raw,total_raw_bp=u_raw+d_raw)
        for col in BASE_FIELDS:
            if col.endswith(('_placed_bp','_exact_bp','_mismatch_bp','_insertion_bp',
                             '_unverified_bp','_stitched')):
                row[col] = 0
        winners, competing, status = candidate_loci(hit, aln_by_contig[c], by_accession)
        row['assignment_status'] = status
        if status != 'matched':
            all_rows.append(row)
            continue
        u_bound, d_bound = flank_boundaries(hit)
        options = []
        for bio, locus, chosen in winners:
            # Avoid credit if a comparable non-equivalent alignment is
            # substantially better. Evaluate this for each rotation.
            stronger = False
            for a in competing:
                overlap = max(0, min(a.q1, chosen.q1) - max(a.q0, chosen.q0))
                smaller = min(a.q1-a.q0, chosen.q1-chosen.q0)
                if smaller > 0 and overlap / smaller >= min_overlap:
                    if a.identity - chosen.identity > max_identity_advantage:
                        stronger = True
                        break
            if stronger:
                continue
            up = measure_flank(aln_by_contig[c], chosen, *u_bound, u_raw, seq,
                               max_split_gap,max_gap_delta)
            down = measure_flank(aln_by_contig[c], chosen, *d_bound, d_raw, seq,
                                 max_split_gap,max_gap_delta)
            placed = up['placed'] + down['placed']
            exact = up['exact'] + down['exact']
            options.append(((placed, exact, chosen.matches, chosen.q1 - chosen.q0),
                            bio, locus, chosen, up, down))
        if not options:
            row['assignment_status'] = 'uncertain'
            all_rows.append(row)
            continue
        _, bio, locus, chosen, up, down = max(options, key=lambda x: x[0])
        placed = up['placed'] + down['placed']
        exact = up['exact'] + down['exact']
        row.update(locus=locus,biological_locus=bio,assignment_status='matched',
                   upstream_placed_bp=up['placed'],downstream_placed_bp=down['placed'],
                   total_placed_bp=placed,upstream_exact_bp=up['exact'],
                   downstream_exact_bp=down['exact'],total_exact_bp=exact,
                   upstream_mismatch_bp=up['mismatch'],downstream_mismatch_bp=down['mismatch'],
                   upstream_insertion_bp=up['insertion'],downstream_insertion_bp=down['insertion'],
                   upstream_unverified_bp=up['unverified'],downstream_unverified_bp=down['unverified'],
                   upstream_stitched=up['stitched'],downstream_stitched=down['stitched'],
                   identity_on_placed=round(exact / placed, 6) if placed else '',
                   )
        flag, other, margin = alternative_genome_flag(chosen,aln_by_contig[c],hit,alt_margin,min_overlap,molecule_by_target)
        row['alternative_reference_flag'] = flag
        row['alternative_reference'] = other
        row['alternative_identity_advantage'] = margin
        all_rows.append(row)
    # One credited SINGLE reconstruction for each CAMI locus.
    selected = {}
    for row in all_rows:
        if row['assignment_status'] != 'matched':
            continue
        k = row['biological_locus']
        rank = (row['total_placed_bp'],row['total_exact_bp'],row['total_raw_bp'],
                row['contig'],row['seed'],row['contig_start'],row['contig_end'])
        if k not in selected or rank > selected[k][0]:
            selected[k] = (rank,row)
    kept = [pair[1].copy() for _,pair in sorted(selected.items())]
    matched = sum(r['assignment_status']=='matched' for r in all_rows)
    summary = dict(sample=sample,strategy=strategy,accepted_hits=len(all_rows),
                   matched_hits=matched,evaluated_loci=len(kept),
                   duplicate_assignments=matched-len(kept),
                   unmatched_hits=sum(r['assignment_status']=='unmatched' for r in all_rows),
                   ambiguous_hits=sum(r['assignment_status']=='ambiguous' for r in all_rows),
                   uncertain_hits=sum(r['assignment_status']=='uncertain' for r in all_rows),
                   raw_bp_all_hits=sum(int(r['total_raw_bp']) for r in all_rows),
                   raw_bp_assigned_loci=sum(int(r['total_raw_bp']) for r in kept),
                   placed_bp_assigned_loci=sum(r['total_placed_bp'] for r in kept),
                   exact_bp_assigned_loci=sum(r['total_exact_bp'] for r in kept),
                   unverified_bp_assigned_loci=sum(r['upstream_unverified_bp']+r['downstream_unverified_bp'] for r in kept),
                   complete_loci=sum(r['class']=='complete' for r in kept),
                   partial_loci=sum(r['class']!='complete' for r in kept),
                   placed_bp_complete=sum(r['total_placed_bp'] for r in kept if r['class']=='complete'),
                   placed_bp_partial=sum(r['total_placed_bp'] for r in kept if r['class']!='complete'),
                   exact_bp_complete=sum(r['total_exact_bp'] for r in kept if r['class']=='complete'),
                   exact_bp_partial=sum(r['total_exact_bp'] for r in kept if r['class']!='complete'),
                   better_alternative_reference_loci=sum(r['alternative_reference_flag']=='better_alternative_reference' for r in kept),
                   similar_alternative_reference_loci=sum(r['alternative_reference_flag']=='similar_alternative_reference' for r in kept))
    assert summary['accepted_hits'] == matched + summary['unmatched_hits'] + summary['ambiguous_hits'] + summary['uncertain_hits']
    return all_rows,kept,summary


def rotation_offset(canonical, rotated):
    """Return rotation shift, validating FULL sequence identity on a circle.

    Do not infer rotations from similar accession names alone.
    """
    if len(canonical) != len(rotated):
        raise ValueError('Circular rotations have different lengths')
    length = len(canonical)
    if not length:
        raise ValueError('Empty circular reference')
    k = min(length, 96)
    doubled = canonical + canonical
    pos = doubled.find(rotated[:k])
    while pos != -1 and pos < length:
        if doubled[pos:pos+length] == rotated:
            return pos
        pos = doubled.find(rotated[:k],pos+1)
    raise ValueError('Not an exact circular rotation')


def annotate_biological_loci(loci, sequences_by_file):
    """Add biological IDs without modifying the original loci.tsv.

    Circular files are accepted ONLY when their digit-prefixed records
    demonstrably consist of full-length rotations of one sequence.
    """
    offsets, molecule_by_target = {}, {}
    for filename, records in sequences_by_file.items():
        rotated = [name for name, seq in records if re.match(r'^\d+[^\s]*$',name)]
        if rotated:
            if len(rotated) != len(records) or len(rotated) < 2:
                raise ValueError(f'Mixed/unsupported circular records in {filename}')
            choices = sorted(records, key=lambda p: (int(re.match(r'^(\d+)',p[0]).group(1)),p[0]))
            canonical = choices[0][1]
            for name, seq in choices:
                offsets[name] = (filename, rotation_offset(canonical,seq),len(canonical))
                molecule_by_target[name] = filename
        else:
            for name, seq in records:
                molecule_by_target[name] = filename + '|' + name
    result = []
    for loc in loci:
        row = dict(loc)
        name = row['accession']
        if name in offsets:
            filename, offset, length = offsets[name]
            s = (int(row['start']) - 1 + offset) % length
            e = (int(row['end']) - 1 + offset) % length
            # Site coordinates and orientation identify one occurrence.
            # Distinct repeated positions are never merged.
            row['biological_locus'] = f'circular:{filename}:{s}:{e}:{row["strand"]}'
        else:
            row['biological_locus'] = row['locus']
        result.append(row)
    return result, molecule_by_target


def prepare_truth(directory, outfile):
    loci = read_table(directory/'annotation'/'loci.tsv')
    genomes = sorted(p for p in (directory/'genomes').iterdir() if p.suffix.lower() in ('.fa','.fasta','.fna'))
    if not genomes:
        raise ValueError('No reference genomes in ' + str(directory))
    seen = set()
    by_file = {}
    with outfile.open('w') as out:
        for f in genomes:
            records = []
            for name,seq in fasta(f):
                if name in seen:
                    raise ValueError('Duplicate reference accession: '+name)
                seen.add(name)
                # Store sequences only for potentially rotated records.
                # Retaining all full genomes in memory is unnecessary.
                records.append((name,seq if re.match(r'^\d+',name) else ''))
                out.write(f'>{name}\n{seq}\n')
            by_file[f.name] = records
    if {l['accession'] for l in loci} - seen:
        raise ValueError('Some truth loci accessions missing from reference FASTA')
    # Validate non-circular alignments and full circular rotations.
    return annotate_biological_loci(loci,by_file)




def _total(row, suffix):
    return int(row[f'total_{suffix}_bp'])


def create_comparison_reports(out, all_hits, selected_loci):
    """Additional raw-vs-correct tables, with explicit denominators.

    raw/all hits: every accepted ARG alignment, can overlap on a contig.
    raw/one per contig: longest ARG-associated raw flank among hits on a contig;
        this is NOT a count of nonoverlapping genome bases.
    locus-level: one best reconstruction per matched biological ARG locus.
        Unmatched and ambiguous hits cannot be assigned to a locus, so are
        excluded from this denominator, not silently considered correct.
    """
    recovered_fields = ['sample', 'strategy', 'contig', 'seed', 'class',
                        'assignment_status', 'biological_locus',
                        'upstream_raw_bp', 'downstream_raw_bp', 'total_raw_bp']
    write_table(out / 'recovered_per_hit.tsv', all_hits, recovered_fields)

    best_contig = {}
    for r in all_hits:
        k = (r['sample'], r['strategy'], r['contig'])
        rank = (_total(r, 'raw'), r['seed'], r['contig_start'], r['contig_end'])
        if k not in best_contig or rank > best_contig[k][0]:
            best_contig[k] = (rank, r)
    contig_rows = [v[1] for _, v in sorted(best_contig.items())]
    write_table(out / 'recovered_one_hit_per_contig.tsv', contig_rows,
                recovered_fields)

    fields = ['sample','strategy','arg_class','accepted_hits','unique_contigs',
              'raw_bp_all_hits','raw_bp_one_hit_per_contig','matched_hits',
              'ambiguous_hits','unmatched_hits','uncertain_hits',
              'scored_biological_loci','raw_bp_scored_loci',
              'placed_bp_scored_loci','exact_bp_scored_loci',
              'raw_bp_unplaced_scored_loci','placed_bp_not_exact',
              'placed_fraction_of_raw_scored','exact_fraction_of_raw_scored',
              'exact_fraction_of_placed_scored']
    groups = sorted({(r['sample'], r['strategy']) for r in all_hits})
    reports = []
    for sample, strategy in groups:
        for label in ('all', 'complete', 'partial'):
            def include(r):
                return (r['sample'] == sample and r['strategy'] == strategy
                        and (label == 'all' or (r['class'] == 'complete') == (label == 'complete')))
            hh = [r for r in all_hits if include(r)]
            # Select within this class (not the all-class winner) so each
            # class-specific row has its own meaningful per-contig total.
            class_best = {}
            for r in hh:
                k = r['contig']
                rank = (_total(r, 'raw'), r['seed'], r['contig_start'], r['contig_end'])
                if k not in class_best or rank > class_best[k][0]:
                    class_best[k] = (rank, r)
            cc = [v[1] for v in class_best.values()]
            ll = [r for r in selected_loci if include(r)]
            raw = sum(_total(r,'raw') for r in ll)
            placed = sum(_total(r,'placed') for r in ll)
            exact = sum(_total(r,'exact') for r in ll)
            if not 0 <= exact <= placed <= raw:
                raise ValueError(f'Invalid bp accounting for {sample}/{strategy}/{label}: {raw}, {placed}, {exact}')
            count_status = lambda status: sum(r['assignment_status'] == status for r in hh)
            reports.append(dict(
                sample=sample, strategy=strategy, arg_class=label,
                accepted_hits=len(hh), unique_contigs=len({r['contig'] for r in hh}),
                raw_bp_all_hits=sum(_total(r,'raw') for r in hh),
                raw_bp_one_hit_per_contig=sum(_total(r,'raw') for r in cc),
                matched_hits=count_status('matched'),
                ambiguous_hits=count_status('ambiguous'),
                unmatched_hits=count_status('unmatched'),
                uncertain_hits=count_status('uncertain'),
                scored_biological_loci=len(ll),
                raw_bp_scored_loci=raw,
                placed_bp_scored_loci=placed,
                exact_bp_scored_loci=exact,
                raw_bp_unplaced_scored_loci=raw-placed,
                placed_bp_not_exact=placed-exact,
                placed_fraction_of_raw_scored=round(placed/raw, 6) if raw else '',
                exact_fraction_of_raw_scored=round(exact/raw, 6) if raw else '',
                exact_fraction_of_placed_scored=round(exact/placed, 6) if placed else '',
            ))
    write_table(out / 'combined_flank_summary.tsv', reports, fields)
    return reports


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--hits',required=True,type=Path)
    p.add_argument('--truth-root',required=True,type=Path)
    p.add_argument('--out',required=True,type=Path)
    p.add_argument('--sample',action='append')
    p.add_argument('--strategy',action='append')
    p.add_argument('--threads',type=int,default=8)
    p.add_argument('--max-identity-advantage',type=float,default=0.05)
    p.add_argument('--min-overlap',type=float,default=0.80)
    p.add_argument('--max-split-gap',type=int,default=10)
    p.add_argument('--max-gap-delta',type=int,default=3)
    p.add_argument('--alternative-margin',type=float,default=0.02)
    args = p.parse_args()
    if args.out.exists():
        p.error('Output already exists: '+str(args.out))
    if args.threads<1 or args.max_split_gap<0 or args.max_gap_delta<0:
        p.error('Invalid threads/gap')
    hits = read_table(args.hits)
    needed = {'sample','strategy','contigs_path','contig','seed','class','strand',
              'contig_start','contig_end','upstream_flank_bp','downstream_flank_bp'}
    if not hits or not needed <= hits[0].keys():
        p.error('Missing standardized hits.tsv columns')
    groups = defaultdict(list)
    for h in hits:
        if args.sample and h['sample'] not in args.sample:
            continue
        if args.strategy and h['strategy'] not in args.strategy:
            continue
        groups[(h['sample'],h['strategy'],h['contigs_path'])].append(h)
    if not groups:
        p.error('No selected run groups')
    seen = defaultdict(set)
    for sample,strategy,assembly in groups:
        seen[(sample,strategy)].add(assembly)
    if any(len(x)>1 for x in seen.values()):
        p.error('Multiple FASTAs for one sample/strategy')
    args.out.mkdir(parents=True)
    hit_rows,locus_rows,summaries,locus_map = [],[],[],[]
    with tempfile.TemporaryDirectory(prefix='arg_flanks_truth_') as td:
        prev = None
        ref = None
        loci = None
        molecule_by_target = None
        for (sample,strategy,assembly), hh in sorted(groups.items()):
            if sample != prev:
                ref = Path(td)/(sample+'.fa')
                loci, molecule_by_target = prepare_truth(args.truth_root/sample,ref)
                for loc in loci:
                    locus_map.append(dict(sample=sample,locus=loc['locus'],
                                          biological_locus=loc['biological_locus'],
                                          accession=loc['accession'],start=loc['start'],
                                          end=loc['end'],strand=loc['strand'],
                                          best_gene=loc.get('best_gene','')))
                prev = sample
            per_hit,per_locus,summary = score_run(sample,strategy,Path(assembly),hh,ref,loci,
                args.threads,args.max_identity_advantage,args.min_overlap,
                args.max_split_gap,args.max_gap_delta,args.alternative_margin,
                molecule_by_target)
            hit_rows.extend(per_hit)
            locus_rows.extend(per_locus)
            summaries.append(summary)
            print(f'{sample} / {strategy}: {summary["matched_hits"]}/{summary["accepted_hits"]} matched; '
                  f'{summary["placed_bp_assigned_loci"]:,} placed; '
                  f'{summary["exact_bp_assigned_loci"]:,} exact bp',flush=True)
    write_table(args.out/'per_hit.tsv',hit_rows,BASE_FIELDS)
    write_table(args.out/'per_locus.tsv',locus_rows,BASE_FIELDS)
    write_table(args.out/'summary.tsv',summaries,SUMMARY_FIELDS)
    create_comparison_reports(args.out, hit_rows, locus_rows)
    write_table(args.out/'locus_mapping.tsv',locus_map,
                ['sample','locus','biological_locus','accession',
                 'start','end','strand','best_gene'])
    print('Done:',args.out)


if __name__=='__main__':
    main()
