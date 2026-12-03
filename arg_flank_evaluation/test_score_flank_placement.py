import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).parent))
import score_flank_placement as s


def aln(cg, length, strand='+', t0=100, target='ref'):
    pos,br = s.parse_cigar(cg,strand,0,length,t0)
    return s.Aln(target,strand,0,length,t0,t0+length,0,length,cg,pos,br)


def test_exact_and_snp_still_placed():
    a = aln('8=1X11=',20)
    m = s.measure_flank([a],a,4,1,15,'A'*20)
    assert (m['placed'],m['exact'],m['mismatch']) == (15,14,1)


def test_reverse_strand_walk():
    a = aln('20=',20,strand='-',t0=90)
    m = s.measure_flank([a],a,15,-1,10,'A'*20)
    assert (m['placed'],m['exact']) == (10,10)


def test_insertion_counts_as_placed_not_exact():
    a = aln('10=2I8=',20)
    m = s.measure_flank([a],a,7,1,12,'A'*20)
    assert (m['placed'],m['exact'],m['insertion']) == (12,10,2)


def test_large_deletion_breaks_path():
    a = aln('10=30D10=',20)
    m = s.measure_flank([a],a,7,1,12,'A'*20)
    assert m['placed'] == 2


def test_distant_split_not_stitched():
    a = aln('10=',10,t0=100)
    b_pos,br = s.parse_cigar('10=','+',10,20,1000)
    b = s.Aln('ref','+',10,20,1000,1010,10,10,'10=',b_pos,br)
    m = s.measure_flank([a,b],a,7,1,12,'A'*20)
    assert m['placed'] == 2


def test_short_split_stitches_and_counts_only_verified_matches():
    a = aln('10=',10,t0=100)
    bpos,br = s.parse_cigar('9=','+',11,20,111)
    b = s.Aln('ref','+',11,20,111,120,9,9,'9=',bpos,br)
    m = s.measure_flank([a,b],a,7,1,12,'A'*20,max_split_gap=3)
    assert (m['placed'],m['exact'],m['unverified'],m['stitched']) == (12,11,1,1)


def test_split_wrong_strand_not_stitched():
    a = aln('10=',10,t0=100)
    bpos,br = s.parse_cigar('9=','-',11,20,111)
    b = s.Aln('ref','-',11,20,111,120,9,9,'9=',bpos,br)
    m = s.measure_flank([a,b],a,7,1,12,'A'*20)
    assert m['placed'] == 2


def test_other_reference_not_stitched():
    a = aln('10=',10,t0=100)
    bpos,br = s.parse_cigar('9=','+',11,20,111)
    b = s.Aln('other','+',11,20,111,120,9,9,'9=',bpos,br)
    m = s.measure_flank([a,b],a,7,1,12,'A'*20)
    assert m['placed'] == 2


def test_alternative_reference_flag():
    a = aln('10=',10)
    a.matches=90;a.block=100
    b = aln('10=',10,target='other');b.matches=99;b.block=100
    flag,other,difference=s.alternative_genome_flag(a,[a,b],{},0.02)
    assert flag == 'better_alternative_reference' and other=='other'


def test_paf_parsing():
    record='ctg\t20\t0\t20\t+\tref\t200\t100\t120\t19\t20\t60\tcg:Z:8=1X11='
    d=s.parse_paf([record])
    assert len(d['ctg'])==1 and d['ctg'][0].positions[8]==(108,'X')


def test_reverse_boundaries():
    h={'contig_start':'5','contig_end':'15','strand':'-'}
    assert s.flank_boundaries(h)==((14,1),(4,-1))


def test_rotated_plasmid_loci_collapse_but_different_sites_remain():
    canonical = 'ACGTCAGTTGACCTAGCTGA'  # 20 nt; nonperiodic
    seqs = [('0NZ_test', canonical),
            ('1NZ_test', canonical[5:] + canonical[:5]),
            ('2NZ_test', canonical[10:] + canonical[:10])]
    # Position 3 in canonical -> position 18 (0-based) in rotation by 5.
    loci = [
        {'locus':'L1','accession':'0NZ_test','start':'4','end':'6','strand':'+'},
        {'locus':'L2','accession':'1NZ_test','start':'19','end':'1','strand':'+'},
        {'locus':'L3','accession':'0NZ_test','start':'8','end':'10','strand':'+'},
    ]
    # L2 crosses origin; use modulo representation by end=1, allowed for
    # coordinate grouping although the original truth uses non-wrapping loci.
    corrected, mapping = s.annotate_biological_loci(loci, {'p.permuted.fna':seqs})
    assert corrected[0]['biological_locus'] == corrected[1]['biological_locus']
    assert corrected[0]['biological_locus'] != corrected[2]['biological_locus']
    assert mapping['0NZ_test'] == mapping['1NZ_test']


def test_rotated_winners_are_matched_not_ambiguous():
    a = aln('20=',20,target='0NZ_test',t0=100)
    b = aln('20=',20,target='1NZ_test',t0=200)
    for x in (a,b):
        x.matches = 20
    hit = {'contig_start':'6','contig_end':'12','strand':'+'}
    loci = {
        '0NZ_test':[{'locus':'L1','biological_locus':'bio1', 'start':'106','end':'112','strand':'+'}],
        '1NZ_test':[{'locus':'L2','biological_locus':'bio1', 'start':'206','end':'212','strand':'+'}],
    }
    winners, competing, status = s.candidate_loci(hit,[a,b],loci)
    assert status == 'matched' and len(winners) == 2
    loci['1NZ_test'][0]['biological_locus'] = 'bio2'
    winners, competing, status = s.candidate_loci(hit,[a,b],loci)
    assert status == 'ambiguous'


def test_rotation_requires_exact_whole_sequence():
    canonical = 'ACGTCAGTTGACCTAGCTGA'
    bad = canonical[5:] + canonical[:4] + 'A'
    import pytest
    with pytest.raises(ValueError):
        s.rotation_offset(canonical,bad)


def test_alternative_flag_ignores_other_rotation():
    a = aln('10=',10,target='0NZ_test'); a.matches=90; a.block=100
    b = aln('10=',10,target='1NZ_test'); b.matches=99; b.block=100
    mapping = {'0NZ_test':'plasmid','1NZ_test':'plasmid'}
    flag,other,difference=s.alternative_genome_flag(a,[a,b],{},0.02,0.8,mapping)
    assert flag == 'none'


def test_combined_reports_no_double_count_rotations(tmp_path):
    def row(contig, gene, cls, raw, placed, exact, bio='', status='matched'):
        return dict(sample='sample_0', strategy='A-scaffold_align', contig=contig,
                    seed=gene, **{'class': cls}, contig_start='5', contig_end='20',
                    biological_locus=bio, assignment_status=status,
                    upstream_raw_bp=raw//2, downstream_raw_bp=raw-raw//2,
                    total_raw_bp=raw, total_placed_bp=placed, total_exact_bp=exact)
    # Two hits can refer to the same biological locus, but the scorer
    # should credit only the winning hit in selected_loci.
    r1 = row('ctg1', 'pan_a', 'complete', 100, 90, 88, 'bio1')
    r2 = row('ctg2', 'pan_a', 'complete', 120, 110, 109, 'bio1')
    r3 = row('ctg2', 'pan_b', 'partial-truncated', 80, 70, 70, 'bio2')
    r4 = row('ctg3', 'pan_c', 'complete', 60, 0, 0, '', 'ambiguous')
    result=s.create_comparison_reports(tmp_path,[r1,r2,r3,r4],[r2,r3])
    all_row=[r for r in result if r['arg_class']=='all'][0]
    assert all_row['raw_bp_all_hits']==360
    assert all_row['raw_bp_one_hit_per_contig']==280  # 100+120+60
    assert all_row['scored_biological_loci']==2
    assert all_row['raw_bp_scored_loci']==200
    assert all_row['placed_bp_scored_loci']==180
    assert all_row['exact_bp_scored_loci']==179
    assert all_row['ambiguous_hits']==1
    complete=[r for r in result if r['arg_class']=='complete'][0]
    assert complete['raw_bp_scored_loci']==120
    assert complete['exact_bp_scored_loci']==109


def test_combined_reports_reject_impossible_counts(tmp_path):
    r = dict(sample='sample_0', strategy='A', contig='ctg', seed='pan',
             **{'class':'complete'}, contig_start='1', contig_end='4',
             biological_locus='bio', assignment_status='matched',
             upstream_raw_bp=10, downstream_raw_bp=0, total_raw_bp=10,
             total_placed_bp=9, total_exact_bp=11)
    import pytest
    with pytest.raises(ValueError):
        s.create_comparison_reports(tmp_path,[r],[r])
