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
