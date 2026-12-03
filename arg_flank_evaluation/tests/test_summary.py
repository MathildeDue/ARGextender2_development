import importlib.util
from pathlib import Path

p = Path(__file__).resolve().parents[1] / 'standardize_flanks.py'
spec = importlib.util.spec_from_file_location('stdflanks', p)
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)


def test_two_args_same_contig_double_counts_intentionally():
    rows = [
        {'contig':'c1','class':'complete','best_for_contig':1,'upstream_flank_bp':100,'downstream_flank_bp':200},
        {'contig':'c1','class':'partial-truncated','best_for_contig':0,'upstream_flank_bp':250,'downstream_flank_bp':50},
    ]
    s = m.summarize(rows, 'sample_0', 'A-scaffold', 2)
    assert s['hits_all'] == 2
    assert s['contigs_with_multiple_args'] == 1
    assert s['all_total_bp'] == 600
    assert s['complete_total_bp'] == 300
    assert s['partial_total_bp'] == 300
    assert s['best_only_total_bp'] == 300
