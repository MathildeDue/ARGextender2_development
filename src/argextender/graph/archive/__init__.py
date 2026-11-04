"""Retired graph-target code (kept for reference and for the historical slurm/ analyses; not used by runs).

Replaced by `argextender.graph.graph_selection` (D56: Bandage anchors + NetworkX connected components):

- `neighbourhood.py`  own union-find / BFS traversal; `component` and `one-link` policies; gapless
                      Python ARG-segment detection (`find_arg_segments`)
- `targets.py`        the per-round `GraphTargets` with three anchor rules (`legacy-match`, D50;
                      `seed-consistent`, D49; `bandage-reduce`, D54/D55)
- `kma_segments.py`   KMA `-sam` alignments of graph segments (the D49 anchor criteria)

Runs made with these (until commit 920a47c) are described by their manifests' `graph_policy`,
`graph_depth`, `graph_min_length` and `graph_anchor_rule` settings.
"""
