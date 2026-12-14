# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Humaedi95/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![make.fun reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Humaedi95/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for a batch of up to 64 graphs of up to 40
vertices each, in pure Python 3.13 (standard library only).

## How it works

The answer for a graph is `N - alpha`, where `alpha` is the size of a
maximum independent set. Each connected component is solved on its own:

- **Bipartite components** (trees, grids, even cycles, ...) are answered
  directly by Koenig's theorem: the minimum cover equals a maximum
  matching, found with Kuhn's augmenting-path algorithm over bitmasks.
- **Other components** first shed vertices of degree at most 1 — some
  maximum independent set contains each such vertex, so taking it and
  deleting its closed neighbourhood is safe. The remainder is re-split
  and re-checked for bipartiteness.
- Sparse and medium pieces are solved by **branch and bound directly
  on the graph**: degree-2 vertices are folded (or taken, when their
  neighbours are adjacent), a greedy clique cover bounds the
  independent set still available, disconnected remainders split, and
  branching takes or drops a maximum-degree vertex.
- Dense pieces are solved as a **maximum clique of the complement
  graph** with a Tomita-style branch and bound: adjacency is held in
  Python-int bitmasks, candidates are greedily coloured (colour classes
  are cliques of the original graph, so a vertex's colour number bounds
  any independent set inside the candidate prefix), and a greedy
  minimum-degree independent set seeds the incumbent for pruning.

Duplicate and reversed edge lines collapse naturally into the bitmask
adjacency. Parsing is a single `bytes.split()` plus `map(int, ...)`.

## Running

```
python3 -P -s main.py
```

The program reads the single batch file in `$MAKEFUN_INPUT_DIR`
(falling back to `/input`) and writes one integer per graph, in input
order, to `$MAKEFUN_OUTPUT_DIR/<stem>.out` (falling back to `/output`).
With no input directory present it reads stdin and writes stdout, for
local testing only.
