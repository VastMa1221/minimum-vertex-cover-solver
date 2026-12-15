# Minimum Vertex Cover solver

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/VastMa1221/minimum-vertex-cover-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/VastMa1221/minimum-vertex-cover-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of small graphs
(N <= 40), in Python 3 (standard library only).

## Approach

- Parse the whole input as integers in one pass (`map(int, data.split())`).
- Adjacency as Python int bitmasks, so duplicate edges collapse naturally.
- Split each graph into connected components and solve each separately;
  isolated vertices contribute 0.
- Leaf reduction: a leaf's neighbour belongs to some minimum cover, so
  take it and delete it, repeatedly.
- Bipartite components are solved by maximum matching (Koenig's theorem:
  minimum cover size equals maximum matching size).
- Remaining components use minimum cover = N - maximum independent set,
  computed as a maximum clique on the complement graph with a
  Tomita-style branch and bound and a greedy-colouring bound, seeded by
  a greedy clique lower bound.

## I/O

File mode: reads each case file in `/input/<id>.in` and writes
`/output/<id>.out`. If `/input` is missing or empty, reads stdin and
writes stdout (for local testing).

Input: first line T; per graph a line `N M` then M lines `u v`.
Output: T lines, the minimum vertex cover size per graph.
