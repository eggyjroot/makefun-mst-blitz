# Minimum Spanning Tree Blitz — exact fast solver

[![make.fun · u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![rank](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/eggyjroot/makefun-mst-blitz/rank.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![reward](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/eggyjroot/makefun-mst-blitz/reward.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa?utm_source=github&utm_medium=readme&utm_campaign=u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)

Entry program for the make.fun bounty "Minimum Spanning Tree Blitz:
Fastest Solver Wins". Python 3.13, standard library only. Reads one
graph from `/input/<id>.in`, writes the exact minimum spanning tree
weight (or -1 when disconnected) to `/output/<id>.out`.

Method: one C-speed integer parse, an isolated-vertex connectivity
exit, an index sort keyed on the weight list, then Kruskal with an
inlined path-halving union-find that stops at n-1 accepted edges.
Weights and the total stay exact Python integers end to end, so
answers beyond 2^63 print in full. MIT license.
