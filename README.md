# u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/soluska/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/soluska/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 graphs with up to 40
vertices each, written for least CPU time in pure Python 3.13 standard
library.

## Approach

Each graph is split into connected components, which are solved
independently and cached across the batch. Every component is first
kernelised: isolated vertices are dropped, neighbours of leaves are
taken into the cover in batches, and both neighbours of a degree-2
vertex sitting in a triangle are taken. The remaining core is then
dispatched by structure:

- Bipartite cores are solved exactly in polynomial time via Koenig's
  theorem (maximum matching with Kuhn's augmenting-path search).
- Cores with maximum degree at most 2 are disjoint paths and cycles
  with closed-form answers.
- Denser cores are solved as a maximum independent set problem
  (cover = vertices - independence number) with a Tomita-style
  maximum-clique branch and bound on the complement graph, using
  greedy colouring bounds over Python integer bitmasks.
- Very sparse non-bipartite cores use a direct cover branch and bound
  (branch on a maximum-degree vertex: take it, or take all of its
  neighbours) with matching lower bounds, the same kernel reductions
  inside the recursion, and memoisation on vertex masks.

Input is parsed with a single `map(int, data.split())` pass and
adjacency is stored as integer bitmasks throughout, so the hot paths
are big-int operations rather than per-edge Python work.

## Run

The program reads the batch file `/input/<id>.in` and writes one
integer per line (the minimum vertex cover size of each graph) to
`/output/<id>.out`:

```sh
python3 -P -s main.py
```

For local testing, `INPUT_DIR` and `OUTPUT_DIR` environment variables
override the default `/input` and `/output` directories.

Entered on [make.fun](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?ref=esagh3na)
