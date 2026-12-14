# Are 39 people enough?

> **14 December 2026.** A new [proof proposal for 36](36/README.md) uses samples of nine people. [Try the example](36/index.html) or [read the paper](36/six.pdf). The original proposal for 39 is preserved below.

**Proposed result for independent review · 12 December 2026.** In every simple graph on 39 vertices one can choose six vertices so that each has the same number of neighbours among the other five. The six form a regular *induced* subgraph. Equivalently, N₆ ≤ 39.

[Read the four-page proof](six.pdf) · [Read in a browser](six.html) · [Download the TeX source](six.tex) · [Open the project page](https://theodornengoy.github.io/six-people/)

[Dyson and McKay](https://arxiv.org/abs/2604.08215) gave examples on 27 vertices with no such set. [Paul W. Dyson's 9 December preprint](https://arxiv.org/abs/2612.14762) gives an upper bound of 52. If correct, this argument puts N₆ between 28 and 39 inclusive. The exact threshold remains open. Finding a regular set of *at least* six vertices is a different problem.

The previous version of this repository gave [a weaker bound of 42](https://github.com/TheodorNEngoy/six-people/tree/7d8f9f58438e2d13c8a91585a0fbaf0203413172). This revision also counts overlapping pairs, triples and four-sets using all eight sample positions. It extends the local tables by one vertex and adds a separate check of all labelled eight-vertex graphs.

OpenAI Codex developed the argument and programs for Theodor Engøy. The work is a computational proof proposal, with no claim of priority or independent peer review. Every integer needed to check it is in [graph39.json](verify/graph39.json).

## Reproduce the proof

Use Python 3.10 or newer and a modern GCC or Clang with C11. In a terminal at the top level of this project, run

```sh
cd verify
cc -O3 -std=c11 -Wall -Wextra enumerate.c -o enumerate
python3 -B check.py
```

This checks both the local and the global inequalities. It uses only the Python standard library and the included C enumerator. Run with assertions enabled. The program rejects Python's optimization flag. No solver, network access, downloaded graph database or external graph library is needed. [Expected output](verify/independent.log) is for comparison only. Progress from the C process goes to standard error.

### Optional separate global check

From the same `verify` directory, use a 64-bit machine with a compiler supporting signed `__int128` and run

```sh
cc -O3 -std=c11 -Wall -Wextra direct.c -o direct
python3 -B direct.py
```

This version works from the same JSON without importing the first checker. It traverses 268,435,456 possible graphs on eight labelled vertices. For the first unmarked graph it visits every relabelling and its complement, marking the actual images in a bit set. It checks all 28 six-subsets of a representative for regularity, stopping at the first match. For each admissible representative it sums all 80,640 ordered scores individually, including repetitions. The score terms determined by the first seven positions are precomputed.

The second check covers 6,178 classes and sums 422,553,600 outcomes in the 5,240 admissible ones. Its [largest sum](verify/direct.log) agrees with the first program. The Python wrapper bounds the intermediate absolute values before passing coefficients to C. For each square use its multiplier times the square of the maximum absolute flag value times C(39−r,k). The last factor is the sum of the overlap coefficients by Vandermonde's identity. For each local vector use its sum of absolute values times its largest binomial factor. Multiplying the total by 80,640 gives a 97-bit upper bound. This second program checks the global inequality only. The local enumeration is still necessary.

## How to read the numbers

Read the JSON integers at full precision. Vertices start at zero. For i > j, the edge between positions i and j is bit i(i−1)/2+j. Both indices and bit positions start at zero. In a uniformly ordered sample of eight distinct vertices one independent fair coin chooses whether to complement the whole graph.

Each entry `[weight, "square", r, mask, k, flag, q]` contributes a positive multiple of equation (1) on page 2. It contributes zero unless the first r vertices, in order, have adjacency mask `mask`. The same function q is used on both k-sets. Its index depends only on the unordered set together with the labelled roots.

| Flag | Roots | Additional vertices | Index into q, starting at zero |
|---|---:|---:|---|
| `links` | 6 | 1 | Bit mask of neighbours among the roots, with root 0 least significant. |
| `pair` | 4 | 2 | Sort the two link masks and append the bit for their mutual edge. Rank the resulting triple lexicographically among all possibilities. |
| `rooted3` | 2 | 3 | Two independent roots. Rank the 120 types by the least five-vertex adjacency mask under the six orders of the three additional vertices, fixing the roots. |
| `shape4` | 0 | 4 | Rank the eleven graphs on four vertices by the least adjacency mask over all 24 permutations. |
| `triple` | 1 | 3 | Count internal edges, links to the root and the sum of internal degrees of the vertices linked to the root. Rank these 20 distinct triples lexicographically. |

The local vectors `pools["2"]` and `pools["3"]` are for pairs and triples of independent roots. Count each subset of the common neighbours once. Both lists begin with the empty set and the singleton, then pairs and triples in increasing edge count. Four-vertex types occur in this order of sorted degree strings.

```text
0000  0011  0112  0222  1113  1111  1122  1223  2233  3333
```

The four-cycle is excluded. Next come the 27 types on five vertices with no induced four-cycle and no five-clique. For the pair of roots, append the 90 types on six vertices with those same exclusions and no regular six. Within each of these two sizes, sort by the least adjacency mask over all permutations. Types impossible for a triple of roots can be left in the table because their counts vanish. See [profiles.h](verify/profiles.h) for the two lists of masks.

## Why the first verifier works

1. **Local graphs.** Start with the empty graph. At each size add every allowed neighbourhood subject to the deletion rule on page 3. Each stored key encodes the actual adjacency bits after a permutation, split over two 64-bit integers. A hash collision alone never merges graphs. Uniqueness is unnecessary for coverage. The C program emits subset counts. Python checks the size totals and the weighted inequalities using unbounded integers.
2. **Squares.** For the same roots, mask and flag type, combine positive multiples of outer products into a matrix M by adding `weight × q qᵀ`. This rearranges integer additions. An entry is the combined product of flag values for a pair of sets.
3. **Ordered samples.** For a sample of length L, each fixed ordered tuple of r roots and pair of k-sets meeting in j points occurs `(k−j)!² j! (L−r−2k+j)!` times. Order the first difference, the intersection, the second difference and the unused positions. Multiply by the binomial factors in equation (1). Count a pair both ways if its members differ. For a local term, an unordered independent t-set and a k-set of common neighbours have `t! k! (L−t−k)!` orders, with the binomial factor in equation (2).
4. **Prefixes.** Partition all 2²¹ seven-vertex graphs by a cycle, a transposition and complementation. Of these, 2,026,870 avoid a regular six and fall in 482 classes. For each representative sum the contributions using at most seven positions over both orientations and all 7! permutations. On eight vertices, add one such sum per choice of the last vertex.
5. **Extensions.** Test all 128 extensions of each seven-vertex representative. Discard an extension when any of its eight deletions contains a regular six. Every forbidden six survives some deletion. Add the local terms with t+k=8 and the squares with r+2k=8. For caching, each key is the complete 28-bit mask of a relabelled graph or its complement. Matching degree or deletion data alone never causes a cache hit.
6. **The six-root shortcut.** For each unordered pair of extra vertices, put the remaining roots into a stored six-root mask if possible. The checker verifies that distinct stored masks are in different orbits. There are 15 possible edges on six vertices, so no such graph is isomorphic to its complement. Apply the automorphisms of the target mask to one mapping to recover all mappings. After every mapping the two orders of the pair contribute `M[a,a] + M[b,b] + 2(n−7)M[a,b]` for link masks a and b. Flip the links when the roots are complemented.
7. **The four-root shortcut.** Try every root order and both coin values. The other four positions yield six possible pairs. Each pair coincides with itself, meets four others once and is disjoint from one. For one unordered pair of distinct pairs the coefficients, including both orders and the binomial factors, are 8 C(n−6,2) when disjoint and 4(n−6) when meeting once. The diagonal coefficient is 4.

## Expected checks

All 574,333 local graphs pass the pair inequality. The 60 without an independent triple also pass the triple inequality. Both minima must be nonnegative. Of 61,696 eight-vertex extensions, 56,926 survive, including isomorphic repetitions. Every survivor must have a strictly negative sum.

| Order | Squares | Pair minimum | Triple minimum | Largest sum |
|---:|---:|---:|---:|---:|
| 39 | 398 | 350,238,026,017,640 | 6,814,138,560 | -45,376,831,429,264,563,840 |

The SHA-256 digest of the 56,926 decimal sums, each with its sign and followed by one LF in checker order, is `4110dd764caa52a405569ae64062a7a8ebd7b3eae2343f558425b5126dd57ab9`. This fingerprint helps compare implementations. Both verifiers test the signs directly.

## Try it yourself

[Play the 28th-guest puzzle](puzzle.html) in a browser with JavaScript. It works offline. In each room, 27 people initially avoid all regular six-person groups. Choose who knows you, then page through the resulting groups. The puzzle illustrates the specific construction on 27 vertices. It does not prove the general upper bound.

Read the [separate four-page note](guest-note.pdf) for the exact minimum counts at 28 on these examples. The [counting code and reproduction instructions](guest/README.md) include an optional identification of the published graphs. You can run this calculation independently of the main proof.

## Where to look for a mistake

Approximate optimization and eigenvectors suggested the weights. The proof uses only integer tables. Especially useful checks would be a separate derivation of the overlap factors on page 2, another local enumeration for page 3, or a challenge to the use of relabelling and complementation on page 4. The programs were developed in the same research session. Independent scrutiny of the mathematical argument is still needed.
