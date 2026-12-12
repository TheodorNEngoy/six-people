# Six people with equal numbers of acquaintances

**Proposed bound for independent review, 12 December 2026.** Every simple graph on 42 vertices contains six vertices whose induced degrees are all equal. Degrees here count only edges within the chosen six. This is a finite problem and requires exactly six vertices. The smallest number that guarantees such a group remains unknown.

Read the [four-page argument](six.pdf) or the [offline HTML](six.html). The editable [TeX](six.tex) has the same mathematical content, with the opening examples described in words. The calculation is self-contained. OpenAI Codex developed the argument and code for Theodor Engøy. No independent peer review or priority is claimed.

The [December preprint by Paul W. Dyson](https://arxiv.org/abs/2612.14762) gives 52 as an upper bound. [Dyson and McKay](https://arxiv.org/abs/2604.08215) exhibit graphs on 27 vertices with no such group. If the argument here checks out, these results put the answer between 28 and 42. The related question about groups of *at least* six is different.

## Reproduce the proof

Use GCC or Clang with C11 and a standard Python 3.10 or newer. From this folder run

```sh
cd verify
cc -std=c11 -O3 -Wall -Wextra enumerate.c -o enumerate
python3 -B check.py
```

The verifier reconstructs every local graph. No graph database, optimization software, scientific packages or network connection are required. Do not use Python's optimization flag, which removes assertions. Running the C program alone prints the enumeration counts. Its `--stream` mode also sends small integer counts to the Python verifier. The [expected output](verify/independent.log) is for comparison only.

## How to read the numbers

Each JSON file gives the number of vertices, a window of eight, two local weight vectors and a list of terms. Read the integers at their full precision. Floating-point conversion can change the result. The sample is ordered uniformly without replacement. Independently, one fair coin decides whether to complement the entire graph. In an ordered graph, pair i,j with i greater than j is bit i(i−1)/2+j, starting at zero.

* A term `[weight, "square", r, mask, k, flag, q]` is the positive integer weight times equation (1). It contributes only when the first r vertices have the specified adjacency mask. Use the same q for both k-sets in the product. Each flag selects the following zero-based index into q.
* For `links` use the new vertex's bit mask of neighbours among the roots, root zero least significant. For `pair` take the two link masks in nondecreasing order, followed by the indicator of an edge within the pair. Use the index in the lexicographic list of all such triples.
* For `edges` use the number of edges among the three new vertices. For `triple` take the number of internal edges among those three, the number linked to the single root and the sum of the internal degrees of the linked vertices. Use the index among the 20 distinct triples so obtained, in lexicographic order.
* `pools["2"]` and `pools["3"]` are the weights for independent roots of size two and three. Count each subset once. In both vectors begin with empty and singleton. Continue with pairs of 0 or 1 edge and triples of 0, 1, 2 or 3 edges. Four-vertex types follow in the order of these sorted degree strings.

```text
0000  0011  0112  0222  1113  1111  1122  1223  2233  3333
```

The omitted four-cycle would give a regular six with two roots. For the pair of roots, append the following 27 five-vertex types in order of their least adjacency mask over all 120 permutations.

```text
0 1 3 7 11 12 13 15 31 63 75 76 77 79 86 87 95 116 117 119 127 223 235 236 239 255 511
```

## What the verifier sums

For fixed roots, mask and flag type, combine each positive multiple of a square into a matrix M by adding the outer product `weight × q qᵀ`. This only rearranges integer sums. A matrix entry is the combined weighted product of flag values for one ordered pair of sets.

1. **Local graphs.** The C program starts with the empty graph. At each size it adds every allowed neighbourhood subject to the deletion rule on page 3. Each stored key encodes adjacency bits after a permutation, split over two 64-bit integers. A hash collision alone never merges graphs. Uniqueness is unnecessary for coverage. The program emits subset counts in the order above. Python verifies the two local inequalities and checks that each row counts the right number of subsets of every size.
2. **The first seven positions.** Use a cycle, a transposition and complementation to partition all 2²¹ seven-vertex graphs. The 2,026,870 labelled graphs avoiding a regular six fall in 482 classes. For each representative sum the prefix terms over both orientations and all 7! permutations. Each ordered root tuple and ordered pair of k-sets meeting in j points occurs `(k−j)!² j! (7−r−2k+j)!` times, including the orders of unused vertices. Equation (1) supplies the additional binomial factors. The pair is counted in both orders when its two members differ. For each local term, an unordered independent t-set and an unordered k-set of common neighbours have `t! k! (7−t−k)!` orders. Multiply by the binomial factor in equation (2).
3. **Eight positions.** Test all 128 extensions of each seven-vertex representative. Discard the extension if any of its eight vertex deletions contains a regular six. A forbidden six always survives some deletion, so this is exact. For the prefix contribution, add the eight precomputed sums, one for each possible last vertex.
4. **The remaining squares.** For each of the 28 unordered choices of two extra vertices, put the other six roots into a mask with nonzero weight, if possible. Six vertices have 15 possible edges, so a graph on six vertices cannot be isomorphic to its complement. The checker requires distinct stored six-root masks to lie in different orbits under relabelling and complementation. It accounts for every mapping to the selected mask by applying its automorphisms to one mapping. For link masks a and b after each such mapping the two orders contribute `M[a,a] + M[b,b] + 2(n−7)M[a,b]`. The link masks are complemented when the roots are complemented. This gives the full sum over 2 × 8! choices, with no division or symmetry assumptions on the vectors q.

## Expected checks

All 574,333 local graphs pass the pair inequality. The 60 without an independent triple also pass the triple inequality. Their minima must be nonnegative. Of 61,696 extensions tested, 56,926 survive, including isomorphic repetitions. Every survivor must have a strictly negative sum.

| Order | Squares | Pair minimum | Triple minimum | Largest sum |
|---:|---:|---:|---:|---:|
| 42 | 1,497 | 19,323,707,108,837,827,231,809,982,800 | 0 | -72,358,015,184,982,168,491,189,465,379,072,000 |

The SHA-256 digest of the 56,926 signed decimal sums, each followed by one LF in checker order, is `d826fab1f1e49f40d59ca37c5116f4057d243603a365e9ab599a7064f7ed990d`. This fingerprint helps compare implementations. The verifier checks the inequalities themselves.

## Try it yourself

[Play the 28th-guest puzzle](puzzle.html) in a browser with JavaScript. It works offline. In each room, 27 people initially avoid all regular six-person groups. Choose who knows you, then page through the resulting groups. The puzzle illustrates the specific construction on 27 vertices. It does not prove the general upper bound.

Read the [separate four-page note](guest-note.pdf) for the exact minimum counts at 28 on these examples. The [counting code and reproduction instructions](guest/README.md) include an optional identification of the published graphs. You can run this calculation independently of the main proof.

## Where to look for a mistake

Approximate optimization and eigenvectors suggested the weights. The proof uses only the integer tables, checked with unbounded Python integers. Especially useful checks would be a separate derivation of the overlap factors on page 2, a different enumeration of the allowable common-neighbour graphs on page 3 or a direct summation of the ordered samples on page 4. Reproducing the program output is one check. Independent scrutiny of the argument is still needed.
