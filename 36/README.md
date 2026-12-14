# Are 36 people enough?

[Four-page proof](six.pdf) · [Web version](six.html) · [Try a group of nine](index.html) · [Integer certificate](graph36.json)

**Proposed theorem, 14 December 2026.** Every simple graph on 36 vertices has a regular induced subgraph on exactly six vertices. In a room of 36 people with mutual acquaintances, six can be chosen so each knows the same number of the other five.

[Dyson and McKay](https://arxiv.org/abs/2604.08215) give a counterexample on 27 vertices. [Dyson’s December preprint](https://arxiv.org/abs/2612.14762) gives an upper bound of 52. The [earlier proposal for 39](https://github.com/TheodorNEngoy/six-people/tree/e67bbd785908a071f8a1bd0ed6136e713724e528) used samples of eight. This revision uses a ninth vertex and a new integer certificate. If correct, it leaves 9 possible values, 28 through 36 inclusive. The separate question about at least six vertices has different bounds.

Theodor Engøy initiated and directed the project. OpenAI Codex in Persistent mode, identified in the project as GPT-6.3 Astra, developed the argument, computed the weights and wrote and ran the programs. No independent human review of this revision or determination of priority is claimed. The public AI Proof Watch item for 39 concerns the earlier version only.

## Check the result

Use Python 3.10 or newer. The full check also needs GCC or Clang with C11, C++17 and signed 128-bit integer support. The scripts use only standard libraries, perform no downloads and build the executables in a temporary directory. Leave assertions enabled.

| Command | What it proves computationally |
|---|---|
| `python3 -IBu verify.py --witness` | Python alone sums all 725,760 orders and orientations for the pattern closest to zero. |
| `python3 -IBu verify.py --first` | Checks every local inequality and every global sum. |
| `python3 -IBu verify.py` | Also runs the witness test and a separate global implementation. |

Use the CC and CXX environment variables if your compilers have other names. The driver checks the supplied file hashes first. To audit the programs independently of the recorded outputs, run the following from this directory.

```sh
cc -std=c11 -O3 -Wall -Wextra -ftrapv enumerate.c -o enumerate
c++ -std=c++17 -O3 -Wall -Wextra -ftrapv nine.cpp -o nine
python3 -IBu check.py
c++ -std=c++17 -O3 -Wall -Wextra -ftrapv direct.cpp -o direct
python3 -IBu direct.py
python3 -IBu literal.py
```

## One case you can draw

A, B and C form a triangle. H and I know each other. Each of D, E, F and G knows just H and I. A also knows I. There are no other edges.

Any six include at least one of D, E, F and G. Call those four the middle group.

* Without H or I, a selected middle person knows nobody. At least two people from the triangle are present, so someone else knows at least one.
* With just one of H and I, every middle person selected knows one. To keep everyone at one, only one middle person can be present. Even the whole triangle would bring the total to just five.
* With both H and I, a selected middle person knows two. Since H and I know each other, a tie would require exactly one middle person. Then all three people from the triangle are present and I also knows A, making three.

Thus all 84 choices fail. This is the graph closest to zero under the scoring rule. The labelling in [literal.py](literal.py) numbers A–I from 0 through 8 and gives mask 67092086791. Counting strangers replaces each degree d by 5−d, preserving the test.

| Sum over 362,880 orders | Amount |
|---|---:|
| Original | −6,573,943,489,840,491,294,065,856 |
| Complement | +6,573,557,917,083,677,672,616,576 |
| Combined | **−385,572,756,813,621,449,280** |

The positive second line shows why the orientation choice belongs in the proof. The sign of the combined score matters. Its magnitude depends on the normalization of the certificate.

## How to read the numbers

Read the JSON integers at full precision. Vertices start at zero. For i > j, the edge between positions i and j is bit i(i−1)/2+j. Both indices and bit positions start at zero. In a uniformly ordered sample of nine distinct vertices one independent fair coin chooses whether to complement the whole graph.

Each entry `[weight, "square", r, mask, k, flag, q]` contributes a positive multiple of equation (1) on page 2. It contributes zero unless the first r vertices, in order, have adjacency mask `mask`. The same function q is used on both k-sets. Its index depends only on the unordered set together with the labelled roots.

| Flag | Roots | Additional vertices | Index into q, starting at zero |
|---|---:|---:|---|
| `links` | 7 | 1 | Bit mask of neighbours among the roots, with root 0 least significant. |
| `pair` | 3, 4 or 5 | 2 | Sort the two link masks and append the bit for their mutual edge. Rank the resulting triple lexicographically among all possibilities. |
| `rooted3` | 2 | 3 | Two independent roots. Rank the 120 types by the least five-vertex adjacency mask under the six orders of the three additional vertices, fixing the roots. |
| `shape4` | 0 | 4 | Rank the eleven graphs on four vertices by the least adjacency mask over all 24 permutations. |
| `triple` | 1 | 3 | Count internal edges, links to the root and the sum of internal degrees of the vertices linked to the root. Rank these 20 distinct triples lexicographically. |
| `edges` | 0 | 3 | Number of edges among the three vertices. |

The local vectors `pools["2"]` and `pools["3"]` are for pairs and triples of independent roots. Count each subset of the common neighbours once. Both lists begin with the empty set and the singleton, then pairs and triples in increasing edge count. Four-vertex types occur in this order of sorted degree strings.

```text
0000  0011  0112  0222  1113  1111  1122  1223  2233  3333
```

The four-cycle is excluded. Next come the 27 types on five vertices with no induced four-cycle and no five-clique. For the pair of roots, append the 90 types on six vertices with those same exclusions and no regular six. Within each of these two sizes, sort by the least adjacency mask over all permutations. Types impossible for a triple of roots can be left in the table because their counts vanish. See [profiles.h](profiles.h) for the two lists of masks.

## How the two calculations work

* [enumerate.c](enumerate.c) grows the possible common-neighbour graphs one vertex at a time. The deletion rule on page 3 preserves coverage. Each retained key has every adjacency bit of an actual relabelling, and duplicates require equality of both words. [profiles.h](profiles.h) counts subsets by their induced types. Python checks that each order sums to the corresponding binomial coefficient and verifies the local inequalities with integers.
* [check.py](check.py) groups square terms with common roots and flag type into a matrix by summing positive multiples of q qᵀ. For an ordered root tuple and two k-sets meeting in j vertices, the number of orders of an L-vertex sample realizing them in the specified positions is (k−j)!² j! (L−r−2k+j)!. All smaller terms can be summed on eight vertices. An unused last position is accounted for by summing over its possible occupants.
* [nine.cpp](nine.cpp) appends the ninth vertex to each eight-vertex representative in every possible way. It drops a graph if a seven-vertex subset already contains a regular six. Each forbidden six occurs inside such a subset. For a surviving graph, sum its nine eight-prefix scores. For each of the 36 remaining pairs, the other seven vertices serve as ordered roots. A seven-vertex graph cannot be isomorphic to its complement because 21 is odd. One mapping to the required root mask followed by all its automorphisms therefore gives precisely the matching orders and orientations. For link masks x, y the two pair orders contribute M[x,x] + M[y,y] + 56 M[x,y], since 36−7−1 = 28. The minimum code over these pair choices, maps and swaps retains all 36 bits up to the representative number, so matching codes certify equivalence. A second count uses the number of ways to attain the least code as the symmetry group order.
* Five-root terms use the 126 ways of choosing five vertices. For each set, the first program lists every root ordering and orientation that matches a weight table, including both orientations when possible. Among the four remaining vertices, there are six unordered pairs. Over their 24 orders, any fixed first pair occurs four times. Its disjoint partner is then forced, the pair itself is forced at overlap two, and each of the four one-overlap partners occurs once at overlap one. With M symmetric, the resulting multipliers for each diagonal, unordered intersecting pair and unordered disjoint pair are 4, 4(n−7), and 4(n−7)(n−8) respectively.
* [direct.py](direct.py) and [direct.cpp](direct.cpp) calculate the global sums again. They build graphs from order one by all extensions, using degree and neighbour signatures to order vertices. The final key retains all edge bits. The programs explicitly sum every eight-vertex order in both orientations. For a matching five-root tuple they run through all 24 orders of the remaining four vertices. They visit ordered seven-root tuples and skip a prefix only when no remaining term can use it. They do not read the earlier checker’s data or graph list.
* [literal.py](literal.py) implements the two scores directly for a single graph. It uses Python integers throughout. For a different qualifying test mask, supply its decimal value and expected signed sum as two arguments.

In the two C++ stages Python bounds all weighted sums before they are sent to the executable. For a single square term the sum of its binomial coefficients is C(n−r,k) by Vandermonde’s identity. Multiply by its weight and the largest squared entry. The sum of the absolute local weights multiplied by the largest binomial coefficient at that root size bounds the local contribution. Sum these bounds and multiply by 2·9!. The result takes 105 bits. All C++ score arithmetic uses signed 128-bit integers.

## Expected results

| Check | Expected |
|---|---:|
| Local graphs for two roots | 574,333 |
| Local graphs for three roots | 60 |
| Least local scores, two and three roots | 678,096,802,662,994 and 0 |
| Admissible seven-vertex classes | 482 |
| Admissible eight-vertex classes | 5,240 |
| Ninth-vertex extensions tested by the first checker | 1,341,440 |
| Surviving extensions including repetitions | 1,100,102 |
| Admissible nine-vertex classes | 95,902 |
| Admissible labelled nine-vertex graphs | 48,687,621,192 |
| Smallest signed sum | −2,738,813,447,527,438,746,503,188 |
| Largest signed sum | −385,572,756,813,621,449,280 |

Sort the 95,902 signed integers numerically, write each in ordinary decimal with one LF after it, and take SHA-256. The two global programs give the same result.

```text
a1e8c0df30e5ac008b139256aa5867e55400a7bc79c8a726531baf2ebdb0404d
```

## What needs human review

Please check the overlap law on page 2, the reach of the local enumeration on page 3 and the way each program sums over orderings and the complement. The optimization that found the weights used floating point. Every step of the certificate verification uses integers. Matching programs help detect implementation mistakes and still leave the mathematical argument to be assessed.
