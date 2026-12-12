# The 28th guest

Read the [four-page note](../guest-note.pdf) or [try the puzzle](../puzzle.html). We use labelled seats to count assignments, and unordered six-person subsets to count groups. A group is regular when all six people have the same number of links to the other five.

## Reproduce both counts

From this directory run the following commands with GCC or Clang on a machine with at least 32-bit unsigned integers.

```sh
cc -std=c11 -O3 -Wall -Wextra count.c -o count
./count
```

The calculation is self-contained. The [recorded output](count.log) lists a witness in each case. It tries every one of the 32 possible connection patterns for each old five-set. It prunes a partially assigned pattern only after enough groups have already been counted. Each witness is checked again with a separate direct count over every six-set. No symmetry reduction is needed.

## Identify the examples

The 25 core seats are numbered 1 to 25. The bit for guest 1 has value 1, the bit for guest 2 has value 2 and so on. The first extra guest is 26. Their core mask is the sparse pair. The second extra guest is 27. Their core mask is all ones except for the omissions given below. The second case digit records adjacency of 26 and 27.

| First digit | Links of 26 | Omissions of 27 | Rooms in the puzzle | Minimum | Ways per room |
|---:|:---|:---|:---|---:|---:|
| 0 | None | None | 3, 4 | 60 | 1,250 |
| 1 | 1, 3 | None | 1, 2 | 46 | 50 |
| 2 | None | 1, 2 | 5, 6 | 46 | 50 |
| 3 | 1, 3 | 1, 2 | 7, 8 | 46 | 100 |
| 4 | 1, 3 | 1, 5 | 9, 10 | 46 | 100 |
| 5 | 1, 3 | 4, 5 | 11, 12 | 46 | 100 |
| 6 | 1, 3 | 6, 7 | 13, 14 | 46 | 100 |
| 7 | 1, 3 | 11, 12 | 15, 16 | 46 | 100 |

These correspond to the 16 examples in [Dyson and McKay](https://arxiv.org/abs/2604.08215). The optional `identify.py` takes the eight [original graph6 lines](https://users.cecs.anu.edu.au/~bdm/data/regsub_eq6.27some.g6) from [Brendan McKay's archive](https://users.cecs.anu.edu.au/~bdm/data/ramsey.html) and checks them and their complements. Supply the file yourself to run just that comparison with Python 3.10 or newer.

```sh
python3 -I -B identify.py regsub_eq6.27some.g6
```

The expected file fingerprint and case correspondence are in [identify.log](identify.log). The existence of additional rooms on 27 vertices without the specified 25-vertex core remains open in this work.

## Three extra guests at once

With no restriction on the first two arrivals, any choice of three extra guests has two with at most 12 core links each, after complementation if necessary. The core is self-complementary. Choose those two, ignoring all groups containing the third. The floor of 36 counts the groups formed by the chosen pair and the core, including groups containing just one member of the pair. The pair loop uses both edge values and every unordered pair of sparse masks with repetition whose individual counts sum to at most 36. It stops counting each candidate only after the current best is exceeded. A direct 28-vertex witness with a universal third guest realizes the bound.

Here 46 counts groups in particular rooms. In the [main paper](../six.pdf) 39 is a proposed upper bound on the number of people needed to guarantee one group in every room.
