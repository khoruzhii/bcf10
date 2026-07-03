# BCF10: Boolean Cubic Forms in Ten Variables

[![arXiv:2607.02365](https://img.shields.io/badge/arXiv-2607.02365-b31b1b.svg)](https://arxiv.org/abs/2607.02365)
[![arXiv:2606.28473](https://img.shields.io/badge/arXiv-2606.28473-b31b1b.svg)](https://arxiv.org/abs/2606.28473)

Supplementary C++20 code for the classification of Boolean cubic forms in ten
variables and the Reed--Muller weight-distribution computation based on that
classification.

Core reusable code is in `src/`. Standalone reproduction and inspection
programs are in `exp/`.

## Reproducibility Examples for "Classification of Boolean Cubic Forms in Ten Variables"

### Complete Invariant Test

`tests/test_invariant.cpp` is a small deterministic test and benchmark for
`src/invariant.h`. It checks GL(10,2)-invariance on random forms in dimensions
8, 9, and 10, checks the hardcoded 348 m=9 representatives, verifies that
their invariant hashes are all distinct, quickly probes expressiveness on
random m=10 forms by counting distinct hashes, and reports basic timing
numbers for random forms.

Compile and run:

```bash
g++ -std=c++20 -O3 -pthread -I src -I third_party tests/test_invariant.cpp -o bin/test_invariant
bin/test_invariant
```

Example output:

```text
GL(10,2) invariance on hardcoded m=9  reps  : 64/64
GL(10,2) invariance on random    m=8  forms : 64/64
GL(10,2) invariance on random    m=9  forms : 64/64
GL(10,2) invariance on random    m=10 forms : 64/64

speed m=8 : 1000 random forms, 106 ms total, 0.106 ms/form,
speed m=9 : 1000 random forms, 259 ms total, 0.259 ms/form,
speed m=10: 1000 random forms, 501 ms total, 0.501 ms/form,

all m=9 representatives : distinct hashes 348/348
random m=10 orbit hashes: distinct 1000/1000 samples
```

### Rank-Stratified BFS

`exp/bfs9.cpp` is a complete rank-stratified BFS example for Boolean cubic
forms in 9 variables. It starts from the unique rank-1 orbit `x0*x1*x2`,
expands by adding rank-1 cubics, identifies orbits with `src/invariant.h`, and
stops after finding all 348 nonzero m=9 orbits.

`exp/bfs10.cpp` is the analogous m=10 code. It is included as a readable
version of the catalog-construction principle; a direct full run is expected to
be long and should be split for production use.

Compile from the repository root:

```bash
g++ -std=c++20 -O3 -pthread -I src -I third_party exp/bfs9.cpp -o bin/bfs9
bin/bfs9 -r 4
```

Example output:

```text
rank    rows      known      time
----  ------  ---------  --------
   1       1     1/348     0.002s
   2       2     3/348     11.56s
   3       8    11/348       1.1m
   4      38    49/348       5.7m
```

Completed layers are written to `data/bfs9/layer_RR.npy` or
`data/bfs10/layer_RR.npy`. These files store the representative and the
rank-1 terms giving its alternating-rank decomposition. The rank layers can be
compared with Table 2 of the paper.

### Graph-Isomorphism Tests

`exp/gi.cpp` compares selected catalog pairs using the orthogonality graph
`G_f` and the colored incidence graph `B_f`. When GI hashes match, the program
also constructs and checks an explicit graph isomorphism through canonical
labels.

This demonstrates the certification role of graph isomorphism: `G_f` or `B_f` alone are not complete in dimension 10, while the pair `(G_f, B_f)` is complete in m=10 invariant.

Compile and run:

```bash
g++ -std=c++20 -O3 -pthread -I src -I third_party exp/gi.cpp -o bin/gi
bin/gi
```

Example output:

```text
| pair             | isomorphic G_f  | isomorphic B_f  |
| ---------------- | --------------- | --------------- |
| f_341 vs f_342   |       NO        |       NO        |
| f_381 vs f_382   |       YES       |       NO        |
| f_441 vs f_442   |       NO        |       NO        |
| f_496 vs f_497   |       NO        |       YES       |
| f_1097 vs f_1144 |       YES       |       NO        |
| f_1386 vs f_1387 |       YES       |       NO        |
```

### Stabilizer Orders

`exp/stabilizer.cpp` is a compact example around `src/stabilizer.h`. It parses
selected catalog representatives, computes their natural dimension and
stabilizer order, and prints a table together with the invariant hash.

Compile and run:

```bash
g++ -std=c++20 -O3 -pthread -I src -I third_party exp/stabilizer.cpp -o bin/stabilizer
bin/stabilizer
```

Example output:

```text
| form   | representative                           | dim | |St|           | invariant hash   |
| ------ | ---------------------------------------- | --- | -------------- | ---------------- |
| f_12   | 012+034+067+135                          |   8 |        2359296 | 751a7b0c180666ff |
| f_31   | 012+034+057+147+156+236                  |   8 |            192 | 06d55037e205023f |
| f_32   | 012+034+056+078                          |   9 | 12128668876800 | 8edd24685be67c7a |
| f_204  | 012+034+057+058+134+167+238+246+256+268  |   9 |             48 | 3f53b8383a2d958b |
| f_349  | 029+035+078+125+248+568                  |  10 |    21139292160 | fe0c80e78564a8ac |
```

### Monomial-Count Reduction

`exp/thickness.cpp` reproduces the GL(10,2) transvection heuristic used to make
catalog representatives sparse. It starts from a hardcoded dense form, performs
a greedy descent with short plateau walks, prints the reduced form, and prints
the change of variables `y = A x`.

This is a heuristic upper-bound procedure for the monomial count in an orbit,
not a certificate of minimum thickness.

Compile and run:

```bash
g++ -std=c++20 -O3 -pthread -I src -I third_party exp/thickness.cpp -o bin/thickness
bin/thickness
```

## Reproducibility Examples for "The Weight Distribution of the Third-Order Reed--Muller Code of Length 2048"

TBD.

## Citation

If you use this work in research, please cite one of the following BibTeX entries.

```bibtex
@misc{khoruzhii2026rmwd,
  author        = {Kirill Khoruzhii and Patrick Gel{\ss} and Sebastian Pokutta},
  title         = {The Weight Distribution of the Third-Order Reed-Muller Code of Length 2048},
  year          = {2026},
  eprint        = {2607.02365},
  archivePrefix = {arXiv},
  url           = {https://arxiv.org/abs/2607.02365}
}
```

```bibtex
@misc{khoruzhii2026cbcf,
  author        = {Kirill Khoruzhii and Patrick Gel{\ss} and Sebastian Pokutta},
  title         = {Classification of Boolean Cubic Forms in Ten Variables},
  year          = {2026},
  eprint        = {2606.28473},
  archivePrefix = {arXiv},
  url           = {https://arxiv.org/abs/2606.28473}
}
```
