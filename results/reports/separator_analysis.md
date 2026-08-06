# Why divide-and-conquer does not rescue these instances

Splitting the variables and solving both halves is meet-in-the-middle, and its general form -- tree decomposition -- is the standard *exact* method for factor graphs. Its cost is set not by the number of variables but by the **separator**: the variables both halves share, every assignment of which must be enumerated because each half's optimum depends on it.

| instance | vars | q | bisection separator | cost q^sep | treewidth bound | cost q^(tw+1) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| synthetic frustrated packing | 80 | 8 | 30 | 10^27 | 27 | 10^25 |
| protein design 1AKI | 117 | 16 | 25 | 10^30 | 29 | 10^36 |
| protein design 1BDD | 59 | 16 | 15 | 10^18 | 15 | 10^19 |
| protein design 1CRN | 42 | 16 | 10 | 10^12 | 12 | 10^16 |

## Reading

The separator, not the variable count, is the wall. A balanced split of these graphs leaves a separator of tens of variables, and every one of its `q^|separator|` assignments has to be enumerated before either half can be solved -- which is larger than the brute-force space of many smaller problems. The treewidth bound says the same thing about the best possible decomposition rather than one particular cut.

This is the same wall the exact search hit in experiment 33: after sound dead-end elimination the residual space was still 10^25-10^45, and it is why only the 17-position structure could be proved. It is also why these instances are worth solving heuristically at all -- a graph with a small separator would simply be solved exactly and there would be nothing to benchmark.

Where the idea does work is where the separator is small by construction: chains and trees (separator 1), grids of bounded width, and the linear-chain phase constructions in experiments 12-13, whose constant bond dimension is exactly the statement that their separator does not grow. Sparse structure, not cleverness about which end to start from, is what makes meeting in the middle affordable.
