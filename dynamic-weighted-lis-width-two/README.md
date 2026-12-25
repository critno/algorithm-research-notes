# Dynamic Weighted LIS Parameterized by Deletion Distance to Width Two

**Abstract.** Let k be the current minimum number of sequence elements whose removal leaves a sequence that can be partitioned into two strictly increasing subsequences. We maintain arbitrary positional insertions, deletions, substitutions and nonnegative real weight assignments in worst-case polylogarithmic representation-update time. Exact weighted LIS queries for the whole sequence or any position/value rectangle take O((k+1) polylog n) worst-case time, with near-linear space. The parameter k is not supplied and changes dynamically.

**Approach.** On a width-two point set, the weighted chain problem is the complement of weighted vertex cover in a bipartite incomparability graph. A monotone capacitated interval matching has a greedy solution whose state is a scalar cumulative-demand position, and each block has a constant-size composable summary. The dynamic two-chain components allow positional edits and rectangular clipping. A disjoint packing of nonincreasing triples certifies at most 3k outliers; CDQ batch transitions through the clean core evaluate the exact solution without enumerating all pairs. The method is independent of static range-LIS guides and does not require knowing k.

- [Paper (PDF)](paper/main.pdf)
- [LaTeX source](paper/main.tex)
- [Fixed-coordinate weighted matching](proof-support/WIDTH-TWO-DYNAMIC-WLIS.md)
- [Fully dynamic width-two positional structure](proof-support/WIDTH-TWO-FULLY-DYNAMIC-POSITIONAL.md)
- [Deletion-distance algorithm](proof-support/DELETION-DISTANCE-WIDTH-TWO-DYNAMIC-WLIS.md)
- [Companion output-sensitive witness proof](proof-support/OUTPUT-SENSITIVE-WLIS-WITNESSES.md)
