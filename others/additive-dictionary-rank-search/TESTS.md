# Reference implementation checks

Run:

```text
python -B rank_cover.py
```

Observed result:

```text
all 954 exhaustive/random differential cases passed
```

The test compares the rank-search solver with direct enumeration of seed multisets for every nonempty target subset of {1,...,M}, respectively Z/MZ, for M=4,5,6 and seed budgets k=1,2,3. It also checks 300 fixed-seed random small instances, half in each model. On every reported solution, actual represented targets are checked from the returned seed vector. The procedure exercises duplicates, singleton and doubled-seed equations, cyclic graph consistency, positive-bound infeasibility, modular carry branches, and inactive-variable relabelling.

This is a small differential check of the reference implementation, not a runtime benchmark. The general complexity and correctness bounds follow from the proof.
