# Dynamic Matching with Fixed Cardinality in Forests

[Paper (PDF)](paper/main.pdf) · [LaTeX](paper/main.tex) · [Full proof notes](proofs/) · [C++17 reference implementations](code/)

Maintain an exact maximum-weight matching of a fixed prescribed cardinality K in a dynamically updated forest. Edge links/cuts and weight changes take O(log n) worst-case time, the exact global optimum value is available in O(1), and a matching witness takes O(K log n). Upper- and lower-bound cardinality variants and unit-edge-capacity b-matchings are included.

The algorithm keeps an actual optimal matching and its supporting cardinality penalty. Alternating paths repair the penalized optimum after a single change, after which at most a constant number of cardinality-neighbor steps restore the target. On a fixed path, a much simpler segment tree over alternating vertex potentials and unmatched gaps gives O(n) initialization, O(log n) weight changes, and O(1) value queries. A bijection to the event path solves whole-array exact-k or at-most-k disjoint subarrays with arbitrary signed weights, including position-dependent opening/closing rewards, in the same bounds; interval output takes O(k).

For arbitrary online target cardinalities, arbitrary scalar penalties, or fixed-K arbitrary spatial range queries, a rectangular OMv reduction gives the conditional update/query exponent tradeoff p+q≥1, already on paths and signed arrays, even for +1 weight updates. This does not apply to the fixed global target algorithm.

The two reference implementations use signed 64-bit integers under the documented intermediate bounds. The simple variant initializes in O(n log n), the linear variant in O(n). Each was tested against exhaustive small-instance comparators on 355,000 dynamic matching cases and 153,000 dynamic array cases.

Compile either supplied test with g++ -std=c++17 -O2 and run it from the code directory. The forest theorem uses top trees; the C++17 code implements the path version.
