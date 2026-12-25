# One scalar auxiliary symbol cannot suffice for ternary ordinary DTW
2026-12-26 Beijing. Standalone lower bound, exact oracle, arbitrary query length, adaptive/nonadaptive. p=1 only.

## Theorem
Let fixed finite scalar alphabet S subset R contain at least three distinct points. If query alphabet is S plus at most one extra real value, there exist two distinct input words of length 6 over S with identical ordinary DTW distance to every allowed query (nonempty arbitrary length). Thus no exact recovery possible, even adaptive with unlimited queries, for n>=6. In particular Hu et al. arXiv:2612.19393v1 Appendix G ternary extension cannot retain the binary one-auxiliary palette. Prior paper says ternary extension open, but does not explicitly require one auxiliary for ternary; this is a precise obstruction, not a criticism of their multi-aux recovery objective. Our separate finite-alphabet upper uses 2sigma auxiliary values and O(sigma n) queries, which is consistent with lower ≥2.

Proof via binary one-sided exterior equivalence below.

## Lemma: arbitrary high-side exterior query alphabet
Let query alphabet be {0} union [1,infinity), i.e. any number of query values on high side, none inside (0,1) or below 0. Input words
 s=100101, t=101001
both length6, start/end1, two interior zero runs of lengths 2,1 and 1,2 separated by a singleton1. Then d_DTW(s,q)=d_DTW(t,q) for EVERY nonempty q over that alphabet.

A warping path is monotone in query row and input column, with steps horizontal (advance input only), vertical (advance query only), diagonal (both). Each query row visits a nonempty interval of input positions. High query row y>=1 pays w=y−1>=0 per visited input1 and w+1 per visited input0. Low row y=0 pays 1 per visited input1 and 0 per visited input0. Thus reassigning a high row's visited interval to one singleton input1 always nonincreases its cost, saving >=1 for each zero comparison previously in that row, while extending low row over new zero columns costs zero and over a singleton one costs at most1.

### Case 1: no low query rows
Let k=|q|, m=|s|, z=#zeros(s), w_i=q_i−1>=0. All query rows high. Any path has at least max(k,m) cells, each row at least one, each zero input column visited at least once. Hence cost >= sum_i w_i + z + (m−k)_+ min_i w_i.
If k>=m choose expansion of input repeating any input1 to length k, exactly one cell each row, each zero visited once, attains bound. Input1 exists. If k<m choose a row i* of minimum w_i, give it contiguous input interval of length m−k+1, and every other row exactly one input position (in order). This makes every input col visited once; cost attains bound. Thus distance depends only m,z and query, not order. Applies both s,t.

### Case 2: at least one low query row
Call a zero run COVERED if at least one low row visits some position of that run. We show any optimal path can be normalized to cover BOTH zero runs with no cost increase. Label input positions abstractly as
  1_initial, Z1 (one or two zeros), 1_middle, Z2 (one or two zeros), 1_final.
All high rows with roles changed below will be mapped to singleton input1. All untouched rows preserve their original cells. Connections remain legitimate horizontal/vertical/diagonal transitions; detail below.

#### Repair when one zero run covered and the other not
Suppose Z1 covered and Z2 not. Let low row i be the LAST low row visiting any column strictly before Z2. It exists because Z1 covered, and its final visited position r lies in Z1 or at 1_middle (at or after an earlier covered zero). It cannot touch Z2 since assumed uncovered. Extend row i's interval end from r to last position of Z2 by visiting intervening columns horizontally. New cost <=1 (at most the middle singleton1; all other new cols zero).

Every query row after i and before reaching final1 is high: a low row in those columns would either visit a position before Z2 (contradicts last choice) or visit Z2 (contradicts uncovered). More explicitly, consider rows after i whose old interval intersects any column from r through end of Z2; disregard possible shared occurrence at r by a low row, impossible by last choice. They form a contiguous block of high rows. Include the row that also crosses into final1, if any. Reassign all these high rows to singleton final1. Rows after this block already visited only final1. There is at least one changed high row because old path had to visit Z2 but no low row visited it. Reassigned rows after extended low row can enter final1 diagonally (advance both indices once), then progress vertically at final1; following untouched rows also at final1, so valid. No row omitted.

Every cell originally visiting Z2 belongs to a changed high row, so costs saved >=|Z2|>=1, while new low cost <=1. Additional savings nonnegative because each changed high row retains at least one cost w_i and reduces its mismatch and degree. Earlier covered Z1 remains covered. Thus new path covers both zero runs at no larger cost.

If Z2 covered and Z1 not, reverse BOTH q and s (DTW costs unchanged by reversal); reversed configuration is first covered, second uncovered. Apply same operation and reverse back. Query alphabet closed under reversing order, no change of values. No need to assume input is symmetric or query fixed under reversal.

#### Repair when neither zero run covered
Every low row then visits only input1 positions. Because the three singleton ones are separated by nonempty zero runs, its visited interval must be a single position (one of 1_initial,1_middle,1_final). Choose any low row and an adjacent zero run in direction forward or backward (exists for all three ones). If choosing forward, select the last low row at that one position, extend its interval through the immediately following zero run. Added cost zero (all newly visited positions zero). All intervening rows previously crossing that zero run high until next singleton1; reassign to that adjacent next1, including row crossing into it, exactly as in previous repair. Any subsequent row already starting at that next1 can be left unchanged; if first such row previously started BEFORE next1, include it in reassigned contiguous high block. This preserves monotone connections and decreases mismatch cost by at least one. Backward case symmetric by reversal. Now at least one zero run covered, so previous repair covers remaining.

Hence any optimal path in Case2 can be taken with both zero runs covered. In fact argument generalizes to any number of internal nonempty zero runs separated by singleton ones and surrounded by singleton ones, by propagating coverage one run at a time to adjacent unmatched run (reassign high rows only through next singleton1; all later low covers untouched).

### Transfer duplicate zero between runs
Starting with normalized optimal alignment for s (both zero runs covered), collapse its length-two first zero run into one zero column. Map the two adjacent identical zero columns to one, shift later columns left, and remove any duplicate consecutive grid cells. Monotone path remains valid (steps zero after projection become removed; horizontal/vertical/diagonal remain allowed, or vertical if diagonal's two input cols collapse), still visits every query row because duplicate grid cells share row. Cost nonincrease, all zero column matches retained except duplicates; in particular coverage of remaining second zero run unaffected.

Now duplicate second (single) zero col to length two. Choose ANY low row that visits this zero col. Split the old column into two adjacent identical ones (zeros! input symbol zero); map all cells before the chosen cell to first copy, insert one horizontal step at chosen low row to second zero, and map all subsequent cells from old col to second copy, shifting later columns right. Valid monotone path, extra low cell comparing 0 to0 cost0, no other cost change. Result input t, so d(q,t)<=d(q,s). Starting from normalized optimal for t, collapse second run and duplicate first gives reverse inequality. Done.

### Stronger class
The same proof transfers duplicate zeros between any two internal runs once all are covered, provided zero runs nonempty, each separated and bracketed by singleton ones. Thus within this family with fixed run count, total zero count, all positive zero-run length allocations are indistinguishable by any one-sided exterior-high query alphabet. This generalization is optional; length-6 pair sufficient.

### Reflection and affine scaling
Reflect 0<->1 by map x->1−x on inputs and queries, preserving absolute distances. Reflected pair indistinguishable for query alphabet (−infinity,0] union {1}. Positive affine transformations to any two distinct real values preserve distance up to common positive scale. Thus if input restricted to pair a<b and query alphabet contains only a and real values >=b, there is indistinguishable length6 pair, with arbitrary high query values allowed. Likewise if alphabet only b and real values <=a via reflected pair.

## Consequence for scalar alphabet with >=3 values
Write S={a_1<...<a_sigma}, sigma>=3. Add only one auxiliary value mu.
- If mu>=a_2 (or no auxiliary), restrict hidden inputs to lowest pair a_1,a_2. Every allowed query value is either a_1 or >=a_2. Affine lemma produces equivalent pair.
- If mu<a_2, then mu<=a_{sigma−1}, restrict hidden inputs to highest pair a_{sigma−1},a_sigma. Every allowed query value either a_sigma or <=a_{sigma−1}. Reflected lemma gives equivalent pair.
Thus at least TWO scalar auxiliaries required to recover all inputs length<=n for sigma>=3,n>=6. More precisely necessary query alphabet must contain some value less than a_2 apart from a_1 (to avoid first pair obstruction) AND some value greater than a_{sigma−1} apart from a_sigma (to avoid reflected last pair obstruction). They cannot be supplied by same extra value. They need not lie within adjacent gaps as far as this argument is concerned; they can be farther outside.

For ternary {0,1,2}, mu single value either >=1 or <1, so explicit invisible s/t rescaled or reflected on an extreme adjacent pair. Adaptive recovery cannot help: every query answer identical, so entire transcript same for any shared random seed (success probability ≤1/2 on at least one pair member). This is an oracle identifiability lower, stronger than query-count lower.

## Scope: ordinary p=1 only
If p>1, exterior-high cost difference |y|^p−|y−1|^p depends y, hence Case1 formula no longer holds with arbitrary high values. Two distinct high auxiliary values can distinguish and indeed our finite p>1 upper uses two outside bases. Do not extrapolate to all p. Reroute part itself remains valid since high mismatch increment >=1, but all-high queries are the problem.

## Primary context and confidence
Hu et al., arXiv:2612.19393v1, Appendix G lists ternary DTW construction extension open. Their binary one-midpoint construction minimal; ITCS23 Hu et al. arXiv:2209.05676 Theorem 6.1 proves some binary strings indistinguishable with binary queries, but our lemma is stronger in permitting arbitrary many high-side exterior real symbols, not just binary values, and gives ternary lower. Check potential prior equivalence characterizations before final novelty claim.
Exhaustive exploratory tests: no differences for q lengths<=9 over {0,1,M} with M=1.1,1.5,2,3,10; also none for lengths<=7 over {0,1,1.2,2,10}. Outside-below queries distinguish the unreflected pair, e.g. q=(-0.1,1) gives 2.3 vs2.5; thus reflection necessary. Interior midpoint likewise distinguishes. Proof independent of finite tests.


## Rerouting clarification (important for both-uncovered case and multiple-run generalization)
When repair extends a low row through an internal zero run whose following singleton1 is not the final input column, the first affected high row that reaches that next1 may originally continue into subsequent input columns. Do NOT reassign that crossing row entirely to singleton1 if it had a longer suffix interval. Instead replace its start by the next1 coordinate, retaining its original end and all cells from next1 onward. All intervening high rows strictly ending before next1 become singleton at next1. If the first row reaching next1 originally starts there (possibly low), leave it unchanged; otherwise it is high because intervening zero run was uncovered. The preceding extended low row ends immediately before next1, so first affected row can enter diagonally, followed by any vertical steps at that singleton1; the crossing row then continues horizontally exactly as originally beyond next1. Subsequent row connections preserved because its original final column is retained. Every high comparison removed from interval before next1 is saved, and any added singleton at next1 costs at most old row's minimum cost w (total degree never increases). Thus cost comparison valid and no later input columns lost. This clarification is unnecessary for the first-covered/second-uncovered length6 case (next1 is final position), but required for both-uncovered repair and stronger many-zero-run family. Reverse analogue truncates end rather than start.

