
# Dynamic vertex connectivity in fixed permutation graphs with changing removal costs

Private companion to PERMUTATION-VERTEX-CONNECTIVITY-ORACLE.md.

## Theorem
Fix a permutation representation of n vertices. Each vertex v has a nonnegative real removal cost a(v), subject to point replacement. For terminals s,t which are nonadjacent, answer exactly the minimum cost of a vertex separator forbidden to remove s,t. For adjacent terminals, answer the analogous separator after excluding the direct edge st; in the unit-cost setting the original maximum number of internally vertex-disjoint paths is one plus this answer. For arbitrary real vertex costs this latter answer is a separator value after removing st, not an asserted max-flow packing interpretation.

For any block size 1<=B<=n, preprocessing and space O~(n^2/B), update and query O~(n/B+B), on the usual exact-real arithmetic/comparison model. Hence with B=ceil(sqrt n), update and query O~(sqrt n), space O~(n^1.5). In the fixed universe a failed nonterminal can be simulated by giving it removal cost zero: a separator of the original graph can always include all failed vertices for free, and exactly the remaining graph is then considered. This does not change fixed permutation ranks and does not claim arbitrary graph edge updates.

## Proof
Use coordinates x(v),y(v) with distinct ranks for the permutation diagram. Define X(i)=sum a(v) with x(v)<=i; Y(j) analogously; F(i,j)=sum a(v) with both coordinates at most i,j. The cost of the crossing scanline is
 D(i,j)=X(i)+Y(j)-2F(i,j).
For each nonadjacent terminal pair orient them coordinate-wise and take the minimum of D on the rectangle in the static note. For adjacent terminals with x(s)<x(t), y(s)>y(t), besides the two separate-terminal singleton neighbor candidates, take minimum on the interval x(s)<=i<x(t) of
 (D(i,y(t)-1)+D(i,y(s)))/2 + (Y(y(s))-Y(y(t)-1))/2 -a(s)-a(t).
Equivalently this is X(i)+Y(y(s))-F(i,y(t)-1)-F(i,y(s))-a(s)-a(t). Also consider transposing x,y. Thus only ordinary rectangular minima, and minima of the sum of two specified columns over a row interval, are needed. All endpoint and singleton formulas follow the static note. A dynamic weighted orthogonal range sum structure (rank grid Fenwick/range tree) finds each singleton neighbor candidate in O(log^2 n) and maintains X,Y.

Partition rows i=0,...,n into contiguous blocks I of O(B) rows. For each block whose first row is l, write D(i,j)=A_I(j)+R_I(i,j), where A_I(j)=D(l,j) and R_I(i,j)=D(i,j)-D(l,j). R is determined by the at most B rows between l and the final row. It is constant as a function of j between their y ranks. Compress columns to O(B) distinct classes. R has Monge orientation (mixed difference -2 a(v)<=0) and at most B nonzero second differences. Define f_I(j)=min_i R_I(i,j). Store:
* A_I as a lazy range-add/min segment tree over all n+1 columns.
* m_I(j)=A_I(j)+f_I(j) in another such tree, for full-block rectangular minima.
* R_I in condensed Monge form and H_I=R_I^T tensor R_I (min-plus product), storing condensations. The ESA 2025 core-sparse Monge multiplication bounds cited in the static note give O(B log B) time and O(B) or O(B log B) space for these, and O(log B) (or polylog B) entry queries. For compressed columns j1,j2, H_I(j1,j2)=min_i (R_I(i,j1)+R_I(i,j2)).
* A sorted list of the local points in the block, including current weights.

Full row block queries: rectangular minima from m_I over the requested y interval. Two-column sum minimum from H_I plus the two A_I point values.

Boundary row blocks: compute the minimum for at most B consecutive rows on a requested column interval directly in O(B log n) rather than multiplying B by interval length. At their first row, start from A_I plus contributions of at most B local rows before that row (represented as O(B) prefix/suffix range adds). Each next local row crosses exactly one vertex of weight a, and D increments +a on columns strictly below its y and -a on columns at or above its y. To minimize over a y interval, apply these updates sequentially to the lazy tree A_I, querying min on the y interval at each row, then undo all O(B) updates. This mutates only temporarily and no dependent structure reads that A_I while the query is executing. For two-column sum, simply read A_I(j1),A_I(j2), compute local contributions by scanning the local points and update two scalars over the O(B) rows. This is O(B+log n). Applying the same structures to the transpose provides the reverse adjacent orientation query.

Update cost: a weight replacement at point (r,c) changes D(i,j) by Delta if exactly one of i>=r,j>=c is true, zero otherwise. For a block strictly preceding row r, all its rows have i<r, so add Delta to a suffix j>=c of A_I and m_I. For a block strictly following r, add Delta to prefix j<c of both. Each operation O(log n); their R_I,H_I,f_I do not change. For the block containing r, update A_I by that same rule for i=l. Recompute local R_I, f_I, H_I from at most B local rows and breakpoints (core Monge multiplication and row minima, O~(B)). Update m_I with the change in A_I, then apply f_I(new)-f_I(old) as O(B) interval adds, since both are piecewise constant on the same O(B) local breakpoint intervals. Update transposed structures identically. The total O~(n/B+B) bound follows. Segment trees across all row blocks use O(n^2/B) cells, and all local condensed products use O~(n). The initial segment-tree arrays can be generated by scanning rows and using weighted dominance sums, O~(n^2/B); no n^2 materialization is needed.

## Scope and caveats
The static scanline separator theorem and adjacent-terminal formula are the exact same representation identities in the previous proof; no re-derivation or unclaimed edge-edit support is assumed. This result supports exact cut VALUES, not fast output of all separator vertices (that can require linear output). No lower bound or novelty claim yet.

