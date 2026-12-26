# Exact dynamic Top-k for k>=3 contains min-plus matrix multiplication

Research supplement, Dec 26, 2026. This is an unconditional algorithmic reduction, not a claim of a lower bound based on the now-refuted traditional APSP conjecture. The earlier ordinary OMv-conditional Top-2 lower bound remains a separate statement with arbitrary polynomial preprocessing.

## Theorem

Let k>=3 be any fixed integer. Suppose an algorithm maintains the exact minimum sum of the k largest edge weights on an s–t path under single-edge weight changes, on a fixed directed two-terminal series-parallel graph of N vertices plus edges, with preprocessing P(N), amortized update U(N), and amortized scalar query Q(N). Then it computes the exact min-plus product of two n-by-n matrices in time
  O(n^2 + P(Theta(n^2)) + n^2(U(Theta(n^2))+Q(Theta(n^2)))).
The reduction uses simple DAGs of treewidth at most 2 with constant path length k+1 and finite nonnegative edge weights. Polynomially bounded integer matrix entries lead to polynomially bounded integer graph edge weights in O(log N)-bit words. Arbitrary finite real entries are also supported using comparison/addition and multiplication by small integers (the latter avoidable by repeated additions), with the dynamic algorithm understood in the same arithmetic model. No precision-dependent loop is required.

The reduction itself is valid even if all edge-update and query operations are known before execution: more generally any offline algorithm processing a sequence of O(N) updates and exact queries on such fixed graph instances gives a min-plus product algorithm of the corresponding total running time on N=Theta(n^2). Thus this is a genuine offline matrix-product connection, unlike the ordinary Boolean OMv premise which inherently constrains online output.

## Construction for k=3

Let matrix A have finite entries A_{i,j}, and let v be a column of the second matrix. We aim to recover z_i=min_j(A_{i,j}+v_j) for every row i.

Subtract global minimum a0 from A and global minimum b0 from all columns of the second matrix so that M_{i,j}=A_{i,j}-a0>=0 and y_j=v_j-b0>=0. For the offline problem both minima can be found in O(n^2) time. For online finite real vectors, the second minimum may instead be chosen independently per arriving vector, with its own known offset recovered afterward, in O(n). Let W=max_{i,j}M_{i,j}, q=W+1, C=4q*n+1, G=C+W+1. For each column j create a parallel branch consisting of a gate edge followed by n parallel internally disjoint two-edge paths indexed ell=1,...,n. Give the gate variable weight G+y_j. The two static weights on row choice ell are:
  a_{ell,j}=C-q*ell+M_{ell,j},
  b_ell=2q*ell.
After all column branches join at a common vertex r, append a single selector edge from r to t whose weight is x_i=2q*i when querying row i. The graph is TTSP (series and parallel composition), simple and acyclic; every s–t path has four edges. The total graph size is Theta(n^2).

All a,b,x are nonnegative, and
  G+y_j > a_{ell,j} >= 3q*n+1 > max(b_ell,x_i).
The largest path weight is therefore the gate, second largest is a_{ell,j}, and third largest is max(b_ell,x_i). At ell=i the exact Top-3 path cost is
  G+y_j+C+q*i+M_{i,j}.                                  (1)
For ell<i, subtract (1) from the cost of choice ell:
  q(i-ell)+M_{ell,j}-M_{i,j} >= q-W >0.
For ell>i, the difference is
  q(ell-i)+M_{ell,j}-M_{i,j} >= q-W >0.
Thus for every fixed column j and row query i, the unique optimal local branch is ell=i, independent of all other row entries and of y_j. Taking min over j gives
  OPT_3(i) = G+C+q*i+ min_j(M_{i,j}+y_j).
The desired numeric min-plus result is therefore
  z_i=OPT_3(i)-G-C-q*i + a0+b0.
No threshold decision or binary search is needed; one exact scalar query returns the whole entry.

For each column vector of the second matrix, update n gate weights. Then for each row i update the one selector edge and query the optimum. There are O(n^2) updates and O(n^2) queries in total for n vectors, and an O(n^2) graph construction. Fixed offsets C, G and q*i are computable by O(n) repeated additions once q is known. Shifting inputs back is exact. The claimed time follows even for amortized data structure bounds or a single offline operation sequence. Randomized data structures transfer their correctness guarantees to the product algorithm; standard amplification gives polynomial sequence success if required.

For fixed k>3, prepend k-3 common forced edges of weight H greater than every other weight ever used, including gate weights. Since in offline min-plus multiplication all entries are finite and known at setup, choose H=G+max y+max a+max b+max x+1 (overestimate harmless). Every path's k largest then consist of all k-3 forced edges plus its original three largest, so subtract (k-3)H. For truly online unbounded finite vectors, adjust these O(k) common weights per vector to exceed all current values, which preserves the operation count. The graph remains treewidth 2 and each s–t path has k+1 edges.

## Quantitative implications after the 2026 fine-grained advances

The classical relationship of min-plus product to APSP is documented, e.g., by Vassilevska Williams and Williams, "Subcubic Equivalences Between Path, Matrix, and Triangle Problems," FOCS 2010 (primary PDF: https://www.khoury.northeastern.edu/home/viola/classes/papers/VassilevskaWilliamsSubcubic.pdf ). However, the original conjecture prohibiting *every* polynomial savings over cubic APSP/min-plus time is no longer a justified premise:
- Alman and Vassilevska Williams, arXiv:2610.06783v1, https://arxiv.org/abs/2610.06783 , explicitly report truly subcubic APSP and refute the traditional integer/real APSP hypotheses, as well as three thin-hint conjectures; their paper's Section 1.2 and Theorem 4 distinguish those hinted conjectures from ordinary HKNS OMv.
- Saha and Ye, arXiv:2610.20297v1, https://arxiv.org/abs/2610.20297 , report deterministic polynomial-bounded-integer min-plus product time ~O(n^2.9964).
- Yilin Liu, Hexagon preprint 2612.01673v1 dated Dec 13, https://hexagonmath.org/pdf/2612.01673v1 , Theorem 1.1, claims O(n^2.8543) deterministic integer min-plus product (polynomial-bounded integers) on word RAM, the same expected exponent for Las Vegas finite-real min-plus, and O(n^2.8549) deterministic finite-real min-plus, in a word RAM augmented by exact copying, addition and comparison of real registers. Its source page https://hexagonmath.org/2612.01673v1 explicitly identifies the text as primarily AI-generated with partial human checking and mentions a claimed, separate unpublished exponent 2.853965 for integer/Las Vegas-real and 2.854595 deterministic real. We have not independently verified those complicated upper bounds; report them as preprint claims, not unconditional certified records. The direct graph reduction in this note does not depend on them.

Accordingly the exact mathematical conclusion is an implication about *any achieved exponents*. If preprocessing is ~O(N^p), update ~O(N^u), query ~O(N^q0), then exact min-plus can be computed in
  ~O(n^{max(2,2p,2+2u,2+2q0)}).
If p<1.42715 and u,q0<0.42715, with fixed strict savings, this would beat the public 2.8543 claim above for polynomial-bounded integers / Las Vegas reals; p<1.42745 and u,q0<0.42745 similarly for deterministic real 2.8549. To beat even the separately mentioned unpublished integer claim, compare with 2.853965 instead. A balanced ~O(sqrt N) upper bound is not excluded and would yield cubic product time. The old APSP-conjecture “cannot both beat sqrt” inference is therefore deliberately omitted. If a new explicit exponent hypothesis is desired, it must be stated as such and kept compatible with actual known/preprint algorithms; we introduce none.

The earlier fixed-k>=2 OMv-conditional barrier comes from *ordinary* online Boolean matrix-vector multiplication (HKNS STOC15 definition/Theorem 2.2), and allows arbitrary polynomial preprocessing. This min-plus reduction is complementary: works for k>=3 even offline but constrains preprocessing if used to obtain a meaningful exponent. It does not by itself establish a stronger unconditional or conditional dynamic exponent under ordinary OMv.

## Checks

5,250 random row tests were run for n=1..14, arbitrary signed integer matrix/vector entries from a range of size 10,000, using min shifts, explicit enumeration of all n^2 four-edge paths per row and sorting their actual weights. After subtracting the offset, all exact Top-3 answers agreed with direct min-plus matrix-vector multiplication. This validates the formula and constants numerically, independent of any fine-grained hypothesis. Full proof above. Private, not published.

