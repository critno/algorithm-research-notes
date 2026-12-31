# Independent internal pivot threshold: update exponent 0.940

This supplements the [row-snapshot proof](PROOF.md). It replaces its static/refresh constructions, not the reference-state protocol, true phase schedule, query identity, or exact arithmetic model. It gives the stronger O~((m+1)^.940) deterministic worst-case bound with only the established SODA 2025 matrix multiplication exponents.

## Two separate cutoffs

Use T=M^a to define the base-heavy **query** label set H={v:deg0(v)>T}. As before |H|=h=O(M/T). This is the only set of y for which a saved response R_y is necessary, and the only set of vertex base rows covered by the tables. A base-light queried endpoint before activation still has degree <=T+2L, and a response queried at y outside H still scans <=T base neighbors.

Independently, use S=M^b <=T to split **internal pivots** for constructing tables: J={w:deg0(w)>S}, with j=|J|=O(M/S), and H subset J. A vertex outside J has degree at most S. This classification depends solely on the same frozen base graph. It is not involved in dynamic queries or version creation.

Base tables:
- R contribution from a middle w outside J: enumerate ordered triples of its H-neighbors, as in §3.1, but the total is now O(M S²).
- R contribution from w in J: form Z_{(u,v),w}=A0(u,w)A0(v,w) for u,v in H and w in J. Multiply Z (h² by j) by A0[J,J] (j by j). The resulting columns restricted to H give exactly the remaining R. Keep the full product for next item.
- Q for an internal base edge with an endpoint outside J: assign the outside-J endpoint canonically and enumerate pairs of its H-neighbors; O(M S²).
- Q for internal edges both in J: dot each row of Z with the full corresponding product row (divide by 2).

Thus frozen setup costs O~(M S² + MM(h²,j,j)), including construction/output O(h² j) and dot products. If h²<j there is no issue; bound by padding to declared exponents.

One new immutable row U:
- Replace the low-middle R pair enumeration and low-internal-edge Q loop by the J cutoff. Their combined cost O(M S).
- High-middle matrix Z'_{v,w}=U(w)A0(v,w), v in H,w in J; multiply by A0[J,J]. Use restricted columns H for high-middle R and whole row dots for Q. Pad the H×J×J product to square j, cost O(j^(omega+epsilon)).
- All earlier-nonbase-version pair tables are untouched: charge O(MK/L) via their actual edge scans, including every earlier-created version.

The new per-real-operation expression is therefore
  O~((T+L)^2 + K + [M S² + MM((M/T)^2,M/S,M/S)]/K
       + [M S + (M/S)^(omega+epsilon) + MK/L]/L).
Because the query protocol still only needs response values at H, no table or scan of an additional live label is introduced. All deamortization/replay and finite-space arguments from the original proof remain valid with the new work bounds.

## Numerical bound

From SODA 2025 Table 1 (https://arxiv.org/html/2404.16349v2):
  omega(1,1.5,1)<=2.794633,
  omega(1,2,1)<=3.250035.
Convexity under tensor product/block padding gives, for 1.5<=κ<=2,
  omega(1,κ,1)<=1.428427+0.910804 κ.
Use cyclic symmetry for the shape (h²,j,j). If j=M^(1-b) and h²=M^(2-2a), its exponent is at most
  f(a,b)=1.428427(1-b)+0.910804(2-2a)
provided κ=(2-2a)/(1-b) lies in [1.5,2].

Exact rational parameter choices:
  a=.4696, b=.4090, ell=.4697, k=.8790, x=.9400.
Then b<a and κ=1.0608/.591 ~=1.795. The required exponent bounds are
  max(2a,2ell,a+ell,k,
      1+2b-k, f(a,b)-k,
      1+b-ell, omega*(1-b)-ell, 1+k-2ell).
The accompanying arithmetic check computes every term exactly as a rational and confirms strict <.9400 including fixed matrix multiplication slack. In particular the dominant terms are .9396, .9394, .9393; no new assumptions.

For limiting exponent set a=ell=x/2, b=1.5x-1, k=2x-1. The low refresh, low setup, pair refresh, query support and low query terms equal x. High setup needs
  1.428427(2-1.5x)+.910804(2-x) <= 3x-1
or x >= 5.678462/6.0534445 ~= .938055.
High refresh square padding needs
  omega(2-1.5x) <= 1.5x
or x >= 4omega/(3(omega+1)).
Take the maximum of these exact thresholds; parameter perturbations yield every sufficiently close fixed x above it. The stated .940 theorem uses comfortably positive slack.
