# Constant-cost access to the units of selected lists

This note sharpens [38](38_MASTER_LP.md) and [36](36_POWER_TRANSFER.md). Use \(d=2t\) for the number of steps per batch, \(K=d^2\), \(D=(r+1)^4\) for the coarsening divisor. In [38](38_MASTER_LP.md) its local letter \(D\) denotes our \(d\), not this divisor. Write \(l=\lceil\log_2(2d)\rceil\). No quantities pertaining to the hidden grammar are used by the algorithm.

## 1. How many small powers need random access?

Call a run supply **mixed at its source** if, after tracing unchanged passes, it is not just old explicit positions of its source rule. Count such outward values once at their sources, not at every use. Let \(E_q\) count these sources in batch \(q\), including both ends when relevant. Then
\[
                         \sum_q E_q=O(g).                            \tag{40.1}
\]
Indeed an unchanged extreme pass does no work. When an old exterior joins an incoming run with the slot surviving, it exhausts the exterior. Such an exterior cannot reappear on that side while the slot survives. Disappearances and losses also occur only \(O(g)\) times, each involving at most four units. This is the supply argument of [W1](../03_POWERS.md) with all ends open.

In one batch take the internal names \(C_0\) created at exceptional owners. For each pre-pass name \(x\), take the largest \(k\ge2\) in either of the following families, using zero for an empty family.

* The run \(x^k\) is an operation in \(C_0\).
* The run \(x^k\) is an outward supply unit.

Let \(b_x\) be this maximum capped at \(d\). Then
\[
                     \sum_x b_x=O(U+dJ+dE_q).                         \tag{40.2}
\]
Here \(U,J\) are the batch's exceptional explicit volume and owner count. If the same token name occurs at multiple passes, taking a maximum across passes is allowed.

For the proof, pay \(d\) once for each base with any mixed source. For the others, let \(c_x\) count the old explicit positions of letter \(x\) at exceptional owners that are either passed away or consumed by a nontrivial local contraction, summed over the steps of the batch. Each explicit position is consumed at most once before being replaced. New positions are born by a local operation or by an incoming unit retained without a nontrivial operation. By the local operation bound of [34, (1)](34_AMORT.md) and at most four incoming units per step,
\[
                           \sum_x c_x=O(U+dJ).
\]
A purely explicit source is necessarily at an exceptional owner, as all other nonstart owners pass through their extreme child's supply unchanged. Thus every supply of such an \(x\) has length at most \(c_x\). A local run in an exceptional owner has at most \(c_x\) old explicit members and at most four incoming units, each also bounded by \(c_x\). Even several copies of the same source incur only this factor of four. Hence \(b_x\le 5c_x\) for every uncharged base. This proves (40.2).

## 2. A linear-program modification

Use all the profiles, initial pieces, representatives and constraints of [38, §§1–3](38_MASTER_LP.md). Augment the program by variables
\(1\ge r_{x,1}\ge\cdots\ge r_{x,d}\ge0\). For a side option \(p\), let \(b_x(p)\) be the capped maximum defined as in §1 but using only

* the atoms of this option, and
* the run operations in the histories of their pre-transfer bases, including the base node itself.

In each root and orientation separately impose for each \(x,j\)
\[
                     \sum_{p:b_x(p)\ge j} z_{ip}\le r_{x,j}.
\]
These variables need not be forced by unrelated operations. A gate bought merely for another reason can still be built by ordinary powering. A true option uses only outward units and their bases' histories in \(C_0\). Thus the hidden integral choice satisfies the constraints by taking \(r_{x,j}=\mathbf1_{j\le b_x}\).

Replace the objective (38.6) by
\[
             l\left(\sum_{v\ {\rm ordinary}}y_v+
                       \sum_B |B|x_B+\sum_{i,j}u_{ij}\right)
                    +\sum_{x,j}r_{x,j}.                              \tag{40.3}
\]
In the notation of [38](38_MASTER_LP.md) its hidden witness costs
\(O(l(m+e+U+dJ)+dE_q)\) by (40.2), the linear total representative length, and (38.2).

Round as there, activating also each table entry with \(r_{x,j}\ge1/6\). For every base \(x\) which is available and has a nonempty activated table, put \(j_x=\max\{j:r_{x,j}\ge1/6\}\). Build the first \(j_x\) powers by successive concatenation. If \(j_x=d\), also build the multiples \(d,2d,\ldots,d^2\) by successive concatenation of the \(d\)-th power. Total cost is \(O(\sum r_{x,j})\). Do this after the ordinary and forced gates and the large powers are available. Gates needed to obtain bases do not depend on these extra tables.

**Claim.** Every atom \(x^k\) with \(k\ge2\) used from a kept option after final trimming satisfies \(j_x\ge\min(k,d)\).

As in [38, §4](38_MASTER_LP.md), the base itself is available. Take a raw position in this atom. Every option in the last half of the same covering mass has that raw position in its retained segment. Its profile sends the position no earlier. If it sends it later, the later base contains in its history the whole actual run of exponent at least \(k\) contracted at the earlier step. If it sends it at the same step, the later profile removes at least as many copies of \(x\) at that position. For a prefix the two pre-removal cursors are ordered. Equal-letter suffixes reaching the same position have the same left endpoint and the later cursor is at least as far right. The suffix case is reversed. The retained options take whole atoms. Both cases force \(b_x(p)\ge\min(k,d)\) in every option of the last half. Its mass is at least \(1/6\), proving the claim.

For \(k<d\) use the table directly. For \(d\le k<d^2\) use at most two entries by radix \(d\). For \(k\ge d^2\), (38.3) supplies some actual \(x^M\) with \(0\le M-k\le d\). Append \(k-(M-d)\) copies to the shifted handle \(x^{M-d}\) using at most one table entry. Omit zero-length parts. Thus **each used atom costs \(O(1)\)**, including any join.

Now select representatives with the same probabilities as in [38, §4](38_MASTER_LP.md). Only the union of their used intervals is built. Its expected price including interval trees is \(O(l\sum_B |B|x_B)\), exactly the scale in (40.3). A missed segment costs \(O(d)\), with probability at most \(d^{-2}\). Each interval query still uses \(O(l)\) references. Middle pieces and activated ordinary gates can keep the old \(O(l)\) allowance. Use the same deterministic conditional-mean rounding with prices proportional to \(|B|\) for selected representatives and \(d\) for uncovered demands. This proves a per-batch cost outside the large-power interface of
\[
                         O(l(m+e+U+dJ)+dE_q).                         \tag{40.4}
\]
At \(t=\max(2,\lfloor\sqrt R\rfloor)\), (40.1) and [30, (4)](30_MAIN.md) give a total mean \(O(g\sqrt R\log(2+R))\).

## 3. A separate improvement for arithmetic residues

At the same \(t\) we can avoid a logarithm on the term counting large requests in [36, (P3)](36_POWER_TRANSFER.md). Let \(B\) count the nonempty large-request groups, including small and tail requests before the quotient filter. Then
\[
                              B=O(g+S/K).                            \tag{40.5}
\]
Pick one request per group. The exceptional classes in [36](36_POWER_TRANSFER.md) contribute \(O(g)\) groups. Direct explicit requests or offsets of at least \(K/2\) give \(O(S/K)\) groups. In the remaining case the supply has length at least \(K/2\), and its source was mixed or used at least \(K/2\) pure old explicit positions. Indexing by step and base, a source feeds just one group. This proves (40.5).

Set \(w=\lceil\sqrt{r+1}\rceil\) at a guess \(r\). In each group build all \(j w^i\) copies of the base, \(1\le j\le w\), \(0\le i<8\), by successive additions at each position. The last entry at one position starts the next position. Since \(w^8\ge D\), every positive number below \(D\) needs at most eight references. The unit of size \(D\) itself is also available at constant additional cost. Use this for all small requests and all residues of \(k\) and \(k-d\) from [36](36_POWER_TRANSFER.md). The tail \(k>2^{2r}\) still uses binary powering. At the correct guess the **whole arithmetic interface** now costs
\[
                    O(g+B\sqrt R+N)+\sum_j C_j .                     \tag{40.6}
\]
Here \(N\) counts all distinct large requests, \(C_j\) is the ordinary cost of the addition answer in group \(j\), and \(S\) has mean \(O(gR)\). Use (40.5), [36, (P1)](36_POWER_TRANSFER.md) and \(K=\Theta(R)\). The non-oracle part of (40.6) has mean \(O(g\sqrt R)\).

Combining (40.4) and (40.6) improves (2) in [30](30_MAIN.md) to
\[
          \boxed{\ O\!\left(g[\rho(2R+1)+\sqrt R\log(2+R)]\right).\ }  \tag{40.7}
\]
In the unconditional adaptive version replace \(\rho(2R+1)\) by \(O(L/\log(2+L))\) with \(L\) from [30, (9)](30_MAIN.md). The power term remains an obstacle for the worst case. This refinement is not needed for the equivalence.
