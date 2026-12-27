# Approximating a run-length optimum by a run-length grammar

**Strongest candidate.** Section 7 gives a deterministic polynomial-time \(O(R^{2/3})\) approximation when both the optimum and output use run-length rules. Sections 1–6 retain a simpler compiler and establish the common simulation.

## 1. Theorem and dependencies

Allow ordinary RHSs at their total length and rules \(X\to Y^k\), \(k\ge2\), at cost two, including the exponent. A power operand may also be a letter. Let \(g\) denote the smallest size **in this model** and put \(R=1+\lceil\log_2(n/g)\rceil\). There is a deterministic polynomial-time construction of a run-length grammar of size
\[
        O\!\left(g R^{5/6}\log_2^{1/6}(2+R)\right).                 \tag{R1}
\]
Using only a second-moment estimate gives \(O(g R^{10/11})\).
These are research proof candidates. We use the unweighted rounds and arithmetic ensemble of [31_ENDNAMES](31_ENDNAMES.md) and the pending-run construction of [34_AMORT, Section 3](34_AMORT.md). We give the changes here. The guarantees do not price arbitrary powers at ordinary concatenation cost.

## 2. Periodic residuals

Binarize ordinary rules with \(O(g)\) owners, keep every power rule intact, and remove useless and unit rules. For \(n\ge2\) add a virtual start with one reference to the old root. The old root is now a nonstart owner. For \(n=1\) use the literal. Every round groups maximal equal-letter runs and then merges all adjacent LR pairs, using fresh pairwise-independent fair bits across distinct names. Operations of arity at least two receive fresh names indexed by step and tuple, including the exponent. At a run step every nonstart owner passes its entire first and last maximal runs, counting a uniform value once. At a pair step pass an initial R and a final L. Do the passes bottom up before contracting as in [31_ENDNAMES, Section 2](31_ENDNAMES.md). The interval proof applies without a bound on the number of copies, because a removal entering a surviving copy uses only material already supplied by that copy.

Fix a power owner \(X\to Y^k\). While the original child survives, its \(k\) copies remain, the outside margins stay empty, and there is exactly **one gap word** \(G\) repeated \(k-1\) times. Each adjacent pair of copies receives the same supplies around the same gap, and no substitution crosses a retained copy. Write \(s=|G|\), paying once. If the child survives a full batch, treat this owner as protected. Its external streams pass through unchanged. The copies of the gap evolve identically and stay separated by surviving copies. Thus one selected occurrence per end name charges a given old gap letter at most once, counting its index in one gap. This also holds for a local operation at a specified position of the gap and a specified step.

If \(Y\) vanishes in a step, the old word of \(X\) is \(Y(GY)^{k-1}\) in current letters. It is a factor of the two-sided periodic sequence with period word \(YG\). The surviving value of \(X\), if any, is a factor of the sequence obtained by doing the actual operation periodically.

* In a run step a constant sequence makes the finite owner disappear. Otherwise removing both extreme runs leaves only complete periodic runs. In one period the old \(Y\) consists of at most two runs because it vanishes, so the new period has length at most \(s+2\).
* In a pair step the passes leave a union of whole periodic groups. An initial R cannot pair forward, a final L cannot pair backward, and the retained endpoints cannot require a removed or external partner. The old \(Y\) has length at most two. The new period has length at most \(s+2-F\), where \(F\) counts LR pairs internal to \(G\).

For an infinite extension one may assign names formally by the same operation tuples. To avoid any coins on absent names, whenever the period would be longer than the actual retained word, switch to that whole finite word as a period. Otherwise every period letter is present because a complete period fits into the retained word. This convention only decreases our length bounds.

After loss of the child maintain a period of length \(p\) for the remaining factor, set \(s=p\), and put \(s=0\) on death. A rule \(X\to a^k\) starts in this state with \(p=1\). The same complete-group argument applies to every subsequent step. A constant period makes the owner vanish in the next run step. For a nonconstant period, collapsing cyclic runs gives a cyclic word with unequal neighbors, of length \(p_0\le p\). Pairing on it has expected new period length \(3p_0/4\), by counting its cyclic edges. If we switched to a shorter finite word just after the run, its length \(v<p_0\) has \(v-1\) unequal internal edges. The pair output has expected length at most \(3v/4+1/4\le3p_0/4\). Thus a full round started in the periodic state contracts its measure by \(3/4\) in expectation, assigning zero on disappearance.

Before loss, the repeated gap has at most two incoming units in a step. Its new measure after a run is at most \(s+2\), including the possible switch to periodic form. In a pair step on an old gap of length \(u\), the new measure is at most \(u+2-F\), also on a loss. Its internal edges after a run are unequal. If the periodic state was entered in the run half of this round, its measure cannot increase in the pair half and the internal period edges are unequal, except possibly the closing edge of a newly shortened finite word. The same inequality using just internal edges suffices. Therefore the estimates
\[
 s'\le s+8,\qquad
 \mathbb E(s'\mid\text{old state})\le 3s/4+8,\qquad
 \mathbb E((s')^2\mid\text{old state})\le 7s^2/8+456              \tag{R2}
\]
hold for power owners as well as binary owners. The second moment follows by multiplying the first two bounds. The virtual start has at most two explicit exteriors around a single child and obeys (R2) by the ordinary internal-edge and incoming-unit bound.

## 3. Removing the permanent start exception

In the run-length model \(g\) can be a constant for arbitrarily large \(R\), as for a single power. An additive \(b\) in the exceptional volume could therefore be expensive. When the virtual start's child survives a batch, treat both start exteriors as protected. A final token on the left consists of an interval of the old exterior followed by a consecutive interval of the child's leftward stream. On the right the order is reversed. Either piece may be empty. No old exterior letter leaves its side, so it is paid at most once **in that batch**. A new unit on either side comes from that same child's corresponding end. Old letters can be charged again in later batches. Their total expected cost is \(O(b)\) by (R2), which is affordable as part of the ordinary center budget \(O(gb)\). They never contribute \(b\) to the exceptional volume.

If the child is already gone and the text has length one at batch start, there are no operations and we treat this root as protected with a one-letter center. All other virtual-start batches are exceptional. After loss, a virtual start with length \(v\) satisfies
\(\mathbb E[v'-1\mid v]\le(3/4)(v-1)\).
The potential \(v-1\) thus contracts and pays \(1+v\le3(v-1)\) whenever \(v\ge2\). The loss itself occurs at most once.

## 4. Exceptional volume

Take \(b\) batches of \(t\) rounds, \(T=bt\). Use the binary exceptions of [31_ENDNAMES](31_ENDNAMES.md) for ordinary nonstart rules, namely any slot-loss batch, a live zero-slot state, or a live positive unary exterior. For power rules take the loss batch and all live batches beginning in the periodic state. Use the virtual-start exceptions above. Let \(A\) sum \(1+s\) over exceptional owner-batches, \(G_0\) sum \(s\) over all owner-batches, and \(M\) sum the numbers of distinct end names. One copy of a repeated gap or one period suffices to count its distinct explicit names. By (R2),
\[
          \mathbb E(G_0+M)=O(gb).
\]

For each owner there are at most two loss batches. Newly periodic lengths at the end of a loss batch enter the continuation potential at cost at most the new \(s\). Thereafter they contract by \(3/4\) per round. The same argument applies to the virtual start with \(v-1\). Ordinary owners have continuation contraction \(11/12\) by [31_ENDNAMES, Sections 4–5](31_ENDNAMES.md). Summing these geometric recurrences costs a constant times the initial measures and the measures at the two ends of loss batches plus the number of losses. Cauchy–Schwarz over histories and batch indices bounds these adaptive loss terms by \(O(\sqrt b)\) per owner using (R2). Alternatively [31_ENDNAMES, Section 7](31_ENDNAMES.md) applies verbatim to (R2) and bounds the mean maximum over all times by \(O(\log(T+2))\) per owner. Consequently
\[
      \mathbb E A=O(g\sqrt b),\qquad
      \mathbb E A=O(g\log(T+2))\quad\text{with the stronger test}. \tag{R3}
\]

## 5. Compiling the end trees with native run rules

Use one entire history tree per distinct end name, with separate copies of children in a run. Let \(C_q\) consist of internal operation names created at exceptional owners in batch \(q\), and put \(H=\sum_q|C_q|\).

* In a periodic state there are at most \(p\) distinct local operation names in a step because retained groups are complete periodic groups. In a transition from a repeated gap to a period there are at most \(s+2\). While the child survives, the operations in all repeated gaps are identical. By the stepwise bounds above the local count in an exceptional owner-batch is \(O(t(s_{\rm initial}+t))\). Binary owners obey the same coarse bound. Hence \(H=O(t^2 A)\).
* A local operation at a protected owner stays between surviving slots, inside a surviving repeated gap, or in a protected virtual-start exterior. A transparent alias creates nothing. Thus the internal histories of operations at exceptional owners, and of the tokens inside all units just before transfer through a surviving protected interface, lie in \(C_q\). This is the immovability argument of [34_AMORT, Section 1](34_AMORT.md). Subsequent mergers of units within a protected gap need not themselves be in \(C_q\).
* Count tree occurrences with multiplicity. Any event created at a protected owner occurs at most once in the chosen trees when indexed by rule, step and local position. For a power owner the position is in one representative gap, as proved above. For the virtual start there is only one occurrence. Each protected owner creates \(O(s_{\rm initial}+t)\) such events in the batch, since at most four incoming units per step can induce new groups, and other genuine groups decrease the explicit count. Thus the total occurrences outside \(C_q\), summed over batches, are \(O(G_0+tgb)\).
* Inheriting the extreme streams through protected and transparent nonstart owners leads to at most \(2A\) directed source streams over the batches, each with at most \(2t\) units. The virtual start supplies no stream. There are \(O(t^2A)\) distinct words of consecutive units. A unit is never split in a subsequent step.

Capture only internal names with at least \(\tau=2t\) occurrences in their batch's trees. Their internal descendants are captured too. Their definitions cost
\[
                O\big(H+(G_0+tgb)/\tau\big)
\]
using one native rule per pair or power. Stop at captured nodes, original letters, and also at any remaining run whose base is a captured node or a letter. Such a pending run costs one ordinary run-length rule when needed, independently of its exponent. Across all trees there are at most \(\tau H\) uncaptured occurrences of names in the exceptional sets. Call these occurrences rare.

A tree all of whose internal names are exceptional and which has \(r\) rare occurrences has at most \(1+2r\) frontier atoms. Each expanded pair adds one leaf to the initial count of one. An expanded run has uncaptured internal children, so its degree is charged to those distinct rare child occurrences. An end tree owned by an exceptional rule can thus be spelled directly. For a protected tree the two sides are consecutive intervals of whole supplied units surrounding old explicit letters, with either side possibly empty. Move the at most two frontier atoms crossing a side boundary into the middle. They take complete units from that side because an operation crossing the boundary was made after the affected units arrived. The residual sides remain consecutive intervals of units. The total middle size is at most \(G_0+2M\).

Each unit contributes at most one atom plus three times the number of rare occurrences inside its supplied tokens. A singleton uses the tree estimate. A run whose base is available lies in one captured or pending atom or an ancestor thereof. With an unavailable base, every supplied copy has a rare root, so the sum of the individual tree estimates is at most three times the rare count. Later operations can only coarsen these lists. A side longer than \(4t\) therefore has length at most six times its own rare count, and all such sides cost \(O(\tau H)\) in total.

Enumerate prefixes and suffixes of up to \(4t\) frontier atoms per tree. Compare decoded words in the batch-input alphabet separately per orientation. Store a dictionary definition for each key with at least \((4t)^2\) incidences, spelling one listed occurrence. Their total cost is \(O(M)\) by counting incidences. In each tree choose disjoint stored ends, allowing empty ends, minimizing the uncovered atom count. The true short sides have at most \(O(t^2 A)\) distinct keys. Each omitted one costs \(O(t^3)\) in total by its frequency and length. This counts the actual pending rules and the joins. The resulting cost over the batches is
\[
 O\left(M+G_0+\tau H+t^5 A+H+(G_0+tgb)/\tau\right)
          =O(M+G_0+t^5 A+gb).                                    \tag{R4}
\]
No addition-chain subroutine is used.

## 6. Parameters and algorithm

Guess \(R\) over \(1,\ldots,1+\lceil\log_2 n\rceil\), take
\[
   t=\max\{2,\lfloor(R/\log_2(2+R))^{1/6}\rfloor\},
   \qquad b=\lceil16R/t\rceil
\]
at the correct guess, and return the smallest actual grammar including the literal candidate. The visible length has expected value at most \((3/4)^{bt}n+1=O(g)\) by ordinary contraction. Use the final sequence as the start RHS. Equations (R3) and (R4) give (R1) since \(t^5\log(T+2)=O(b)\). With just the first bound in (R3), take \(t=\max\{2,\lfloor R^{1/11}\rfloor\}\), so \(t^5\sqrt b=O(b)\).

For deterministic polynomial time use the common ensemble of [31_ENDNAMES, Section 6](31_ENDNAMES.md), with pairwise-independent affine bits as the comparison distribution. In addition to ordinary binary interval tests, enumerate every candidate power interval and base length dividing that interval length with at least two equal copies, testing equality directly. The virtual start is a separate state above the whole nonstart interval. Track each candidate's residual interval and the base copies by the global passes. While copies survive the distance between consecutive kept copies gives the common gap. After their loss track the periodic update above, using a whole period from the actual retained interval or the entire shorter retained word. All these states and updates have polynomial size and time even by explicit scans. They do not depend on any other hidden rules.

Include the two moment tests of (R2), and, for candidates beginning a batch in the periodic state, their continuing measure after each round, zero upon death. For the virtual start with its slot already gone use \(v-1\) instead. As an ensemble test this last quantity is bounded by \(2+8T\) because the virtual-start explicit length obeys (R2) pathwise. Include the optional bounded exponential test for (R1). These tests have the ranges of [31_ENDNAMES](31_ENDNAMES.md) after the polynomial-in-\(T\) enlargement there. At a stage enumerate the polynomial support of the affine bits for each history when fixing its linear objective. This gives exact conditional means and a choice no worse than the mean. The product argument with tolerance \((T+2)^{-2}\) now gives (R2) and the continuation estimates in arithmetic means up to the stated tolerance. Geometric summation and the bounded exponential test give (R3) for the same list, with absolute-constant errors per owner absorbed. For visible length use the separate scalar from that construction. Finally (R4) holds pathwise, so selecting the cheapest completed grammar proves the deterministic guarantee.

## 7. Stronger bound by separating the count and volume of exceptions

The minimum-cut compiler of [34_AMORT, Section 4](34_AMORT.md) gives a stronger theorem in the same run-length model. The second moment alone suffices:
\[
        \boxed{\text{output size } O(g R^{2/3}).}                     \tag{R5}
\]
The earlier bounds remain available without solving a minimum cut. All three account for the same original run-length optimum.

### 7.1 Count the first boundary after loss separately

Write \(A=J+U\), where \(J\) counts exceptional owner-batches and \(U\) sums their initial measures \(s\). From (R3) we already have \(\overline U=O(g\sqrt b)\). Bars denote either expectations or deterministic list means. We claim
\[
             \overline J=O\big(g(1+\rho^t\sqrt b)\big),
             \qquad \rho=11/12 .                                     \tag{R6}
\]

Fix an owner. Use the boundary continuation potential \(V_q\) from [31_ENDNAMES, Section 5](31_ENDNAMES.md) for ordinary nonstart owners. For power owners use \(p\) in the live periodic state, zero otherwise. For the virtual start use \(v-1\) once the slot is gone and zero otherwise. Let \(L_q\) indicate a loss in batch \(q\), treating the simultaneous loss of all repeated copies as one loss. Let \(W_q\) be the continuation potential at the end of batch \(q\) obtained by following only states already contributing to \(V_q\), setting the continuation to zero upon loss. The contraction tests in Section 6 and [31_ENDNAMES](31_ENDNAMES.md) give
\[
 \overline{W_q}\le \rho^t\overline{V_q}+O(\epsilon),\qquad
 \sum_{q<b}\overline{V_q}=O(\sqrt b),\qquad \epsilon=(T+2)^{-2}.
\]
Indeed the first bound sums a geometric recurrence with additive test errors, and the second is precisely the continuation estimate of Section 4. For the indicator \(I_q\) of this owner's exceptional status at the start of batch \(q\), including a possible loss within the batch, we have pathwise for \(q\ge1\)
\[
                  I_q\le L_q+L_{q-1}+W_{q-1}.
\]
If neither batch has a loss, every exceptional boundary state must be a continuation of the preceding state and carries potential at least one. The indicator \(I_0\) is at most one, \(\sum_q L_q\le2\), and \(b\epsilon\le1\). Summing proves (R6). In particular no factor \(\sqrt b\) multiplies the first post-loss indicator.

For ordinary SLPs one may instead keep the permanently exceptional start of [31_ENDNAMES](31_ENDNAMES.md), adding \(O(b)\) to both (R6) and the volume estimate. In that model \(b=O(g)\) for the parameters below. The virtual start of Section 3 is what permits (R6) here even for constant \(g\).

### 7.2 Linear operation accounting for periodic states

Pathwise we can sharpen the estimate of Section 5 to
\[
                           H=O(U+tJ).                                \tag{R7}
\]
For an ordinary exceptional owner or the virtual start this is the incoming-unit bound of [34_AMORT, Section 1](34_AMORT.md). For a power owner with a surviving child, apply it to one representative gap. Up to but excluding a possible loss step the total count is \(O(s_{\rm initial}+t)\), and the gap at loss also has length at most \(s_{\rm initial}+4t\). In the loss step there are at most \(s_{\rm loss}+2\) new names and the initial periodic measure is at most \(s_{\rm loss}+2\), where \(s_{\rm loss}\) is the pre-step gap length.

Within a periodic state of measure \(p\), suppose the cyclic contraction gives period length \(p_0\). Each nonsingleton cyclic group accounts for at least one of the \(p-p_0\) removed positions per period. Every genuine operation made locally on the finite retained interval is one of these cyclic groups, by the complete-group argument. Thus the number of distinct local operation names is at most \(p-p_0\le p-p'\), where \(p'\) includes the possible switch to a shorter period. A vanishing owner makes no retained local operations. This includes the constant-period run case without defining a cyclic contraction there. Telescoping pays at most the initial periodic measure over the whole periodic portion of the batch. This proves (R7).

### 7.3 Minimum cut on the frontier

Use \(\tau=2t\) and the captured and pending atoms of Section 5. The number of directed source streams is at most \(2J\), improving the coarse \(2A\). For each true pure left side include its nonempty prefixes ending at atom boundaries, and for each true pure right side include its suffixes beginning there. Keys are decoded words over the batch-input alphabet, distinguished by orientation and batch. Their total number is
\[
                           O(t^2 J+\tau H).                           \tag{R8}
\]
A cut at a whole-unit boundary gives a consecutive interval of units from one stream. Cuts inside units can arise only when their base is unavailable. Section 5 bounds such cuts for a unit by three times the number of rare occurrences inside its supplied tokens. Summing over disjoint units costs \(O(\tau H)\). There is no requirement that equal decoded words have equal atom boundaries. The true central portions, counting all exceptional roots entirely as centers, cost \(O(G_0+M+\tau H)\) atoms.

Use the graph in [34_AMORT, Sections 4.2–4.3](34_AMORT.md) to minimize the number of bought keys plus the number of uncovered atoms. In each list the choice is a prefix, a disjoint suffix, and the intervening atoms. A chosen prefix buys every intermediate prefix key, and similarly for suffixes. These are exactly the keys bounded in (R8) for the hidden choice. The graph only uses visible decoded labels. A bought key used by a selected position is made by extending the adjacent shorter selected key by a single atom at one witness occurrence. The construction is acyclic in decoded length. Every pending atom in such an extension or in a center costs at most one extra native power rule. Thus the cut converts to actual grammar cost within a constant factor plus \(O(M)\) for joins. In this model there is no charge proportional to the logarithm of the exponent.

Including the captured definitions gives pathwise
\[
 O\left(M+G_0+t^2J+\tau H+H+\frac{G_0+tgb}{\tau}\right)
             =O(M+G_0+t^2J+tU+gb).                                  \tag{R9}
\]
Here (R7) and \(\tau=2t\) were used. At the correct guess take \(t=\max(2,\lfloor R^{1/3}\rfloor)\) and \(b=\lceil16R/t\rceil\). Then \(b=\Theta(t^2)\), \(\sqrt b=O(t)\), and \(\rho^t\sqrt b=O(1)\). From (R6), \(\overline J=O(g)\), while \(\overline U=O(gt)\). Averaging (R9), paying the final start RHS, and choosing the cheapest grammar gives (R5). The graph has polynomial size in the explicit input. The deterministic ensemble needs only the tests for (R2) and continuations specified in Section 6, with no bounded exponential test.
