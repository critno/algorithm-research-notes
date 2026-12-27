# A sublogarithmic approximation for the smallest grammar problem

**Model and theorem.** Let \(T\) be an explicit word of length \(n\) over an arbitrary alphabet. A grammar is a straight-line program producing exactly \(T\); its ordinary size is the sum of all right-hand-side lengths, including the start rule. Write \(g=g^*(T)\) for the minimum such size and define
\[
 R=1+\left\lceil\log_2(n/g)\right\rceil.
\]
There is a grammar construction of expected size
\[
 O\!\left(g\,\frac{R}{\log_2(2+R)}\right).
\]
It is always correct, takes \(n(\log(n+2))^{O(1)}\) time on the word RAM with ranked letters, and admits a deterministic \(n^3(\log(n+2))^{O(1)}\)-time implementation with the same approximation guarantee. In particular the ratio is \(o(\log(n/g))\) when \(n/g\) grows, and uniformly \(O(\log(n+2)/\log\log(n+4))\). The analysis below gives the complete research proof.

All logs below are base two.

## Overview: how the construction saves a logarithm

A usual recompression argument performs a sequence of simple rounds: turn equal-letter runs into single tokens, and merge nonoverlapping pairs. A round shrinks the actual word by a constant factor in expectation. Comparing each round to a hidden optimal grammar usually costs \(O(g)\) new RHS symbols and therefore \(O(gR)\) over the useful \(O(R)\) rounds.

We perform the same sort of operations, but do **not** output the rules of every intermediate round. A batch of \(t=\Theta(\log(2+R))\) rounds directly compiles the distinct tokens remaining at the batch end, in terms of the already supplied batch-input alphabet. This creates three problems:

1. A token can become far too long inside a batch. Give it the weight equal to its expansion length in the batch input. After each step choose a common random threshold, freeze tokens above it, and increase the threshold scale by a factor two at every step. A frozen token is inactive until the next batch. The normalized active weight of a hidden grammar rule then obeys a telescoping potential inequality, even if material is copied through shared references. This shows that a hidden rule accumulates only a constant expected number of frozen explicit positions per batch.
2. A batch-end token is a short substring of the batch input, but the hidden grammar cuts are not known. We avoid guessing them. Most live binary rules have two long child references and no exterior material. A token crossing that rule's central gap is a suffix of one child, a short literal center, and a prefix of the other. All original occurrences of a gap position belong to the same batch-end **name**, so that gap is paid at most once over the actual requests. Repeated prefix and suffix **words of the requests** are compiled into a literal dictionary. Unusual unary rules are amortized via a short randomized preliminary phase that permanently clears their exteriors. This replaces an expensive general-purpose substring compiler with a near-linear-in-\(g\) total cost per batch.
3. A frozen run can have arbitrarily large exponent. Supply its short base separately and use ordinary shared-power addition chains. A hidden rule's central gap can give rise to a selected two-sided large-power creation only once, over **all batches**. The earliest creator of that power leaves an immutable history marker in the gap which can never occur in a strict descendant. This is what allows the exceptional large powers to be grouped and paid globally.

We mix all these mechanisms in the same visible compression history. The expected end length after \(O(R)\) rounds is \(O(g)\). Every batch costs \(O(g)\) on average, plus global lower-order terms. Hence the number of batches \(O(R/\log(2+R))\) gives the claimed bound.

### Visible algorithm in one paragraph

For each guess \(r\in\{1,\ldots,1+\lceil\log n\rceil\}\), set
\[
 t=\max(64,\lfloor\log(2+r)/256\rfloor),\quad b=\lceil16r/t\rceil,\quad
 J=512,\quad K=t^8,\quad B=2K\,2^{J+10t}.
\]
Run \(b\) batches of the weighted recompression defined in Section 1. For every distinct end name of a batch, obtain its whole short expansion (or the short expansion of the first copy of the base of a special power). Intern frequent prefix/suffix words, choose the most economical disjoint dictionary prefix and suffix of each requested word, and spell the uncovered middle. Compile special powers with ordinary shared doubling/grouped-digit rules. Freeze flags reset at batch boundaries; all batch-end handles become the next alphabet. After the last batch, concatenate the final token sequence as the start rule. Return the cheapest resulting grammar over guesses and the literal start candidate. For \(n=1\), output the literal. The deterministic algorithm replaces the random history by the explicit ensemble in Section 5 and keeps the least expensive member.

**What is counted.** Every concatenation gate has ordinary RHS cost; appending a precomputed handle means writing one RHS symbol, not arbitrary substring extraction. Powers always use actual concatenation rules. The hidden comparison DAG and path support are proof devices only and are never required as algorithm inputs.

## 1. Weighted batches and the hidden grammar

For analysis fix a binarization of an optimal grammar having \(O(g)\) rules. Empty, unreachable and unit rules are removed before binarizing. At the start an original operand is either a literal or a nonempty reference of length at least two. Residual aliases are allowed. We first analyze a random history; Section 5 gives deterministic local averaging.

### 1.1 Visible operation

Take \(t\ge64\) and an absolute constant \(J=512\). These conservative constants simplify estimates. At a batch boundary unfreeze everything and give every current token weight one. Within the batch, weight is length in the batch's input alphabet, so each concatenation adds weights. Reset weights only at the next boundary.

A **pair step** gives each active name a fair bit L or R, pairwise independently across names and freshly for each step. Replace all adjacent active LR pairs simultaneously. A **run step** groups each maximal active equal-letter run into one token. Frozen tokens stand still and separate active regions. Use one name per operation type, step and tuple of operands, with a run represented by its letter and length. A singleton may keep its name. When freezing a singleton, use a fresh wrapper name with a pointer to the old name. It will cost no extra grammar gate.

First use \(J\) preliminary slots with no freezing. Independently in each slot, with probability \(1/2\) do nothing at all (including no end transfers), and otherwise perform one pair step. Next perform \(t\) rounds of a run step and a pair step. Number these last \(2t\) steps \(i=1,\ldots,2t\). Put
\[
 M_i=2^{J+8t+i},\qquad U=M_{2t},\qquad K=t^8,\qquad B=2KU .
\]
For each such step draw a fresh common integer \(u_i\) uniformly in \([1,M_i]\), after choosing any LR partition. Every output formed from active input, **including a singleton**, freezes until the next batch if its weight is at least \(u_i\). Previously frozen tokens persist. A common threshold ensures identical actions on identical operands.

A token remaining active after step \(i\) has weight less than \(M_i\). After the preliminary steps the weight is at most \(2^J\). The only end tokens whose batch-input words we will not spell as short factors are frozen runs \(a^k\) with \(k\ge K\) made in this batch. Call them special powers. For each distinct end name ask for one word.

* For an ordinary end name ask for its batch-input expansion.
* For a special power ask for the expansion of its base \(a\) in that alphabet. Choose its first copy inside the power for the occurrence used in the proof.

All these words have length at most \(B\). In particular a nonfrozen run, even with \(k\ge K\), respects the current weight cap. A frozen run below \(K\) has weight at most \(KU\). An input to a special power has weight at most \(U\). There are no later operations on a frozen token in that batch. Thus these requests are indexed injectively by end names, even when requested word contents coincide. They can be materialized using the batch-input intervals of the visible end tokens. There is no need for grammar gates for the intervening token histories.

### 1.2 Hidden rules

Keep the original reference slots until they disappear, without inserting new ones. Each residual RHS has at most two such slots and up to three explicit strings. The start never passes material out. Use two simulations of the very same visible history.

In either simulation, in a run step an open nonstart end passes out its entire active end run if present. In a pair step an open left end passes out its first token if active and R, and an open right end its last token if active and L. Use the old value for these decisions. A wholly active uniform word in a run step is removed just once if both ends are open. An empty rule disappears. Transfer the removed parts outward to all original references before performing the local replacements. No frozen token is passed.

* In simulation A nonstart ends are open at batch start. During a numbered step, close a surviving end for the rest of the batch if the **weight of its own supply** is at least \(u_i\).
* In simulation B all nonstart ends stay open. Only the visible frozen tokens are inert.

In both cases a surviving child supplies at most one unit at each end, a unit being one whole active run or one token in the pair step. A disappearing child supplies at most two units. The old pass decisions are independent of the new threshold, which is applied only to the results of the pass and to the flags.

Here are the transfer and uniformity details. A qualifying supply is contained in one global output group. For a run this follows from equal letters, and for a pair pass the supply is a single token. The global group's weight is at least that of the supply. Thus it freezes even when the supplied singleton remains alone. Its position just outside the surviving child is protected until reset. If a closed child is flush with the corresponding end of its nonstart owner, the owner end is closed too. Indeed, at the closing pass either the whole supplied unit passed through the owner and qualified there, or a frozen token remains inside that owner separating its end from the child. The latter token cannot disappear during the batch. A closed owner with an open child is allowed.

These properties allow the transfers to be done bottom up. When a prescribed end removal reaches a surviving child, it can consume only already supplied material. A closed interface cannot obstruct it by the flush-end implication above. After a run pass the surviving end next to a removed run is different or inert. In a pair pass an initial R cannot pair forward and a final L cannot pair backward. No global substitution crosses a surviving slot. Thus the kept interval consists of whole new tokens, every occurrence of a rule evolves identically, and no material flows from parent into child. These assertions also hold for the preliminary pair steps and for resetting flags. In B an empty outer margin of a nonstart owner stays empty while that extreme slot survives, since the parent and child send the same end material. In A this last property holds if their flags agree at the empty margin. Their equal supplies then have equal weights and lead to equal flags. In particular an empty margin at a batch boundary stays empty as long as the same extreme slot survives.

### 1.3 Claim: the normalized-weight potential

Fix one comparison rule in A. At numbered step \(i\) put \(p_i\) equal to the total weight of its old **active explicit** tokens divided by \(M_i\). Define \(p_{2t+1}\) with denominator \(2M_{2t}\) before reset. Let \(X_i\) count newly frozen explicit positions of this rule and \(C_i\) count qualifying incoming child units, including those that will pass through or whose slots disappear. The count \(C_i\) uses the threshold on the units themselves. For a deleted rule set later quantities to zero.

Over a batch \(\sum C_i\le 8\) pathwise. Each surviving slot can qualify once per end and on disappearance contributes at most two more units. Conditional on the pre-step state and, in a pair step, the partition, one has
\[
 \mathbb E[X_i+2p_{i+1}-2C_i]\le 2p_i.                              \tag{10}
\]
Indeed an active output group kept here of weight \(zM_i\) contributes
\(\min(1,z)+(1-z)_+ z\le 2\min(1,z)\) in expectation to the first two terms. The set of groups before freezing does not depend on \(u_i\). Its old explicit weight can be used just once. Each incoming unit contributes to at most one such group, with normalized contribution bounded after capping by \(\min(1,w/M_i)\) for a unit of weight \(w\). An outward pass may only discard material for this upper bound. Subadditivity of the capped sum proves (10), since the latter cap is precisely the probability that the unit qualifies. Summing yields
\[
 \mathbb E\sum_i X_i\le 16+2p_1.                                     \tag{11}
\]
Here \(p_1\) is taken after the preliminary steps. If the old batch-start explicit count is \(s\), then \(p_1\le(s+4J)2^{-8t}\). Every preliminary pair step receives at most four tokens and each token at that time has weight at most \(2^J\).

### 1.4 Explicit size and second moment

Let \(s_0\) be the count at batch start. A single run or pair step adds at most four explicit positions. In a full round let \(s\) be the pre-round count, \(v\) the post-run count, \(f\) its frozen part and \(s'\) the final count. Conditional on the run outcome, at least \(v-3-2f\) adjacent active pairs lie wholly in the explicit strings and their endpoints are distinct by the run step. Each contracts with probability \(1/4\). Passing an initial R or final L cannot break any of these LR pairs. Thus in both simulations
\[
 v\le s+4,\qquad s'\le s+8,\qquad
 \mathbb E[s'\mid\text{run outcome}]\le (3/4)s+8+f/2.               \tag{12}
\]
Freezing after a pair does not change \(s'\). In A every \(f\) is bounded by the cumulative births in this batch. By (11) and summing the geometric recurrence, conditional on the batch-start state,
\[
 \mathbb E s_{\rm end}
 \le (3/4)^t(s_0+4J)+64+4(s_0+4J)2^{-8t}
 \le s_0/8+70.                                                       \tag{13}
\]
In particular the mean count at each batch boundary is bounded by an absolute constant for every fixed initial rule.

For either simulation in the first numbered run step, charge any group meeting a supply to one of at most four units. The expected number of frozen groups using only old explicit weight is at most \((s_0+4J)2^{-8t}\). Equation (12) therefore gives for the count \(x\) after this first round
\[
 \mathbb E x\le 0.8s_0+4J+12,\qquad x\le s_0+4J+8.
\]
Multiplying the two bounds gives \(\mathbb E x^2\le 0.85s_0^2+O_J(1)\) by absorbing the linear term. At most \(8t\) further positions can be added. The inequality \((x+8t)^2\le1.1x^2+11(8t)^2\) shows that the second moment contracts per batch with coefficient at most \(0.94\) and additive \(O_J(t^2)\). Consequently
\[
 \mathbb E s_0^2=O_J(t^2)\quad\text{at every batch start},\qquad
 \mathbb E s=O_J(t)\quad\text{at every step in A or B}.              \tag{14}
\]
The initial explicit count is at most two. The second estimate also follows by the deterministic bound on additions within one batch.

### 1.5 Contraction of the visible word

The batch starts with length \(n_0\). At each numbered step the conditional expected number of newly frozen positions in the **text** is at most \(n_0/M_i\) by summing the weights of disjoint groups. Previously frozen positions persist, so the expected frozen count is at most \(n_0 2^{-8t}\) at any time in this batch. For pre-round visible length \(v\) and post-run frozen count \(f\), the conditional expected next length is at most \(3v/4+1/4+f/2\). The preliminary steps only shorten the text. Consequently
\[
 \mathbb E n_{\rm next}\le ((3/4)^t+2^{1-8t})n_0+1
                          \le (0.9)^t n_0+1.                          \tag{15}
\]
The \(O(t)\) bound on the logarithm of the largest short request and the exponential contraction in \(t\) hold simultaneously.



## 2. Compiling short requests by a prefix/suffix dictionary

Use simulation A. The central insight is that the actual requests, unlike arbitrary interval requests, are indexed by distinct **end names**. A position that stays inside a protected central gap can be charged only once. We first show that nonprotected exterior strings are amortized.

### 2.1 Claim: lifetimes of exterior strings

Call a nonstart rule unary here when exactly one of its original **reference slots** remains. This refers to the residual DAG, not to a string over one letter. Its original left slot, if still present, is flush with the left end at every batch boundary, and the symmetric assertion holds for the right slot. This follows from the empty-margin and equal-flag property in Section 1.2, starting at the initial binary rule. Therefore a unary rule with \(j>0\) explicit tokens has just one exterior string of length \(j\). Once \(j=0\) at a boundary it cannot become positive again with that child alive. No new slot ever appears.

### A fixed chance of clearing a short exterior

Suppose the batch starts with a unary rule and \(1\le j\le J=512\). With conditional probability at least \(\eta=8^{-J}/2\), at the next boundary it can never again be unary with a positive exterior. This includes disappearance of the slot or rule.

For a left exterior \(w\) followed by the live child, use the following sufficient outcomes for the preliminary slots, adaptively for this one rule. All ends are open. If the child vanishes we have succeeded. While it survives, its first token is denoted by \(b\) before a slot, and \(a\) is the first token of \(w\).

* If \(a\ne b\), ask for an executed pair step with \(a\) in R and \(b\) in L. One exterior token leaves and none arrives from the child on this side.
* If \(a=b\) and \(w\) is not constant, take any adjacent unequal pair in \(w\) and ask for an executed step giving this pair LR. The outgoing and incoming left singleton decisions agree since \(a=b\). The internal LR is not broken, so the length drops by at least one.
* If \(w\) is constant with letter \(b\), ask for a skipped slot. This preserves equality at the interface. If already empty or the child is gone, impose no further conditions.

A right exterior uses the reversed word and exchanges L and R. Each requirement has conditional probability at least \(1/8\). Thus after \(J\) successful slots the exterior is empty, the child has disappeared, or the entire nonempty exterior matches the adjacent letter of the child. In the latter case the first run pass consumes the whole exterior and the corresponding child supply. If the child survives and its supply has weight \(y\), the parent's supply weighs \(y+d\) where \(d\le J2^J\) is the weight of the exterior after the preliminary operations. The flags on that side can disagree only when \(y<u_1\le y+d\). This has probability at most \(J2^J/M_1<1/2\). Agreement leaves the empty margin invariant. The opposite original margin already has agreement. The probability claim follows. Skipping is literal in this argument, so that even a change of the child's first letter during a nominally idle step is excluded.

### Summing the lengths

Use \(b\) for the total number of batches from here on. At boundary \(q\), for one fixed nonstart rule let \(Z_q\) be its explicit count if unary and positive, and zero otherwise. Write \(I_q=1_{\{Z_q>0\}}\), \(D_q=1_{\{1\le Z_q\le J\}}\) and \(s_q\) for its unrestricted explicit count. The successful exits just proved can happen at most once on a history. Hence
\[
 \sum_{q<b}\mathbb E D_q\le 1/\eta.                                  \tag{16}
\]
A new positive unary state from \(I_q=0\) requires a slot disappearance. Let \(L_q\) be the event of a slot loss in batch \(q\) in this owner. On every history \(\sum_q 1_{L_q}\le2\). Using (13) on the \(I_q=1\) histories gives
\[
 \mathbb E Z_{q+1}\le \tfrac18\mathbb E Z_q+70\mathbb E I_q
                     +\mathbb E[1_{L_q}s_{q+1}].
\]
Pathwise Cauchy–Schwarz and then (14) bound the sum of the last terms by
\(\sqrt{2\sum_q\mathbb E s_{q+1}^2}=O(t\sqrt b)\). Since \(I_q\le D_q+Z_q/J\) and \(1/8+70/J<1\), summation and absorption yield
\[
 \sum_{q<b}\mathbb E Z_q=O(1+t\sqrt b).                               \tag{17}
\]
The constants can depend on \(J\) and \(\eta\), not on the text. Conditional estimates on the \(I_q=1\) histories can be replaced by unconditional estimates multiplied by this batch-start indicator, as in Section 5.

### 2.2 Counting path support

At batch start, locally substitute into each rule the full literal values in the current alphabet of its child slots of length at most \(B\). This is solely for the existence proof. Keep all rule definitions, even if unused after substitution. References remaining in these displayed rules are called long. Each nonstart slot at a batch boundary strictly shortens or disappears by the next boundary. Indeed it either disappears in the preliminary slots or reaches the first run step with both ends open and no frozen letters. Hence over all batches and all rules the cost of the substitutions is \(O(gB^2)\), since each original slot contributes at most \(1+\cdots+B\).

Call a rule protected in a batch if it is nonstart, has two long slots at the start and both slots survive to the end. It has no exterior strings. Its only explicit material is its central gap. Let \(h_q\) count all displayed literal positions **except** the central gaps of protected rules. Then
\[
 \sum_{q<b}\mathbb E h_q
   =O\left(gB^2+g(1+t\sqrt{(B+1)b})+b\right).                         \tag{18}
\]
To see this, first count the substituted positions by the preceding paragraph. The start contributes \(O(b)\) old explicit positions in expectation by (13). For a nonstart rule the unary case is covered by (17). Once a live rule has zero slots, it can never regain a child. We bound its old explicit positions separately below. A two-slot rule outside the protected case has either a slot loss in the current batch or a short slot at its start. Per owner there are at most \(2+2B\) such boundary indices. Cauchy–Schwarz with (14) pays \(O(t\sqrt{(B+1)b})\) per owner, allowing adaptive choices of these indices.

For the zero-slot case, let \(j\) be the first boundary with a live zero-slot owner, if any. Its current length \(s_j\) decreases by at least one per batch until it disappears. A crude bound \(s_j^2\) for the total could be too expensive at an adaptive \(j\). Use the following refinement. At a zero-slot owner there are no incoming units. At batch start all positions are active. Each ordinary pair step followed by a run can only decrease length. If its old length is \(s\), after the preliminary slots and the first run the remaining number of positions \(v\) satisfies \(v\le s\). The expected frozen count is at most \(2^{-8t}s\). After the first pair, and therefore at the next boundary, expected length is at most \((3/4+2^{-8t})s+1/4\). For \(s\ge2\) this is at most \(0.9s\). For \(s=1\) the open nonstart word disappears. Thus the expected sum of zero-slot lengths is at most a constant times the initial length plus the expected sum of \(1_{L_q}s_{q+1}\), by applying this drift with the indicator of a live zero-slot owner and summing the recurrence. This is \(O(1+t\sqrt b)\) per owner, proving (18).

### 2.3 Claim: each protected center position is paid once

At each batch there are forward and reversed forests with \(O(h_q)\) labeled vertices in total. Each requested word \(Q\) can be written \(P E S\) with \(P\) a downward path word in the forward forest and the reversal of \(S\) a downward path word in the reversed forest. Any part may be empty. For \(e_q\) the sum of lengths of all these literal centers \(E\),
\[
 e_q\le \text{total old explicit count at batch start}.               \tag{19}
\]

Here is the construction. Represent a suffix of at least \(\min(B,|X|)\) letters for each value \(X\) by inheriting its last long child's suffix path and appending the explicit tail. With no long child use a fresh path for the whole displayed literal word. Represent prefixes symmetrically in reverse. Paths may start anywhere. Protected rules inherit both endpoints without additional letters. At an unprotected rule with two long children, append a separate copy of the central gap to the left child's suffix path and append the reversed gap to the reversed prefix path of the right child. All new paths use fresh vertices and these costs are \(O(h_q)\).

For each request choose an occurrence by selecting one occurrence of its indexing end token and, in the special case, the first base within it. Descend in the displayed grammar as long as the interval lies inside a long child. At the stopping rule a length-\(B\) or shorter request cannot contain an entire long slot. At an unprotected rule it is a single path or two paths with empty center. In particular, an explicit part on the left followed by a prefix of a long child is **one reversed path**, traversed in reverse reading order for the output. A suffix of a child followed by an explicit part is one forward path. If both long children are met, put the gap on the forward side. Pure literal intervals are also available. At a protected rule pay literally for just the intersection with the central gap. The two remaining pieces are a suffix of the left child and a prefix of the right child.

It remains to justify charging the same protected gap only once despite different occurrences. Fix an old explicit position in that gap. Through every pass it stays between the two surviving slots. It can be merged with supplied material, but cannot be passed outward. The position belongs to the same end **name** at every occurrence of this rule, since each residual RHS and its grouping operations are identical. Only one request is indexed by this end name. In its chosen interval only one occurrence of the stopping rule is charged. Thus the position contributes at most once to all paid centers together. The displayed substitution did not alter locations in the real simulation. This proves (19).

### 2.4 The visible dictionary algorithm

Let \(m_q\) be the number of requests. List all prefix and suffix strings of the requests, counting prefix and suffix incidence separately, with multiplicities over the list. For either orientation put into the dictionary every nonempty word appearing there at least \(B^2\) times. Spell each selected word by an ordinary literal RHS over the batch-input handles. For each request choose disjoint dictionary prefix and suffix, either possibly empty, minimizing the number of uncovered tokens. Spell the uncovered middle literally. Concatenate the chosen parts to produce its handle. No forest, orientation guess, comparison grammar or protected gap is used by the algorithm.

There are at most \(2m_q B\) incidences, so the dictionary costs at most \(2m_q\). In a forest with \(r\) labeled nonroot vertices, at most \(rB\) distinct nonempty downward words have length at most \(B\), by specifying the terminal vertex and length. Thus the hidden \(P,S\) in Section 2.3 use only \(O(h_qB)\) possible nonempty strings. Each omitted one in its orientation is used fewer than \(B^2\) times and costs at most \(B\) per use if left uncovered. The visible minimum therefore has total cost at most
\[
 O(m_q+e_q+h_q B^4).                                                  \tag{20}
\]
A literal lookup or one handle for a single token costs at most a constant. The method deliberately uses the end-name property in (19). It makes no linear-cost assertion for arbitrary offline interval-product queries.



## 3. Compiling special powers with ordinary RHS cost

We use simulation B of Section 1, in which both nonstart ends always remain open (frozen tokens themselves are inert). In a random or deterministic history let \(S\) be the sum of the pre-run explicit sizes in B over all full rounds; Section 1 gives \(\mathbb E S=O(gtR)\). We charge just one selected creation for each distinct frozen run name of exponent \(k\ge K=t^8\). No claim equates \(K\) with the weight threshold. Ordinary frozen runs below \(K\) are handled in Section 2. The compression framework refines the one-sided/two-sided accounting in [Jeż, §3.4](https://arxiv.org/pdf/1301.5842).

An exponent request is indexed by (step,base,exponent); every selected power occurs in the visible text and is frozen immediately. Over all distinct requests in a history, \(\sum k\le2n\), since each corresponding actual run reduces length by \(k-1\), and \(k\ge2\). The input handle for its base is available from Section 2.

### 3.1 Claim: hidden sources and earliest central-gap creators

We show that the requests can be partitioned into the following three classes.

1. At most \(O(g)\) exceptional requests.
2. Direct explicit requests of lengths at least \(K\) with sum of lengths at most \(S\).
3. Requests \(k=b+\delta\) with \(b\ge1\) and \(\delta\ge0\). The sum of the offsets \(\delta\) is at most \(S\). Considering distinct \((i,a,b)\) used, the bases \(b\) either belong to a set of \(O(g)\) exceptional values or are lengths of old explicit monochromatic pieces of total length at most \(S\).

The third class uses "base" for an integer summand, separate from the token \(a\). There is no need to recover these witnesses algorithmically.

### Exceptional supplies

In a run pass the supply from one side of a surviving child is a whole run. Trace its computation down the DAG through exterior margins. At each owner that has no disappearing child slot and survives, an outward run is either entirely old explicit material, the unchanged corresponding supply of an extreme child with empty margin, or a nonempty explicit margin joined to a nonempty supply. In the last case that outer margin has been exhausted. In B this happens \(O(g)\) times altogether, as proved in Section 1.2. Rules disappearing or losing slots contribute at most two outward values per such event, again \(O(g)\) in all. Tracing unchanged passes reaches one of these exceptional sources or a wholly explicit run. Counting distinct supplies is important, since an unchanged pass may be reused arbitrarily often. Wholly explicit sources can be charged to disjoint old explicit positions within each rule and phase. More explicitly, the old explicit part used as an entire outward run is a maximal run of active equal explicit tokens at that end, and the two ends cannot use the same positions twice. This proves the assertion on available \(b\) values.

### Selected creations and the central gap

At each run step every new power name is introduced on one or more explicit RHSs after the end passes. Choose the **earliest rule in the fixed children-before-parents order** creating that name. Pick one creation in the rule if there is a tie. Use fresh names by round even if an old expansion is equal. Charge any chosen block meeting material from a disappearing child slot to that incidence. Its supplied word has at most two runs, so this accounts for \(O(g)\) requests.

Otherwise, if no supply participates, the block is old explicit and belongs to class 2. If just one participates, it participates in full, since only entire maximal end runs were passed outward. The rest consists of \(\delta\) old explicit tokens and we have class 3. No old position contributes to more than one local compressed block in a step. The only case left is a block joining two nonempty supplies from surviving children. It necessarily occupies the **entire** central gap between the two child slots. This case contributes at most one selected request per rule, across every batch.

To prove the last claim, let the selected name be \(P\). Immediately after creation, the central gap consists of the single token \(P\). No strict descendant rule has this token at that time, since names are fresh and the selected rule is the earliest creator. Think of each token as carrying its full tree of operation names. Later descendants can obtain material only from their own explicit words and their descendants, never from their parents. They therefore never contain \(P\) in the history of any token. The same holds of a later supply made by either child.

As long as both child slots survive, the central gap cannot be passed out across either child. It may gain letters and its tokens may be combined, but at least one token in it keeps \(P\) in its history. Another two-sided creation would require the whole old gap and both new supplies to consist of copies of a single letter. That letter has one history, so it would both contain \(P\) and lack \(P\). This is impossible. If either slot disappears there are never two again. This proof concerns selected creations and allows many unselected occurrences of a repeated name. Together these arguments prove the source classification.

### 3.2 Shared doubling tables

For each pair \((i,a)\) with any request let \(M\) be its maximum requested exponent. Prepare powers \(a^{2^j}\) up to \(M\) by doubling. We prove that the total cost of these tables is
\[
 O\left(g+ S\,\frac{\log K}{\sqrt K}\right).                              \tag{5}
\]

Fix a pre-step simulated grammar. Let \(s_a\) count its active explicit copies of \(a\) and let \(d_a\) count its nonstart live variables whose entire value consists of active \(a\) tokens. All these variables disappear in this run pass in B. Thus the sum of \(d_a\) over letters and steps is \(O(g)\).

To bound a run of \(a\) in the generated word, follow its interval in the derivation, descending past a containing child until it meets explicit positions or more than one operand. At the first such rule it can have at most two partial children. Below that rule only a suffix and a prefix path of partial children can occur. At any rule on these paths, fully covered child slots must be pure \(a\) variables. They and everything under them use only pure variables. Equivalently stop at maximal fully covered pure nodes and at contributing explicit letters of the partial rules. Partial rules occur at most twice per rule type, since a single path cannot repeat a type. Count incoming references explicitly because many partial rules may point to the same pure variable.

Let \(e_a\) be the number of child slots pointing to pure \(a\) variables in this pre-step grammar. Each such slot disappears in this pass and \(\sum_{i,a}e_a=O(g)\). A single pure variable has expansion length at most \(s_a 2^{d_a}\) by binary branching along at most \(d_a\) pure levels. The two partial paths and the first rule give at most \(2e_a\) fully covered pure slots and at most \(2s_a\) direct explicit positions. If the whole start is pure the same argument starts at the start RHS. Therefore the bound used is
\[
 M\le 2s_a(1+e_a)2^{d_a}.                                            \tag{6}
\]

If \(s_a\ge\sqrt K\), pay \(O(s_a\log K/\sqrt K)\) for \(\log(2s_a)\). Otherwise \(M\ge K\) and (W6) force \(d_a+\log(1+e_a)=\Omega(\log K)\), absorbing that term. Summing proves (W5).

### 3.3 Computing powers without knowing the classification

Put
\[
 \phi(x)=1+\frac{\log(1+x)}{\log(2+\log(1+x))}.
\]
Given the doubling table, one requested \(a^k\) costs \(O(\phi(k))\) additional RHS symbols. Here is the familiar grouped-digit trick. With \(L=\lfloor\log k\rfloor+1\) take a radix \(2^b\) with \(b=\max(1,\lfloor(\log L)/2\rfloor)\). For each nonzero digit value \(v\) concatenate the entries \(a^{2^{bj}}\) for the positions \(j\) bearing \(v\). Repeat that product \(v\) times by ordinary binary powering, then concatenate the results over \(v\). The one-letter base makes the order immaterial. This uses \(O(L/b+2^b(b+1))=O(\phi(k))\) RHS symbols. Small cases use direct concatenation.

In increasing order of the actual requested exponents for each \((i,a)\) choose the cheaper of that construction and appending the difference to the immediately preceding requested power, using its handle and the binary digits of the difference. There is no predecessor option for the first. This is a completely visible algorithm.

For any set of \(O(g)\) positive integers with sum \(O(n)\), the total \(\phi\) cost is \(O(g(1+R/\log(2+R)))\). Indeed the total of \(\log(1+x)\) is \(O(gR)\) by concavity, padding with zeros if needed. Terms with log at most \(\sqrt R\) are cheap individually and on the others the denominator is \(\Omega(\log(2+R))\). This pays for class 1 by Section 3.1. Class 2 costs \(O(S\log K/K)\) by using ordinary binary digits.

For class 3, temporarily group requests by their witness \((i,a,b)\). At the smallest requested \(k_0=b+\delta_0\) of each such group, the grouped-digit option costs
\[
 O\big(\phi(b)+1+\log(1+\delta_0)\big)
\]
by \(\log(1+b+\delta_0)\le\log(1+b)+\log(1+\delta_0)\). At every subsequent \(k\) in this group the actual predecessor is at least \(k_0\), so the difference option costs \(O(1+\log(1+\delta))\). The \(O(g)\) exceptional summands \(b\) used have sum at most \(2n\), by assigning each to its first request. Thus their \(\phi\) costs have the same bound as class 1. For wholly explicit \(b\ge\sqrt K\) pay \(O(S\log K/\sqrt K)\) in all. For \(b<\sqrt K\) the first request needs \(\delta_0\ge K-\sqrt K\), so absorb \(\phi(b)\) in its offset cost.

For clarity, the count of requests also admits a bound independent of the unknown witness partition. With \(J=\lfloor\sqrt K\rfloor\), offsets \(\delta\ge J\) occur at most \(S/J\) times and cost \(O(S\log K/\sqrt K)\) in all, including the additive constant. For \(\delta<J\) we have \(b\ge K-J\). There are \(O(g+S/K)\) distinct such summands with indices, and at most \(J\) distinct targets per summand. Their total offset cost including the additive constant is \(O((g\sqrt K+S/\sqrt K)\log K)\). This also handles offset zero.

Combining these bounds, for **each history**, the total ordinary cost for all large powers is
\[
 O\left(g\left(1+\frac{R}{\log(2+R)}\right)
       +g\sqrt K\log K+S\frac{\log K}{\sqrt K}\right).                 \tag{7}
\]
In particular the weaker mean estimate \(\overline S=O(gtR)\) for B suffices. This is why B can leave every end open. The count of large-power **bases requested as words** uses A separately, as in Section 2. Both arguments observe exactly the same set of token names.



## 4. Approximation bound and randomized implementation

Use the correct guess \(r=R\). We have \(t=\Theta(\log(2+R))\), \(b=\Theta(R/\log(2+R))\) and \(bt=O(R)\). By (15) and \(bt\ge16R\), the expected final visible length is \(O(g)\). By (14) in B, \(\mathbb E S=O(gtR)\). With \(K=t^8\), equation (21) costs in expectation
\[
 O\left(g\left(1+R/\log(2+R)+t^4\log t+R\log t/t^3\right)\right)=O(gb).
\]
Measured in simulation A, \(m_q\) is at most the end explicit size, since every visible name comes from some explicit position. By (13) and (19), \(\sum_q\mathbb E(m_q+e_q)=O(gb)\). Equations (18) and (20) now give total expected short-word cost
\[
 O\left(gb+B^4\left[gB^2+g(1+t\sqrt{(B+1)b})+b\right]\right).         \tag{22}
\]
For the last \(b\) term, \(b=O(g)\) because binarizing produces \(O(g)\) binary nodes and therefore \(n\le2^{O(g)}\). For large \(R\),
\[
 B=O((2+R)^{10/256}(\log(2+R))^8).
\]
In particular \(B^6=O(b)\) and \(B^9t^2=O(b)\), the latter giving \(B^4t\sqrt{(B+1)b}=O(b)\). Thus (22) is \(O(gb)\). The fixed minimum \(t\) affects only absolute constants. These estimates prove the randomized claim. They apply with arithmetic means over the deterministic list using the estimates of Section 5. Since that list is the same for all costs, returning the smallest actual result proves the deterministic claim.

In the ratio this gives \(O(\log(n/g)/\log\log(n/g))\) when \(n/g\) tends to infinity, and \(O(\log(n+2)/\log\log(n+4))\) uniformly. No lower bound for approximating SGP is claimed.

### Randomized implementation

The pair partition can use independent random bits, or the standard pairwise-independent affine-bit family (distinct binary letter IDs, uniform inner-product vector and common uniform additive bit). Common thresholds are uniform in powers of two. Use global integer ranks for token names within a history, restarting only the weights and frozen bits. Keep for each token occurrence its endpoints in the current batch input. At creation of a run also keep the first copy's endpoints and the exponent. Thus every needed request is an explicit input interval. One representative per distinct end name gives disjoint intervals in the batch input, since distinct names occur at different final positions.

One may rank names by sorting, intern the request prefixes and suffixes in two tries in opposite reading orders, and store counts on visited nodes. Compare disjoint pairs by lengths, including length zero. Even quadratic work per request length is enough, since it is at most \(\min(B,n)\) and \(B=(\log(n+2))^{O(1)}\). The same holds for the number of rounds and guesses. Binary arithmetic on indices and thresholds takes at most polylogarithmic time. Only actual positions and trie nodes need allocation. Under a comparison alphabet add initial sorting. The result is \(n(\log(n+2))^{O(1)}\) time and space. Independent repetitions and the minimum output give high-probability size bounds by Markov's inequality if desired.



## 5. Deterministic construction

We now replace a random history by a polynomial-size ensemble of histories using only observable local tests. The grammar returned is the cheapest actual ensemble output. No comparison grammar is given to the construction.

### 5.1 States and bounded tests

Use one guess \(r\). A **stage** is one preliminary slot or one whole numbered run-pair round. Denote the total number by \(T=b(J+t)=O(r)\). Set \(\epsilon=(T+2)^{-2}\). For each history maintain the two simulations of Section 1 on every original interval of length at least two, with start status only for the whole text. This takes a current interval of whole token indices or an empty marker, and the end flags. Subtract the prescribed end passes in the old interval and map the remainder by the global contraction. Each retained endpoint is valid by the no-crossing argument in Section 1.2. Decisions need only the interval, flags and visible choices.

For every triple \(l\le m<r'\) of character positions use the parent interval \([l,r']\) and the original children \([l,m]\) and \([m+1,r']\), treating length-one children as literals. Every such triple individually occurs in some binary parse of the input. Thus its residual slots are disjoint and inside the kept parent. Deleting these slot intervals from the parent leaves precisely the explicit positions. A dead owner contributes zero. All observations below are therefore computable from this triple. There is no need to realize all triples simultaneously in any parse. One fixed occurrence of each rule of the comparison grammar gives one fixed triple across all histories.

In a comparison distribution choose independent coins in the preliminary slots, independent fair bits on active names in pair steps, and the two independent uniform thresholds for each round. For every stage choose one joint continuation for each of a list of histories so that, for each local observable specified below, the new arithmetic mean differs from the average of the one-stage conditional expectations by at most \(\epsilon\). The construction in Section 5.3 ensures a separate scalar upper estimate for global length. Histories start identical.

Use the following observables for each triple, counting only their numerical values for this stage. Values needed before the reset are recorded before it.

* In both simulations take the explicit count after the stage and its square. In a full round include the post-run frozen explicit count \(f\).
* In A, in a full round include the sum of the two \(X_i\), the sum of the two \(C_i\), and \(p\) at the end of the round, using the next denominator as in (10). Include \(p_1\) after the last preliminary slot.
* Also take copies of the preceding A tests multiplied by the indicator \(I_q\) from Section 2 at this batch's start. A copy with the batch-start live zero-slot indicator is used for the first round's final explicit count. These indicators are fixed through the batch within each history.
* In A, tag the histories satisfying \(D_q=1\) at this batch start. At each preliminary slot count by a zero-one indicator those tagged histories still obeying all sufficient outcomes in Section 2.1 so far. Fix the first eligible unequal adjacent pair whenever that part asks for one. Once the child is gone or the exterior empty all later preliminary choices pass. In the first full round include the indicator that this tag and all sufficient outcomes persisted and that the first run has either removed the slot, or given an empty exterior with agreeing flags. Observe the success immediately after that run.

The total number \(P\) of local tests at a stage is \(O(n^3)\), padding with zeros if needed. A fixed triple starts with at most two explicit positions and can gain at most eight per stage. Thus all local tests, including squares, are in \([0,H]\) with \(H=100(2+8T)^2\). For \(p\) each active token weighs at most its denominator. The visible text length is handled separately.

### 5.2 Consequences of the tolerances

We give the details since a per-stage additive error in unscaled text length or a nonlocal conditioning argument could change the approximation.

For a rule use a tag \(L\) fixed at batch start, either 1 or \(I_q\). Write \(\langle\cdot\rangle\) for arithmetic mean. Sum (10) conditionally over the two numbered steps of a round, then use the tests to replace the output means. The internal \(p\) cancels. Over the whole batch this gives
\[
 \left\langle L\sum X_i\right\rangle
 \le 16\langle L\rangle+2\langle Lp_1\rangle+O(t\epsilon).
\]
Indeed the pathwise sum of \(C_i\) is at most eight and the relaxed inequality incurs only a constant times \(\epsilon\) per round. The pathwise bound on \(p_1\) is unchanged. The actual mean of \(Lf\) at any run is at most this cumulative birth bound. Applying (12) with the tagged \(s'\) and \(f\) tests, iterating its geometric contraction and using the deterministic preliminary bound gives
\[
 \langle Ls_{\rm end}\rangle\le \tfrac18\langle Ls_0\rangle
                         +70\langle L\rangle+O(t\epsilon).           \tag{23}
\]
For the first full round in either simulation the conditional second moment bound in Section 1.4 transfers directly using the square test. The subsequent bound by \(x+8t\) is pathwise. This proves (14) for arithmetic means. For a zero-slot owner use the tagged first-round terminal count and monotonicity in the later rounds as in Section 2.2, obtaining the factor \(0.9\) plus an additive \(\epsilon\) in the mean.

Each preliminary success indicator has mean at least one eighth of its previous mean minus \(\epsilon\). The first-run indicator has mean at least one half of the last such mean minus \(\epsilon\). Thus the mean exit count in one batch is at least \(\eta\langle D_q\rangle-O_J(\epsilon)\). It is still at most one when summed pathwise over all batches. This proves (16) with an additive \(O_J(b\epsilon)/\eta\). In (17) use (23) with \(L=I_q\) and the identical Cauchy–Schwarz argument. The summed error is \(O_J(bt\epsilon)=O_J(1)\). This proves all bounds (16)–(22) for arithmetic means except for the visible length term, treated next.

### One scalar for the entire visible text

Let \(\rho=3/4\). For a state with \(k\) full rounds left in the batch write
\[
 G_k(v,f)=\rho^k v+2(1-\rho^k)f
\]
where \(v\) is current length and \(f\) counts **all** frozen text positions. For a round with \(k\ge1\) remaining before it, use as scalar \(G_{k-1}(v',f')\) after it. This lies in \([0,2n]\). Under the local comparison distribution its expectation is at most
\[
 G_k(v,f)+\tfrac14\rho^{k-1}
             +2n_0(1/M_i+1/M_{i+1}),                                \tag{24}
\]
where \(i\) is the run step and \(n_0\) is this history's batch-start length. Indeed the expected next length is at most \(\rho v+1/4+\) half the expected post-run frozen count. Each step's expected frozen births are bounded by \(n_0/M_i\) at its own denominator. The coefficient on old \(f\) is exactly \(2(1-\rho^k)\) after adding the two terms.

Require only that the actual mean scalar be at most its comparison mean plus \(\epsilon\). The preliminary slots never lengthen the text. Summing (24) throughout a batch gives (15) for arithmetic means with additive \(t\epsilon\) besides 1. This proves the start-cost estimate. For preliminary stages take scalar zero.

### 5.3 Obtaining the required choices

Here is a rational conditional-expectation procedure with polylogarithmically many histories. Let \(N\) be the least integer with \(2^N\ge 64(P+1)(n+2)/\epsilon\). Put
\[
 m=\left\lceil 8NH^2/\epsilon^2\right\rceil,\qquad
 \gamma=\epsilon/(2H).
\]
Use \(m\) histories for this guess. Fix one stage. For any one test and each history \(j\) let \(Y_j\) be its current random output and \(\mu_j\) its conditional expectation given the pre-stage history. For each of the \(P\) tests include the two products
\[
 2^{-N}\prod_{j=1}^{m}\left(1\ \pm\ \gamma (Y_j-\mu_j)/H\right).
\]
All factors are positive. Sum the products and add the mean scalar from (24) divided by \(4(n+2)\). Under independent local choices across histories, the expected product sum is \(2P\,2^{-N}\) and the scalar term is at most \(1/2\).

Fix the histories one at a time without increasing conditional expected total. For a fixed history the objective still to be chosen is a constant plus a linear combination of its tests and its scalar. The future product factors have expectation 1. Section 5.4 describes how to achieve the conditional expectation bound on this linear objective without enumerating all bit assignments.

The resulting total is less than 1. If some test violated its tolerance, the natural logarithm of one unscaled product would be at least
\[
 m(\gamma\epsilon/H-\gamma^2)=m\epsilon^2/(4H^2)\ge2N
\]
by \(\ln(1+z)\ge z-z^2\) for \(|z|\le1/2\). Even after the \(2^{-N}\) scaling this term would exceed 1. This contradiction proves every tolerance. Nonnegativity of the products bounds the increase of mean scalar by \(4(n+2)\cdot 2P\,2^{-N}<\epsilon\). Reinitialize the products at each stage. All estimates use the same finished ensemble.

### 5.4 Computing a stage

A simple polynomial implementation can use a pairwise-independent affine bit family of polynomial support for (12), and for the specified preliminary successes. The comparison distribution for this variant uses this family in place of fully independent bits. Enumerate its support and the threshold choices, compute the tests for each outcome and perform Section 5.3 by exact means. This already suffices for polynomial time.

For the cubic bound up to polylogarithms use fully independent bits. We give more detail on the local computation to distinguish it from enumerating all partitions.

* Both threshold ranges have size at most \(2^{J+10t}=(\log(n+2))^{O(1)}\) for the guesses in Section 4. Enumerate the pair of threshold values, or the skip/execute choice at a preliminary slot. Their order of sampling relative to independent bits does not matter. For fixed thresholds the run map, post-run interval states, flags and active names are known before choosing any pair bit.
* At the pair step of a given triple there are at most three old explicit strings, with total length \(O(T+1)\). Add to their **candidate positions** the first and last token of each surviving post-run child, or use the pre-slot states for a preliminary step. Every explicit token after the pair step comes from these positions. A child passes at most its two endpoint singletons, and a child that disappears this way had length at most two. At a boundary the flags and the first and last token bits of the parent and children decide exactly which positions belong to their kept intervals before applying the pair map. Hence membership in the parent's exposed strings is decided by at most six endpoint bits. If a child slot is dead its old interval is omitted.
* For each distinct candidate position count an output only at its first input position. Whether it is a singleton or a merged pair, whether it freezes, and its weight use only these endpoint decisions and the bits at that position and its two global neighbors. The no-crossing property guarantees a counted group is wholly exposed here. An empty or vanished owner contributes zero. This expresses all counts and normalized weights as sums of terms depending on a constant number of bits each. Incoming qualifications use only the endpoints. The squared explicit count uses products of two such terms, still of constant arity. Required preliminary outcomes use at most two designated bits, or just the skip choice. Tags are already fixed. For the scalar use the same single-position test on the explicit global text with no interval endpoints.
* Thus a history's linear objective, for fixed thresholds, is a sum of \(O(n^3(T+1)^2+n)\) constant-arity terms on independent fair bits, including constants. Each truth table is obtained by enumeration on its **distinct** bit indices, respecting equal letter names. A term's expectation is its table average. This also computes every \(\mu_j\) by averaging over thresholds. Choose a threshold combination with conditional expected objective at most the average. Then fix one name bit at a time to the better conditional mean. Store incidences of terms on bits and update only incident tables. Each term is revisited a bounded number of times. Simulate the resulting choice to update all intervals and the actual test values.

Post-run states can be computed with tables of maximal runs, prefix sums of weights and monotone position maps. Explicit positions for a triple are listed by subtracting its at most two child intervals. One need never scan a long child interior per triple. Initial positions and names take \(O(\log(n+2))\) bits up to absolute factors. For fixed thresholds all local term averages use powers of two of polylogarithmic bit length. Threshold ranges are powers of two as well. The other rational factors in Section 5.3 use common denominators from \(H,T,m,n\) and powers of two, with products over only \(m=(\log(n+2))^{O(1)}\) histories. Common denominators therefore have polylogarithmic bit length, including when adding across triples, and no rational product persists to the next stage. The number of stages and guesses is polylogarithmic. This gives \(n^3(\log(n+2))^{O(1)}\) deterministic bit operations and space after alphabet ranking. The much simpler randomized construction in Section 4 avoids all triple tests.




## References and scope

- M. Charikar et al., *The Smallest Grammar Problem*, IEEE Transactions on Information Theory, 2005. [DOI](https://doi.org/10.1109/TIT.2005.850116).
- A. Jeż, *Approximation of grammar-based compression via recompression*, especially the hidden-grammar popping and one-sided/two-sided power accounting in §3.4. [arXiv](https://arxiv.org/abs/1301.5842).
- X. Chen, *Exact Algorithms and Complexity of the Smallest Grammar Problem*, v2, uses the total RHS length convention. [arXiv](https://arxiv.org/abs/2610.32298v2).
- Bille et al., *Logarithmic Separation between LZ77 and LZ-End and Grammar Compression*, v2. [arXiv](https://arxiv.org/html/2610.32818v2). The present analysis is relative to an actual smallest grammar, not the nonoverlapping LZ77 phrase count, so this separation is not contradicted.

The principal new ingredients are the doubling-scale common weighted freeze, protected-center accounting by actual end names, permanent exterior clearing, the prefix/suffix frequency dictionary, and the earliest-creator strengthening of the large-power accounting. No arbitrary path-query compiler or general hidden-path lemma is a premise of the final theorem. All bounds concern the ordinary grammar cost and explicit input. Very large fixed constants (notably in the randomized exterior-clearing event) make these theoretical guarantees rather than a claim of practical speed or size.
