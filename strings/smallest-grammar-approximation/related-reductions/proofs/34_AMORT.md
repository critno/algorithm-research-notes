# Paying for the visible histories of anonymous suppliers

This note replaces short-slot substitution in the batch argument. It uses no weight threshold and imposes no length bound on inputs or outputs. The cost of powers with large exponents is denoted by \(\mathcal P\) and is **additional** throughout. Section 3 gives an optional stronger version with smaller exponents in the error terms.

## 1. Deterministic accounting

A batch consists of \(t\) run-pair rounds, hence \(d=2t\) steps, with all nonstart ends open. Use the usual bottom-up simulation on a binarization with \(N=O(g)\) original rules. An old rule has at most two remaining child slots. In a run step remove the entire maximal run at each nonstart end, counting a uniform word once. In a pair step remove an initial R and a final L when present. A removed unit is sent to each original reference before doing the substitutions, so no substituted group crosses a remaining reference. A unit in a run step is the **old** run of tokens, potentially very long. In a pair step it is a single token. Some of the supplied units may be passed repeatedly through a chain of owners in one step.

Operations of arity at least two receive fresh names indexed by step and tuple of operands. Runs use the base name and exponent. Keep singleton names. A tree in this note stops at the *current batch input*, whose letters already have grammar handles. Its internal vertices are the genuine, nonsingleton operations. Equal names have identical ordered trees. All run copies count separately in these trees.

For each batch \(q\), use one **whole** tree for every distinct visible end name. Call their forest \(F_q\) and their number \(m_q\). This includes the whole of every power. Different names can be represented by different actual positions of the end text. Their input intervals are disjoint, so even a full traversal of \(F_q\) uses linear time in the current input length. The proof labels occurrences by the hidden grammar, but the algorithm never needs these labels.

Write \(s_{Xq}\) for the number of explicit positions of a live owner \(X\) at batch start. Divide the live owner-batches into three types.

* **Protected.** A nonstart owner has two slots and both survive the batch. There is no exterior material. The gap between them may contain old explicit positions.
* **Transparent.** A nonstart owner has a single slot, no explicit positions and that slot survives the batch.
* **Exceptional.** All others, including the start, every loss of a slot, every owner with zero slots and every positive exterior of a unary owner.

The empty outer margin stays empty on the side of a surviving original extreme slot. Indeed the end-removal decisions see identical end tokens there, and the parent passes exactly the supplied material through that side. This holds initially by binarization and then inductively. For a run, the child must have a retained token of a different name after the run if it survives. For a pair, only the single extreme token can pass. This proves the descriptions of the first two types even for very short surviving children.

Use the following totals across the \(b\) batches.
\[
 A=\sum_{\mathrm{exceptional}\ (X,q)}(1+s_{Xq}),\qquad
 G=\sum_{\mathrm{live}\ (X,q)}s_{Xq},\qquad M=\sum_q m_q .
\]
These bounds are pathwise. For the mean of \(A\), see [the exterior and slot-loss analysis](31_ENDNAMES.md), where this quantity is the sum of the exceptional volumes. The letter \(H\) below instead counts hidden operation names.

### Counting local operations

An operation is local to a rule if it is made there on its exposed RHS after all transfers. In a fixed owner-batch the number of local operations is at most
\[
                         s_{Xq}+8d.                                      \tag{1}
\]
At most four incoming units arrive per step. Each is either passed on or contained in a single local output group. Thus at most \(4d\) local operations meet an incoming unit. Each group using only old explicit positions and actually contracting them reduces their count by at least one. The total increase allowed by the incoming units is at most \(4d\) over the batch, yielding at most \(s_{Xq}+4d\) such contractions. This argument charges a supplied run by one unit even if it is longer than the entire old exposed RHS.

### The hidden set of operation names

For batch \(q\) let \(C_q\) be the names of the local operations made at exceptional owners. Put \(H=\sum_q|C_q|\). Then
\[
                  H\le (1+8d)A.                                       \tag{2}
\]
Furthermore \(C_q\) is closed under taking internal descendants in the operation trees.

To prove closure, a transparent owner creates no operation. Every local operation at a protected owner is between its two surviving slots and remains there through the batch. Its output may enter a larger group but no later pass can carry any part out of this owner. No outside operation can use an internal child occurrence of this kind. Trace an operation at an exceptional owner to its actual earlier operations, using its own history if a name was created in several locations. Every one must have been created at an exceptional owner. The history of the name is fixed, which proves closure as a statement about names.

There is also a stream statement. Fix a surviving slot at a protected owner. In every step the incoming material at its inner end is the corresponding outer supply of the same child. Follow that extreme through protected and transparent rules, which pass those units unchanged. All slots traversed this way survive for the entire batch, so this is a *fixed* chain ending at a particular side of a particular exceptional owner, independent of the step. The stream of units over the batch comes from this last side. Before a unit's transfer, every internal operation inside its tokens belongs to \(C_q\), by the same immovability argument. This includes operations performed before the unit reached an intermediate exceptional owner.

There are at most two such streams per exceptional owner-batch. Each stream has at most \(d\) nonempty units. The side abutting the right end of a left child supplies units in reverse chronological order when read in the final text, whereas the side abutting the left end of a right child supplies them in chronological order. Individual units always use ordinary text order. Consequently there are \(O(d^2 A)\) possible nonempty words of **consecutive whole units** over all these streams, with the batch index included. This count places no bound on the number of letters within one unit.

### Counting occurrences outside the hidden set

For a name \(v\), let \(f_q(v)\) be its total number of occurrences in the trees of \(F_q\), counted with multiplicity. Then
\[
       \sum_q \sum_{\substack{v\notin C_q\\v\ \mathrm{internal}}} f_q(v)
                         \le G+8dNb .                                   \tag{3}
\]
Indeed, label every node of every chosen tree by its actual creating event in the simulation. A name outside \(C_q\) can only be created by a protected owner. A fixed local event there, specified by rule, step and local position, remains between its two slots. All copies of this event therefore end inside the same end name at the same relative tree position. Two copies in different occurrences of the owner cannot both be in one actual end token, since each stays inside its respective residual occurrence. Distinct occurrences of the same rule in the derivation are disjoint by acyclicity. As there is just one tree per end name, the local event is used at most once. Apply (1). The argument concerns occurrences and remains valid when many different protected events make the same name.

## 2. Visible capture and the conservative bound

Set \(t\ge2,\ \tau=t^4,\ K=t^8\). Capture all internal names in \(F_q\) with \(f_q(v)\ge\tau\), and additionally **every** run name of exponent \(k\ge K\). A frequent name has frequent internal children, and every internal child of any extra captured run occurs at least \(k\) times already in one copy of that run. Thus the set of captured names is downward closed. In particular all large powers can be built at their chronological steps using available bases. All visible operations survive inside some end token, so selecting one tree per end name does not lose any distinct operation name.

Build the captured pairs and runs of exponent below \(K\) by ordinary concatenation and binary powering. Write \(\mathcal P\) for the cost of the remaining large powers, including all auxiliary rules used to produce them. Equations (2) and (3) give the cost
\[
                O\left(\left[H+\frac{G+8dNb}{\tau}\right]\log(2K)\right)
                  +\mathcal P .                                      \tag{4}
\]
The number of *occurrences* of uncaptured internal nodes with names in \(C_q\), summed across all forests, is at most \(\tau H\). This counts even the occurrences with internal ancestors of the same kind. Call them the rare occurrences.

Replace every maximal captured subtree by one atom. The leaves that remain exposed are also atoms. Each atom is now a supplied handle. Let the resulting leaf list of a root be its frontier. We use three observations.

1. An end token owned by an exceptional rule has only \(C_q\)-operations in its history, if it has any operations at all. Every uncut internal vertex has degree at most \(K\). A tree with \(r\) such internal vertices has at most \(1+Kr\) frontier atoms. The total cost of spelling these exceptional roots directly is \(O(M+K\tau H)\).
2. For an end token owned by a protected rule, its input interval in the exposed part is a contiguous portion of a left stream, the old gap, and a right stream, in this order. It may lie entirely in just one of these. No old gap position and no incoming unit can be subdivided between two final tokens. A run arriving as \(k\) copies of one token participates in full in the same maximal run output in that very step, with its actual combined exponent, and later operations only concatenate. A singleton is already one token. In the frontier, move into the center any atom straddling a stream-gap boundary or the interface between the two streams. There are at most two such atoms. Each straddling atom covers whole units on the sides that it intersects. In fact its operation must have been made in the protected owner after these units arrived, and the maximal run just described cannot be partially taken by a larger operation. The remaining left and right pieces are therefore still consecutive whole units. Even if the token lies wholly in one stream, the same conclusion holds with the other piece empty. The residual center has at most two atoms plus the number of old gap letters it meets. As in (3), a fixed old gap position can occur in only one selected root. The total number of center atoms is at most \(2M+G\).
3. Let a remaining pure side have \(r\) rare occurrences inside the transferred tokens whose trees are expanded there. Its frontier length is at most \(Kd+Kr\). For a unit of \(k\ge K\) copies the actual maximal run includes all \(k\), so it is captured and occupies at most one atom, possibly shared with other units. For \(k<K\) there are at most \(K\) initial base tokens. Any expansion inside them uses only \(C_q\)-nodes and contributes at most \(K\) additional atoms per expanded node. A node made later at the protected owner can only coarsen that list if captured. Summing \(r\) over the disjoint pure sides uses at most \(\tau H\). Pure sides longer than \(L=2Kd\) together cost at most \(2K\tau H\) by direct spelling.

Here ownership means the actual explicit position of the end token in the simulated derivation. Tokens in slots are attributed to their actual owners by descending those slots. A surviving transparent owner never owns an explicit token. The decomposition uses only the hidden witnesses and imposes no test that the algorithm must perform.

### Compiling the short sides

For each root list all nonempty prefixes and suffixes of at most \(L\) frontier atoms. Compare candidates by their **expanded words over the batch input alphabet**, separately for each orientation. The equality of two expanded words does not require the same cuts into atoms. Enter each word seen at least \(L^2\) times in that orientation in a dictionary by spelling one of its listed occurrences with at most \(L\) handles. For each root use disjoint dictionary prefix and suffix occurrences from its lists minimizing the number of uncovered atoms. Empty choices are always allowed. Spell the remaining consecutive atoms and concatenate the parts. All dictionary rules point only to already supplied handles, so no choice introduces a cycle.

The dictionary costs \(O(M)\) by the \(2ML\) bound on incidences. The short pure sides in the hidden decomposition use at most \(O(d^2A)\) distinct words. Each omitted word occurs fewer than \(L^2\) times among the relevant candidates, with at most \(L\) atoms per use. An omitted side is simply added to the uncovered middle. The costs of the other sides and centers were bounded above. Together with (4) this gives
\[
\boxed{\quad
 O\left(M+G+K\tau H+d^2 A(2Kd)^3+
      \left[H+\frac{G+8dNb}{\tau}\right]\log(2K)\right)+\mathcal P .
 \quad}                                                             \tag{5}
\]
In particular the nonpower error involving \(A\) is \(O(t^{29}A)\). The argument does not require the word of an end name to be short and does not substitute the expansion of any short hidden slot. The raw dictionary keys can be tested by direct comparison of intervals of the explicit batch input in polynomial time.

## 3. Optional refinement using a single pending run

Keep all captured names and their construction unchanged. During a top-down traversal of a tree stop also at an uncaptured run whose base is an input letter or a captured name. This stop is a *pending run*. It counts as one frontier atom. When actually used in a dictionary rule or an uncovered middle, construct the run by ordinary binary powering of its already available base. Its exponent is below \(K\), so this costs \(O(\log(2K))\) RHS symbols, even if repeated occurrences are built separately. Do not use any pending run as the base of another pending run. The only inputs to these extra rules are supplied handles. This matters both for the cost and for acyclicity.

The new cut again uses a visible tree criterion. The protected-stream and center proof is unchanged. The following sharper frontier estimates replace the arity-\(K\) factors.

* Consider one tree whose internal names are all in \(C_q\). Let \(r\) count all rare occurrences in this tree, including pending runs stopped at its frontier. The number of frontier atoms is at most \(1+2r\). Use the identity “number of leaves equals one plus the sum of outdegrees minus one over internal vertices” on the pruned tree. Each expanded pair contributes one. For every expanded run its children are all uncaptured internal vertices, since otherwise it would be a pending or captured run. Charge the run's degree to these children. Each child is charged only once, and all are rare occurrences. These two accounts cost at most \(r\) each.
* For a supply unit in a pure side, it suffices to charge one atom plus three times the number of rare occurrences inside the supplied tokens. A singleton has this bound by the preceding tree estimate. For a run of \(k\ge2\) copies with a supplied base, the actual maximal run node in the owner is captured or pending, hence the unit lies inside one frontier atom. If its base is neither a letter nor captured, all \(k\) token roots are rare occurrences, so the sum of the \(k\) tree estimates is at most \(k+2r\le3r\). Coarsening by an ancestor can only decrease the count. An atom spanning several units can be overcounted here without harm.

It follows that exceptional roots use at most \(M+2\tau H\) atoms and each pure side has length at most \(d+3r\) in the new frontier. Over all sides with length exceeding \(L'=2d\) the cost in atoms is at most \(6\tau H\). Repeat the dictionary procedure with \(L'\) and threshold \((L')^2\). For one key use any listed spelling, including its possible pending runs. The charging of omitted uses applies to the atom count first, followed by the \(O(\log(2K))\) cost per atom. The total bound becomes
\[
\boxed{\quad
 O\left(\left[M+G+\tau H+d^5 A+\frac{G+8dNb}{\tau}\right]\log(2K)\right)
       +\mathcal P
 =O\left(\left[M+G+t^5 A+\frac{Nb}{t^3}\right]\log(2t)\right)
       +\mathcal P .
 \quad}                                                             \tag{6}
\]
Here \(\tau=t^4,\ K=t^8\) as before. Every output rule uses ordinary RHS symbols. Reading a prefix candidate directly from the batch input is only an equality test, never a free grammar operation.

## 4. Stronger refinement by a minimum cut on all prefix and suffix positions

Keep the pending runs of Section 3, now with \(2\le\tau\le K\) arbitrary integers. The capture, closure, and counting proofs above use no other relation between the thresholds. The essential observation is that every intermediate prefix position inside a true left side is affordable in aggregate. The analogous statement holds in reverse for right sides. The algorithm can therefore select all the intermediate positions needed to construct any chosen word.

### 4.1 Accounting for every intermediate cut

Use exactly the decomposition of Section 2, with maximal captured or pending nodes as atoms. For a pure left side take all its nonempty prefixes ending at atom boundaries. For a pure right side take all its nonempty suffixes starting at atom boundaries. Index each word by batch and orientation, and use equality of the decoded batch-input word. The union of these keys has size
\[
                         O(d^2 A+\tau H).                            \tag{7}
\]

Indeed a cut coinciding with a supply-unit boundary, including a terminal cut, gives a consecutive interval of whole units. These contribute \(O(d^2A)\) words by Section 1. Every other cut is strictly inside some unit, and we charge these cuts as follows.

* A singleton whose token is an input letter or captured name cannot have an internal cut. For a supply of two or more copies of such a base, the **actual maximal run node** in the receiving protected owner contains the entire unit, even if the actual exponent also counts neighboring material. That node is captured or pending. Any ancestor atom only coarsens it. Hence again no cut strictly inside the unit is possible.
* In the remaining case all \(k\) token roots in the unit, including \(k=1\) for a singleton, are uncaptured internal occurrences with a name in \(C_q\). This last assertion uses the stream statement for the tokens **before transfer**. It is unnecessary to claim that operations later joining several units within a protected owner are in \(C_q\). If the \(k\) token trees contain \(r\) rare occurrences, then \(k\le r\). By Section 3, expanding them into atoms gives at most \(k+2r\le3r\) atoms. Any cut still strictly inside the unit is among these atom boundaries, because new operations concatenate entire earlier tokens. Across the disjoint units of the chosen pure sides, \(\sum r\le\tau H\). A root is counted by its single selected tree even if many copies of that root occur in the text.

This proves (7). Nothing requires consistent tokenization of equal words in different contexts. The total number of atoms between the true sides is \(O(M+G+\tau H)\) by the center estimate, counting an exceptional root entirely as a center. Both bounds work for lists of any length.

### 4.2 The visible graph

Build a separate graph for each batch. For every root write its visible list of atoms as \(a_1,\ldots,a_h\). Use **every** atom cut. Denote by \(P_j\) the decoded word of \(a_1\cdots a_j\), and by \(S_j\) that of \(a_j\cdots a_h\). These are labels, not free substring handles.

A vertex on the source side of a cut has bit one. For each occurrence of \(j\) in a list use two vertices \(x_j,v_j\). The first denotes membership in the selected left side, and the second denotes *nonmembership* in the selected right side. For each distinct prefix key \(P\) use a vertex \(y_P\) indicating its purchase. For each distinct suffix key \(S\) use \(w_S\) indicating that it is *not* purchased. Prefix and suffix vertices are distinct even for equal words.

Use the following directed arcs. The capacity called infinite can be one more than the sum of all finite capacities.

| Directed arc | Capacity | Purpose |
|:--|--:|:--|
| \(x_{j+1}\to x_j,\quad v_{j+1}\to v_j\) for adjacent positions | infinite | Both selected portions start at their respective ends |
| \(x_j\to v_j\) | infinite | The two portions are disjoint |
| \(x_j\to y_{P_j},\quad w_{S_j}\to v_j\) | infinite | Each chosen position buys its key |
| \(y_P\to\mathrm{sink},\quad \mathrm{source}\to w_S\) once per key | 1 | Price of the dictionary |
| \(v_j\to x_j\) | 1 | Literal atom in the uncovered middle |

A feasible choice avoiding the infinite arcs always exists by putting every atom in the middle. Those arcs imply that a list has an initial prefix of \(x=1\), then positions with \(v=1,x=0\), then a terminal suffix of \(v=0\). The finite cost is exactly the number of bought keys plus the number of middle atoms. The hidden choices above therefore exhibit a cut of total cost \(O(d^2 A+\tau H+M+G)\) across the batches. An ordinary minimum cut finds one of at most that cost. No hidden labels, supplies or source streams are input to the minimum cut.

### 4.3 Turning the chosen paths into rules

Ignore any purchased key not used at a selected position. For each remaining prefix key choose one selected occurrence, say \(P_j\). If \(j>1\), the position \(j-1\) is selected in the same list, so its key \(P_{j-1}\) has been purchased and is used. Make \(P_j\) by appending \(a_j\) to this shorter key. At \(j=1\) use \(a_1\) alone. Symmetrically, make each selected suffix key by prepending one atom to a shorter selected suffix. Order all these rules by strictly increasing decoded length. This is acyclic even when two equal words were cut into different atoms. A pending run used as that one atom is made from its already supplied base at cost \(O(\log(2K))\). Each root then needs only the last selected key on each side and the intervening literal atoms, with the same allowance for pending runs. No operation in the cut graph stands for an uncharged grammar gate.

The graph has linear size in the total number of frontier positions. To identify decoded keys, walk the ordinary tries of the root expansions and their reversals, recording the nodes at atom boundaries. The expansions of the chosen roots have disjoint representatives, so the total trie traversal length is at most the batch input length per orientation. Integral augmenting paths already give polynomial time since the trivial cut is at most that length. The graph and the grammar can be computed deterministically from the visible histories.

Combining with (4), whose proof applies to any \(2\le\tau\le K\), gives the pathwise bound
\[
\begin{split}
 &O\left(\left[M+G+\tau H+d^2 A+
                \frac{G+8dNb}{\tau}\right]\log(2K)\right)+\mathcal P\\
 &\hspace{4em}=\boxed{\ O\big((M+G+t^2 A+Nb)\log(2t)\big)+\mathcal P\ } .
                                                                    \tag{8}
\end{split}
\]
The second line uses \(H=O(dA)\), \(\tau=d=2t\), and any \(K\ge\tau\) bounded by a fixed polynomial in \(t\), for example \(K=(2t)^2\).

For example, applying the optional estimate in Section 7 of [31](31_ENDNAMES.md) gives \(\overline A=O(g\log(2+R)+b)\), while \(\overline M+\overline G=O(gb)\). With \(b=\lceil16R/t\rceil\), we have \(b=O(g)\) by the binary expansion bound \(n\le2^{O(g)}\). Take \(t\) of order \((R/\log(2+R))^{1/3}\), rounded up to at least two. The nonpower part of (8) is then
\[
             O\left(g\,R^{2/3}\log^{4/3}(2+R)\right).               \tag{9}
\]
The exponent threshold in the separate power argument should be chosen to match this scale. With \(K=t^8\), the generic count bound \(g\sqrt K+S/\sqrt K\) alone would be too large at this value of \(t\). Taking \(K=(2t)^2\) instead is compatible with \(\tau=2t\). With \(\overline S=O(gR)\), the count term \((g\sqrt K+\overline S/\sqrt K)\log(2+R)\) is then within (9). The cost of computing large quotient sets still has to be added separately.

## 5. Scope and failure cases

These are deterministic compiler bounds conditional on the history. Any expected or ensemble-mean bounds on \(A,G,M,\mathcal P\) can be substituted linearly. In particular, (6) does not by itself improve the general approximation ratio if computing large powers already consumes the old bound.

Counting one tree per **occurrence** of an end token instead of per **name** breaks (3). A protected rule with one internal pair can have arbitrarily many references, each carrying that same event, although it should be paid only once. Conversely, simply charging a supplied run by one literal in the emitted grammar is invalid. For a batch input \(a^{2^j}\), one actual run step has a single output, but any ordinary grammar of size \(s\) has expansion length at most \(2^s\) by binarization. Thus this run alone requires \(\Omega(j)\) symbols. The charge \(\mathcal P\) and the separate cost of pending runs are essential.

