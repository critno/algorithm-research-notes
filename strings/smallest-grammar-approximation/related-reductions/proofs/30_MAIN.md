# From arbitrary strings to addition sequences and back

Research draft. The statements below are proof candidates. The main reduction does **not** assume a way of approximating the arithmetic subproblem better than the grouped-digit bound. We separate the direction proved here from that open algorithmic goal.

## 1. Models and statements

The string is explicit, length \(n\ge1\). The alphabet may vary. Count the sum of all RHS lengths of a straight-line grammar, including the start and all auxiliary rules, with one symbol per operand. There are no free powers, substring extractions, or subtractions. Let \(g\) be this optimum, \(R=1+\lceil\log_2(n/g)\rceil\) and \(\lambda(x)=\log_2(2+x)\).

For a finite set \(F\) of positive integers, let \(A(F)\) be the least sum of arities of a DAG of additions from 1 making all targets available. Output pointers are free. Ignore 1 as a target, and define the optimum for no other targets to be zero. Put \(\ell(F)=1+\lceil\log_2\max F\rceil\) on nonempty sets. A binary addition sequence differs by a constant factor in cost since an addition of arity \(k\) can be binarized in \(k-1\) additions. The time bound for this problem is polynomial in \(\sum_{f\in F}f\), the **unary** input length. This convention matters throughout.

**Forward theorem.** Suppose the addition problem has a polynomial-time algorithm with nondecreasing ratio bound \(\rho(\ell)\ge1\). Then an ordinary grammar can be constructed in polynomial time with size
\[
 O\!\left(g\left[\rho(2R+1)+R^{2/3}\lambda(R)\right]\right).          \tag{1}
\]
With the linear program of [38](38_MASTER_LP.md) in place of a minimum cut, the bound improves to
\[
 O\!\left(g\left[\rho(2R+1)+\sqrt R\,\lambda(R)^2\right]\right).      \tag{2}
\]
The additional table argument in [40, (40.7)](40_TABLES.md) removes one logarithm from the second summand of (2), giving \(O(g[\rho(2R+1)+\sqrt R\,\lambda(R)])\).

All versions use explicit lists of addition problems whose summed optimum at the correct guess is \(O(g)\) **in arithmetic mean over a constructible ensemble**. All powers and their lengths are observable. The algorithm never sees an optimum grammar. Either a deterministic guarantee or a randomized expected guarantee transfers in the corresponding sense.

**Converse.** An ordinary grammar algorithm on just binary strings with nondecreasing ratio bound \(f(R)\) gives an addition algorithm of ratio \(O(f(\ell+O(1)))\). Thus, in each of these time and guarantee models,
\[
\begin{array}{c}
 \text{ordinary SGP has ratio }o(R/\lambda(R))\\
 \Updownarrow\\
 \text{unary simultaneous addition sequences have ratio }o(\ell/\lambda(\ell)).
\end{array}                                                         \tag{3}
\]
This equivalence applies to unrestricted SGP and to binary SGP. The same argument works with the big-O target \(x/\lambda(x)^{1+\delta}\) for **each fixed** \(\delta>0\). It also works with \(x^\beta\) for fixed \(\beta>2/3\) by (1), or \(\beta>1/2\) by (2). For a nonmonotone ratio in a little-oh statement take its running maximum. This retains little-oh by separating the bounded initial segment and using eventual monotonicity of the benchmark.

The direction that encodes numerical targets as runs has the classical precedent of [Charikar et al., Theorem 2](https://web.cs.ucla.edu/~sahai/work/web/2005%20Publications/TransOnInfoTheory2005.pdf), which uses unique separators. We give a binary version with a direct proof. What needs the batch construction is the opposite direction starting at an **arbitrary string**. The analysis of large powers builds on the distinction in [Jeż, §3.4](https://arxiv.org/pdf/1301.5842) and its refinement in [the earlier power note](../03_POWERS.md). No priority claim is needed for these statements.

## 2. Common algorithm and estimates

Return a literal for \(n=1\). Always include the literal input as one candidate. Guess \(r=1,\ldots,1+\lceil\log_2 n\rceil\), run the construction below, and choose the cheapest completed grammar. All parameter expressions in the algorithm use \(r\). In the analysis take \(r=R\). Take
\[
 b=\lceil16r/t\rceil,\quad T=bt,\quad d=2t,\quad
 K=d^2,\quad D=(r+1)^4.
\]
Here \(t=\max(2,\lfloor r^{1/3}\rfloor)\) in (1), or \(t=\max(2,\lfloor\sqrt r\rfloor)\) in (2). In both cases \(d<D\), \(b=O(g)\) at the correct guess, and \(T=O(r)\). Indeed a binarization has at most \(g\) internal rules, so \(n\le 2^g\) and \(R\le1+g\).

In every round merge all maximal equal runs, then color the resulting distinct names L or R and merge the adjacent LR pairs. Give genuinely merged groups fresh names shared precisely by step and operands. A singleton retains its old name. There is no preliminary phase and no freezing at any size. Keep the whole history for \(t\) rounds. One occurrence of each distinct name at the end of the batch gives a forest over already compiled input symbols. Work on these trees, including multiplicities of all power children. Compile one handle per distinct end name. The last visible text becomes the start RHS.

The comparison alone uses a fixed binarization of an optimum. Remove the first and last run at every nonstart end before the run pass, or the initial R and final L before the pair pass. Deliver these words to each reference. No replacement now crosses a retained child. A nonstart rule with two child slots surviving the batch has a protected central gap and no exterior. A one-slot alias with the slot surviving throughout is transparent. All other live owner-batches, including the start, are exceptional. See [31, §§1–5](31_ENDNAMES.md) for the interval proof and one-round estimates.

Use the following totals across all batches. The bar denotes expectation or the arithmetic mean over the histories constructed in [31, §6](31_ENDNAMES.md).

| Symbol | What it counts |
|---|---|
| \(M,G\) | Distinct end names per batch, and explicit comparison positions per batch start, respectively |
| \(S\) | All explicit positions just before each run pass |
| \(J,U\) | Exceptional owner-batches, and explicit positions in them at batch start |
| \(H\) | Distinct internal operation names created at exceptional owners, counted separately by batch |

We use
\[
 \overline{M+G}=O(gb),\quad \overline S=O(gR),\quad
 \overline J=O(g),\quad \overline U=O(g\sqrt b),\quad H=O(U+tJ).        \tag{4}
\]
The final visible length has mean \(O(g)\). The last, pathwise bound follows by applying (1) of [34](34_AMORT.md) separately to exceptional owners. A unit arriving in a run pass, however long, contributes at most one contracted position. This gives at most the old explicit size plus \(8d\) local operations per owner-batch.

For clarity the indicator \(J\) needs neither optional refinement of [31](31_ENDNAMES.md). For a fixed nonstart let \(L_q\) be its slot-loss indicator in batch \(q\), \(V_q\) its positive exterior or zero-slot potential, and \(W_q\) the potential at the next boundary restricted to loss-free continuations of those states, zero otherwise. With \(\epsilon=(T+2)^{-2}\) for the ensemble or zero in expectation, [31, §§5–6](31_ENDNAMES.md) gives
\[
 \sum_{q<b}\overline{V_q}=O(\sqrt b),\qquad
 \overline{W_q}\le (11/12)^t\overline{V_q}+O(\epsilon).
\]
The exception indicator in batch \(q\ge1\) is at most
\(L_q+L_{q-1}+W_{q-1}\). Without such losses a positive exceptional state must have continued from the preceding boundary. Count batch zero separately. Each history has at most two losses and \((11/12)^t\sqrt b=O(1)\), so the mean number of exceptional batches per nonstart is bounded. The start contributes \(b=O(g)\). This proves (4), using [31, (31.1)](31_ENDNAMES.md) for \(U\). In particular \(\overline H=O(gt)\) for both choices of \(t\). See also [33, §7](33_RLSLP.md).

## 3. Two ways to compile the same histories

Force every visible power with exponent at least \(K\) and all its internal descendants into the supplied handles. Count the descendants below. The large powers themselves are paid in §4. Compile the supplied set chronologically before building the remaining end roots. Actual oracle answers may be prepared in advance. This makes all dependencies acyclic.

### 3.1 Minimum cut

Use [34, §§1, 3, 4](34_AMORT.md). Capture all internal names with at least \(d\) occurrences in the chosen forest and also the large powers. This contains all descendants just required. At an uncaptured run with a supplied or literal base one can stop and regard the run as a pending atom, paid by ordinary binary powering when used. A protected end token has at most two sides from incoming streams, surrounding its old explicit center, with a constant number of extra atoms allowed at the interfaces. An exceptional end token can be charged entirely to its center.

Use **all** atom boundaries in a directed minimum cut. Buying a prefix buys its preceding shorter prefixes along the same occurrence. The suffix choice is encoded in reverse. The objective pays once per distinct decoded key per orientation and once per uncovered middle atom. Even if equal words have different tokenizations, each selected key has a witness extending a shorter selected key by one atom. Keys are built by increasing decoded length.

The precise bound, separating the stream count from the volume in [34, (7)–(8)](34_AMORT.md), is
\[
 O\!\left(\left[M+G+dH+d^2J+(G+dgb)/d\right]\log(2K)\right).          \tag{5}
\]
There are at most \(2J\) streams. Thus \(O(d^2J)\) counts all intervals of whole units, while \(O(dH)\) pays for the cuts strictly inside a unit and the rare expansions in exceptional roots. The logarithm pays ordinary powering for all small run atoms and captured small powers. By (4) and \(b=\Theta(t^2)\) this has mean \(O(g R^{2/3}\lambda(R))\). The cut graph has linear size in the visible frontier. This route is independent of [38](38_MASTER_LP.md).

### 3.2 Shared lists of units

Use [38](38_MASTER_LP.md) to replace the \(d^2J\) term by sharing subintervals of selected lists and to avoid the \(dH\) charge by buying the necessary base gates jointly. A list records complete units, each consisting of one token or several copies of a single pre-run token. A true side of a protected root takes consecutive units of one source. On each such source a linear total length of representative lists suffices by covering its intervals with unions of neighboring ones. A list of \(h\) available units takes \(O(h)\) concatenations for an interval tree and then \(O(\log(2+h))\) per query, with the cost of forming the units paid separately.

The key point of the linear program is how it avoids guessing the names of the source rules. For a left side, advancing the original right endpoint of the supplying child cannot cause any common position to be passed out earlier. Trimming a final run or a final L maps boundaries in order. Earlier token histories in a common covered prefix are therefore contained in the later histories. A constant quantile of the fractional supply choices can use bases whose entire subtrees have constant fractional purchase. A separate interval cover after this thresholding pays a logarithmic factor. The proof in [38](38_MASTER_LP.md) includes the case of an end name lying wholly in one stream, and the trimming of crossing atoms.

For the forced descendants the number of distinct small gates is at most
\(H+O((G+dgb)/K)\). Indeed each such descendant occurs at least \(K\) times under some large power, so [34, (3)](34_AMORT.md) pays for those outside the exceptional names. The total apart from the large powers is bounded by
\[
 O\!\left(\left[M+G+H+dJ+(G+dgb)/K\right]\lambda(t)^2\right).         \tag{6}
\]
This conservative estimate uses ordinary binary powering on each needed unit of exponent below \(K\). For a unit with exponent at least \(K\) on a pure side, its actual maximal run contains at most \(d\) extra copies from earlier units on that same side. A forced run crossing a side interface has already been moved into the center. Thus [36](36_POWER_TRANSFER.md) supplies the shifted handle for this case. Section 4 pays for those handles. With \(b=\Theta(t)\), (4) gives mean \(O(g\sqrt R\,\lambda(R)^2)\) for (6).

## 4. Paying for every large power

Group all distinct visible \((i,a,k)\) with \(k\ge K\) by run step and base name. Let their count be \(N\). Use binary powering for \(k<D\) and for \(k>2^{2r}\). For the other requests present to the arithmetic algorithm the positive quotients \(\lfloor k/D\rfloor\) in each group. In the second compiler also include their positive predecessors. Denote these sets by \(F_j\), omitting empty ones. The proof in [36, (P1)–(P3)](36_POWER_TRANSFER.md) gives
\[
\begin{aligned}
 \sum_{j}\sum_{z\in F_j}z &\le 4n/D,\qquad
 \ell(F_j)\le 2r+1,\\
 \sum_j A(F_j)&=O(g+S/D),\qquad
 N=O(g\sqrt K + S/\sqrt K).
\end{aligned}                                                       \tag{7}
\]
For the optimum bound, use one supply length per exposed old end run, propagating its floor in the comparison DAG. Rounding a sum of at most four supplied lengths and a local term costs a bounded carry. A small one-sided change of a large supply can need only its rounded value or its successor. Only \(O(g)\) exceptional or two-sided sources require individual payment. This is the step that controls the **sum of optimal circuit costs**, beyond controlling the number of distinct exponents.

Let \(C_j\) be the actual cost of the addition answer in group \(j\). Realize its unit by \(a^D\), append the residue, and in the second compiler make \(a^{k-d}\) too. Including the tails, the total at the correct guess is
\[
             O(g+N\lambda(R))+\sum_j C_j.                           \tag{8}
\]
A shift for the last \(d\) copies uses only the quotient or its predecessor, never subtraction in a grammar. This construction includes the cost of each seed \(a^D\). Since \(\overline S=O(gR)\), (7) gives
\[
 \overline{\sum_j A(F_j)}=O(g),\qquad
 \overline N=O(g(t+R/t)).
\]
Consequently the mean of the final sum in (8) is \(O(g\rho(2R+1))\). The remainder of (8) fits (5) or (6), respectively. Adding the last start RHS and taking the least expensive candidate proves (1) and (2). For a randomized arithmetic algorithm take conditional expectations first. No oracle answer need be checked against the unknown optimum.

The simulation and forest construction are polynomial on the explicit text. Determinism follows by taking the common list from [31, §6](31_ENDNAMES.md), including all its guesses and compiling each history. One may instead sample a history if expected guarantees suffice. The list generation takes \(n^3(\log(n+2))^{O(1)}\) bit operations after alphabet ranking. This is not a time bound on an arbitrary arithmetic oracle or on the larger linear program. All groups in one history have polynomial total unary length by (7).

## 5. Converse on two letters

Let \(F=\{x_1,\ldots,x_m\}\) be the distinct nonunit targets, in arbitrary order, with \(m\ge1\). Form the binary word
\[
                      B=\prod_{i=1}^{m} a^{x_i} b.
\]
A circuit makes one handle for each \(a^{x_i}\). The start RHS costs \(2m\), so \(g_B\le A(F)+2m=O(A(F))\). For the reverse convert **any** straight-line grammar for \(B\) to binary concatenations. At a concatenation \(UV\), make the sum of the lengths of the final \(a\)-run of \(U\) and the initial \(a\)-run of \(V\). Skip zero summands. Keep also whether each operand consists entirely of \(a\)'s. The prefix length of the new word is either that of \(U\) or the sum just made, according as \(U\) has a \(b\) or not. The suffix update is symmetric. A positive answer is a handle and an empty boundary is stored as absence.

Every maximal \(a\)-run of length at least two crosses the child boundary at the lowest binary parse vertex containing it. Its length is exactly the sum made there. Leaves supply the unit. Thus at most one addition per binary rule suffices to recover every \(x_i\), and the ordinary cost is at most twice the input grammar size. In particular \(A(F)=O(g_B)\), so \(m=O(g_B)\) and \(R_B\le\ell(F)+O(1)\). The construction is polynomial in unary time. This proves the converse, with the empty case requiring no work.

## 6. What follows without any oracle improvement

Let \(P\ge1\) be the maximum exponent of a nonempty substring power and let \(L=\min\{2R+1,1+\lceil\log_2 P\rceil\}\). Using the grouped digits in [36](36_POWER_TRANSFER.md), (2) yields
\[
            O\!\left(g\left[\sqrt R\,\lambda(R)^2+
                                L/\lambda(L)\right]\right).         \tag{9}
\]
There is a simpler version replacing the first summand by \(R^{2/3}\lambda(R)\) from (1). The algorithm does not need \(P\). Both estimates give a strict improvement on families with \(\log P=o(R)\). They still give only \(O(gR/\lambda(R))\) in the unrestricted worst case. The same limitation persists for an oracle which is fast only on low-rank families of exponents.
