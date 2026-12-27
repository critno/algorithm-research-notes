# Supply and selected-creation accounting (W1)

This is the W1 component of the earlier power proof, used by the unfrozen construction in [30](proofs/30_MAIN.md) and [36](proofs/36_POWER_TRANSFER.md). The all-open comparison simulation is explained directly in [31](proofs/31_ENDNAMES.md) and in the relevant [older simulation excerpt](02_SIMULATION.md). A history's S counts the sum of explicit comparison-grammar tokens before run passes; K is the large-request threshold. Only the accounting below is used, not the old frozen-parser parameters or its approximation theorem.

## W1. What the simulation witnesses

We show that the requests can be partitioned into the following three classes.

1. At most $O(g)$ exceptional requests.
2. Direct explicit requests of lengths at least $K$ with sum of lengths at most $S$.
3. Requests $k=b+\delta$ with $b\ge1$ and $\delta\ge0$. The sum of the offsets $\delta$ is at most $S$. Considering distinct $(i,a,b)$ used, the bases $b$ either belong to a set of $O(g)$ exceptional values or are lengths of old explicit monochromatic pieces of total length at most $S$.

The third class uses "base" for an integer summand, separate from the token $a$. There is no need to recover these witnesses algorithmically.

### Exceptional supplies

In a run pass the supply from one side of a surviving child is a whole run. Trace its computation down the DAG through exterior margins. At each owner that has no disappearing child slot and survives, an outward run is either entirely old explicit material, the unchanged corresponding supply of an extreme child with empty margin, or a nonempty explicit margin joined to a nonempty supply. In the last case that outer margin has been exhausted. In B this happens $O(g)$ times altogether, as proved in S2. Rules disappearing or losing slots contribute at most two outward values per such event, again $O(g)$ in all. Tracing unchanged passes reaches one of these exceptional sources or a wholly explicit run. Counting distinct supplies is important, since an unchanged pass may be reused arbitrarily often. Wholly explicit sources can be charged to disjoint old explicit positions within each rule and phase. More explicitly, the old explicit part used as an entire outward run is a maximal run of active equal explicit tokens at that end, and the two ends cannot use the same positions twice. This proves the assertion on available $b$ values.

### Selected creations and the central gap

At each run step every new power name is introduced on one or more explicit RHSs after the end passes. Choose the **earliest rule in the fixed children-before-parents order** creating that name. Pick one creation in the rule if there is a tie. Use fresh names by round even if an old expansion is equal. Charge any chosen block meeting material from a disappearing child slot to that incidence. Its supplied word has at most two runs, so this accounts for $O(g)$ requests.

Otherwise, if no supply participates, the block is old explicit and belongs to class 2. If just one participates, it participates in full, since only entire maximal end runs were passed outward. The rest consists of $\delta$ old explicit tokens and we have class 3. No old position contributes to more than one local compressed block in a step. The only case left is a block joining two nonempty supplies from surviving children. It necessarily occupies the **entire** central gap between the two child slots. This case contributes at most one selected request per rule, across every batch.

To prove the last claim, let the selected name be $P$. Immediately after creation, the central gap consists of the single token $P$. No strict descendant rule has this token at that time, since names are fresh and the selected rule is the earliest creator. Think of each token as carrying its full tree of operation names. Later descendants can obtain material only from their own explicit words and their descendants, never from their parents. They therefore never contain $P$ in the history of any token. The same holds of a later supply made by either child.

As long as both child slots survive, the central gap cannot be passed out across either child. It may gain letters and its tokens may be combined, but at least one token in it keeps $P$ in its history. Another two-sided creation would require the whole old gap and both new supplies to consist of copies of a single letter. That letter has one history, so it would both contain $P$ and lack $P$. This is impossible. If either slot disappears there are never two again. This proof concerns selected creations and allows many unselected occurrences of a repeated name. Together these arguments prove W1.

