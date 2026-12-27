# Earlier comparison-simulation lemma (S2)

Relevant historical excerpt. In the transfer construction all ends remain open and there are no frozen tokens; see [31](proofs/31_ENDNAMES.md) for the direct unfrozen simulation.

## S2. Simulation for the proof only

For $n>1$ first remove unreachable and empty rules and substitute any one-symbol aliases. Binarize a fixed optimum of ordinary RHS cost $g$ by chains, using $O(g)$ rules and child slots. Every initial rule has two operands and every nonliteral original operand expands to length at least two. A terminal is an explicit token. Keep the original topological rule order. At every stage a live rule has at most its two original child slots, separated and flanked by strings of explicit tokens. No new reference slot is made. A nonstart rule can disappear when its entire current value is removed from its ends. A slot then disappears at every reference. Retain aliases and do not merge equal residual rules.

Fix one occurrence of each original rule in the full original derivation. Its surviving value always occupies a contiguous interval of the global current text within that occurrence. The same removals and replacements apply at every occurrence of the rule. The proof of this invariant follows.

### Two separate simulations of the same token process

Use **A** for the size at batch boundaries and **B** for the cost of large powers. They share the actual text, names and histories. They need not produce the same residual grammar. Each starts from the original grammar and proceeds through all the batches.

* In A, both ends of a nonstart rule are open at batch start. Close a surviving end for the rest of that batch as soon as it passes out a run of length at least the current $H$. Every closed end then has a frozen neighbor just outside at every occurrence, since the passed run can only be extended in context. That neighbor stays in the text until the batch ends.
* In B, all nonstart ends always remain open.
* The start never passes anything out.

In a run step, remove from each open end the entire maximal active run there if present, even of length one. At a uniform active word with both ends open, remove it only once, from the left. The choices refer to the old values, before any removals. Pass those strings out to every reference, in order on the corresponding sides of the remaining child. A vanishing child supplies its whole old value, consisting of at most two runs. Perform the transfers bottom up, removing each rule's own prescribed end strings before sending them higher.

A removal never needs to cut inside a surviving child. On entering an open child end the needed run has been supplied there, or the child disappeared. A closed child end has a frozen exterior neighbor. There is one subtle situation if an open parent begins exactly with a closed child and the frozen neighbor is outside the parent. This cannot occur in A. A closed child at an empty outer margin of a nonstart owner forces that owner end to be closed as well. At the closing step, its whole long supply must have passed through the owner if the child survived with empty margin. In later steps an intervening frozen token cannot be removed. If a different child used to be at that end, the same argument applies to the frozen token separating it from the closed child. At the start a closed child cannot sit flush with the text end. These observations prove the stated one-way implication inductively. A closed parent with an open child is allowed and can accumulate a new margin.

Compress all remaining maximal active runs of explicit tokens locally in each RHS. A global run crossing an old child edge has had its entire inside part transferred out, unless the edge was already protected. A surviving child at a popped end starts or ends with a different letter from the removed run or with an inert letter. An end that supplied nothing is protected or inert. These facts persist when an exposed run passes farther out. No run crosses a surviving slot. This proves exact simulation of the global run step and permits the indicated flag updates.

Before pair replacement use the same procedure, now removing just the first token if active and in R at an open left end and just the last token if active and in L at an open right end. The same singleton cannot be demanded twice. An LR pair crossing an old slot is exposed by these passes. No internal LR pair can be cut by removing an initial R or final L. Closed ends remain protected. Apply the global pair naming to all exposed pairs. These two steps prove the interval and occurrence invariants. Each explicit token used in this argument represents one global token at a fixed occurrence, and every global token comes from a live explicit position.

### Different accounting properties

In A, at each reference and on each side at most one supply of length at least the current threshold occurs per batch while its child survives. We count vanishing incidences separately. No bound on the lifetime number of empty-margin transitions is used in A.

In B, between disappearances of child slots of a nonstart rule, an empty outer margin with a child stays empty. Indeed the parent and child pass out exactly the same material on that side whenever the child survives, for both kinds of steps. If the first token is frozen neither passes there. Thus over the entire execution there are $O(g)$ events of consuming a nonempty outer margin fully in an outward pass with a neighboring child still present. Count the two sides separately and restart the count on any slot disappearance. There are only $O(g)$ original slots to lose. We make no bound on the number of long supplies at an individual reference in B.

For example, consider a nonstart word beginning with an explicit $a$ followed by the child $a^{H-1}bcd$, with both ends open and all letters active. The parent passes $a^H$ leftward and the child passes $a^{H-1}$. They both pass $d$ to the right. The empty left margin now has a closed parent and open child in A. A later left pass of the child may repopulate this margin. In B both left ends stay open, so that pass continues through the owner. This is why the two counting arguments use different simulations.


