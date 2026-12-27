# Counterexample: applying the strict pivot routine verbatim to weak rules

Set k=5. There are fixed sources a=s1=0 and s2=10. Rules a->u of cost 8 and s1->x->y->u of cost 0.2 per arc give u true value 0.6, initially activated at 8 in round 1 and corrected in round 3. The rule into v computes max(u,s2)+1. It activates v exactly at value 11 in round 2 with u still at the inexact estimate 8. Append unit-cost chain v->w1->w2->w3->w4->....

At end of round 5, the current-value stamps of u,v,w1,w2,w3 are 3,2,3,4,5 respectively. For v, neither tail has stamp 1: u has stamp 3 and s2 stamp 0. The strict pivot forest makes v a root outside the seed set. Seed s1 has tree {s1,x,y,u}, size 4<k; a and s2 have singleton trees. Total W size 10<=5*3, so early-stop does not apply. No pivot is selected. w4 and the subsequent chain are omitted. This is strictly primary-causal but weakly coordinate-monotone; it refutes the naive use of the strict algorithm, not the strict theorem.

The weak approximation, gap-adaptive exactification, and explicit rational lattice exactification do not use this invalid substitution, and remain valid.
