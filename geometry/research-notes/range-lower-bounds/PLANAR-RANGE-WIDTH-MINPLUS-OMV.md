# Exact planar orthogonal range width is min-plus and OMv hard

## Main results and scope

For a planar point set S, its width is the minimum over unit directions n of
    width_n(S)= max_{p∈S} n·p − min_{p∈S} n·p.
Equivalently the minimum distance between two parallel lines enclosing S. Our query asks width of S∩Q for an axis-aligned rectangle/strip/halfplane. No colors.

1. Given exact static range-width queries for vertical strips, r-by-r arbitrary-real min-plus matrix product reduces to N=4r²+O(r²) planar points, O(r²) queries, i.e. P(N)+r² Q(N)+O(r²) time. Returns exact width value, enough to recover the min-plus value directly. For polynomial integer weights, the geometric instances can be on polynomial integer grid by rounding with constant margin and recovering integer output from exact geometric value. 
2. Fully dynamic range width even for vertical halfplanes, on polynomial integer coordinate grid and fixed coordinate universe, satisfies ordinary OMv conditional operation exponent tradeoff u+q≥1 for any fixed polynomial preprocessing. Only one group of vector-marker points changes (four updates per changed bit). No colors, no general-position caveat. Polylog or both exponents below 1/2 consequently unlikely under ordinary OMv.
This is hardness of **range width**, not ordinary whole-set dynamic width. It does not resolve the old global dynamic-width sub-√N update question, and does not contradict static approximate or convex-position special cases.

Prior baseline: Brass, Knauer, Shin, Smid, Vigan, *Range-Aggregate Queries for Geometric Extent Problems*, CATS 2013, https://people.scs.carleton.ca/~michiel/cats2013.pdf, Theorem 2, exact static range width query O(k log⁴n+log⁵n) with O~(n²/k) preprocessing/space. They distinguish width's nonconvex direction-minimization from SED's convex optimization; approximate range width via coresets already polylog (Nekrich–Smid 2010 and others). Davoodi–Smid–van Walderveen 2012's diameter set intersection reduction and width in convex position does not establish general width computation hardness. Chan, *A Fully Dynamic Algorithm for Planar Width*, SoCG 2001, https://tmc.web.engr.illinois.edu/wid.pdf, global fully dynamic width O(√n log³n) amortized update and asks sub-√n for global problem. Focused searches for dynamic planar range width/OMv/min-plus and later exact range width did not find these reductions. This is a new candidate quantitative hardness argument, not absolute priority assertion.

The construction is different from the earlier antipodal diameter gadget: use **paired tangent offsets** around each narrow-cone label direction so the support at nearby directions is no smaller than the exact label score, while these two points do not dominate the support at other label directions. This isolates the minimum over discrete labels despite optimizing over all continuous directions. The original plan using parabola midpoint/marker gaps is not needed.

## 1. One uniform geometric encoding

Let a≥1 upper bound group indices on either side, b≥1 number of ordinary labels, H≥1 upper bound nonnegative ordinary weights. Define
    S0=2b+2, T=100(a+1) S0², η=S0/T,
    R=1000 H T², C=100 R η²=100000 H S0²,
    d=2R/(3T), r_i=R+C i for 0≤i≤a.
Use labels j∈{-2b,...,2b}; ordinary labels are j=1,...,b; all other labels are guards. Put t_j=j/T, and rational unit direction
    v_j=((1−t_j²)/(1+t_j²), 2t_j/(1+t_j²)),
with perpendicular unit direction
    w_j=(-v_{j,y},v_{j,x}).
All |t_j|≤η; direction angles in narrow cone around +x. For every entry weight w≥0, let its two positive-cap sites be
    P_{i,j}^{±}(w)=(r_i+w)v_j ± d w_j.
Negative-cap sites are the reflected negatives −P_{i,j}^{±}(w). Use guard weight 3H for all guard indices in every group. Ordinary weights in [0,H].

All radii r_i+w, including guards, lie in [R,1.01R]: indeed
    a C / R = a/[100(a+1)² S0²] < 1/6400,
and 3H/R=3/(1000T²) tiny. Write r_max= r_a+3H, an upper bound on all these radii.

Let c_i=r_i+C/4 for each i. The x projection of a positive-cap point of radius r (and either tangent offset) satisfies
    r−4Rη² ≤ x ≤ r+Rη².
Proof: radial x deficiency ≤2rη²≤2.02Rη², tangential |dx|≤2dη=(4/3)Rη/T≤(1/3)Rη² since S0≥4. Loose constants above dominate. Therefore x≤c_i selects exactly positive groups u≤i: included points have x≤r_i+3H+Rη²<c_i by C=100Rη²; excluded next group has x≥r_i+C−4Rη²>c_i. Both inequalities have margin Ω(C), much greater than 1. Negative mirrored groups similarly selected by x≥−c_j; all pos x>0, neg x<0.

## 2. Support lemmas eliminating all continuous directions inside cone

Use unit directions n in the right half-plane (width invariant under n→−n), angle θ relative +x in [−π/2,π/2]. All label angles θ_j=2 arctan(t_j) ordered by j; formula used analytically only, algorithm creates rational coordinates. Let θ_max=θ_{2b}>0; extreme left label angle −θ_max.

### Lemma A (exact own label score, no cross-label domination)

At direction n=v_k, dot product of either positive-cap point of matching label k with radius r is exactly r (v_k·w_k=0). For a different label j≠k, any such point radius r has dot product at most r−300H against v_k.

Proof. Let φ be unsigned angle between v_j and v_k, lying in (0,4η) up to harmless constant; certainly <π/2. Half-angle tangent identity gives
    u=tan(φ/2)=|t_j−t_k|/(1+t_j t_k)
      ≥ 1/[T(1+η²)] > 0.99/T,
and u≤1. Thus sinφ=2u/(1+u²)≥u>0.99/T. The larger of two offset-point dot products is r cosφ+d sinφ. Its deficit from r equals
    r(1−cosφ)−d sinφ = sinφ · (r u−d).
Since r≥R and d=2R/(3T), this exceeds (0.99/T)(0.99R/T−2R/(3T)) > 0.3 R/T²=300H. QED.

At such a direction, negative-cap points have negative support values (dot v_k < 0) because angular separation within cone tiny: r cosφ≥0.99R while tangent magnitude d sinφ ≤d≪R. Symmetric statement for positive cap at direction −v_k. This excludes opposite side from accidentally maximizing the other support. At any true label matching point in selected group i, earlier positive groups u<i have support at most r_u+3H≤r_i−C+3H<r_i; for same label this is exact radius upper bound, for different label Lemma A only reduces it. Different labels in same row have ≤r_i+3H−300H<r_i. Thus if the selected positive groups are exactly prefixes 0..i or 1..i with group i containing all its ordinary and guard label pairs, at an ordinary label k the positive-cap support is exactly r_i+w_{ik}; analogous negative cap selected prefix j has support in −v_k direction exactly r_j+z_{kj}.

### Lemma B (cover the space between neighboring labels)

For every unit direction n whose angle is between extreme label angles θ_{−2b}, θ_{2b}, there exists a label l with the following property: for ANY radius r∈[R,1.01R], the maximum dot product of its two offset points r v_l ±d w_l with n is at least r. In particular this holds independently of input weight.

Proof. Write t=tan(θ/2)∈[−2b/T,2b/T]. Choose nearest grid index l (ordinary or guard) with |t−t_l|≤1/(2T). Absolute half-angle tangent of separation φ obeys
    tan(φ/2)=|t−t_l|/(1+t t_l) ≤1/[2T(1−η²)] <0.51/T.
On the other hand d/r ≥2/(3·1.01 T)>0.65/T. If φ=0 dot equals r. Otherwise
    max dot −r = d sinφ −r(1−cosφ)
         = sinφ (d−r tan(φ/2)) ≥0.
This proves that both cap supports at the same nearest label are no smaller than that label's specified radii, for every direction in designed interval. The tangent ± choices are essential; a single radial point's support would decrease between labels and could create an off-label smaller width. QED.

### Auxiliary points for all outside directions

Add two fixed points (0,Y),(0,−Y), where
    Y = r_max / sin θ_max
(the sine is rational v_{2b,y}=2t_{2b}/(1+t_{2b}²)>0, so no trig computation). Their span along n of angle θ is 2Y |sinθ|. For any direction outside label cone but within right half-plane (θ_max<|θ|≤π/2), monotonicity of |sin| yields width≥2r_max. Thus outside directions cannot go below any desired sum r_i+r_j+w+z (≤2r_max). Vertical direction included; negative-x directions represented by reversing n. Both auxiliary points have x=0, hence included in every query strip/halfplane used below; choose y range large enough if queries require bounded rectangle.

At an ordinary label k∈[1,b], the auxiliary support max is Y sinθ_k:
    sinθ_k/sinθ_max =
      (k/(2b))·(1+(2b/T)²)/(1+(k/T)²)
      ≤ 0.5(1+η²)<0.501.
Hence auxiliary support ≤0.501 r_max <0.51R, well below each intended matching radius ≥R. The auxiliary points therefore do not distort exact width at any ordinary direction. For guard directions they may increase width, which is harmless. This completes all-angle coverage, including normalizing n to unit length: all formulas explicitly use unit v_j, unit w_j, and unit arbitrary n, not vertical-gap surrogate.

## 3. Static min-plus product reduction

Given r×r finite matrices A,B, shift each by global minimum so all entries ≥0, store offsets, choose H≥1 bounding shifted entries. Set a=b=r in above construction.
- Positive group i contains the pair P_{i,k}^{±}(A_{ik}) for every ordinary label k∈[1,r], and two points of guard weight 3H for each guard label.
- Negative group j contains reflected pair −P_{j,k}^{±}(B_{kj}) for every ordinary label k, plus guard pairs weight 3H.
- Two global auxiliary points ±Y on y-axis.

Total points Θ(r²), specifically two per side per group per 4b+1 labels plus 2. Coordinates rational directions times input real radius and rational tangent coefficients. Query product entry (i,j) by strip Q_{ij}=[−c_j,c_i]×R (or rectangle with y covering all possible points). x projection margins from §1 show exactly prefixes positive groups≤i and negative≤j plus aux are inside.

Let W=r_i+r_j. At ordinary direction v_k, positive support is exactly r_i+A_{ik} and negative support along −v_k exactly r_j+B_{kj}, by Lemma A, including older rows and aux exclusions. Therefore
    width_{v_k}(S∩Q_{ij})=W+A_{ik}+B_{kj}.
For any direction inside label cone, Lemma B selects some nearest label l. Latest group i contributes support ≥r_i+w_{il}, latest j negative support ≥r_j+z_{lj}. Thus width ≥W+A_{il}+B_{lj} for ordinary l, and ≥W+6H for guard l. Guard bound >W+2H≥W+min desired. For direction outside label cone, aux width≥2r_max≥W+min desired. Consequently the minimum over **all unit directions** is exact
    width(S∩Q_{ij}) = W + min_{k=1}^r (A_{ik}+B_{kj}).
Recover product entry by subtracting W and restoring offsets. No need to know which direction or supporting site realizes min. Returning exact width numerical value suffices. If oracle outputs squared width solely, exact square root or integer decoding for integer inputs available. Arbitrary real inputs must retain exact coordinates; no rounding assumption. Time O(P(Θ(r²))+r² Q(Θ(r²))+r²) in real RAM. Nearlinear prep and polylog query would imply near-quadratic min-plus product. As in diameter proof, do not invoke disproved original cubic APSP conjecture; give quantitative implication directly.

Polynomial-bit integer variant: H,C,R,r_i integers (d rational factor 1/3 etc), T polynomial. Use scale factor 100 on all coordinates, round each independently to nearest integer. Coordinate displacement in original units ≤√2/200<0.01. For any unit direction n, support max and min each change in magnitude by <0.01 (same point IDs with same membership), so normalized width in that direction changes <0.02; minimization over all directions preserves absolute error <0.02. x membership cut margins Ω(C)≫1 unchanged after rounding and scaling cuts by100. Desired true width W+integer sum, so exact rounded-grid width divided by100 rounds to correct integer value. Even a value-only squared oracle permits integer recovery by binary comparisons to half-integer candidate width thresholds. Coordinates polynomial magnitude/B+O(log r) bits for polynomial-bit integer weights. Thus finite-word version of reduction as well, not relying on exact irrational geometry.

## 4. Dynamic OMv with no colors, one halfplane bound

Let A be a×b Boolean matrix and use H=1. Define numeric ordinary weights A'_{ik}=0 if A_{ik}=1 and 1 otherwise. Preprocess all positive groups i=1,...,a with the two points P_{i,k}^{±}(A'_{ik}) per ordinary k and all guard pairs weight 3. Unlike sparse diameter OMv gadget, this includes all ab ordinary entries (zero and one). Number Θ(ab), as desired.

Negative side has a single group index 0, so radius r_0=R. For current online Boolean vector v of length b, set its ordinary weight B'_k=0 if v_k=1, else 1. Maintain pair −P_{0,k}^{±}(B'_k) for each k. On each changed bit delete old two point IDs and insert new two point IDs, at most four operations per bit. Guard pairs always present weight 3. Auxiliary ±Y always present. Fixed universe includes both alternatives of each negative pair, polynomial total. Positive sites never edited. Use same constants with a max row count, b labels. 

For row i query halfplane x≤c_i (or finite rectangle from global min x and y bounds), selecting all negative points, aux, positive groups≤i. The static proof applies verbatim to one negative group index 0 because every ordinary/guard label has two sites with its corresponding radius; width exact
    width_i = r_i+R + min_k(A'_{ik}+B'_k).
This minimum is 0 iff ∃k with A_{ik}=1 and v_k=1, namely Boolean product row bit. Otherwise it is ≥1. Compare exact width to threshold r_i+R+1/2 strictly; lower means bit1, upper means bit0. All directions already accounted for in §§2–3.

Now apply constant scale100 integer rounding as above with H=1. Absolute error <0.02 measured before scale, so yes/no gap preserved strictly; squared-distance threshold compare if width² supplied. Every coordinate is polynomial in a+b. T=O((a+1)(b+1)²), R=O(T²), d=O(T), Y=O(RT/b) bounded O(T³); coordinate numerator/denominator polynomial also; rounded coords and squared widths use O(log(a+b)) bits (constant number words). x cuts c_i integer with chosen C, threshold after scale integer (100r_i+100R+50). No coincident rounded distinct points obstruct result: x groups strictly separated; within group the two tangent-offset points separated by 2d≫1. Some cross-label offset positions could coincide in theory, but distinct-label tangent projection loss at label direction proves no exact coincidences between same-row different labels (one label's own support higher by >300H); integer rounding preserves these large support separations too. Distinct negative weight alternatives may coincide after rounding? Their radial difference is 1, scale100 and Euclidean displacement 100 ensures distinct. Even if some duplicates existed, indexed point-set semantics or coalesced coincident sites suffice for width.
Thus reduction works in polynomial-grid Euclidean model, with uncolored points.

For square r×r OMv, split rows and columns into a≈r^s,b≈r^t blocks as in our other geometric lower proofs. Each block instance size Θ(ab), polynomial preprocess n^p. For each of r online vectors update current b negative markers per instance (≤4b ops), query all a rows and OR over column blocks to complete output before next vector. Total preprocess O(r²(ab)^{p−1}), dynamic time
    O~(r³/a · U(Θ(ab)) + r³/b · Q(Θ(ab))).
If exponents u+q<1, choose s/(s+t)∈(u,1−q) and s+t small positive so preprocess/dynamic exponents strictly below 3 (details identical to earlier CRCP/diameter note). Contradicts ordinary Boolean OMv (Henzinger–Krinninger–Nanongkai–Saranurak STOC15). This is conditional tradeoff for range width, including amortized guarantees and polynomial preprocessing; random bounded error amplification straightforward. All actual operations depend only on current vector and static matrix, and all output bits returned before future vector. Ordinary OMv matching computational model assumption as usual.

## 5. Distinction from dynamic global width and other prior geometry

The hard query has a moving positive x cut selecting latest row group (older groups inside prefix don't affect intended support); global set width would always include all row groups, generally dominated by largest radii. Thus we do **not** obtain a lower bound for global dynamic width and do not settle Chan's √n global open question. Likewise constant-factor or fixed ε approximations can't recover small additive differences versus radius-scale baseline. The prior range-width static upper uses substantial space; this proof explains why nearlinear preprocess/polylog exact queries would be a large algorithmic improvement (via min-plus), and why both range operation exponents cannot be below square root under OMv.

The two tangential points are the key distinction from diameter antipodal construction: for maximum distance the exact-label angular alignment is a maximum edge length; here, minimizing normalized support width requires a lower-bound at EVERY intervening direction, supplied by ± tangential offsets with r tan(φ/2)≤d for closest label, but d small enough to lose projection at another label. Auxiliary vertical points cover all outer directions. No unproved approximation or geometric heuristic in reductions.
