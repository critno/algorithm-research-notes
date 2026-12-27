# Planar range diameter: polynomial-grid set-intersection reduction, max-plus, and dynamic OMv

## Results and attribution

Exact planar orthogonal range diameter asks for the farthest two points of an uncolored point set lying in a (bounded, strip, or halfplane) query range. No color constraint; ordinary Euclidean distance.

The following reductions use only polynomial-size coordinates for finite-word inputs:
1. Static set intersection on total m-element occurrences reduces to planar exact range diameter on 2m integer-coordinate points in a polynomial grid. This addresses the explicit open remark following Theorem 2 of Pooya Davoodi, Michiel Smid, and Freek van Walderveen, *Two-Dimensional Range Diameter Queries*, 2012, https://people.scs.carleton.ca/~michiel/2Drangediam.pdf, §2.1 p.5. Their Theorem 1 uses matching elements mapped to antipodal points on exponentially growing circles and concludes hardness only in unbounded real RAM, asking for a word-RAM transformation. We keep their antipodal idea but restrict directions to a very narrow rational wedge, use linearly increasing radii and quantitative separation margins, then round to integer coordinates. Thus their set-intersection reduction works in word RAM/cell probe and even vertical strip or axis-aligned square queries. The open remark's exact wording (p.5 after Theorem 2) begins: “An interesting open problem is giving a transformation algorithm in the word RAM”.
2. Static exact range diameter of vertical strips yields r-by-r max-plus (equivalently min-plus by negation) matrix product using N=2r² points, P(N)+r² Q(N)+O(r²) time if P,Q are build/query bounds. Unlike set intersection this handles arbitrary additive real matrix weights, with exact arithmetic; polynomial-grid rounding also works for polynomial-bit integer weights. Nearlinear build and polylog query would imply near-quadratic arbitrary-real max-plus/min-plus product.
3. Dynamic planar exact range diameter already for vertical halfplanes has ordinary OMv conditional update/query exponent tradeoff u+q≥1, with polynomial preprocessing allowed. Fixed coordinate universe, polynomially bounded integer coordinates, no colors. Only one antipodal cap is updated. This gives a time lower-bound separate from the earlier space/query set-intersection conjecture.

The 2012 paper also shows static diameter queries in convex position efficiently; our hard instances need not be in convex position, and we make no claim about that special case. The use of antipodal directions for element equality is established prior and must be credited. New contributions are the quantitative polynomial-grid encoding (answering their explicit word-RAM question), additive-weight extension, and online dynamic lower bound. Focused searches for later word-RAM set-intersection transformation, range diameter OMv and max-plus found the above primary source and its thesis repetition, not a later matching solution. This is not a claim of exhaustive literature search.

## 1. One reusable narrow rational direction construction

Let a bound the number of groups on either side of origin, b the number of labels. Choose H≥1 bounding nonnegative additive weights. Define integers or reals
    M = a+b+2,
    T = 100 M (b+1),
    R = 100 H T²,
    C = 1000 H (b+1)².
M,T are integers; R,C integers if H integer. For label k∈[1,b], put t_k=k/T and
    v_k = ((1-t_k²)/(1+t_k²), 2t_k/(1+t_k²)).
These are unit vectors, all in a narrow cone near positive x-axis. Let η=b/T≤1/(100M). The following direct inequalities hold for all allowed radii r=R+C i+w, 0≤i≤a, 0≤w≤H.

A. Radius range: r∈[R,2R], indeed 
    (aC+H)/R = a/(1000 M²)+1/(100T²) < 1/100.
Consequently aC+H<R/100.

B. x projection: v_{k,x} =1−2t_k²/(1+t_k²)∈[1−2η²,1], so
    r−4Rη² ≤ r v_{k,x} ≤ r.
The absolute deficiency 4Rη² = 400 H b². Choose cut value
    c_i = R+C i+2H.
All positive-cap points in groups u≤i have x≤R+C i+H<c_i, while all positive-cap points in groups u≥i+1 have x≥R+C(i+1)−400 H b² > c_i+1 (since C=1000H(b+1)², H≥1). Thus x≤c_i selects exactly positive prefix groups. All points satisfy |y|<|x| with matching signs; therefore intersection with the square [−c_j,c_i]² selects exactly the same points as the vertical strip [−c_j,c_i]×R (also after rounding). Likewise x≥−c_j selects exactly negative prefix groups. Strict margin at least H≥1 for included and much larger for excluded; ties in coordinates irrelevant. Negative cap always lies in x<0 and positive in x>0. Radius group 0 allowed for shared dynamic markers.

C. Matching labels on opposite caps. For r_1 v_k and −r_2 v_k, distance exactly r_1+r_2.

D. Different labels on opposite caps. Rational parametrization identity gives
    ||v_k−v_l||² = 4(t_k−t_l)² / ((1+t_k²)(1+t_l²)).
If k≠l, this is at least 1/T² (η<1 makes denominator≤4). Let d=||r_1 v_k+r_2 v_l||. Then
    (r_1+r_2)²−d² = r_1 r_2 ||v_k−v_l||²,
hence
    (r_1+r_2)−d
      = [r_1 r_2||v_k−v_l||²]/(r_1+r_2+d)
      ≥ R²/(8R T²) = R/(8T²) = 12.5 H.
We used r_1,r_2∈[R,2R] and triangle inequality d≤r_1+r_2. Different-label opposite pair loses at least 12.5H in distance relative to its radial sum, irrespective of particular k,l.

E. Same-cap distances are small. By triangle inequality,
    ||r_1 v_k−r_2 v_l|| ≤ |r_1−r_2|+r_2||v_k−v_l||
      ≤ aC+H+4Rη < R/2,
since ||v_k−v_l||≤2|t_k−t_l|≤2η. Same bound for negative cap. Every matching opposite-cap distance ≥2R. Also any different-label opposite pair has radial upper bound r_1+r_2; no assumption about lower bound necessary for our reductions.

These estimates are deliberately loose; all are strict where needed to permit integer rounding in Boolean/integer variants.

## 2. Word-RAM set intersection, resolving prior open encoding question

Given a collection of nonempty sets S_1,...,S_a, total m memberships. Empty sets can be answered directly without geometric queries and excluded from index. Relabel distinct universe elements by ranks k∈[1,b] with b≤m (compare/hash ordinary word keys, nearlinear preprocessing; if arbitrary real keys, sorting also works, but word-RAM transfer concerns word labels). Remove duplicates within a set or count distinct memberships, either at most m. Take H=1 and parameters above; a≤m. For each incidence k∈S_i, create two points
    +(R+C i)v_k ,  −(R+C i)v_k .
The number is exactly 2m if total memberships count distinct per set. These points lie in positive and negative narrow caps. For a set-intersection query (i,j), let strip Q=[−c_j,c_i]×R (or y bounded by global data coordinate extrema plus margin). The x-projection property B says exactly positive copies from sets u≤i and negative copies from sets v≤j occur in query.

Desired radial sum W=2R+C(i+j). If S_i∩S_j nonempty, matching antipodal copies of common label have distance W. They maximize: any opposite pair of rows u≤i,v≤j has radial sum≤W; same side distance<R/2. If no common label, all desired row-pair labels differ and distance≤W−12.5; every older opposite row pair has radial sum≤W−C, with C≫12.5; same-cap distance<R/2. Thus diameter at most W−12.5 (if fewer than 2 points, use diameter 0). This creates a constant additive yes/no gap using only polynomial radial scale.

Integer conversion: rational point coordinates are r*(T²−k²)/(T²+k²), r*2kT/(T²+k²) with r=R+C i integer H=1 and all numerator/denominator O(log(m+2))-bit integers. Round each coordinate to nearest integer independently (deterministic tie convention). Point displacement ≤√2/2<1. Any pair distance changes by <2 by triangle inequality. The strip cuts c_i,c_j are already integers; included margin is ≥2 for zero-weight points, excluded margin≫1; rounding preserves membership exactly. All same-cap lengths remain <R/2+2, and output YES diameter≥W−2 if intersect, NO diameter≤W−10.5 if disjoint. Compare returned exact squared diameter to (W−5)², strictly: YES larger, NO smaller, no square root. The geometry can be translated rigidly by an integer shift into [0,m^{O(1)}]² if required; adjust query boundaries. There are no coincident rounded distinct sites that would affect results (within one group different labels are separated by r||v_k−v_l||≥R/T≫1; between different same-cap groups x separation clear; opposite caps differ in signs).

Word size and runtime: With H=1, a,b≤m imply T=O(m²), R=O(m⁴), C=O(m²), all radii and rounded coordinate magnitudes O(m⁴), squared distances and rational numerators O(m⁸). In particular their bit widths are at most approximately 4 log₂(m+2)+O(1) for coordinates and 8 log₂(m+2)+O(1) for squared distances and intermediate rational numerators. T,R,C and products by T²+k² bounded polynomial in m. Thus O(log m)-bit words (constant number words if word size has smaller log coefficient). Rational rounding uses only integer multiplications/additions and quotient (integer division), or O(log m) binary search comparisons if division not native; one-time nearlinear construction. Query requires only computing integer c_i,c_j,W−5, constant word arithmetic on stored parameters, and one diameter query. The exact squared distances also fit O(log m) bits (constant-word arithmetic). No irrational values/exponential radii, no unbounded real-RAM assumption. 
Therefore any static diameter data structure with S(2m) words and query time Q(2m) gives static set-intersection with that space up to O(m) auxiliary mapping and Q+O(1) query time, in standard word-RAM/cell probe as applicable. Transfer **whatever stated appropriate word-RAM set-intersection conjecture/lower bound is assumed**, e.g. Strong SetDisjointness tradeoff space Õ(m²/t²); do not call that unconditional. This answers original paper's explicit coordinate-model transformation question and permits their conditional space/query comparison in finite words. It does not by itself prove a new unconditional set-intersection lower bound.

## 3. Static max-plus weighted extension

Given finite r×r matrices A,B, shift each matrix by subtracting its global minimum so all entries in [0,H], H≥1. Store shifts for recovery; max over sums shifts by constant. Set a=b=r in Section 1.

Positive-cap points (one per A entry):
    P_{u,k} = (R+C u+A_{u,k}) v_k .
Negative-cap points (one per B entry):
    N_{k,v} = -(R+C v+B_{k,v}) v_k .
All entries produce actual points. Use exact real rational unit-vector arithmetic, 2r² points. Query strip Q_ij=[−c_j,c_i]×R to select exactly positive rows u≤i and negative columns v≤j. 
For a desired matching pair P_{i,k},N_{k,j}, distance = W+A_{i,k}+B_{k,j}, W=2R+C(i+j). Candidate distances ≥W. Every opposite pair with (u,v)≠(i,j) has radial sum ≤W−C+2H<W, and actual distance ≤sum. Every opposite pair in desired (i,j) with differing labels loses at least 12.5H by D, so distance≤W+2H−12.5H <W. Every same-cap pair has distance<R/2<W. Consequently the exact (uncolored) diameter necessarily is a desired matching-label pair, with maximizing k for A_{i,k}+B_{k,j}. Read witness IDs, output matrix sum and restore original shifts. Distance ties among maximizing k do not harm. This is a direct max-plus product reduction, min-plus by negating A,B input/output. No square root needed with exact pair witness; if oracle returns exact distance value, just subtract W plus restore shifts. If only squared value, exact square root or integer binary search for integer matrices suffices.

Bit complexity: rational directions with bit length O(log r), multiplied by exact real radii (unit-cost real arithmetic). For integer/rational entries of bit length B, coordinates have O(B+log r)-bit rational representations (only constant arithmetic operands per point). If all entries integers polynomial in r, H integer polynomial, our weighted coordinates can also be rounded to integer polynomial grid with fine scaling:
 multiply ideal coords by a fixed absolute scale, e.g. 100, round to nearest integer, then interpret geometric distances divided by 100. Error <0.02 per pair. For distinct integer matrix sums, desired matching lengths differ by ≥1, so ordering of unequal sums preserved. Wrong-side/group/label pairs have much larger strict margins. Scale strip boundaries by 100 (integer) and membership preserved. Thus returned witness still maximizes integer sum exactly on polynomial integer coords. Do not round arbitrary real weights whose sums may differ below machine precision; use exact rational/real model there.

Total runtime with N=2r² points O(P(N)+r² Q(N)+r²) under real arithmetic or O~(r²) coordinate construction under word arithmetic. Nearlinear preprocessing and polylog queries would imply near-quadratic max-plus/min-plus product, a longstanding algorithmic objective. Do not assert classical cubic APSP conjecture, refuted in Oct 2026, as a conditional contradiction. The reduction quantifies the consequence of any exact query/builder improvement. Static set-intersection version yields separate conditional space bound.

## 4. Dynamic ordinary OMv, even vertical halfplanes on polynomial grid

Let Boolean A have a rows,b columns. Take H=1. For each A_{u,k}=1 put positive-cap point
    P_{u,k}=(R+C u)v_k .
Keep fixed, no updates to A. Negative-cap marker
    N_k=−R v_k
is live iff current online Boolean vector bit v[k]=1 (avoid confusing vector name with unit direction; marker label distinct). Thus ≥0 and ≤b mutable sites. For output row i, query vertical halfplane x≤c_i (pure uncolored diameter). All negative markers included, positive rows exactly u≤i; or use bounded rectangle including all y and x lower extent of negative points. Desired matching radial sum W_i=2R+C i. If some A_{i,k}=1 and marker k present, distance exactly W_i. Conversely, older rows u<i have opposite radial sum≤W_i−C; desired row different labels lose ≥12.5; same-cap pairs length<R/2. The maximum cannot exceed W_i, and if no match in row i is at most W_i−12.5 (or none/0). Thus diameter exceeds W_i−5 iff (Av)_i=1. With nearest-integer rounding of both coordinates (as Section 2, H=1), distance changes by <2 and halfplane membership unchanged. The same threshold remains strictly correct by margins. Moreover Q can be the anchored square [−c_0,c_i]²: the x-selected negative markers fit as |y|≤|x| and y<0, and positive points fit as 0≤y≤x. The same reasoning applies after rounding (large margin). Compare squared diameter to (W_i−5)². All coordinates polynomial in a+b (bounded spread because integer distinct sites have minimum positive distance≥1); fixed coordinate universe of ab+b possible points. No point colors, queries all output rows unconditionally. Data structure need not know labels, only point coordinates. Updates only insert/delete negative-cap markers. This is ordinary online vector, no preprocessing on future vectors, no offline query tailoring.

Total per vector ≤b updates+a queries, so rectangular blocking proof already in PLANAR-COLORED-RANGE-CP-MINPLUS-OMV applies unchanged: for r-square OMv, partition into a≈r^s,b≈r^t blocks; initialize O(r²/(ab)) structures polynomial P(ab), update every block's b markers for each of r vectors, query a rows per block and OR over column blocks before next vector. Runtime:
    O(r²(ab)^{p−1}) + r^{3−s+(s+t)u+o(1)} + r^{3−t+(s+t)q+o(1)}.
If u+q<1 choose rho=s/(s+t)∈(u,1−q), small s+t making preprocessing subcubic even for any fixed polynomial exponent p. Thus OMv conjecture implies u+q≥1 (with standard interpretation for amortized expected/randomized bounded error; amplification and model matching as in prior lower note). In particular simultaneous updates/query O(N^{1/2−epsilon}) impossible conditionally, even arbitrary polynomial preprocessing and polynomial integer coordinates.

This is not contradicted by polylog maintenance of global diameter: halfplane/range restriction is essential. Nor by approximation results: matching-vs-mismatch additive gap is inverse polynomial relative to enormous radial distance, so fixed-factor approximate diameter need not distinguish.

## 5. Upper frontier and scope

Gupta et al., *Data Structures for Range-Aggregate Extent Queries*, Comput. Geom., DOI:10.1016/j.comgeo.2009.08.001, §6 gives static diameter tradeoff O((N+(N/k)²)polylog N) space, O(k polylog N) query, using range tree canonical subsets, furthest Voronoi diagrams, and pair summaries for large sets, as restated by 2012 prior paper. This upper matches the expected static set-intersection time-space curve in the relevant regime; our contribution transfers the comparison to word-RAM bounded coords too.

The generic dynamic canonical-block wrapper established for colored closest pair also applies to diameter: replace ordinary NN by furthest NN, pair-BichromaticClosest by whole-set farthest pair of A∪B (any pair in either full selected canonical subset is valid; if same-side returned larger, also fine). Chan SoCG19 Theorem12 maintains ordinary global planar diameter with polylog amortized edit, heap min/max answer. Store all large canonical subset pair dynamic union diameter structures, handle small endpoint via Q furthest NN. Membership duplicates for overlap handled by canonical disjoint query subsets or multiset reference counts. This yields O~(N/k) amortized update, O~(k) query, O~(N²/k) space/build, matching OMv operation exponents at k=√N but superlinear space. Formal wrapper proof is in DYNAMIC-PLANAR-COLORED-RANGE-CP-UPPER.md, and no new space improvement claimed here.

The main new contributions remain polynomial-coordinate static set intersection, weighted max-plus, and dynamic halfplane OMv hardness. 
