# Frontier's raw row-event representation has a quadratic-log worst case

Not a data-structure problem lower bound. This is an exact obstruction to improving the present algorithm merely by constant-time per changed raw event or by faster pointer maintenance.

Take n=2^K fixed positional slots and a balanced dyadic rank value tree over [1,n]. For asymptotically large K, choose q=floor(K/3), k=floor(K/3), r=ceil(log2(k+2)), κ=ceil(log2(3K+10)). Then κ+k<K, r<q, q−r−1=Θ(K). Work in a fixed physical dyadic block of length 2^q (all selected seams inside this block). Use zero-based p=2^q−2^r relative to its start. Ancestor windows of widths 2^{r+1},...,2^q containing p all put p in right half; suffix tail from p to block end has length 2^r. Discard first ancestor (width 2^{r+1}); its entire left half lies between p and every subsequently selected seam. Put one seed point z₀ in that first left half. At each selected outer ancestor seam g (width 2^{r+2},...,2^q), put two low keys u_g,v_g in its left sibling half, u_g closer to seam, v_g farther, with
u_g < z_{g} < v_g < x,
where z_g is seed z₀ for first selected seam, else previous selected v. Choose all u_g distinct smaller than seed, all v_g strictly increasing, x=2^κ. There are O(K) such ranks, all fit below x.

Let x slot at p vacant in before-state. For i=1..k choose high key H_i in (2^{κ+i−1}, 2^{κ+i}], e.g. upper endpoint. Place H_i at p+(k−i+1), so increasing i appears nearer p and all lie within common tail. For each value ancestor V_i=[1,2^{κ+i}] where x∈D_i=[1,2^{κ+i−1}] and H-child is (2^{κ+i−1},2^{κ+i}], that H_i is the only such high key inside selected positional block. All other block slots filled with distinct keys >2^{κ+k}, unavailable in any selected V_i. Fill slots outside block with all unused rank keys; enough slots since 2^{κ+k}+2^q<n for large K. Thus even a balanced rank-tree (rather than unbalanced huge universe) exhibits this. During insertion, x is the unique added slot.

For every selected positional seam g and i≥2, examine red focal left:
- focal left low records E_D are precisely (u_g,v_g): only these eligible D points in that half, and both less than opposite right D-maximum c≥H_{i−1}>x.
- focal a=v_g (no focal H).
- opposite scan from seam toward p sees seed and previous left siblings, maximum z_g among <x keys, then first high H_i behind p. Older H_j (j<i, now low and >x) all spatially farther than H_i, hence do not contribute to b. So b=z_g.
- d=min(a,b)=z_g, L=(u_g), M=(v_g), N=empty. B empty since all focal keys <c. P=M=(v_g). Thus phase1 cuts u_g|v_g and phase7 rejoins u_g+v_g.
- inserting x at p makes b=x>a, c unchanged≥H_{i−1}; d=a, L=(u_g,v_g), M empty, P empty. Both phase1 and phase7 events removed.

Hence 2(q−r−1)(k−1)=Ω(K²) actual changed raw micro-events, distinct absolute phase for each i at fixed g. Physical neighbor pairs exactly O(K) across the displayed events. Other unchanged or changed gates irrelevant. This matches the new O(K²) row event enumeration bound up to constants for the Frontier representation. It does NOT prove Ω(K²) update time for Cartesian-tree DP itself or even for a compressed version of this network that avoids row-event materialization. 
