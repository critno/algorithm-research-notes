# Additive certificate-sensitive algorithms for directed eccentricities

[Formal paper (PDF)](paper/main.pdf) · [LaTeX source](paper/main.tex)

Compute exact radius and every out-eccentricity of a directed graph with arbitrary nonnegative real arc weights. Rather than running shortest paths from every vertex, adapt to a small collection of witnesses that certify the answers.

- Exact radius and lexicographically least center in near-linear graph time times the unknown lexicographic basis size.
- All exact eccentricities in expected soft-O((b_L+b_U+1)(n+m)) time, where b_L and b_U are the sizes of smallest tight lower/upper certificates.
- An exact minimum tight upper certificate can be recovered from the sink SCCs of the tight-edge graph in O(n+m) time after eccentricities are known.
- Approximate certificates with factors alpha and beta give certified upper estimates within alpha² beta of true eccentricities, with the same additive dependence on approximate certificate sizes.

The algorithm is Las Vegas; the output is always correct. Infinite eccentricities are handled through the SCC condensation. Its key ingredient is sampled set cover plus a monotone procedure for ruling out expensive upper-certificate hubs, improving certificate dependence from a product to a sum in the stated model.

The paper builds on Dragan–Ducoffe–Habib–Viennot's certificate framework (SODA 2025, revised January 2026), with citations and exact scopes. The complete mathematical proof note is included.

AI-assisted research and drafting: ChatGPT GPT-6.2 Astra and Claude Opus 5.5.

