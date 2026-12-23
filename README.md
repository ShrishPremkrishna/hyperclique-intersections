# Clique intersections in uniform hypergraphs for large cliques

**Shrish Premkrishna** · Project lead · 21 December 2026, revised 23 December 2026

[Read the paper](hypercliques.pdf) · [LaTeX source](hypercliques.tex) · [Reproduce the checks](CHECKS.md)

Fix a set of $t$ vertices and take every labelled $k$-uniform hypergraph on $[n]$ containing all $M=\binom{t}{k}$ edges on those vertices. This family has density $2^{-M}$. Could a larger family work if the shared clique could vary from pair to pair? We include pairs of the form $(x,x)$.

**For $n\ge t\ge2048$ and $3\le k\le t-2$, the answer is no.** The construction above gives every family of maximum size, up to the choice of the $t$ vertices. This concerns [Fang and Huang’s Question 7.2](https://arxiv.org/pdf/2611.27793v1#page=22), which asks for the bound for each fixed $k$ and all large $t$. The same threshold works throughout the stated range of varying $k$.

**The answer to that question was posted earlier, in two places.** We found both only after this paper was public.

- Adrián Vázquez Velasco posted it on December 12, 2026 ([note r075](https://github.com/aadrianvv/kiwi-math-slopdrop/blob/a0afc4cb6/results/posets-and-topology/r075-clique-intersecting-hypergraphs/PROOF.md)), for all sufficiently large $t$ and all $2\le k<t$, with a threshold independent of $k$, for two families and with the cases of equality. This includes the graphs and the endpoint $k=t-1$. The companion [note r128](https://github.com/aadrianvv/kiwi-math-slopdrop/blob/a0afc4cb6/self-posed/r128-typical-hypergraph-targets/PROOF.md) has the version for agreement and treats many other target hypergraphs.
- The GitHub user wispiANt posted a [proof in Lean](https://github.com/wispiANt/lean-proofs/tree/5cf087e1a7/cliqueintersecting) on December 17, 2026, for one family and $3\le k\le t-2$, with the explicit threshold $t\ge4096$ and the case of equality.

The methods are similar: all of these proofs extend Fang and Huang’s. What this paper adds is the bound for arbitrary product measures with its cases of equality, and the threshold $2048$ in place of $4096$.

## Two families and arbitrary edge probabilities

Say that two families are *separated by cliques* if every member of the first differs from every member of the second on all edges of some $t$-vertex clique. The witness may depend on the pair. For any common product law $\mu$ on the edge bits, Theorem 1 gives

$$
\mu(\mathcal A)\,\mu(\mathcal B)\le 4^{-M}.
$$

Edges may have different inclusion probabilities, including zero and one. Among separated pairs, equality holds precisely when some clique has all its edges fair and the two families, restricted to the support of $\mu$, are full opposite cylinders on it. One family fixes a pattern on the clique, the other fixes its complement, and both allow every outside assignment in the support.

Under the uniform law, complementing the second family turns agreement into separation. Corollary 2 gives the same density-product bound for agreement and for intersection. Equality in agreement requires the same full cylinder on both sides. In intersection the common pattern must be all ones.

If one tests only distinct pairs in a single family, the bound remains valid. The equality description changes only when $n=t$, where every singleton then attains the bound.

## Proof and scope

The proof adapts [Fang and Huang’s Fourier construction](https://arxiv.org/abs/2611.27793v1). Signed reflections on individual edge bits extend the spectral bound to product laws. On a finite host, counting pairs of overlapping cliques controls the correction to the Fourier certificate. Random vertex labels then transfer it to every host size. Lemma 5 bounds the coefficients of the probability that every edge contains a repeated label, uniformly in the number of vertices and edges. The associated counting polynomial is the chromatic polynomial of a pure $C$-hypergraph in [Voloshin’s terminology](https://doi.org/10.1090/fim/017).

For graphs ($k=2$), the paper uses Fang and Huang’s Theorem 2.1 to obtain the two-family conclusions for sufficiently large $t$. This gives the size and uniqueness parts of [Berger and Zhao’s Conjecture 1.6](https://arxiv.org/pdf/2103.12671v2#page=2) in that range. No explicit threshold is given for graphs. The paper does not address $k=t-1$, which is treated in [note r075](https://github.com/aadrianvv/kiwi-math-slopdrop/blob/a0afc4cb6/results/posets-and-topology/r075-clique-intersecting-hypergraphs/PROOF.md) for large $t$, or establish stability.

The hypergraph proof requires no computation. The [reproduction guide](CHECKS.md) describes the finite tests and the PDF build.

## Licence

The paper ([PDF](hypercliques.pdf) and [LaTeX source](hypercliques.tex)) and this overview are licensed under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/). The verification programs, expected outputs and check guide are excluded from this grant.
