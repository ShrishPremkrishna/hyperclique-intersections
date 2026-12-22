# Reproducing the paper and finite checks

From this directory, run the complete verification in a fresh temporary directory with

~~~sh
sh verify.sh
~~~

The script compares both deterministic programs with their expected outputs, rebuilds the paper and checks the final typesetting log. It leaves the supplied files untouched. It reports a byte-for-byte PDF match separately from a match of extracted text alone. Neither check requires network access, local imports or external data. Keep assertions enabled.

The reference environment uses Python 3.12.3, GCC 13.3 and pdfTeX 1.40.25. For the programs, use Python 3.10 or later and a C++17 compiler with GCC bit-count builtins. The paper requires pdfLaTeX with Latin Modern, geometry, AMS-LaTeX, amssymb, amsthm, microtype, fancyhdr, xcolor and hyperref. Poppler supplies pdftotext for the fallback comparison.

## Running the programs separately

~~~bash
set -eu
out=$(mktemp -d)
python3 -I check.py > "$out/check.txt"
diff -u check.expected "$out/check.txt"
g++ -std=c++17 -O2 -Wall -Wextra -fsanitize=undefined \
    -fno-sanitize-recover audit.cpp -o "$out/audit"
"$out/audit" > "$out/audit.txt"
diff -u audit.expected "$out/audit.txt"
~~~

Both comparisons should be silent. The optional undefined-behavior sanitizer can be omitted on compilers without it.

## Python checks

* Compute the empty-quotient polynomial by partition enumeration and by the forest expansion, comparing coefficients, path counts and absolute tails. Exhaust nonempty 3-graphs and 4-graphs on five vertices and test six further 3-graphs on six vertices.
* Test the union projection on 61 basis vectors for the small-input cancellation subspace at $(N,t,k)=(5,4,3)$. Verify invariance of the constraints, idempotence up to transform normalization, the pair majorant and Fourier support after complementing. Test the simple quotient pullback on all 51 partitions of five vertices into at most four classes.
* Check 16 signed-reflection eigenvectors by rational matrix arithmetic. For a separate test, fix two of the ten triples on five vertices, leaving two possible tetrahedra. On this support each of three product laws gives 3,424 nonempty maximal separated pairs. Compare every equality pair with the full opposite cylinders on fair copies. With two, one or zero fair copies there are respectively 32, 16 or zero ordered equality cases. Strictly positive point masses on the support ensure an equality pair must be maximal. Also test the deterministic support and the single-copy convention at $n=t=4$.
* Verify rational interpolation moments and total weight at eight sizes through $M=51$. Test integer estimates for every $3\le k\le t-2$ at $t=2048,2049,4096$. Section 3 of the paper proves the uniform estimate for every $t\ge2048$.

## C++ checks

The second implementation compares the local collision identity with every equality type through $k=9$, including negative factors. It computes the projection error kernel on the full $20$-bit cube with $(N,t,k)=(6,5,3)$ by Walsh transformation and independently by inclusion–exclusion. Its largest absolute entry is $210/2^{20}$ against the pair bound $240/2^{20}$. These finite hosts test identities only.

For each $k$ and $n$ in the output, enumerate vertex partitions. For a partition into $b$ blocks, add the coefficients of $(m)_b/m^n$ to the table entry indexed by the set of edges repeating a block. A superset sum then gives the polynomial for every input edge set at once. Independently contract the blocks of a single selected edge, using multiplicity $\prod_C(|C|-1)!$ for a partition with classes $C$. Compare all coefficients for every nonempty system with $k=3,4$ and $k\le n\le6$, or $k=5$ and $5\le n\le7$. The output lists the maximum absolute coefficient at each rank. Test the absolute tail at every nontrivial cutoff $L$ at $m=4k^2$. After multiplication by $m^L$ the majorant is nonincreasing in $m$.

## Paper

The source includes its bibliography. To rebuild the paper alone and compare extracted text with the included PDF, run the following from this directory.

~~~bash
set -eu
out=$(mktemp -d)
export SOURCE_DATE_EPOCH=1797854400 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$out" hypercliques.tex > "$out/tex.txt"
done
pdftotext -layout hypercliques.pdf "$out/included.txt"
pdftotext -layout "$out/hypercliques.pdf" "$out/rebuilt.txt"
diff -u "$out/included.txt" "$out/rebuilt.txt"
~~~

Different TeX or Poppler versions can change line breaks and text extraction. The paper gives the sources and version numbers for the mathematical references. The [Fang–Huang v1 PDF](https://arxiv.org/pdf/2611.27793v1) used for Theorems 1.2 and 2.1, Lemma 4.1 and Question 7.2 had SHA-256
`10030b725bf43214c70843895f60d3686cce1152bf03815bac989fdf7dab3a60`.

## Scope

The proof is analytic. The programs exercise finite identities and examples and do not construct the certificate at the theorem’s threshold. The verification programs, expected outputs and this guide are outside the CC BY 4.0 grant covering the paper and overview.
