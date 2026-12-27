# The sharp logarithmic term in maximum star arboricity

Peiwei Wu and Qian Peng · December 28, 2026

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Finite checks](verify.py)

## Results

The star arboricity of a graph is the least number of star forests in an edge partition. Let $M(D)$ be its maximum over finite simple graphs of maximum degree at most $D$, and put $A(D)=\lceil D/2\rceil$. Theorem 1 proves

$$
\tfrac12\ln D-\ln\ln D-O(1)
\le M(D)-A(D)
\le \tfrac12\ln D+\tfrac12\ln\ln D+O(1).
$$

The leading coefficient is $1/2$ even for regular bipartite graphs with any prescribed finite girth bound. When each pair of distinct vertices has at most $D/(\ln D)^7$ common neighbors, the upper bound improves to $A(D)+\tfrac12\ln D+O(1)$. The exact value and the second-order term remain undetermined.

Theorem 2 gives explicit parameters for the lower examples. For integers $D\ge 2^{32}$, $g\ge5$ and $n\ge(8D)^{g+1}$, the proof gives existence on $2n$ vertices. It uses random perfect matchings and switches to remove short cycles.

Proposition 5 considers balanced orientations of simple $2r$-regular graphs. When each arc must point from a leaf to its center, the maximum number of classes required is $r+\ln r+O(\ln\ln r)$. This maximum ranges over both graphs and prescribed balanced orientations.

## Reproduction

Run these commands from the directory containing this file. Check the distributed files before rebuilding, since a new PDF may have different timestamps.

```sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
tectonic main.tex
```

The standalone program uses Python 3.8 or later and the standard library. Keep assertions enabled. Tectonic builds `main.pdf` directly from `main.tex` and may download TeX packages on its first run.

The program examines 33,867 labeled graphs through six vertices and tests matching-preserving switches, sampling inequalities, singleton estimates and competing repair requests. On four vertices it checks 24,576 signed Hall configurations and constructs matchings in all 18,928 passing cases. It also checks the directed five-cycle and all 90 balanced orientations of the complete bipartite graph $K_{4,4}$.

The numerical checks cover selected constants. The switching budgets, reserve sum, small-set exponent and geometric comparison in the repair argument are justified in Sections 3, 5 and 8. The asymptotic estimates and existence results are analytic. The script is self-contained.

## Citation and correspondence

Peiwei Wu and Qian Peng. *The sharp logarithmic term in maximum star arboricity*. Preprint, December 28, 2026. See [CITATION.cff](CITATION.cff) for the accompanying software citation.

Correspondence should be addressed to Qian Peng at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

## Lean 4 Companion Archive (`v1.0.1`)

`star-arboricity-lean4-v101.tar.gz` provides a partial Stage-1 Lean 4 formalization archive covering verified structural components of the manuscript (zero `sorry`, standard axioms only); the complete analytic proof remains in `main.tex` / `main.pdf`.
