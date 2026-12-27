# Restricted reciprocal moments and spectral gaps for hyperbolic surfaces

Peiwei Wu and Qian Peng  
Preprint · December 28, 2026 · Release 1.0.0  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

## Result

For a fixed convex cocompact hyperbolic surface $X$, let $\delta$ denote the
Hausdorff dimension of the limit set. Let $a_X$ be the limiting supremum
of the real parts of resonances at heights $|\operatorname{Im}s|\ge T$ as
$T$ tends to infinity. Theorem 1.1 gives

$$
a_X\le \frac{7\delta+2}{12},\qquad
\delta-a_X\ge \frac{5\delta-2}{12}
\qquad\text{for }\frac25<\delta<\frac47.
$$

At $\delta=1/2$, only finitely many poles lie to the right of
$11/24+\varepsilon$ for each $\varepsilon>0$. This gives a supremal
essential spectral gap of at least $1/24$. The endpoint line and the
full Jakobson–Naud gap of $1/4$ remain open.

The proof uses the discretized planar Furstenberg theorem of
[Ren and Wang](https://arxiv.org/abs/2308.08819v2), Patterson–Sullivan
regularity and the spectral transfer theorem of
[Dyatlov and Zahl](https://arxiv.org/abs/1504.06589).
The $1/40$ gap in [Cohen and Dyatlov, version 2](https://arxiv.org/abs/2609.30261v2)
is a comparison at half dimension. No theorem from 2026 enters the proof.

## Build and verify

Run both commands from the directory containing the five release files.
The LaTeX source has an inline bibliography. Tectonic may fetch TeX
resources on its first run. The temporary directory keeps the PDF and
log outside the release.

~~~sh
build_dir=$(mktemp -d)
tectonic --keep-logs --outdir "$build_dir" main.tex
printf '%s\n' "$build_dir/main.pdf"
~~~

The verifier requires Python 3.8 or newer, uses only the standard library
and reads no external data. A successful run exits with status 0 and ends
with the line `PASS`.

~~~sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
~~~

## What the verifier checks

- Exact rational arithmetic checks the exponents, the loss from the
  neighborhood width, the line coordinates and the two changes of scale.
  The checks cover rank selection through degree 32 and the block
  inequalities for binary branching profiles of depth ten.
- Direct sums over pairs of reciprocal frequencies test the binning
  estimate. All 512 graphs on two sets of three vertices with fixed
  nonuniform weights are tested against the nine threshold pairs in
  $\{0,1/2,1\}^2$. The tests include empty graphs and zero thresholds.
- The final tables concern a separate calculation with integer matrices.
  They provide finite tests of trace identities and length multiplicities.

The program checks finite identities and examples. The incidence
induction, the uniform operator bound and the deduction about poles
require the analytic arguments in the paper.

## Reading the trace tables

The alphabet consists of $A,A^{-1},B,B^{-1}$ with

$$
A=\begin{pmatrix}5&3\\3&2\end{pmatrix},\qquad
B=\begin{pmatrix}13&-8\\-8&5\end{pmatrix}.
$$

The enumeration gives 96,174 primitive cyclically reduced words up to
rotation and group inversion through word length 13. For lengths 8, 9
and 10, the script also replaces $B$ by
$B(t)=B\left(\begin{smallmatrix}1&t\\0&1\end{smallmatrix}\right)$.
It compares grouping by reversal, by trace polynomial up to sign, and
by absolute trace at $t=0$ and $t=1/101$. Each tuple reports total
classes, distinct groups, largest multiplicity and sum of squared
multiplicities. A degree at most $n$ polynomial is determined by its
values at $0,1,\ldots,n$ after fixing the sign at zero.

The length table uses the original matrices. The columns give the
left endpoint $L$ of $[L,L+1)$, number of classes, number of distinct
lengths, largest multiplicity, sum of squared multiplicities, scale
$T=2^{\lfloor L/3\rfloor}$ and count of ordered pairs at distance
at most $1/T$, including coincidences. The script compares integer
bounds on the expanding eigenvalues and rational bounds on exponentials.
A moving endpoint and a direct double sum give the same counts in all
16 windows. These finite windows give no asymptotic multiplicity bound.
The cyclic shift check separately illustrates why initial power traces
alone cannot determine a determinant at one.

## Citation

The citation file identifies the verification software and gives the
preprint as the preferred citation. The Zenodo metadata describe the
preprint. Both records use the author order and date above.
