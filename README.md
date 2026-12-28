# Essential spectral gaps for convex cocompact hyperbolic surfaces with $2/5 < \delta < 4/7$

Peiwei Wu and Qian Peng  
December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

The [initial deposit](https://doi.org/10.5281/zenodo.25699387) contains the spectral bound under the title *Restricted reciprocal moments and spectral gaps for hyperbolic surfaces*. The two-set estimate and the frequency averages below extend that deposit.

## The resonance bound

For a fixed convex cocompact hyperbolic surface $X$, let $\delta$ denote the
Hausdorff dimension of the limit set. Let $a_X$ be the limiting supremum
of the real parts of resonances at heights $|\operatorname{Im}s|\ge T$ as
$T$ tends to infinity. Theorem 1.1 gives

$$
a_X\le \frac{7\delta+2}{12},\qquad
\delta-a_X\ge \frac{5\delta-2}{12}
\qquad\text{for }\frac25<\delta<\frac47.
$$

At $\delta=1/2$, every essential gap strictly below $1/24$ holds.
The result permits a sequence of poles approaching $11/24$ from the
right. It does not establish the Jakobson–Naud prediction $a_X=\delta/2$.

## Two estimates for the boundary operator

Theorem 1.2 allows two different closed sets with uniform upper
covering bounds down to the respective widths. For $h\le w_1,w_2\le\sqrt h$
and $2/5<d<4/7$, the operator restricted to their respective
neighborhoods satisfies

$$
\Vert \mathbf{1}_{E(w_1)}\mathcal B_\chi(h)\mathbf{1}_{F(w_2)}\Vert_{2\to2}
\lesssim_\varepsilon h^{(4-7d)/12-\varepsilon}
\left(\frac{w_1w_2}{h^2}\right)^{(1-d)/3}.
$$

The proof estimates reciprocal sums on the rows and columns of a
single graph. Section 2 uses [Wang and Wu](https://doi.org/10.1007/s00208-026-03520-7).
Appendix A gives an alternative using [Ren and Wang](https://arxiv.org/abs/2308.08819v3).
For a limit set, Patterson–Sullivan regularity and
[Dyatlov and Zahl, Theorem 3](https://arxiv.org/html/1504.06589)
give the resonance bound. The comparison at half dimension is with
[Cohen and Dyatlov](https://arxiv.org/abs/2609.30261v2).

Proposition 6.1 deals separately with a fixed $d$-regular set,
$0<d<1$, and a cutoff nonzero at some pair of its points. At
$h=1/t$ and widths $w_1=w_2=h$, the fourth Schatten moment has mean
comparable to $T^{3d-2}\log T$ over $[T,2T]$. The resulting norm
bound outside exceptional unit intervals does not suffice for the
spectral transfer theorem.

Appendix B extends Theorem 1.2 to smooth real phases with nonvanishing
mixed derivative and nonvanishing mixed derivative of its logarithmic
absolute value. This extension uses the preprint of
[O’Regan, Wu and Yi, Theorem 4.6](https://arxiv.org/abs/2607.08461).
The proof of the spectral bound is independent of Appendix B.

Appendix C treats phases $xy+f(x)g(y)$ with nonzero mixed derivative
when the second derivatives of the factors have at most finitely many
zeros of order at most $m$, $m\ge1$. At half dimension and widths $h$,
the exponent is $1/(4(2m+5))$ up to arbitrary positive loss. This
argument uses the line estimate from Section 2. For the phase
$xy+x^2y^{m+2}$, Proposition C.2 gives an obstruction to any exponent
above $1/(4(m+2))$ valid for all regularity constants. The dependence
on the order is thus determined up to a constant factor.

## Build and verify

The TeX file includes the bibliography. From this directory run the
following commands. Tectonic may fetch TeX resources on its first run.

~~~sh
build_dir=$(mktemp -d)
tectonic --keep-logs --outdir "$build_dir" main.tex
python3 -I -B -W error verify.py
~~~

The same source also compiles with pdfLaTeX and the Latin Modern fonts.
Use a separate output directory for this build.

~~~sh
pdf_dir=$(mktemp -d)
for pass in 1 2 3
do
  pdflatex -halt-on-error -no-shell-escape -output-directory="$pdf_dir" main.tex || exit 1
done
~~~

The verifier uses the Python standard library (3.8 or newer) and no
external data. It exits with status 0 and prints `PASS` on success.
The checksums refer to the supplied files. A new PDF build may have
different metadata.

## What the verifier checks

- Exact arithmetic tests the powers in the incidence, width and moment
  estimates, the line coordinates and the two changes of scale. It also
  tests cumulative rounding on 3,125 lists of weights, interval selection
  on 255 nonempty slope sets, rank selection up to degree 32 and the
  block inequalities on binary profiles of depth ten.
- Direct sums over pairs of reciprocal frequencies test the binning
  estimate. All 512 graphs on two sets of three vertices with fixed
  nonuniform weights are tested against the nine threshold pairs in
  $\{0,1/2,1\}^2$. The tests include empty graphs and zero thresholds.
- For Appendix C the program tests interpolation and scaling at 876
  pairs of dimensions and orders, and the line identity for the polynomial
  example in both coordinate orders at 800 triples.
- The final tables concern a separate calculation with integer matrices.
  They provide finite tests of trace identities and length multiplicities.

The program checks finite identities and examples. The geometric
incidence estimates, the analytic bounds on oscillatory integrals,
the frequency averages, the change of coordinates in Appendix B, the Cantor set
example and the conclusion about poles all rely on
the proofs in the paper.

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

## Formalization

The companion Lean 4 archive (`jakobson-naud-lean4-v110.tar.gz`) verifies finite incidence, reciprocal-coordinate, energy, and graph calculations together with the conversion of exponents. Its spectral conclusion assumes the analytic pole-finiteness estimate; the surface theorem, Schatten moment estimate, and nonlinear phase extension remain analytic. See `SCOPE.md` inside the archive for the exact hypotheses.

## Citation

The citation file identifies the verification software and gives the
preprint as the preferred citation. The Zenodo metadata describe the
preprint. Both records use the author order and date above.
