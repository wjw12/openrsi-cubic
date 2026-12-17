# Does cubic Hubbard sign loss survive the thermodynamic limit?

For the [continuous Gaussian spin-field representation](finite.md), let $\mathcal L_h$ be minus the logarithm of the mean sign of both grand determinants and $h=\beta(\mu-U/2)$. On even periodic squares of side $L$ at every fixed inverse temperature $\beta>0$ and repulsion $U>0$, the question is whether
$$
0<\lim_{h\to0,\ h\ne0}|h|^{-3}\lim_{L\to\infty,\ L\ {\rm even}} L^{-2}\mathcal L_h<\infty.
$$
This includes existence of the inner limit near compensation. At each finite size the cubic coefficient is strictly positive. The proof and an estimator are given [here](finite.md). The [spatial bound and remainder](volume.md) control the coefficient per site for $0<\beta<0.3$ and the actual loss in a simultaneous limit. They leave the fixed-offset thermodynamic limit open.

## Independent plaquette experiment

Take a four-site ring with four undirected bonds, hopping −1, β=2 and U=3. Each of $m$ Gaussian increments per site has variance $v=\beta U/m$. One time step has kinetic matrix $T=\exp(-\beta k/m)$ and diagonal field multiplier. For independent steps the product in either time order has the same law. Let $P$ be the normalized Gaussian increment law. The finite mesh is held fixed when defining its coefficient $C_4$ for **total** log loss.

Averaging the mean-mode estimator by direct rejection gave too few root observations in [the first test](sample.txt). The follow-up integrates the discarded mean in the sampling density too. It keeps every proposal and downweights unlikely histories analytically. This leaves more histories with roots to estimate the coefficient. The measured quantities are the coefficient and the negative integral $B_h/Z_0$ at $h=0.6$. SE denotes the sample standard deviation divided by the square root of the number of independent draws. These are descriptive errors, with no coverage guarantee.

| Steps | Nonzero contributions out of 4,194,304 | $10^6 C_4$ ± SE | $10^6\mathcal L_{.01}/.01^3$ | $10^6 B_{.6}/Z_0$ ± SE | Direct two-spin control ± SE, same units |
|---:|---:|---:|---:|---:|---:|
| 4 | 2,022 | 12.374 ± 0.336 | 12.374 | 1.331 ± 0.036 | 1.178 ± 0.281 |
| 8 | 1,308 | 4.959 ± 0.175 | 4.959 | 0.527 ± 0.019 | 0.551 ± 0.086 |
| 16 | 968 | 2.836 ± 0.124 | 2.835 | 0.300 ± 0.013 | 0.352 ± 0.072 |

The two coefficient columns use the same draws. The negative control uses separate draws and directly evaluates the original opposite-spin determinants without integrating their endpoint mean. The signed traces also have a deterministic Fock-space control. No continuum coefficient can be inferred here. Doubling the number of steps changes the estimate by much more than sampling error.

## How to sample without a Markov chain

Let $K_{ab}=\det T_{a,b}$ for occupation subsets of equal size, and zero otherwise. At fixed history the sum of closed hopping paths is
$$
D(f)=\mathrm{tr}\prod_{j=1}^m[\mathrm{diag}_a(e^{a\cdot f_j})K]
=\det(I+X(f)).
$$
Here $f_j$ denotes an increment and $a$ its zero-one occupation vector. Define $D_+(f)$ by replacing each entry of $K$ by its modulus. This gives a computable nonnegative proposal density $e^{-\sum_{ij}f_{ji}}D_+^2/Z_+$ relative to $P$. To sample it, integrate two closed paths against those independent Gaussians. The transfer is
$$
T_+=\mathrm{diag}_{a,b}\exp\{v\|a+b-1\|^2/2\}\,(|K|\otimes|K|),\qquad Z_+=\mathrm{tr}(T_+^m).
$$
Draw the starting pair $i$ with probability $(T_+^m)_{ii}/Z_+$. From pair $j$ with $l$ remaining steps to return to $i$, draw the next pair $k$ with probabilities proportional to $(T_+)_{jk}(T_+^{l-1})_{ki}$. Conditional on the paths, independently draw each increment with mean $v(a+b-1)$ and covariance $vI$. The proposal is exact in real arithmetic. With signs retained in both factors of $K$, the corresponding trace, multiplied in each pair sector by $e^{h(|a|-|b|)}$, gives the physical signed $Z_h$ on that mesh.

The acceptance probability at history $f$ is $D(f)^2/D_+(f)^2\le1$. Accepted histories have the compensated law. For the direct finite-offset check use the proposal importance weight
$$
e^{-nh+\sum_{ij}f_{ji}}\det(I+e^h X(f))\det(I+e^h X(-f))/D_+(f)^2 .
$$
Its expectation is $Z_h/Z_+$, and its negative part averages to $B_h/Z_+$. Divide by the independently known trace ratio $Z_0/Z_+$.

For the improved estimator discard the endpoint mean $x$ from **every** proposal. Let $M_+$ be the conditional squared mass [as defined for $M$](finite.md#mean-coordinate) using unsigned hopping minors. The sampled residual now has density $M_+/Z_+$ relative to the residual Gaussian. Thus use the weight
$$
w=\frac{M}{M_+}\frac{Z_+}{Z_0},\qquad 0\le w\le Z_+/Z_0 .
$$
The average of $wY$ estimates $C_4$ without rejection or normalization by a noisy sample sum. Use the same weight with the signed and negative integrals of $\phi(x)F_{x+h}(b)F_{x-h}(b)$ divided by $M$. Taking the logarithm of one plus twice the observed negative-to-signed ratio is a consistent plug-in estimate with finite-sample bias.

The code obtains the coefficients from separate charge traces. The Gram entry at charges $i,j$ equals $\exp(\sigma^2(i+j-n)^2/2)$. A signed displacement adds the factor $\exp(h(i-j))$. For the negative part, sort each real log root shifted by $\pm h$. Consecutive pairs mark precisely the negative intervals, counting multiplicities. Use 24-point Gauss–Legendre integration there. In floating point a nearly colliding pair or a poorly conditioned polynomial can be missed. The independent path tests probe this issue without certifying every sampled history.

## Validation and replay

Read the [frozen checks](gate.md) and [log](log.md). Python 3.12, NumPy and SciPy suffice. Use five physical cores for the three sampling programs and one for the path test. Set BLAS and OpenMP to one thread per process. No data download is needed.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python sample.py
python paths.py
python improve.py
python refine.py
~~~

1. [Rejection run](sample.txt) failed the root-count and precision criterion at all three mesh sizes. Signed checks passed. The eight-slice independent negative sample had only 19 events, one short of its count threshold.
2. [Selected-path tests](paths.txt) passed after fixing a [failed polynomial-order check](paths-first.txt). At β=1 and U=3 use four staggered plaquette pulses with small noise. Direct opposite-spin quadrature, real sign bracketing and row-by-row determinant differentiation agreed with root integration on 40 plaquette and 12 periodic 4×4 histories. The maximum normalized integral difference was below $1.3\times10^{-12}$. The relative error of the squared-slope sum was below $7.2\times10^{-12}$. This deliberately selects root-bearing histories. The 4×4 ensemble was not sampled.
3. [Four-step weighted test](improve.txt) passed the independent direct comparison and the coefficient checks. Its direct comparator comes from the four-step stream of check 1.
4. [Mesh refinement](refine.txt) passed the corresponding checks with fresh independent controls. The proposal construction scales exponentially in spatial volume.

## Scope and precedents

[Iglovikov, Khatami and Scalettar, Fig. 6](https://arxiv.org/abs/1501.02832) report an approximately exponential dependence of the mean sign on absolute density offset over a sampled range on a 10×10 square. Their discrete-field sampling and accessible density range do not specify an infinitesimal chemical-potential exponent for continuous Gaussian fields. [Iazzi, Soluyanov and Troyer, p. 3](https://arxiv.org/abs/1410.8535) discuss the sign changes from real negative eigenvalues. The finite proof here uses the Gaussian endpoint mean to weight roots by squared slopes. Fixed-spin canonical determinants, Ising fields, and differently grouped paths define different tests. We found no direct precedent deciding the displayed limits in our scoped search. This is a newly posed question, without a claim that the finite proof has established it.

The finite-volume theorem and mean-mode proposal are from earlier work in this project. This packet reconstructs that argument and adds a sampler and numerical checks. The [reviewed numerical excerpts](trace/excerpts.txt) and [analytical extension](trace/extension.txt) cover the present work only.

[Problem statement and sources](problem.md) · [Work log](log.md) · [Selected Codex tool records](trace/excerpts.txt)
