# Why the finite system loses sign cubically

Take a square torus of even side at least four, $n$ sites, with nearest-neighbor hopping matrix $k$ of entry $-1$ per bond and zero diagonal. All arguments also apply to the four-site ring with each bond counted once. Fix $\beta,U>0$, $h=\beta(\mu-U/2)$, $g=\beta U$. We use the grand canonical ensemble. Write $K$ for the second quantization of $k$ on both spins, $S_i=n_{i\uparrow}-n_{i\downarrow}$ and $N$ for total particle count.

## Which sign

For independent real Brownian fields $f_i$ of variance rate $U$ started at zero on $[0,\beta]$, put $D(t)=\mathrm{diag}(\exp f_i(t))$, $Y'=-D^{-1}kDY$, $Y(0)=I$ and $X=D(\beta)Y(\beta)$. Define
$$
F_s(f)=e^{-(ns+\sum_i f_i(\beta))/2}\det(I+e^s X),\quad
W_h=F_h F_{-h},\quad
Z_h=\mathbb E W_h,\quad
\mathcal L_h=\log(\mathbb E|W_h|/Z_h).
$$

The other spin has one-body evolution $X(-f)=JX^{-T}J$ where $J$ alternates signs on the two sublattices. This follows for smooth paths by differentiating and using $JkJ=-k$, then for continuous paths by uniform approximation in the gauge equation. Since $\det X=\exp\sum_i f_i(\beta)$, $W_h$ is the product of the two grand determinants at fugacity $e^h$, times $e^{-nh}$.

On the finite Fock space the same gauge yields the evolution with Stratonovich differential $-K\,dt+\sum_i S_i\circ df_i$ acting on the left. Indeed removing the diagonal exponential gives exactly the exterior powers of the ordinary gauge equation. The Itô correction is $U\sum_i S_i^2/2$. Finite-dimensional linear stochastic equations with bounded matrix coefficients have finite second moments on bounded time intervals, so taking the expectation gives
$$
Z_h=\operatorname{Tr}\exp[-\beta(K-U\sum_i S_i^2/2)+h(N-n)].
$$
This is the ordinary onsite Hubbard grand partition function times $e^{-nh}$. The same determinant identities hold on an independent Gaussian time mesh using products of kinetic steps and diagonal field increments. The mesh trace then uses the corresponding split transfer matrix. Charge-sector weights are positive in both cases, for the mesh by similarity of the step to a positive definite symmetric transfer. Charge symmetry also follows from evenness in $h$.

## Mean coordinate

Let $x=n^{-1}\sum f_i(\beta)$ and $b_i(t)=f_i(t)-tx/\beta$. The covariance of $x$ with each $b_i(t)$ is zero, giving independence by Gaussianity. Write $\phi$ for the centered Gaussian density of variance $\sigma^2=g/n$. Scaling $X$ by $e^x$ gives $F_s(f)=F_{s+x}(b)$. Set
$$
A(x)=\sqrt{\phi(x)}F_x(b),\quad M=\int A^2,\quad dq(b)=M\,dP_b/Z_0,\quad B_h=\mathbb E(-W_h)_+.
$$
Here $P_b$ is the residual Gaussian law. Completing the square shows
$$
B_h=e^{h^2/(2\sigma^2)}\mathbb E_b\int[-A(x+h)A(x-h)]_+dx,
\qquad \mathcal L_h=\log(1+2B_h/Z_h).
$$
Each $F_x(b)$ is $e^{-nx/2}$ times a polynomial in $e^x$ with constant term one. At sufficiently small $h>0$, for fixed $b$, only intervals of radius $h$ around odd-multiplicity real roots contribute. A simple root $r$ gives $|A'(r)|^2\int_{-h}^h(h^2-y^2)dy+o(h^3)$. Higher multiplicity $m$ contributes at most $O(h^{2m+1})$.

For a uniform majorant split the line into cells of length $h$. If the integrand is positive somewhere in a cell, its enlargement by $h$ at both ends contains a root. On the contributing set the product is bounded by $4h^2\sup |A'|^2$ on this enlargement, by using a root between the arguments. Bound this supremum by the squared derivative at one chosen root plus twice the integral of $|A'A''|$ on the enlargement. Overlap and repetitions of each chosen root are at most four. Also
$$
\sum_r |A'(r)|^2\le 2\int |A'A''|
$$
by integrating from a preceding zero of the derivative supplied by Rolle, or from minus infinity for the first root. This bounds the integral of the negative part by an absolute constant times $h^3\|A'\|_2\|A''\|_2$ without requiring uniform root separation.

The autocorrelation identity
$$
\mathbb E_b\int A(x+t)A(x-t)dx=e^{-t^2/(2\sigma^2)}Z_t
$$
and Cauchy–Schwarz give $1\le Z_t/Z_0\le e^{t^2/(2\sigma^2)}$. The lower bound uses symmetry and positivity of charge weights. The same upper bound holds for the absolute trace normalized by $Z_0$. Using $t=\pm\sigma$ bounds every fixed charge moment of order $2j$ at compensation by $e^{1/2}(2j)!/\sigma^{2j}$. Differentiating the identity $2j$ times at zero gives $(-4)^j\mathbb E_b\|A^{(j)}\|_2^2$ on the left by integration by parts. This is legitimate because the Gram matrix for $M$ on the finite basis of Gaussian-weighted exponentials is positive definite and $\mathbb E_b M=Z_0$. Thus the averaged squared derivative norms are $O_j(Z_0\sigma^{-2j})$.

Dominated convergence now gives
$$
\mathcal L_h=C_n|h|^3+o(|h|^3),\quad
C_n=\mathbb E_q Y,\qquad
Y=\frac{8}{3M}\sum_r |A'(r)|^2.
$$
Fourier interpolation yields $\|A'\|_2\|A''\|_2\le\|A\|_2\|A'''\|_2$. Therefore $\mathbb E_q Y^2\le(256/9)\mathbb E_b\|A'''\|_2^2/Z_0=O(\sigma^{-6})$. The majorant gives $\mathcal L_h\le c|h/\sigma|^3$ for $|h|\le\sigma$, with an absolute constant $c$. The bound $\mathcal L_h\le h^2/(2\sigma^2)$ holds for all $h$ and extends the cubic bound outside that range. Dividing by $n$ leaves a factor $\sqrt n$ in the cubic estimate. This is the order-of-limits obstruction.

## Strict positivity in the continuous model

Choose a plaquette labeled in cyclic order and use the following sequence of occupied site sets for a single species, leaving every other site empty.
$$
13\longrightarrow23\longrightarrow24\longrightarrow34\longrightarrow13.
$$
A diagonal field pulse of integrated strength $+a$ on occupied sites and $-a$ elsewhere acts on Fock space as an occupation projector in the limit $a\to\infty$, after multiplication by $e^{-2a}$. Between consecutive pulses evolve freely for a short time $t$ with $4t<\beta$. Close the trace by free evolution for the remaining time. Each of the four short propagator matrix elements has leading term $t$ times the corresponding fermionic hopping sign. Their product is $-t^4+O(t^5)$ because the two labels are exchanged. The remaining diagonal matrix element is strictly positive by positive definiteness. Hence a finite choice of pulses gives a negative one-species trace. Replacing the pulses by sufficiently short finite ramps preserves that sign by convergence of the finite matrix exponentials.

One can arrange a simple log-fugacity root without moving far from this negative example. A constant diagonal drift with sufficiently separated entries makes the one-body generator real symmetric with simple spectrum by disjoint Gershgorin intervals. Its exponential also has simple spectrum. Interpolate linearly in the fields from the negative example to this drift. The discriminant of the endpoint characteristic polynomial is real analytic in the interpolation parameter by the finite ordered series, and is nonzero at the second endpoint. Thus arbitrarily close to the first endpoint there is a negative-trace example with simple spectrum. Since $\det(I+zX)$ starts at one at $z=0$ and is negative at $z=1$, it has a positive simple root. Subtracting the mean ramp translates that log root. It persists on a relatively open set of residual paths by continuity. Brownian motion gives positive probability to every uniform neighborhood of a piecewise linear path starting at zero. The continuous projection onto residual paths therefore gives this set positive probability. Hence $C_n>0$. This construction uses finite volume throughout.
