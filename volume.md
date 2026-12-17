# A size-independent upper bound on the cubic coefficient per site at high temperature

Use the continuous field, conventions and total log loss of [the finite argument](finite.md). Fix $g=\beta U>0$. On the even square tori the following estimates hold.

1. If $0<\beta<3/10$ and $\rho=(10\beta/3)^2$, then $0<C_n\le K(g,\rho)n$. The condition is sufficient and quite restrictive. No restriction on $U>0$ is needed.
2. For $|h|\le\sigma=\sqrt{g/n}$, at **all** temperatures,
$$
\left|\mathcal L_h-C_n|h|^3\right|\le c |h/\sigma|^5
$$
with an absolute constant. Thus in the indicated high-temperature range the total loss is at most a constant times $n|h|^3$ for $|h|=O(n^{-3/4})$. For $0<|h|=o(n^{-3/4})$ the difference $\mathcal L_h/(n|h|^3)-C_n/n$ tends to zero, even without a temperature restriction, at fixed $g$.

These results do not give a size-independent positive lower bound, convergence of $C_n/n$, or control at fixed nonzero $h$ as $n$ grows. The last limitation matters for the order of limits in the proposed question.

## 1. Spatial locality at the zeros

Write $F=F_0$. Condition the Brownian fields on their bridges so that the remaining variables are independent endpoints $x_i$ of variance $g$. Let $D_i$ be differentiation in $x_i$, adding a ramp of slope $1/\beta$ at site $i$. Then $\sum_i D_i F=\partial_h F_h|_0$. At fixed bridges the traces are analytic in the endpoints by the convergent ordered series in the diagonal gauge.

Use the notation
$$
\langle H\rangle_* = \mathbb E[\delta(F)H]
$$
for surface integration on the **regular** endpoint zero set with density equal to the product Gaussian density divided by $|\nabla F|$, followed by bridge expectation. The coefficient from the mean-coordinate proof is exactly
$$
C_n=\frac8{3Z_0}\left\langle \left|\sum_i D_i F\right|^3\right\rangle_*.
$$
Indeed slice along the common ramp. On the transverse part each simple root contributes its Gaussian density times its squared directional slope. Tangencies give zero. This is ordinary change of variables in implicit-function charts. Likewise a nonnegative integrand containing $|D_l F|^p$, $p>1$, can be sliced in the single coordinate $x_l$, summing over simple zeros with a factor $|D_l F|^{p-1}$ instead. Only the part with $D_l F\ne0$ is needed, so even an identically zero slice causes no difficulty.

### Two insertions

For one spin let $Q_{ij}(s,t)$ be its trace with a creation at site $i$ at time $s$ and annihilation at $j$ at time $t$, time ordered and including the factor $\exp(-\sum_i x_i/2)$ of $F$. Use the same one-spin evolution between insertions. Signs from ordering odd operators will cancel in squares. Write $R_i(s)$ for the trace with a density $n_i$ inserted. In this section time integrals use normalized measure $ds/\beta$. Thus $D_i F=\int (R_i(s)-F/2)\,ds/\beta$.

At a zero of $F$ and for distinct sites,
$$
|R_i(s)R_j(t)|=|Q_{ij}(s,t)Q_{ji}(t,s)|.
$$
To verify this, off the zero set the normalized free-fermion trace obeys the two-density contraction identity. Its two terms are the product of the density means and the crossed product of the two time-ordered single-particle contractions with a permutation sign. One direct derivation pulls each creation and annihilation through the number-preserving evolution by one-body conjugation. For the resulting equal-cut trace with weight $\Gamma(X)$, commute the first linear fermion operator through the others using the canonical anticommutators, then around the trace. Solving the resulting linear recurrence uses $I+X$ for creations or its inverse-transpose counterpart for annihilations and gives the pair-contraction recursion. Multiplying the two-density identity by $F^2$ leaves $F$ times the unnormalized two-density trace on the left. All unnormalized expressions are continuous across a zero, approached by a common ramp. This proves the equality. Coincident times may be omitted. Consequently, on the regular surface,
$$
|D_i F D_j F|\le G_{ij}^2,
\qquad G_{ij}^2=\iint \frac{|Q_{ij}(s,t)|^2+|Q_{ji}(t,s)|^2}{2}\frac{ds\,dt}{\beta^2}.
$$

### Bounds before conditioning

For any $l$ and $m=0,1,2$ we have
$$
\mathbb E|D_l^m F|^2\le Z_0,\qquad
\mathbb E|D_l^m Q_{ij}(s,t)|^2\le 4 Z_0\rho^{d(i,j)}\quad(i\ne j)
$$
when $\rho<1$. Here $d$ is graph distance. To see this, express each derivative as an integral over $m$ insertion times of the centered density $n_l-1/2$ in the ordered trace. This follows from differentiating the ramp perturbation, including its scalar centering factor. Jensen bounds the square by averaging squared traces with identical insertion times in both copies. These operations also hold for continuous fields by the gauge equation on each time segment.

Squaring uses two copies on commuting tensor factors. Average each segment's **centered** evolution over the independent Brownian increments. The resulting generator is $-H$ for
$$
H=K_1+K_2-\tfrac U2\sum_j(n_{j1}+n_{j2}-1)^2,
\qquad \operatorname{Tr}e^{-\beta H}=Z_0 .
$$
Indeed the scalar centering can be distributed among the segments. The Itô correction then gives the displayed square. Every inserted tensor operator has norm at most one. Schatten Hölder with exponents $\beta/\Delta t$ for the intervening exponentials and infinity for insertions bounds the ordinary trace by $Z_0$ in modulus. This gives the $F$ estimate.

For $Q_{ij}^2$, work in one copy first. The ordered insertions have odd total parity at $i$ and $j$, meaning that conjugating the product of the insertion operators by the site parity $(-1)^{n_v}$ gives a minus sign precisely at these two sites in that copy. The extra centered density insertions are even. Call the two odd sites $v,j$ with $v=i$ initially.

In that copy only, scale all current hoppings incident on $v$ by a common parameter $u$ from zero to one. At zero the trace vanishes because that site's parity commutes with the Hamiltonian. Throughout the interpolation the Hamiltonian is the convex combination with weights $(1+u)/2,(1-u)/2$ of the current Hamiltonian and its conjugate by site parity. Hence the partition function cannot increase above its pre-interpolation value, by convexity and unitary invariance of $\operatorname{Tr}\exp$.

Write the original trace as the integral of the derivative. Duhamel differentiation inserts one of at most four incident one-copy hopping operators, with **unnormalized** time integral of total length $\beta$ across all intervening segments. Each operator has norm at most one because a single-spin edge hop plus its adjoint has eigenvalues $0,\pm1$, and the current hopping modulus is at most one. The insertion toggles parity at $v$ and at the chosen neighbor $w$. Thus at each fixed set of times and parameters the same argument applies with odd sites $w,j$ in the interpolated Hamiltonian, unless $w=j$.

The walk cannot reach $j$ before $d(i,j)$ steps. Iterate exactly that many times, keeping earlier insertions fixed when varying the next Hamiltonian. Now repeat in the other copy, whose original odd sites remain unchanged because all added hops acted on the first copy. After these $2d(i,j)$ insertions, bound the trace by Schatten Hölder and the monotone partition-function bound, regardless of final parities. Taking all edge strengths to be one in the estimate would cost $(4\beta)^{2d(i,j)} Z_0$. There is no series tail.

A sharper estimate keeps just the attenuations due to immediate reversals. In one copy write $d=d(i,j)$ and let its walk be $v_0=i,\ldots,v_d$. At step $a$ the interpolation variable $u_a$ scales all current edges incident on $v_{a-1}$. The derivative inserts the pre-interpolation hopping on the chosen edge. **Later** derivatives retain $u_a$ whenever they choose any edge incident on $v_{a-1}$. If $v_{a+1}=v_{a-1}$, step $a+1$ uses this multiplier, and so does step $a+2$ if present, regardless of its direction. Integrating $u_a^2$ gives a factor $1/3$ for each such immediate reversal, except that a reversal on the last step costs $1/2$. These products use distinct variables even for overlapping reversals. All uncounted attenuation factors are at most one. The walks have at most four first-step choices and subsequently at most three nonreversing choices plus the reversing one. The total per-copy bound including time integration is thus at most
$$
\tfrac32\cdot 4\beta^d (3+1/3)^{d-1} < 2 (10\beta/3)^d.
$$
Squaring this cost for the two copies proves the derivative estimate.

### Keeping the decay on the zero set

Fix $i\ne j$ and any site $l$. Then
$$
\left\langle |D_l F|^{5/2}G_{ij}^{1/2}\right\rangle_*
 \le K(g) Z_0\rho^{d(i,j)/4}.
$$
Slice in $x=x_l$ holding the bridges and other endpoints fixed. Write $a=\sqrt{\phi_g(x)}F$ for the variance-$g$ Gaussian density $\phi_g$, and let $b$ be the Hilbert-space vector of the two crossed traces times $\sqrt{\phi_g(x)/2}$ in normalized two-time $L^2$. Its norm is $\sqrt{\phi_g(x)}G_{ij}$. The sliced expression is the sum over simple roots $r$ of
$$
|a'(r)|^{3/2}\|b(r)\|^{1/2}.
$$
On each unit interval $I$ the sum of $|a'(r)|$ is bounded by $\sup_I |a'|+\int_I |a''|$ by Rolle between consecutive roots. Sobolev embedding in one dimension, also for Hilbert-valued functions, bounds the required sum by $c\|a\|_{H^2(I)}^{3/2}\|b\|_{H^1(I)}^{1/2}$. Use half-open intervals for counting and apply Hölder both in summation and in the remaining expectation.

The averaged squared Sobolev norms are controlled by the preceding derivative estimates. In fact multiplication by $\sqrt{\phi_g}$ maps Gaussian $H^m$ boundedly to ordinary $H^m$ for $m=1,2$. For a scalar or Hilbert-valued $u$, Gaussian integration by parts gives
$$
\int x^2\|u\|^2 d\gamma_g
\le 2g\int \|u\|^2 d\gamma_g +4g^2\int\|u'\|^2 d\gamma_g.
$$
Apply this also to $u'$ and $xu$ and differentiate the Gaussian square root. One may start with smooth cutoffs and pass to the limit in the norm. This proves the sliced bound. In exactly the same way $\langle |D_l F|^3\rangle_*\le K(g) Z_0$ using the squared $H^2$ bound alone.

Expand the absolute cube of the derivative sum by the triangle inequality. For each ordered triple choose a farthest pair $i,j$, and denote the remaining index by $k$. Unless all three agree,
$$
|D_i F D_j F D_k F|
\le G_{ij}^{1/2}|D_i F|^{3/4}|D_j F|^{3/4}|D_k F|
\le G_{ij}^{1/2}\sum_{l\in(i,j,k)}|D_l F|^{5/2}.
$$
Triples of diameter $r$ number at most $c n(1+r)^4$ on the square torus by the volume of a graph ball. Exponential decay after slicing makes their sum at most $K(g,\rho)n Z_0$. This proves the first assertion.

## 2. A uniform fifth-order remainder

Return to the one-dimensional mean-coordinate function $A$ with variance $\sigma^2=g/n$ in [the finite proof](finite.md#mean-coordinate). For $m=1,2,3$ set
$$
U_m=\int_{\mathbb R}|A^{(m)} A^{(m+1)}|.
$$
For any finite family of intervals $I_a$ each containing a root and with overlap bounded by a fixed absolute constant,
$$
\sum_a\sup_{I_a}|A^{(m)}|^2\le c_m U_m.
$$
Indeed, first sum over distinct roots in increasing order, grouping root indices modulo $m$. Between consecutive roots of one group there are at least $m+1$ roots counting both endpoints. Thus $A^{(m)}$ vanishes between them by iterated Rolle. For the first point in each group use decay at minus infinity. Integrating the derivative of $|A^{(m)}|^2$ gives a sum bound $2mU_m$. Choose one root in each interval and add the variation of the square within that interval. Bounded overlap controls both repetitions and variation. Here and below count distinct roots, regardless of multiplicity.

Take $h>0$. Call a root isolated if its distance to every other root exceeds $2h$. On $[r-h,r+h]$ around an isolated simple root $r$ the product $A(x+h)A(x-h)$ is nonpositive. With $y=x-r$ its negative is
$$
(h^2-y^2)\left[A'(r)^2+y A'(r)A''(r)+
 O\left(h^2\{M_2^2+|A'(r)|M_3\}\right)\right],
$$
where $M_j=\sup_{[r-2h,r+2h]} |A^{(j)}|$. This follows by expanding each divided difference $A(r+t)/t$ through first order, and bounding the product of its deviations from $A'(r)$ by $c h^2 M_2^2$. For an isolated multiple root the entire absolute product is at most $c h^4 M_2^2$. The odd term integrates to zero. Enlarged intervals have bounded overlap, so the total isolated contribution differs from $\tfrac43 h^3\sum_{\rm isolated}|A'(r)|^2$ by at most
$$
c h^5(U_2+\sqrt{U_1 U_3}).
$$

Each nonisolated root has a consecutive neighbor within $2h$. Its squared slope is at most $4h^2\sup |A''|^2$ on that connecting interval, by Rolle. The connecting intervals have bounded overlap, even counting repetitions. The nonisolated part of the proposed leading term is therefore at most $c h^5 U_2$. To bound the actual integral outside the isolated intervals, partition the line into cells of length $h$. Each contributing cell has a point with a nonisolated root between the two arguments. Its enlargement by $3h$ at both ends contains that root and a second root, and hence a zero of $A'$. Throughout that cell both arguments have function values bounded by $c h^2\sup |A''|$ on the enlargement, by two integrations. Summing over the enlarged cells costs at most $c h^5 U_2$ by bounded overlap. We obtain
$$
\left|\int[-A(x+h)A(x-h)]_+ dx-
\tfrac43 h^3 \sum_r|A'(r)|^2\right|
\le c h^5(U_2+\sqrt{U_1 U_3}).
$$

The autocorrelation derivative bounds in the finite proof give $\mathbb E_b U_m\le c_m Z_0\sigma^{-2m-1}$ by Cauchy–Schwarz. Thus the expected error divided by $Z_0$ is $O((h/\sigma)^5)$. In $2B_h/Z_h$ the remaining factor $e^{h^2/(2\sigma^2)} Z_0/Z_h$ is $1+O((h/\sigma)^2)$ for $h\le\sigma$. The normalized leading term is $O((h/\sigma)^3)$ by the $m=1$ bound, and replacing the ratio by $\log(1+2B_h/Z_h)$ costs at most $O((h/\sigma)^6)$. Evenness completes the second assertion.
