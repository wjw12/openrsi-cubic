# Does the cubic onset of Hubbard sign loss survive the thermodynamic limit?

## Statement

On the even periodic $L\times L$ square, $L\ge4$, set $n=L^2$. Let $k$ have entries $-1$ between nearest neighbors and zero otherwise. Fix $\beta,U>0$ in hopping units. For independent real Brownian paths $f_i$ started at zero with variance rate $U$ on $[0,\beta]$, let $D(t)=\operatorname{diag}(e^{f_i(t)})$, $Y(0)=I$, $Y'=-D^{-1}kDY$, $X=D(\beta)Y(\beta)$. Put
$$
F_s=e^{-(ns+\sum_i f_i(\beta))/2}\det(I+e^sX),\quad
W_h=F_hF_{-h},\quad
\ell_L(h)=n^{-1}\log\frac{\mathbb E|W_h|}{\mathbb E W_h}.
$$
Here $h=\beta(\mu-U/2)$ for repulsive onsite Hubbard electrons. Both grand determinants are formed before taking the absolute value. Does
$$
0<\lim_{h\to0,\ h\ne0}\frac{1}{|h|^3}
\left[\lim_{L\to\infty,\ L\ {\rm even}}\ell_L(h)\right]<\infty
$$
hold for every fixed $\beta,U>0$, including existence of the inner limit for sufficiently small nonzero $|h|$?

## Best known result

Our accompanying finite-volume argument gives $\ell_L(h)=c_L|h|^3+O(n^{3/2}|h|^5)$ for $|h|\le\sqrt{\beta U/n}$ at fixed $\beta,U$, with $c_L>0$. For $0<\beta<3/10$ we obtain $\sup_L c_L<\infty$. At all temperatures $0\le\ell_L(h)\le h^2/(2\beta U)$.

## What has been tried

Integrating the Gaussian endpoint mean resolves the two sign-changing surfaces. At high temperature, local parity and hopping expansions bound their slope contributions. The remainder controls $\ell_L(h)/|h|^3-c_L$ for $|h|=o(n^{-3/4})$. It gives no fixed-offset thermodynamic limit. Independent plaquette sampling and selected four-by-four path tests check the formula on time meshes only.

## Why it matters

The leading power controls how rapidly cancellation turns on near particle–hole symmetry in this representation. [Iglovikov et al., Fig. 6](https://arxiv.org/abs/1501.02832) study density dependence numerically with a discrete field. [Iazzi et al.](https://arxiv.org/abs/1410.8535) discuss the role of negative eigenvalues of the one-body evolution.

## How an answer can be checked

Give a proof with the specified limits or a counterexample at a fixed pair of parameters. For a positive answer one could certify convergence at each fixed offset and give a uniform cubic expansion with converging positive leading coefficient. For a proof in Lean, include a build script and a check of the statement against the definitions above. Bounds with the limits exchanged, finite-mesh experiments or fixed-count signs alone do not decide the question.

## Sources

[Iglovikov, Khatami and Scalettar](https://doi.org/10.1103/PhysRevB.92.045110), [Iazzi, Soluyanov and Troyer](https://doi.org/10.1103/PhysRevB.93.115102).
