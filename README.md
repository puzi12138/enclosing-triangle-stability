# Stability of reconstruction from enclosing triangles

[简体中文](README.zh-CN.md)

**Proved.** Rotate a fixed isosceles triangle and, at each angle, measure the smallest scale at which a translate of the triangle encloses a given planar convex body. If the angle parameter has bounded partial quotients, a uniform measurement error of $`\varepsilon`$ gives a sharp worst-case Hausdorff error of order $`\varepsilon^{2/3}`$ after translation. The upper bound holds for arbitrarily thin bodies. The matching examples have smooth boundaries and radii of curvature bounded above and below by absolute positive constants.

## The modulus at every error scale

Let $`B`$ be the closed unit disk. Let $`T`$ be an isosceles triangle of area $`A`$ and equal side length $`\ell`$, with unit outer normals at angles $`-\theta,\theta,\pi`$, where $`0<\theta<\pi/2`$. Write $`R_t`$ for rotation through $`t`$. For nonempty compact convex sets $`K,L\subset B`$, define

```math
\lambda_K(t)=\inf\{s\ge0:\ K\subset x+sR_tT\text{ for some }x\in\mathbb R^2\},
\qquad
d_{\rm tr}(K,L)=\inf_{v\in\mathbb R^2}d_H(K,L+v).
```

Let $`\omega_T(\varepsilon)`$ be the supremum of $`d_{\rm tr}(K,L)`$ over all such pairs with $`\|\lambda_K-\lambda_L\|_\infty\le\varepsilon`$. Introduce the normalized data error and rotation number

```math
\eta=\frac{A}{\ell}\varepsilon,\qquad \beta=\pi-\theta,\qquad
\alpha=\frac{\beta}{2\pi}.
```

**Theorem.** Suppose $`\alpha`$ is irrational, and let $`q_j`$ be the denominators of its continued-fraction convergents. For each sufficiently small $`\varepsilon>0`$, choose $`j`$ by $`q_j\le\eta^{-1/3}<q_{j+1}`$. Then

```math
\boxed{\displaystyle
\omega_T(\varepsilon)\asymp_T \min\{q_j^{-2},\,\eta q_{j+1}\}.}
```

The notation $`\asymp_T`$ means bounds above and below by positive multiples depending only on the fixed test triangle. In particular, if $`\theta/\pi`$ has bounded partial quotients, then there are $`c_T,C_T,\varepsilon_T>0`$ such that

```math
c_T\varepsilon^{2/3}\le\omega_T(\varepsilon)\le C_T\varepsilon^{2/3}
\qquad(0<\varepsilon\le\varepsilon_T).
```

## From enclosure to a translation-invariant operator

Set $`u(t)=(\cos t,\sin t)`$ and $`h_K(t)=\max_{y\in K} y\cdot u(t)`$. Write $`u_i,\ell_i,b_i`$ for the three outward unit normals of $`T`$, its edge lengths and its support numbers. Closing the triangle and decomposing its area into triangles with a common interior vertex give

```math
\sum_{i=1}^3\ell_i u_i=0,\qquad \sum_{i=1}^3\ell_i b_i=2A.
```

The first identity also shows that the second is independent of the origin. Fix $`t`$ and put $`v_i=R_tu_i`$. Enclosure by $`x+sR_tT`$ is equivalent to $`h_K(v_i)\le x\cdot v_i+s b_i`$ for each $`i`$, where $`h_K(v)`$ denotes support in direction $`v`$. The edge-length weighted sum gives $`s\ge s_*=\sum_i\ell_i h_K(v_i)/(2A)`$. To see $`s_*\ge0`$, use any $`y\in K`$ in all three support inequalities $`h_K(v_i)\ge y\cdot v_i`$. At $`s=s_*`$ the three numbers $`h_K(v_i)-s_*b_i`$ form a vector orthogonal to $`(\ell_1,\ell_2,\ell_3)`$. The image of $`x\mapsto(x\cdot v_i)_{i=1}^3`$ is this entire plane since the normals span $`\mathbb R^2`$. Thus one translation attains equality on all three edges.

The third edge has length $`2\ell\cos\theta`$. The formula for $`s_*`$ gives the two identities

```math
\lambda_K(t)=\frac{\ell}{2A}\bigl(h_K(t-\theta)+h_K(t+\theta)+2\cos\theta\,h_K(t+\pi)\bigr),
\qquad
\lambda_K(t)=\frac{V(K,R_tT)}{A},
```

where $`V`$ is planar mixed area with $`|P+sQ|=|P|+2sV(P,Q)+s^2|Q|`$. The mixed-area identity follows from symmetry of $`V`$ and the edge-length measure of $`R_tT`$. [Rataj, mixed-area formula (1)](https://www.ias-iss.org/acta/ActaStereologica_pdf/AS_450.pdf#page=1)

Shifting the argument by $`\pi`$ gives $`\lambda_K(t+\pi)=(\ell/A)Dh_K(t)`$ with

```math
Df(t)=\tfrac12\bigl(f(t+\beta)+f(t-\beta)\bigr)-\cos\beta\,f(t).
```

The multiplier on $`e^{int}`$ is $`m(n\beta)`$, where $`m(s)=\cos s-\cos\beta`$. Its two simple zeros modulo $`2\pi`$ are $`\pm\beta`$. Irrationality implies $`m(n\beta)=0`$ precisely for $`n=\pm1`$. These two modes span the real translation functions $`v\cdot u(t)`$. Remove the first harmonic from $`h_K-h_L`$ and call the result $`f`$. Since $`d_H(K,L)=\|h_K-h_L\|_\infty`$, this choice gives

```math
d_{\rm tr}(K,L)\le\|f\|_\infty,\qquad \|Df\|_\infty\le\eta,\qquad
\widehat f(1)=\widehat f(-1)=0.
```

In particular, equality of all the data forces $`f=0`$, proving uniqueness up to translation.

## An upper bound at each convergent denominator

The Fourier convention is $`\widehat f(n)=(2\pi)^{-1}\int_0^{2\pi}f(t)e^{-int}\,dt`$. Every $`K\subset B`$ satisfies $`|h_K|\le1`$. Its distribution $`\mu_K=h_K''+h_K`$ is a positive measure. Indeed, a point attaining support at $`t`$ gives $`h_K(t+s)+h_K(t-s)\ge2\cos(s)h_K(t)`$. Integration against a nonnegative smooth test function, followed by division by $`s^2`$ and passage to the limit, gives positivity. Its mass is $`\int_0^{2\pi}h_K(t)\,dt\le2\pi`$. For $`n\ne\pm1`$, we have $`(1-n^2)\widehat h_K(n)=(2\pi)^{-1}\int e^{-int}\,d\mu_K(t)`$. Consequently

```math
|\widehat f(n)|\le C(1+n^2)^{-1}
```

with an absolute $`C`$, including for segments and points.

Write $`\|y\|_{\mathbb Z}`$ for distance to the nearest integer. Two elementary convergent estimates, for all sufficiently large $`j`$, are

```math
\|q_j\alpha\|_{\mathbb Z}\lt q_{j+1}^{-1},\qquad
\|k\alpha\|_{\mathbb Z}\ge\|q_{j-1}\alpha\|_{\mathbb Z}\gt
\frac{1}{q_j+q_{j-1}}\quad(0\lt |k|\lt q_j).
```

For clarity, put $`e_i=q_i\alpha-p_i`$. The consecutive errors alternate in sign and decrease in absolute value. The determinant identity gives $`1=q_j|e_{j-1}|+q_{j-1}|e_j|`$, yielding the displayed bounds on $`|e_i|`$. For the best-approximation inequality, express $`(k,p)`$, with $`0<k<q_j`$ and $`p`$ a nearest integer to $`k\alpha`$, in the integer basis $`(q_{j-1},p_{j-1}),(q_j,p_j)`$. The first coefficient is nonzero. If the second is nonzero, the coefficients have opposite signs, so their errors add in absolute value. In either case $`|k\alpha-p|\ge |e_{j-1}|`$.

Fix $`q=q_j`$ and take $`\delta=\pi/(16q)`$. For $`q`$ sufficiently large, the radius-$`2\delta`$ arcs about the two zeros of $`m`$ are disjoint. If $`n\beta`$ lies in the arc about $`\sigma\beta`$, with $`\sigma\in\{-1,1\}`$ and $`n\ne\sigma`$, then $`\|(n-\sigma)\alpha\|_{\mathbb Z}\le\delta/\pi`$. Thus $`|n-\sigma|\ge q`$. Two distinct indices in the same arc are separated by at least $`q`$, by applying the same argument to their difference. Within each arc, order the positive and negative indices separately by absolute value. After omission of $`\pm1`$, the $`k`$-th absolute value in each list is at least $`kq-1`$. The coefficient estimate now gives

```math
\sum_{n\ne\pm1,\,d(n\beta)\le2\delta}|\widehat f(n)|
\le Cq^{-2},\qquad
d(s)=\operatorname{dist}_{\mathbb R/(2\pi\mathbb Z)}(s,\{\beta,-\beta\}).
```

To recover the remaining frequencies from uniformly bounded data, choose a smooth periodic cutoff $`0\le\chi\le1`$ equal to one for $`d\le\delta`$ and zero for $`d\ge2\delta`$, with $`|\chi'|\le C/\delta`$. Set $`g=(1-\chi)/m`$ and extend it by zero at the roots. Simplicity of the two zeros gives $`|m(s)|\ge c_Td(s)`$. Off the inner arcs, $`|g(s)|\le C_T/d(s)`$ and $`|g'(s)|\le C_T/d(s)^2`$. Integrating yields $`\|g\|_2\le C_T\delta^{-1/2}`$ and $`\|g'\|_2\le C_T\delta^{-3/2}`$. Split the Fourier series at $`N=\lceil1/\delta\rceil`$. Cauchy–Schwarz and Parseval give

```math
\sum_{r\in\mathbb Z}|\widehat g(r)|
\le C\bigl(N^{1/2}\|g\|_2+N^{-1/2}\|g'\|_2\bigr)
\le C_T/\delta.
```

The continuous function $`H(t)=\sum_r \widehat g(r)\,Df(t+r\beta)`$ has norm at most $`C_T\eta/\delta`$. Its $`n`$-th coefficient is $`(1-\chi(n\beta))\widehat f(n)`$. The remaining coefficients of $`f-H`$ have absolute sum at most $`Cq^{-2}`$ by the arc estimate. This proves, for each sufficiently large convergent denominator,

```math
d_{\rm tr}(K,L)\le C_T(q_j^{-2}+\eta q_j).
```

## Smooth convex examples and matching bounds

Fix a convergent denominator $`q_j`$ and set $`n=q_j+1`$. The first convergent estimate and the Lipschitz bound for cosine give $`|m(n\beta)|\le2\pi/q_{j+1}`$. Take $`K=B/2`$ and prescribe

```math
h_L(t)=\tfrac12+b\cos(nt),\qquad
b=\min\left\{\frac{1}{8n^2},\frac{\eta q_{j+1}}{2\pi}\right\}.
```

This is a support function with $`3/8\le h_L+h_L''\le5/8`$. Indeed, for any smooth $`h`$ with $`h+h''>0`$, the curve $`x(t)=h(t)u(t)+h'(t)u'(t)`$ has derivative $`(h+h'')(t)u'(t)`$. For fixed $`s`$, the unique maximum of $`x(t)\cdot u(s)`$ occurs at $`t=s`$, since its derivative is $`(h+h'')(t)\sin(s-t)`$. The convex hull therefore has support function $`h`$, smooth strictly convex boundary, and radius of curvature $`h+h''`$. The bounds on $`h_L`$ also give $`(3/8)B\subset L\subset(5/8)B`$.

The data difference is $`(\ell/A)b|m(n\beta)|\le\varepsilon`$. For every $`v`$, the translation term $`v\cdot u(t)`$ averages to zero at $`t=2\pi k/n`$, $`0\le k<n`$, while $`\cos(nt)`$ equals one at all of these points. Hence the uniform distance after every translation is at least $`b`$, with equality for $`v=0`$. Since $`n\le2q_j`$,

```math
\omega_T(\varepsilon)\ge b\ge c\min\{q_j^{-2},\,\eta q_{j+1}\}
```

for an absolute $`c>0`$. The amplitude depends on the error level, which also covers arbitrarily large gaps between successive denominators.

Now choose $`j`$ as in the theorem. The upper estimate at $`q_j`$ is at most $`2C_Tq_j^{-2}`$, since $`\eta q_j\le q_j^{-2}`$. At $`q_{j+1}`$ it is at most $`2C_T\eta q_{j+1}`$, since $`q_{j+1}^{-2}<\eta q_{j+1}`$. Their minimum matches the example. This proves the formula for every sufficiently small error.

## Which angles admit a Hölder bound?

Both entries of the minimum in the theorem are at least $`\eta^{2/3}`$. If $`q_{j+1}\le Hq_j`$ for every $`j`$, the minimum is at most $`(H\eta)^{2/3}`$, by taking the weighted geometric mean of $`q_j^{-2}`$ and $`H\eta q_j`$ with weights $`1/3`$ and $`2/3`$. Bounded denominator ratios are equivalent to bounded partial quotients. The bounded-type condition is equivalent for $`\theta/\pi`$ and $`\alpha`$ since $`2\alpha=1-\theta/\pi`$ and $`\|2x\|_{\mathbb Z}\le2\|x\|_{\mathbb Z}`$. Indeed, a lower bound $`c/|k|`$ for $`\|k\theta/\pi\|_{\mathbb Z}`$ transfers to $`\|k\alpha\|_{\mathbb Z}`$ with $`c/2`$, and a bound for $`\|k\alpha\|_{\mathbb Z}`$ transfers back by using $`2k`$. Thus the constants in the original $`2/3`$ law may depend on both the triangle's shape and size.

More generally, fix $`0<\gamma\le2/3`$ and put $`\tau=2/\gamma-2`$. Then

```math
\omega_T(\varepsilon)=O_T(\varepsilon^\gamma)
\quad\Longleftrightarrow\quad
\sup_j\frac{q_{j+1}}{q_j^\tau}<\infty
\quad\Longleftrightarrow\quad
\inf_{k\ge1} k^\tau\|k\alpha\|_{\mathbb Z}>0.
```

For sufficiency, use $`q_{j+1}\le Cq_j^\tau`$ in the theorem and take the geometric mean with weights $`1-\gamma`$ and $`\gamma`$. The power of $`q_j`$ cancels. For necessity, choose $`\eta=(q_j^2q_{j+1})^{-1}`$. The lower bound is then $`cq_j^{-2}`$, so the Hölder estimate forces $`q_{j+1}\le C' q_j^\tau`$. The two arithmetic conditions are equivalent by the convergent estimates above, applied to $`q_j\le k<q_{j+1}`$. This includes the endpoint $`\gamma=2/3`$. The scale-by-scale equivalence gives upper and lower constants and does not determine a leading asymptotic constant.

## Relation to mixed-area stability

Rataj's criterion for recovery of the boundary-length measure from all rotations of mixed area requires the test body's support coefficients to be nonzero in degrees $`0,2,3,\ldots`$. His examples include isosceles triangles whose apex angle is an irrational multiple of $`\pi`$. Here the apex angle is $`\pi-2\theta`$. Formula $`\lambda_K(t)=V(K,R_tT)/A`$ identifies that qualitative result with uniqueness up to translation for these data. [J. Rataj, *Estimation of oriented normal direction distribution via mixed areas*, Acta Stereologica 15 (1996), p. 80, equations (4)–(5)](https://www.ias-iss.org/acta/ActaStereologica_pdf/AS_450.pdf#page=4)

For bounded type, the simple roots of $`m`$ and $`\|k\alpha\|_{\mathbb Z}\ge c_T/|k|`$ yield $`|m(n\beta)|^{-1}\le C_T(1+|n|)`$ for $`n\ne\pm1`$. Kiderlen's Theorem 2 applies to the first power of the support function after translating each body to remove its first harmonic. The translation has length $`2|\widehat h_K(1)|\le2`$, so the centered bodies have a common outer radius bound of three. The first-power case allows this outer bound alone. With inverse multiplier growth exponent one, the theorem yields the $`L^2`$ exponent $`3/5-\xi`$ for arbitrarily small $`\xi>0`$. The planar conversion in equation (23) yields a Hausdorff exponent $`2/5-\xi'`$ for arbitrarily small $`\xi'>0`$. The sharper uniform bound above uses arithmetic separation of the near-zero frequencies together with absolute summability of the truncated inverse. [M. Kiderlen, *Stability results for convex bodies in geometric tomography*, Theorem 2](https://pure.au.dk/ws/files/34828043/imf_thiele_2007_04.pdf#page=10) · [Equation (23)](https://pure.au.dk/ws/files/34828043/imf_thiele_2007_04.pdf#page=20)

[Mathematics research catalog](https://github.com/puzi12138/math-research)
