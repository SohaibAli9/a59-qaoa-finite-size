# Depth-one pure spin glasses: certified finite-size bounds for q=3,...,20

Sohaib Ali, 17 December 2026. Plain-text companion to `paper.tex`, which is the canonical version (compiled as `paper.pdf`). This is partial progress on Open Quantum Problems entry A59, not a full resolution: q>=21 with n<622080q^3, and every depth p>=2, remain open.

## 1. Statement and normalization

For integers q>=2 and n>=1, let

\[
 C_n(\sigma)=\frac1{\sqrt{q n^{q-1}}}\sum_{I\in[n]^q}J_I\prod_{i\in I}\sigma_i,
 \qquad J_I\overset{\rm iid}{\sim}N(0,1).
\]

The sum includes all ordered tuples, including repetitions. Define B=sum_i X_i, the state exp(-i beta B)exp(-i gamma C_n)|+>^n, and its disorder-averaged energy per spin nu_{q,n}(gamma,beta). Angles range over all real numbers. Let

\[
 V_q(\gamma,\beta)=-\frac{2\gamma}{q}\operatorname{Im}
  [\cos(2\beta)-i e^{-2\gamma^2}\sin(2\beta)]^q.
\]

**Theorem 1 (all finite sizes at eighteen spin orders).** For every q in {3,...,20}, every integer n>=1, and every global maximizer (gamma,beta) of V_q over R^2,

\[
 \nu_{q,n}(\gamma,\beta)<V_q(\gamma,\beta).
\]

**Theorem 2 (optimizer and eventual inequality for every spin order).** For every integer q>=3, V_q has a unique positive principal maximizer, with precisely the symmetry equivalents listed in Section 3. At this maximizer its first finite-size correction is strictly negative. Consequently the strict inequality in Theorem 1 holds for every integer q>=3, every integer n>=N'(q), and every global maximizer, with the explicit polynomial threshold N'(q)=622080q^3 proved in Section 6.2. No all-n result for q>=21 is claimed. Section 6.1 retains the original exponential threshold for comparison.

For q=2 the known exact factor is also independently recovered:

\[
 \nu_{2,n}=V_2(1-1/n)e^{2\gamma^2/n}.
\]

## 2. Derivation of the finite-size formula

Write w=1/n, c=cos(2 beta), s=sin(2 beta), C=cos(beta), S=sin(beta). For an ordered tuple I in [n]^r let O(I) be its odd support, the set of sites occurring an odd number of times in I. Products of spins over a tuple reduce modulo two to products over O(I).

**Lemma 2.1 (ordered-tuple occupancy recurrence).** Let I be uniform on [n]^r and P_{r,j}(1/n)=Pr[|O(I)|=j]. Then

\[
 P_{0,j}=\mathbf1_{j=0},\qquad
 P_{r+1,j}=(1-(j-1)w)P_{r,j-1}+(j+1)wP_{r,j+1},
\]

with P_{r,-1}=P_{r,r+1}=0. Consequently j has the parity of r, j<=min(n,r), and the probabilities sum to one.

*Proof.* A uniform (r+1)-tuple is a uniform r-tuple I followed by an independent uniform site i. Appending i toggles the parity of bin i and of no other bin, so |O| increases by one if i is not in O(I) and decreases by one otherwise. The event |O(I,i)|=j is therefore the disjoint union of {|O(I)|=j-1, i not in O(I)}, of probability P_{r,j-1}(n-j+1)/n, and {|O(I)|=j+1, i in O(I)}, of probability P_{r,j+1}(j+1)/n. No independence between bins is assumed. Parity follows by induction; j<=n because the coefficient n-j+1 vanishes at j=n+1; and summing over j gives sum_i P_{r,i}[(1-iw)+iw]. QED.

The recurrence defines P_{q,j}(w) as polynomials in complex w that agree with the probabilities at w=1/n. The covariance of the Gaussian process is

\[
 K(x,y)=\frac n q\left(\frac1n\sum_i x_i y_i\right)^q=\frac nq\,\mathbb E_I\prod_{i\in O(I)}x_iy_i .
\]

**Lemma 2.2 (Gaussian disorder average; Khan et al., arXiv:2612.19258v1, eqs. (56) and (57) at p=1, with xi(x)=x^q/q).** With U=exp(-i beta B) and z=(1,...,1),

\[
 \nu_{q,n}=\frac1n\sum_{x,y}U_{zx}\overline{U_{zy}}i\gamma
 [K(z,y)-K(z,x)]e^{-\gamma^2(n/q-K(x,y))}.
\]

*Proof.* Expanding |+>^n in the computational basis, <psi|C_n|psi> = 2^{-n} sum_{z',x,y} U_{z'x} conjugate(U_{z'y}) C_n(z') exp(-i gamma (C_n(x)-C_n(y))). For jointly centered Gaussians, E[Z exp(i L)]=i Cov(Z,L) exp(-Var(L)/2). With Z=C_n(z') and L=-gamma(C_n(x)-C_n(y)), Cov(Z,L)=gamma[K(z',y)-K(z',x)] and Var(L)=2 gamma^2 (n/q-K(x,y)). Single-site elements of exp(-i beta X) are cos(beta) on the diagonal and -i sin(beta) off it, so they depend only on whether two signs agree. Simultaneous flips of a site in z',x,y preserve every matrix element and every overlap; all 2^n outputs contribute equally, cancelling 2^{-n}. QED.

**Proposition 2.3 (closed form).** Define E_d and M_j as below. Then nu_{q,n} is given by the boxed formula, and equivalently by its real odd-d form

\[
 \nu_{q,n}=\frac{2\gamma}{q}\sum_jP_{q,j}(1/n)\sum_{d\ \rm odd}(-1)^{(d-1)/2}\binom jd c^{j-d}s^dE_d(1/n).
\]

*Proof.* Put v_i=x_i y_i. At z_i=+1 the single-site weights U_{+x} conjugate(U_{+,xv}) are C^2, S^2 (x=+1,-1) for v=+1 and iCS, -iCS for v=-1. Their sums are 1 and 0; their x-weighted sums are c and is. Let N be the set of sites with v=-1 and d=|N|; then K(x,y)=n(1-2d/n)^q/q, giving E_d. For a tuple with odd support O of size j, the x-sum of the K(z,x) term factorizes: sites outside O give the plain weight sums, sites in O the x-weighted sums. It vanishes unless N is a subset of O, and then equals c^{j-d}(is)^d. The K(z,y) term carries the extra factor (-1)^d. There are binomial(j,d) such N, and the tuple average gives P_{q,j}/q after the 1/n. The factor i gamma [(-1)^d-1](is)^d vanishes for even d and equals 2 gamma (-1)^((d-1)/2) s^d for odd d. QED.

\[
 E_d(w)=\exp\left[-\frac{\gamma^2}{q w}(1-(1-2dw)^q)\right],\quad
 M_j(w)=\sum_{d=0}^j\binom jd c^{j-d}(-is)^d E_d(w),
\]
\[
 \boxed{\nu_{q,n}=-\frac{2\gamma}{q}\operatorname{Im}
 \sum_jP_{q,j}(1/n)M_j(1/n).}
\]

Since the numerator in the exponent vanishes at w=0, E_d extends to an exponential of a polynomial, with E_d(0)=exp(-2 gamma^2 d). Since P_{q,j}(0)=delta_{j,q}, the w=0 limit is V_q. The continuous extension is entire in w. Positivity of P is needed only at physical w=1/n.

For q=2, P_{2,2}=1-w and P_{2,0}=w. Only the d=1 term contributes to the imaginary part, and E_1=exp(-2 gamma^2)exp(2 gamma^2 w), proving the exact factor above. At the known q=2 optimum gamma=1/2 this factor is strictly less than one for finite n: for 0<w<1, log(1-w)+w/2<0; w=1 gives zero.

## 3. Global thermodynamic maximization, including all branches

Let t=4 gamma^2>0, a=exp(-t/2), z=a^2, x=2 beta. First maximize the absolute imaginary part at fixed |gamma|. Reflections and shifts of x reduce its absolute value to c,s>=0. Set theta=atan(a tan x), initially in [0,pi/2]. Then

\[
 |c-ias|=r(\theta)=\frac{a}{\sqrt{a^2\cos^2\theta+\sin^2\theta}},
 \qquad |\operatorname{Im}(c-ias)^q|=r(\theta)^q|\sin(q\theta)|.
\]

For 0<a<1, r strictly decreases on (0,pi/2). For any theta>pi/(2q), the point eta=arcsin(|sin(q theta)|)/q belongs to [0,pi/(2q)], has the same sine factor and a strictly larger radius whenever the objective is nonzero. Thus every absolute global maximizer lies in the first half-lobe. Differentiation there gives exactly

\[
 \tan\theta\tan((q-1)\theta)=a^2. \tag{3.1}
\]

The left side strictly increases from 0 to 1 on [0,pi/(2q)]. More explicitly, with T=tan(theta) and U=tan((q-1)theta), the theta derivative of log(r^q sin(q theta)) is q(1+T^2)(a^2-TU)/((T+U)(a^2+T^2)). Its denominator is positive, and its numerator changes from positive to negative. At the right endpoint TU=1>a^2. Hence (3.1) has exactly one solution for each t>0, in the interior, and it is the unique fixed-t maximum in the reduced quadrant. There are no omitted higher lobes or boundary maxima.

Put k=q-1, h=tan x and H_k(v)=tan(k arctan v)/v. Equation (3.1) is equivalent to h^2 H_k(a h)=1. The function H_k is strictly increasing on 0<v<tan(pi/(2k)): the logarithmic derivative of tan(k theta)/tan theta is

\[
 \frac{2k}{\sin(2k\theta)}-\frac2{\sin(2\theta)}>0.
\]

Indeed strict concavity of sin on [0,pi] gives sin(k y)<k sin y for 0<y<pi/k and k>1. Therefore as t increases and a decreases, h, and hence u(t)=sin^2 x, strictly increases. Its limits are sin^2(pi/(2q)) at t=0 and 1/q as t tends to infinity.

The derivative of the left side of (3.1) with respect to theta is strictly positive. The implicit function theorem therefore makes its unique root a smooth function of t>0. The ordinary chain rule, with the angular derivative zero at that root, justifies the envelope derivative:

\[
 \frac{d}{dt}\log\left[\frac{\sqrt t}{q}(-\operatorname{Im}(c-ias)^q)\right]
 =\frac{1-qtu(t)}{2t}. \tag{3.2}
\]

For completeness, write (c-ias)^{q-1}=R+iI. Stationarity in x gives I=-a c R/s, so -Im(c-ias)^q=a R/s. Partial differentiation in t gives -q a s R/2, whose ratio to the preceding expression is -q u/2. This proves (3.2).

The product q t u(t) strictly increases continuously from 0 to infinity, so it equals 1 at exactly one t=t_q. The envelope increases before this root and decreases after it. At t=0 the objective is zero; at infinity it tends to zero, since |Im(c-ias)^q|<=q a and sqrt(t)a tends to zero. Moreover u(t)<1/q for every finite t, so qtu(t)<t; in particular the root lies above t=1. This proves global existence and uniqueness in the reduced quadrant, with

\[
 t_q>1,\quad u_q=\frac1{q t_q},\quad
 \gamma_q=\frac{\sqrt{t_q}}2,\quad \alpha_q=\arcsin\sqrt{u_q},\quad \beta_q=\frac{\alpha_q}2.
\]

The complete global maximizing set is as follows, with epsilon in {+1,-1} and m in Z:

- If q is odd: gamma=epsilon gamma_q and 2 beta=epsilon alpha_q+2m pi OR 2 beta=pi-epsilon alpha_q+2m pi.
- If q is even: gamma=epsilon gamma_q and 2 beta=epsilon alpha_q+m pi.

These transformations also preserve the finite-n energy, because every occupied j has parity q and every contributing d is odd. Thus it suffices to certify the positive principal pair.

### 3.1 Explicit q=3 optimizer

For gamma>0,

\[
 V_3=\frac{2\gamma}{3}[3a s-(3a+a^3)s^3].
\]

The positive interior maximum over s has s^2=1/(3+a^2) and value inside brackets 2a/sqrt(3+a^2). The possible positive value on the negative-s boundary is a^3, strictly smaller because z^2(3+z)<4 for 0<z<1. The remaining boundaries are zero or negative, or their reflected equivalents. Maximizing the interior envelope sqrt(t)exp(-t/2)/sqrt(3+exp(-t)) gives

\[
 t=1+\frac13 e^{-t},\qquad
 t_3=1+W_0(1/(3e)),\quad
 \gamma_3=\frac12\sqrt{t_3},\quad
 \beta_3=\frac12\arcsin(3+e^{-t_3})^{-1/2}.
\]

The scalar function 3(t-1)-exp(-t) has strictly positive derivative, changes sign between 1 and 3/2, and has exactly one root. The Lambert-W argument is positive, so there is exactly one real branch value. This establishes the requested optimizer independently of numerical fitting.

### 3.2 Algebraic characterization for general q

For q=4 the reduced angular polynomial is 4[1-(1+z)u], with positive prefactor a sqrt(u(1-u)). Its derivative vanishes when

\[
 1-(5+3z)u+4(1+z)u^2=0.
\]

Substituting u=1/(4t) gives

\[
 e^{-t}=\frac{(4t-1)(t-1)}{3t-1}. \tag{3.3}
\]

On t>1 the rational right side strictly increases: its derivative is (12t^2-8t+2)/(3t-1)^2>0. The left side decreases. The rational bracket in the certificate proves existence and the first-half-lobe condition, and Section 3 proves globalness.

For any integer q>=5 set r=floor((q-1)/2) and

\[
 H_q(u,z)=\sum_{k=0}^r(-1)^k\binom q{2k+1}(1-u)^{r-k}(u z)^k.
\]

The fixed-t objective has positive prefactor a sqrt(u) for odd q and a sqrt(u(1-u)) for even q. Define

\[
 D_q=H_q+2u\partial_u H_q\quad(q\text{ odd}),
\]
\[
 D_q=(1-2u)H_q+2u(1-u)\partial_u H_q\quad(q\text{ even}).
\]

The root function checked is D_q(1/(qt),exp(-t)). Exact opposite endpoint signs give a root. Throughout each supplied bracket the checker proves H_q>0 and

\[
 4q^2 z u<9(1-u). \tag{3.4}
\]

Since tan^2(theta)=zu/(1-u), this sufficient test gives theta<tan(theta)<3/(2q)<pi/(2q). It applies to every q>=3, though necessity is not claimed. The root is therefore the unique first-half-lobe stationary point. Section 3 identifies it as the unique global optimizer. Merely checking a stationary root without (3.4) would not suffice.

## 4. All-n finite-size certificates

All arithmetic described here is exact rational interval arithmetic, with explicit outward rounding to multiples of 2^{-320}. No binary floating-point or third-party library is used in the proof verifier. Optimizer t brackets have width at most 19*2^{-195}, below 10^{-55}. Each certificate also contains rational gamma and beta boxes narrower than 10^{-55}. These boxes locate the optimizer for the reader; all energy inequalities depend only on t, so angle-box widths do not enter those inequalities. The gamma endpoints are checked by squaring against t/4. The beta endpoints are checked with rational sine Taylor enclosures against u=1/(qt), using strict monotonicity of sin^2(2 beta) on the containing interval 0<beta<1/2. Transcendentals are enclosed by Taylor polynomials with the geometric tail bound in Section 5.

### 4.1 q=3

At t=t_3, use z=3(t-1) and u=1/(3t), so exp(-t) is eliminated exactly. Set

\[
 P=1-3w+2w^2,\quad A=3w-2w^2+3(1-u)P,
\]
\[
 f_1=t(w-2w^2/3),\quad f_3=t(9w-18w^2).
\]

Then V_3-nu_{3,n}=(2 gamma s a/3)F_3(w), where

\[
 F_3(w)=2-A(w)e^{f_1(w)}+u z P(w)e^{f_3(w)}.
\]

At n=1 and n=2 both expressions reduce to F_3=2-exp(t/3). The checker gives the exact lower bound 552329/1000000 for each. For n>=3 we certify F_3(w)/w on [0,1/3], using its continuous value at zero.

### 4.2 q=4

Set z=(4t-1)(t-1)/(3t-1), u=1/(4t),

\[
 P=1-6w+11w^2-6w^3,\quad
 A=3w-7w^2+4w^3+(1-u)P,
\]
\[
 f_1=t(3w/2-2w^2+w^3),\quad
 f_3=t(27w/2-54w^2+81w^3).
\]

Then V_4-nu_{4,n}=2 gamma a c s F_4(w), where

\[
 F_4(w)=1-(1+z)u-A(w)e^{f_1(w)}+u z P(w)e^{f_3(w)}.
\]

The checker handles n=1,2,3 directly and certifies F_4(w)/w on [0,1/4].

For both q=3 and q=4, write X=f_1/w, Y=f_3/w and phi(v)=(exp(v)-1)/v, phi(0)=1. The identity used before any interval evaluation is

\[
 \frac{F_q(w)}w=-\frac{A(w)-A(0)}w
 +u z\frac{P(w)-1}w-A(w)X(w)\phi(wX(w))
 +u z P(w)Y(w)\phi(wY(w)). \tag{4.1}
\]

The first two quotients are polynomials, implemented by deleting their constant coefficients. Thus the exact zero at w=0 is removed algebraically, with no division by an interval containing zero and no limiting gap left uncovered.

### 4.3 q=5,...,20

The general polynomial implementation also derives P from its recurrence. Factor 2 gamma a s/q from the energy for odd q, and 2 gamma a s c/q for even q. The remaining expression is

\[
 G_q(w)=\sum_{d\text{ odd}} B_d(w)e^{f_d(w)},
\]
\[
 B_d(w)=(-1)^{(d-1)/2}(u z)^{(d-1)/2}
 \sum_{\substack{d\le j\le q\\j\equiv q\ (2)}}P_{q,j}(w)\binom jd
 (1-u)^{\lfloor(j-d)/2\rfloor},
\]
\[
 f_d(w)=\frac{t}{4q}\sum_{k=2}^q(-1)^k\binom qk(2d)^k w^{k-1}.
\]

Here G_q(0)=H_q(u,z). Let F_q=G_q(0)-G_q(w). Its continuous quotient is exactly

\[
 \frac{F_q(w)}w=-\sum_{d\text{ odd}}\left[
 \frac{B_d(w)-B_d(0)}w+B_d(w)\frac{f_d(w)}w\phi(f_d(w))\right]. \tag{4.2}
\]

Direct rational interval evaluations cover integers 1<=n<q. As required by the occupancy interpretation, the direct evaluator omits j>n before exponentiation. Formula (4.2) covers the entire real interval [0,1/q]. For each polynomial p(w)=sum p_j w^j and box w=m+y, |y|<=h, the evaluator translates coefficients exactly: the coefficient of y^k is sum_{j>=k} binomial(j,k) p_j m^{j-k}. Each coefficient interval is enclosed, odd powers use [-h^k,h^k], and positive even powers use [0,h^k]. This centered form removes the large interval overestimates from alternating power-basis coefficients. All prefactors removed above are strictly positive.

### 4.4 Certificate sizes and margins

The two JSON files specify every optimizer endpoint, every small-n lower bound, and every interval endpoint and positive lower bound for F_q/w. The verifier checks contiguous coverage starting at zero and ending exactly at 1/q.

| q | Small n checked | Boxes on [0,1/q] | Minimum certified F_q/w |
|---|---|---|---|
| 3 | 1..2 | 2 | 198339/500000 |
| 4 | 1..3 | 4 | 84487/1000000 |
| 5 | 1..4 | 4 | 58811/1000000 |
| 6 | 1..5 | 6 | 23959/31250 |
| 7 | 1..6 | 6 | 36439/1000000 |
| 8 | 1..7 | 7 | 511749/500000 |
| 9 | 1..8 | 8 | 198419/500000 |
| 10 | 1..9 | 9 | 327157/250000 |
| 11 | 1..10 | 10 | 2016881/500000 |
| 12 | 1..11 | 10 | 1397229/500000 |
| 13 | 1..12 | 10 | 62679/100000 |
| 14 | 1..13 | 11 | 5876507/1000000 |
| 15 | 1..14 | 11 | 30701/6250 |
| 16 | 1..15 | 11 | 3642983/1000000 |
| 17 | 1..16 | 11 | 1672269/1000000 |
| 18 | 1..17 | 12 | 8888321/1000000 |
| 19 | 1..18 | 12 | 8421057/1000000 |
| 20 | 1..19 | 12 | 1580929/200000 |

These are differently normalized F_q, as specified above. Each row proves strict positivity for every positive w in its covered range; together with the small sizes this proves Theorem 1. The positivity at w=0 concerns the continuous quotient, not the energy gap, which is exactly zero at w=0.

## 5. Arithmetic and negative controls

Let |x|<=M<N+2. The entire function phi satisfies

\[
 \phi(x)=\sum_{k=0}^{N-1}\frac{x^k}{(k+1)!}+R_N(x),\qquad
 |R_N(x)|\le\frac{M^N}{(N+1)!}\frac1{1-M/(N+2)}.
\]

This follows by bounding absolute successive tail terms by the indicated geometric ratio. The verifier evaluates the polynomial in Horner form using rational intervals and adds the symmetric remainder interval. For exponentials, each endpoint is reduced exactly to y=x/2^k with |y|<=1/2; exp(y)=1+y phi(y) is enclosed with N=100 and then squared k times, rounding outward at every step. Monotonicity encloses an interval from its two endpoint results. For phi, the exact identity phi(2y)=phi(y)(1+exp(y))/2 propagates the reduced value without division at zero; phi is increasing by its integral representation. The common precision is 320 bits, sufficient for absolute widths below 10^-60 at x=+/-50, checked against a separate 500-term exact rational exponential series. Every elementary operation rounds its lower bound down and upper bound up to the common dyadic grid. These are exact operations on Python integers and Fractions. Intermediate endpoint denominators are thereby controlled without compromising inclusion.

`checks/replay.py` evaluates the configuration sum of Lemma 2.2 by brute force over all 4^n pairs (x,y), independently of Proposition 2.3, using rational sine/cosine Taylor bounds at beta=31/100 and gamma=47/100 with 50 terms and an explicit geometric remainder. It compares with the closed form for every q=2,...,12 and every n=2,3,4,5 (44 cases), requiring each difference to be enclosed in (-10^{-65},10^{-65}) and the brute-force imaginary part to contain zero. The occupancy law is checked at the same 44 sizes by multinomial counting over occupancy vectors, and at the 33 sizes with n^q<=10^5 by enumerating every ordered tuple, repeated sites included. Six further interval comparisons check the q=2 factor. These replay comparisons corroborate, rather than replace, the derivation in Section 2.

Negative controls overclaim every small-size and interval bound by 10^-40 above the recomputed lower endpoint, delete every row in turn, shift each optimizer and angle bracket in both directions, break each coverage endpoint, and change each q label. An additional 240 seeded random overclaims are tested. All 1092 malicious certificates must be rejected. Optimized Python execution is explicitly refused. Caches are keyed by immutable rational inputs, so replaying a previously checked identical bound does not trust a certificate's claimed value. The proof checker does not trust precomputed decimal answers or claim bounds without recomputation.

This is a computer-assisted mathematical proof with an inspectable standard-library verifier. It is not a Lean formalization; the analytic optimizer and algebraic reduction arguments are given in this manuscript and are not represented as kernel-checked proof objects.

## 6. Uniform first-order result for all q>=3

Write nu(w)=V_q+c_1 w+O(w^2) at the global optimizer, u=1/(qt), z=exp(-t), and D=1-u+zu>0. Directly differentiating the finite-size formula at zero gives

\[
 \boxed{\frac{c_1}{V_q}=\frac{q-1}{2D}
 [1-(q+1)u-(q-1)z(1-u)].} \tag{6.1}
\]

Here are the details. Set Z=c-i a s and v=-i a s. To first order, P_{q,q}=1-binomial(q,2)w+O(w^2), P_{q,q-2}=binomial(q,2)w+O(w^2), and all other probabilities are O(w^2). Also

\[
 E_d(w)=a^d[1+(t/2)(q-1)d^2 w+O(w^2)].
\]

Consequently the derivative of the complex sum before taking its imaginary part is

\[
 \binom q2 Z^{q-2}[1-Z^2+t vZ+t(q-1)v^2].
\]

The stationary relation used in Section 3 gives

\[
 \frac{\operatorname{Im}Z^{q-2}}{\operatorname{Im}Z^q}=\frac{1-2u}{D},\quad
 \frac{\operatorname{Im}(vZ^{q-1})}{\operatorname{Im}Z^q}=u,\quad
 \frac{\operatorname{Im}(v^2Z^{q-2})}{\operatorname{Im}Z^q}=-\frac{zu(1-2u)}D.
\]

To verify the ratios explicitly, write W=Z^{q-1}=R+iI. Stationarity gives I=-acR/s and Im(ZW)=-aR/s. Thus Im(vW)/Im(ZW)=s^2=u. Also Z^{q-2}=W conjugate(Z)/D, whose imaginary part is (cI+asR)/D=(-aR/s)(1-2u)/D. Finally v^2=-zu is real, yielding the third ratio from the first. Substitute tu=1/q and simplify to obtain (6.1).

To prove its sign uniformly, put k=q-1, A=tan theta, B=tan(k theta). The stationary equation gives z=AB and u=A/(A+B). Therefore the square bracket in (6.1) is

\[
 \frac{B-(k+1)A-kAB^2}{A+B}.
\]

Since 0<k theta<pi/2,

\[
 B=\int_0^{k\theta}\sec^2 v\,dv
 <k\theta\sec^2(k\theta)<k A(1+B^2).
\]

The bracket is thus strictly less than -A/(A+B)=-u<0. In particular

\[
 c_1/V_q<-(q-1)u/(2D)<0.
\]

The entire extension in w has a Taylor expansion with this strictly negative first derivative. For each fixed q this yields an epsilon_q>0 with nu(w)<V_q for 0<w<epsilon_q, and hence the claimed N(q). This establishes Theorem 2 without a scan or an assumption of global optimizer status.

### 6.1 An explicit uniform tail threshold

The eventual statement can be made fully explicit, although the resulting threshold is far too large to close the remaining finite sizes. Define

\[
 M_q=3\,2^q3^{2q^2},\qquad
 N(q)=72M_q q^6=216q^6 2^q3^{2q^2}.
\]

First, t_q<q: the fixed-t optimizer satisfies u(t)>sin^2(pi/(2q))>1/q^2, so qtu(t)>1 at t=q. Also V_q>1/(6q). To see the latter, evaluate the objective at t=1 and x=1/q. Here a=exp(-1/2)>1/2, v=a tan x is in (1/(2q),1), and theta=atan(v)>v/2>1/(4q), while theta<x=1/q. Thus sin(q theta)>sin(1/4)>1/5. Furthermore r>=cos(x)>=1-x^2/2, so r^q>=1-1/(2q)>=5/6. The test objective r^q sin(q theta)/q is therefore greater than 1/(6q).

Since D<=1 and u=1/(qt)>1/q^2, formula (6.1) yields

\[
 |c_1|>\frac{V_q(q-1)u}{2D}>
 \frac{q-1}{12q^3}\ge\frac1{18q^2}. \tag{6.2}
\]

Now consider the entire extension nu(w) for complex |w|<=R=1/q^2, using its odd-d expression rather than applying an imaginary-part operation to complex w. The same recurrence bound as in Section 6.2 implies

\[
 \sum_j|P_{q,j}(w)|\le\prod_{r=0}^{q-1}(1+2rR)
 \le e^{q(q-1)R}<3.
\]

For every d<=q, the magnitude of the exponent defining E_d is at most

\[
 \frac{t}{4qR}[(1+2qR)^q-1]
 <\frac{tq}{4}(e^2-1)<2tq<2q^2.
\]

The polynomial ((1+2d rho)^q-1)/rho has nonnegative coefficients and increases with rho>=0; use rho<=R and d<=q, followed by |exp(zeta)|<=exp(|zeta|). Here only the elementary bound e<3 is used. Each angular binomial sum in absolute value is bounded by (c+s)^j<=2^q. The energy prefactor sqrt(t)/q is less than one. Hence |nu(w)|<M_q on the disk. If nu(w)=sum_{k>=0} b_k w^k, Cauchy's coefficient bound gives |b_k|<=M_q q^{2k}. For real 0<w<=1/(2q^2),

\[
 |\nu(w)-V_q-c_1w|\le2M_q q^4w^2.
\]

If n>=N(q), then w=1/n satisfies this radius condition and

\[
 2M_q q^4w\le\frac1{36q^2}<|c_1|.
\]

Therefore nu(w)<V_q, proving the explicit version of Theorem 2. This bound is uniform in q but already equals 488038239039168 at q=3, so it is quantitatively ineffective. Section 6.2 replaces it with a polynomial threshold.

### 6.2 A polynomial threshold for every q>=3

The exponential threshold in Section 6.1 can be replaced by

\[
 \boxed{N'(q)=622080q^3.}
\]

This constant is deliberately rounded upward through several elementary bounds. It is not asserted optimal. The proof uses a small complex disk and retains the damping factor a^d in every term. It avoids the large absolute exponential bound in Section 6.1. Thus a real-segment Taylor estimate is not needed for this upgrade.

First we record three uniform estimates at the principal optimizer:

\[
 t<\log(2q)<2\log q,\qquad
 V_q>\frac{\sqrt t}{10q},\qquad
 -c_1/V_q>4q/81. \tag{6.3}
\]

Here are complete proofs. To bound t, take T=log(2q), so a^2=1/(2q), and consider the trial h^2=1/(qT-1). We have T>3/2 because exp(3/2)<6. Put k=q-1 and v=ah. The elementary inequalities sin y<=y and cos y>=1-y^2 imply tan y<=y/(1-y^2) for 0<=y<1. Since kv<1, they give

\[
 h^2H_k(ah)\le \frac{k}{qT-1-k^2/(2q)}<1.
\]

The denominator exceeds k because T>3/2>1+k^2/(2q^2). The unique fixed-T stationary h is therefore larger than the trial h. Its u exceeds 1/(qT); the increasing function qt u(t) has already crossed one by T. This proves t<T and z>1/(2q).

For the value bound, put tau=q theta. Suppose tau<=1/4. Since B/A=qt-1, tan(k theta)<=k theta/(1-(k theta)^2), and tan theta>=theta, we obtain t<=16/15. On the other hand A=tan theta<1/(3q), hence

\[
 z=A^2(qt-1)<16/(135q)\le16/405<1/4.
\]

This contradicts z=exp(-t)>=exp(-16/15)>1/4. Thus tau>1/4, and sin(tau)>1/5. Also r^q>=c^q=(1-u)^{q/2}>=1-qu/2=1-1/(2t)>1/2 by Bernoulli's inequality. Together these prove V_q=(sqrt(t)/q)r^q sin(tau)>sqrt(t)/(10q).

For the slope bound, differentiation gives

\[
 \frac{d}{dB}\left(\arctan B-\frac{3B}{3+B^2}\right)
 =\frac{4B^4}{(1+B^2)(3+B^2)^2}>0.
\]

Consequently B<k theta(1+B^2/3)<k A(1+B^2/3). The square bracket in (6.1) is therefore less than

\[
 -u-\frac23 k uB^2=-u-\frac23 k z(1-u).
\]

Since D<=1, z>1/(2q), u<1/q, and k>=2q/3,

\[
 -c_1/V_q>\frac{k^2z(1-u)}{3D}
 >\frac{k^3}{6q^2}\ge\frac{4q}{81}.
\]

We next bound the analytic extension on |w|<=R=1/(8q^2). Write E_d(w)=a^d exp(delta_d(w)). For d>=1, the exponential series majorant gives

\[
 |\delta_d(w)|\le\frac{t}{4q}\sum_{l=2}^q\binom ql(2d)^lR^{l-1}
 \le\frac{tqd^2R}{2}e^{2qdR}
 <\frac{td^2}{8q}
 <\frac{d^2\log q}{4q}.
\]

We used binomial(q,l)<=q^l/l!, sum_{l>=2} y^l/l!<=y^2 e^y/2, d<=q, and exp(1/4)<2. For all 1<=d<=q, (d/q)log q<=log(d+1). For d>=3 this follows from the decreasing function log(x)/x on [3,infinity); for d=1,2 use log q/q<=1/e<1/2, log 2>1/2, and log 3>1. Hence

\[
 |\delta_d(w)|<\tfrac14 d\log(d+1).
\]

The first-half-lobe property gives qas=qr sin(theta)<pi/2<2. For every j<=q, c<=1 and binomial(j,d)<=q^d/d!, so

\[
 \sum_{d=0}^j\binom jd c^{j-d}(as)^d e^{|\delta_d|}
 \le S:=\sum_{d=0}^{\infty}\frac{2^d(d+1)^{d/4}}{d!}<21. \tag{6.4}
\]

The last numerical inequality is certified using rational upper fourth roots for d=0,...,255 in `checks/kernel_checks.py`. For the tail, d!>(d/e)^d>(d/3)^d (integrate log x), and (d+1)^(1/4)<=sqrt(d) for d>=2, so every term at d>=256 is at most (6/sqrt(d))^d<=(3/8)^d. The geometric tail is added explicitly by the checker.

The occupancy recurrence holds as a polynomial identity for complex w, and each P_{r,i} feeds P_{r+1,i+1} with coefficient 1-iw and P_{r+1,i-1} with coefficient iw. By the triangle inequality, sum_j |P_{r+1,j}(w)| <= sum_i (|1-iw|+i|w|)|P_{r,i}(w)| <= (1+2rR) sum_i |P_{r,i}(w)|, because P_{r,i}=0 for i>r. Iterating from r=0 gives sum_j |P_{q,j}(w)| <= prod_{r<q}(1+2rR) <= exp(q(q-1)R) < exp(1/8) < 8/7. Use the odd-d analytic expression for nu(w), rather than taking an imaginary part at complex w. Its absolute value is bounded by the full sum (6.4). We conclude

\[
 |\nu(w)|<\frac{\sqrt t}{q}\frac87\,21
 =24\frac{\sqrt t}{q}<240 V_q\qquad (|w|\le R).
\]

Cauchy's bound now yields, for 0<w<=R/2,

\[
 |\nu(w)-V_q-c_1w|<480 V_q R^{-2}w^2
 =30720 V_q q^4w^2.
\]

If n>=622080q^3, then w=1/n<=R/2 and

\[
 30720q^4w\le 4q/81<-c_1/V_q.
\]

Thus nu(w)<V_q. All global maximizing angles obey the same inequality by Section 3's symmetries. Every nontrivial numerical constant used here is checked with exact rational enclosures in `checks/kernel_checks.py`: exp(1/4)<2, exp(1/8)<8/7, exp(3/2)<6, exp(16/15)<4, 2<e<3, exp(1/2)<2, sin(1/4)>1/5, S<21, 81*30720/4=622080 and 216*3^6*2^3*3^18=488038239039168. The simple constants are covered implicitly by these enclosures: log 2>1/2 is equivalent to exp(1/2)<2, log 3>1 to e<3, 1/e<1/2 to e>2, and exp(-16/15)>1/4 to exp(16/15)<4. The checker also proves 3<pi<4: pi>3 because sin(1/2)<1/2=sin(pi/6), and pi<4 because cos(1)=2cos(1/2)^2-1>0 has square below 1/2=cos(pi/4)^2. Bernoulli's inequality and the elementary sin/cos/tan inequalities are analytic facts, not numerical inputs.

## 7. Remaining gap and diagnostic evidence

The improved uniform tail bound controls n>=622080q^3. For q>=21 the remaining sizes are not resolved here. A much sharper remainder bound valid at the remaining sizes, or a comparison of the complete hypercube-walk expression, remains needed for an all-q, all-n theorem. Positive occupancy probabilities alone do not control the alternating odd-d energy sum. A coefficientwise positivity argument cannot be inferred from them.

The separate diagnostic computes principal stationary schedules at 80 decimal digits for every q=3,...,40 and every n=1,...,200. It records no ratio nu/V_q>=1. These are non-certified floating-point results, explicitly excluded from the proof. At q=31 the largest sampled ratio occurs at n=22, whereas at q=30 it occurs at n=200; finite energy need not increase with n over this sampled range. No monotonicity-in-n argument is used in the proofs.

No p>=2 result is claimed, and no depth-two computation was undertaken.

### 7.1 What the q-scaling diagnostic establishes, and what it does not

`checks/scaling_diagnostic.py` uses 80-digit mpmath arithmetic at q in {10,20,40,60,100} and n in {1,q,floor(q^2/10),floor(q^2/2),q^2,2q^2,5q^2,q^3}. Its output is `data/scaling_diagnostic.json`. It records the energy ratio, the first five odd-support probabilities, individual d=1,2,3 exponent corrections, the imaginary and absolute M_q ratios where n>=q, and the M_{q-2} imaginary ratio. These are exploratory values, never certificate inputs. In particular neither |M_j(w)|<=|M_j(0)| nor monotonicity of the finite energy is assumed.

The observations below are sketches: they explain the diagnostic data, are not proved here in full, and are not used in Theorems 1 or 2.

*Sketch (Poisson occupancy limit).* For n=floor(xq^2), fixed x>0, the number of colliding pairs of throws should converge in distribution to Poisson(1/(2x)). Its fixed factorial moments tend to (1/(2x))^k: disjoint pairs supply the leading contribution, whereas pair configurations sharing vertices have fewer free labels and are lower order. The probability of any triple occupancy is bounded by binomial(q,3)/n^2 and tends to zero. On the complement of that event, j=q-2K, where K is the number of colliding pairs. This suggests that for each fixed k,

\[
 P_{q,q-2k}(1/n)\longrightarrow e^{-1/(2x)}\frac{(1/(2x))^k}{k!}.
\]

This explains the loss of mass from j=q. It does not imply a comparable loss of energy: adjacent M_j can be nearly equal.

*Sketch (optimizer asymptotics).* Write tau_q=q theta_q. Section 6.2 proves 1/4<tau_q<pi/2. With A=tan(tau_q/q), the stationary equations give

\[
 e^{-t}=A^2(qt-1),\qquad B=(qt-1)A.
\]

Since tau_q is bounded, a bounded subsequence of t would make the first right side tend to zero while its left side stays positive. Thus t tends to infinity. Now A=(tau_q/q)(1+O(q^{-2})), so B tends to infinity; arctan(B)=(1-1/q)tau_q implies tau_q tends to pi/2. Therefore

\[
 \frac{q e^{-t_q}}{t_q}\longrightarrow\frac{\pi^2}{4},\quad
 t_q+\log t_q=\log q+\log(4/\pi^2)+o(1),\quad
 \frac{c_1}{V_q}\sim-\frac{\pi^2}{8}q t_q.
\]

The last identity follows by substitution in (6.1), since u=1/(qt) and D tends to one. In particular the asymptotic first-order slope grows like q log(q), not q^2. Also qas tends to pi/2, while qa^2s^2 tends to zero. The relevant absolute binomial weights for fixed d involve (qas)^d/d!, not powers of qa^2s^2.

For fixed d and x, the exact exponent polynomial gives

\[
 \log\frac{E_d(1/n)}{a^d}
 =\frac{t_q(q-1)d^2}{2n}+O(t_q/q^2)
 =\frac{t_qd^2}{2xq}+O(t_q/q^2).
\]

At w=0 the exact adjacent-support identity in Section 6 is

\[
 \frac{\operatorname{Im}M_{q-2}(0)}{\operatorname{Im}M_q(0)}
 =\frac{1-2u}{D}=1-\frac{(1+z)u}{D}.
\]

Thus an O(1) loss of two-site supports need change the relative energy by only O(1/(qt)). This explains why the Poisson occupancy limit and an energy ratio tending to one are compatible. The d^2 exponent correction acts on an alternating sum; its sign cannot be inferred by comparing its individual positive exponentials.

Combining these observations with the first derivative suggests the fixed-x energy expansion

\[
 \nu_{q,\lfloor xq^2\rfloor}/V_q
 \mathrel{\text{formally}}=1-\frac{\pi^2}{8x}\frac{t_q}{q}
 +o(t_q/q).
\]

This displayed energy expansion is a diagnostic prediction, not a theorem proved by this bundle. Establishing uniform summation errors and explicit finite-q cutoffs for the whole intermediate window is still required. Even a proved asymptotic at each fixed x would not by itself cover x tending to zero or infinity with q. No finite Q_0 with an all-n theorem for every q>=Q_0 has been obtained.

## 8. Provenance

Primary source: Khan, Boulebnane, Larson and Shaydulin, arXiv:2612.19258v1, especially equations (1), (2), (5), (56), (57) and Supplement S4. The arXiv HTML version 1 was read in full; `data/provenance.json` records SHA-256 hashes of the snapshots used, which are not redistributed. `checks/CONVENTIONS.md` pins the normalization independently of the original report. The Gaussian calculation and the ordered-tuple counting above are written out explicitly. All verification commands are self-contained and require no network.

## AI-use statement

This work was carried out by AI agents under the supervision of Sohaib Ali, who directed the work, decided what to claim, and is responsible for the result. Gemini 4 Neon surveyed the catalogue and the literature and selected the problem. GPT-6.3 Astra pinned the conventions against the source, derived the formulas and proofs, and wrote the verification code and certificates. Claude Opus 5.5 carried out two independent adversarial audits, which led to the corrections incorporated here, and prepared the LaTeX manuscript and this release.
