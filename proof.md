# A mass-independent seven-equilibrium range for three Plummer spheres at separation at least √10 times the radius

**Shi Tianle** | Independent researcher

Research draft for [PC-91484](https://openrsi.foundation/openrsi-physics/commons/p/PC-091484/) | 30 December 2026

**Theorem.** Let three noncollinear fixed centers have arbitrary positive masses, common Plummer radius $h>0$ and shortest separation $d$. In the Newtonian model of the problem, with no extra field or rotation, there are at most **seven distinct real force equilibria** whenever

$$
0<h\le \frac{d}{\sqrt{10}}.
$$

Degenerate equilibria are counted once. At equality the bound of seven is attained for squared opposite sides $(20,21,22)$, corresponding masses $(22,21,20)$ and $h^2=2$. The number seven is sharp in this range. Optimality of the radius cutoff is open.

**Comparison and attribution.** [Xinglang Zhang and Zhiqing Cui, Sections 1–3](https://github.com/DelicateNorman/three-plummer-equilibria/blob/4a7a753e868e09f75d553d1c1a311823dbd15fca/proof.md) give finiteness, uniqueness of an equilibrium with positive semidefinite planar Hessian if it exists, and a mass-dependent small-radius theorem. [Zequn Xie, submission 15359](https://github.com/OpenRSI-Foundation/physics-commons/issues/15359), in the [pinned proof](https://github.com/zqxie77/physics-commons/blob/9e74f9cb451c251d2895cc50944304d6cf7751cb/solutions/zqxie77/PC-91484/submission/proof.md), gives the range $h\le d/4$. We use Xie's strategy of excluding two negative semidefinite equilibria by testing derivatives on their chord, and the index argument of those works.

The change is to constrain the total relative weight of the other two centers by using their common projection perpendicular to the line joining them. We propagate two convex bounds for this weight on a chord. A further directional estimate incorporates the minimum separation into a bound for the third derivative. This replaces the earlier trace propagation and derivative envelopes. The resulting radius range includes Xie's and is larger by a factor $4/\sqrt{10}$. The argument does not assume the conclusion of submission 15359.

**Status.** Partial result developed with OpenAI Codex. The arithmetic is reproducible below. The argument has not been independently reviewed or formally verified. The unrestricted conjecture remains unresolved in this draft.

## 1. Bounding the weight of the other two centers

Scale lengths by $h$. Now all separations are at least $\sqrt{10}$. Use the positive function $U$ whose gradient is the force, with

$$
R_i=1+|x-a_i|^2,\qquad A_i=m_i R_i^{-3/2},\qquad U=\sum_i m_i R_i^{-1/2}.
$$

Every equilibrium satisfies $\sum_i A_i(a_i-x)=0$, so is in the open triangle. We work in its plane. In a unit direction $e$ set $u_i=(x-a_i)\cdot e/\sqrt{R_i}$. Then

$$
U_{ee}=\sum_i A_i(3u_i^2-1),\qquad \Delta U=\sum_i A_i(1-3/R_i).
$$

We call an equilibrium with negative semidefinite planar Hessian an NS equilibrium. Its trace is nonpositive, so it lies in a closed disk of radius $\sqrt2$ about a center. These disks are disjoint. Label that center 1 and put

$$
t=|x-a_1|^2,\quad R=1+t,\quad s=\frac{2t-1}{R},\quad
\beta_j=A_j/A_1,\quad b=\sum_{j=2,3}\beta_j,\quad K=3\sum_{j=2,3}\beta_j/R_j .
$$

In particular $0<t\le2$. We claim that at every such equilibrium

$$
t<23/20,\qquad b\le B(t):=\min\left\{\frac9{10},\frac{437}{200}-\frac{11}{8}t\right\}. \tag{1}
$$

### 1.1 The radial and trace inequalities

Write $n=(x-a_1)/\sqrt t$, $v_j=(a_j-x)\cdot n$. The trace bound and $U_{nn}\le0$ give

$$
K\ge b+s-1,\qquad 3\sum_{j=2,3}\frac{\beta_j v_j^2}{R_j}\le b-s.
$$

The separation condition gives $11-t\le R_j+2\sqrt t\,v_j$. Multiply by $3\beta_j/R_j$ and sum. Cauchy–Schwarz followed by $2\sqrt{AB}\le A+B$ gives

$$
(11-t)K\le3b+2\sqrt{tK(b-s)}\le 4b-s+tK.
$$

It follows that

$$
s\le b\le V(t):=\frac{23-17t+2t^2}{(1+t)(7-2t)}. \tag{2}
$$

Here $V$ is strictly decreasing on $[0,2]$, since its derivative is $-6(4t^2-20t+39)/[(1+t)^2(7-2t)^2]$. The function $s$ increases. At $23/20$ we have $V<s$, proving the bound on $t$.

### 1.2 The line through the other centers

Take a unit direction $e$ parallel to $a_2-a_3$. The two vectors $a_j-x$ for $j=2,3$ have a common signed projection $\rho$ perpendicular to $e$. By equilibrium $b^2\rho^2\le t$. Each such vector has squared projection $R_j-1-\rho^2$ along $e$. Using the lower bound $-A_1$ for the first contribution to $U_{ee}$, we obtain

$$
0\ge U_{ee}/A_1\ge -1+2b-(1+\rho^2)K,\qquad
(2b-1)b^2\le (b^2+t)K .
$$

Combine this with $(11-2t)K\le4b-s$. For $0\le t\le1$ the result rules out $b\ge9/10$. In detail, it would require

$$
H=(11-2t)(2b-1)b^2-(4b-s)(b^2+t)\le0.
$$

Put $b=9/10+w,\ t=X/(1+X)$. The coefficients of $1000(1+X)^2(1+t)H$ in increasing powers of $X$ (rows) and $w$ (columns) are

$$
\begin{pmatrix}
3402&22140&36600&18000\\
6740&61700&104000&50000\\
442&29440&58600&28000
\end{pmatrix}.
$$

They are positive, including the leading row that gives the sign at $t=1$.

For $t\ge93/100$ we have $V(t)\le V(93/100)<9/10$. Also $V$ is convex on $[93/100,23/20]$. Its second derivative there has the sign of $265-234t+60t^2-8t^3$, positive by monotonicity and the right endpoint. At both endpoints $V(t)+11t/8<437/200$, so the same holds in between. For $t\le93/100$ the bound $b<9/10$ already implies the affine bound. This proves (1).

## 2. Passing to the chord

Suppose two NS equilibria lie in the same disk. For every point of their segment $t\le23/20$ by convexity. For $j=2,3$ write $k_j=\sqrt{R/R_j}$. Since $\sqrt{10}-\sqrt{23/20}>25/12$,

$$
k_j^2\le\frac{43/20}{1+(25/12)^2}<\frac{81}{200}. \tag{3}
$$

For any unit direction $e$, differentiation of $\beta_j=(m_j/m_1)(R/R_j)^{3/2}$ and completion of a square yield

$$
\begin{aligned}
\frac{R\,(\beta_j)_{ee}}{3\beta_j}
 &=1+u_1^2-6k_j u_1u_j+k_j^2(5u_j^2-1)\\
 &\ge1-\tfrac45 u_1^2-k_j^2\\
 &\ge1-\tfrac45\cdot\tfrac{23}{43}-\tfrac{81}{200}>0 .
\end{aligned}
$$

Thus $b$ and $b+11t/8$ are convex on the chord. Their endpoint bounds give **both inequalities in (1) throughout the segment**. For the local arguments below they also hold at an individual NS equilibrium without assuming a second one.

## 3. Directional test along the chord

Choose the orientation of $e$ so that $u_1\ge0$, and write $z=u_1^2$. Set

$$
p(u)=9u-15u^3,\quad q(u)=9-90u^2+105u^4,\quad P(z)=\sqrt z(9-15z).
$$

Direct differentiation gives

$$
\begin{aligned}
L_3&=\frac{\sqrt R}{A_1}U_{eee}=P(z)+\sum_{j=2,3}\beta_j k_jp(u_j),\\
L_4&=\frac R{A_1}U_{eeee}=q(\sqrt z)+\sum_{j=2,3}\beta_j k_j^2q(u_j).
\end{aligned}
$$

We prove two implications at points satisfying (1) and the separation condition.

* If $z\le1/16$, then $L_4>0$.
* If $z\ge1/16$ and $U_{ee}=0$, then $L_3>0$.

### 3.1 Small and middle projections

For $z\le1/16$, $q(\sqrt z)\ge9-90/16+105/256$. Since $q(u)\ge-72/7$,

$$
L_4\ge9-\frac{90}{16}+\frac{105}{256}
      -\frac9{10}\frac{81}{200}\frac{72}{7}>0.
$$

For $1/16\le z\le1/3$, concavity gives $P(z)\ge129/64$. For $u=u_j$ and $w=u^2\le3/5$ we have $p(u)^2\le36/5$ by differentiation. For $w\ge3/5$ use $1/R_j\le1-w$ and

$$
w(1-w)(15w-9)^2<2\qquad (3/5\le w\le1). \tag{4}
$$

The finite checks in Section 5 verify (4). Therefore $k_j^2 p(u_j)^2\le43/10$ in either case, by (3) and $R\le43/20$. This gives $L_3\ge129/64-(9/10)\sqrt{43/10}>0$.

### 3.2 A separation-dependent estimate for large projections

Now $z\ge1/3$. Write $a=(x-a_1)\cdot e=\sqrt{Rz}$, $y=\sqrt{t-a^2}$. In particular

$$
1/2\le t\le23/20,\qquad 0\le y^2\le(2t-1)/3\le13/30,\qquad y\le2/3.
$$

Set $A(t)=89/80+t/10$. We claim that for each $j=2,3$,

$$
\frac{|p(u_j)|}{\sqrt{R_j}}
 \le A(t)+\frac y3+\frac{3u_j^2-1}{2}. \tag{5}
$$

Let $u=|u_j|$. If $u^2\ge3/5$, the left side is at most $\sqrt2$ by (4) and the right side exceeds $\sqrt2$. Otherwise $p(u)\ge0$. The separation condition and $a\le\sqrt t\le(1+t)/2$ imply

$$
11-t\le R_j+2(au+y)\sqrt{R_j}
 \le R_j+2V\sqrt{R_j},\qquad V=(1+t)u/2+y.
$$

Consequently $X=1/\sqrt{R_j}$ satisfies

$$
(11-t)X^2-2VX-1\le0,\qquad
X\le X_*=\frac{V+\sqrt{V^2+11-t}}{11-t}.
$$

For fixed $u$, $X_*$ is convex in each of $t,y$ separately on the rectangle $[1/2,23/20]\times[0,2/3]$. Indeed, put $g=(11-t)^{-1/2}$ and write $X_*=g\,[gV+\sqrt{1+(gV)^2}]$. In either variable, products of nonnegative increasing convex functions are convex, and $x+\sqrt{1+x^2}$ is increasing and convex for $x\ge0$.

It suffices to show $p(u)X_*<C$ at the four corners, where $C=A(t)+y/3+(3u^2-1)/2$. The difference $p(u)X_*-C$ attains its maximum at a corner by successive one-variable convexity. As $C>0$, the corner check follows from

$$
(11-t)C^2-2VCp(u)-p(u)^2>0\qquad(0\le u\le4/5). \tag{6}
$$

Section 5 checks this polynomial on an interval containing $[0,\sqrt{3/5}]$. This proves (5).

### 3.3 Paying for the projection term at a zero of the second derivative

If $U_{ee}=0$ then $\sum_{j=2,3}\beta_j(3u_j^2-1)=1-3z$. By (5),

$$
\frac{L_3}{\sqrt R}\ge F(t,y)-B(t)[A(t)+y/3],\qquad
F(t,y)=\frac{P(z)}{\sqrt R}+\frac{3z-1}{2}.
$$

It remains to check strict positivity. First,

$$
F(t,y)=\frac{\sqrt{t-y^2}(9-6t+15y^2)}{R^2}
       +\frac{2t-1-3y^2}{2R}.
$$

Here $\sqrt{t-y^2}\ge\sqrt{R/3}\ge(3/4)\sqrt t$ and $9-6t+15y^2\le4R$. Subtracting $F(t,0)$ and using $\sqrt t-\sqrt{t-y^2}=y^2/(\sqrt t+\sqrt{t-y^2})$ gives

$$
F(t,y)-F(t,0)\ge y^2\left[\frac{15\sqrt t-16R/(7\sqrt t)}{R^2}
                                      -\frac{3}{2R}\right]\ge\frac32 y^2.
$$

The last step follows by squaring $210t-32R>21\sqrt t\,R(1+R)$, whose left side is positive on $[1/2,23/20]$. The polynomial after squaring is checked in Section 5. The final estimate needed is

$$
F(t,0)=\frac{\sqrt t(9-6t)}{R^2}+\frac{2t-1}{2R}
      >B(t)A(t)+\frac3{200}. \tag{7}
$$

Section 5 verifies it separately on the two pieces of $B(t)$. Together the estimates give

$$
\frac{L_3}{\sqrt R}>\frac3{200}+\frac32 y^2-\frac3{10}y
=\frac32(y-1/10)^2\ge0.
$$

This completes the directional test.

## 4. Counting points, including degeneracies

On a putative chord between two distinct NS equilibria in the same disk, take $e$ along the chord and let $G=U_{ee}$. The endpoints have $G\le0$ and $\int G=0$ by the vanishing of $U_e$ at both ends. An identically zero $G$ would violate one of the two directional tests. Thus $G$ attains a positive maximum at an interior point, where $U_{eeee}\le0$. The first test forces $z>1/16$ there.

Orient the chord from this point so that $a=(x-a_1)\cdot e>0$. Moving towards the corresponding endpoint, $a$ increases, $y$ stays fixed, and $z=a^2/(1+y^2+a^2)$ increases. At the first zero of $G$ the derivative $U_{eee}$ would have to be nonpositive. This violates the second test, even if the first zero is the endpoint. Thus each disk has at most one NS equilibrium.

We use two results of Zhang and Cui, Sections 1–2, valid for all allowed data. The zeros are isolated and there is at most one equilibrium with positive semidefinite planar Hessian (PS). There are at most three NS points by the preceding argument. Let $N$ count the union of these two sets and $Z$ the number with zero Hessian, so $N+Z\le4$.

For completeness, the index argument of Xie applies as follows. The sum of planar indices is one because the gradient points inward on a large circle. Every indefinite Hessian has index $-1$. A nonzero semidefinite Hessian gives index at most one in absolute value. Indeed choose coordinates with $U_{xx}\ne0$, and use $(v,y)=(U_x,y)$ locally as coordinates. In these coordinates the field has the form $(v,G(v,y))$. Deforming the second component to $G(0,y)$ by linear interpolation leaves the boundary of a small rectangle free of zeros. The absolute degree is then at most one by one-dimensional degree.

At a zero Hessian the trace equation gives $b=K+1-s\ge(2-t)/(1+t)$. Thus $b\le9/10$ forces $t\ge11/19$. In the radial direction $z=t/(1+t)>1/16$ and $U_{ee}=0$, so the second test gives $U_{eee}>0$. In particular the cubic Taylor term is nonzero. A component of the gradient has a nonzero homogeneous quadratic as leading term. On a centered circle of radius $\delta$, that component divided by $\delta^2$ converges in $C^2$ in angle to the quadratic restricted to the unit circle. Such a quadratic has at most four zeros counted with multiplicity, each at most double. On a sufficiently small circle the component has at most four zeros by monotonicity near simple zeros and strict curvature near double zeros. Each full winding of the nonzero field needs at least two zeros of that component, so the absolute index is at most two.

If $S$ counts the indefinite Hessians, the index sum gives $1\le N+Z-S$. Consequently the total number is at most $2N+Z-1\le7$. This proves the theorem subject only to the finite arithmetic below and the two cited general results.

## 5. Exact verification of the polynomial signs

Use **python verify.py** in this directory. The verifier needs only the Python 3 standard library. There is no floating-point tolerance. These tests certify the finite algebra and the example below. They do not formalize the entire argument.

For a polynomial $f$ of degree at most $n$ on $[l,h]$, expand

$$
(1+X)^n f\left(\frac{l+hX}{1+X}\right).
$$

Strict positivity of every power coefficient proves strict positivity on the closed interval. The upper endpoint uses the leading coefficient. The verifier recovers the coefficients from exact values at $X=0,1,\ldots,n$ by Newton interpolation. Equivalently, the monomial $x^j$ contributes $(l+hX)^j(1+X)^{n-j}$.

For (4) take the polynomial $2-w(1-w)(15w-9)^2$. For (6) take the displayed left side with the indicated fixed $t,y$. The two last polynomials used in Section 3.3 are

$$
\begin{aligned}
D(t)&=(210t-32R)^2-441tR^2(1+R)^2,\\
E(t)&=t(9-6t)^2-\left[R^2\left(B(t)A(t)+\frac3{200}\right)
                                -\frac{R(2t-1)}2\right]^2.
\end{aligned}
$$

Positivity of $E$ implies (7) since $\sqrt t(9-6t)>0$. The breakpoint of $B$ is $257/275$. Subdivide (4) at $4/5,9/10$ and each instance of (6) at $1/5,3/10,7/20,2/5$. No other subdivisions are needed. All minima below refer to the unscaled coefficients of the displayed substitution.

| Test | Degree bound | Coefficient entries | Minimum |
|---|---:|---:|---:|
| (4) on $[3/5,1]$ | 4 | 15 | $71/400$ |
| (6) at $(1/2,0)$ | 6 | 35 | $6209553/51200000$ |
| (6) at $(1/2,2/3)$ | 6 | 35 | $24724163/43200000$ |
| (6) at $(23/20,0)$ | 6 | 35 | $863073/16000000$ |
| (6) at $(23/20,2/3)$ | 6 | 35 | $108224113/1296000000$ |
| $D$ on $[1/2,23/20]$ | 5 | 6 | $4743/32$ |
| $E$ on $[1/2,257/275]$ | 6 | 7 | $17051399558716739/1081275024414062500$ |
| $E$ on $[257/275,23/20]$ | 8 | 9 | $17051399558716739/1081275024414062500$ |

## 6. Seven points at the new endpoint

Here we use the original unscaled lengths. Take opposite squared side lengths $(20,21,22)$, masses $(22,21,20)$ and $h^2=2$. These lengths form a nondegenerate triangle, $d^2=20$, so $h/d=1/\sqrt{10}$. The example has no reflection symmetry.

For barycentric coordinates $(x,y,z)$ with $z=1-x-y$, the three squared softened distances are

$$
\begin{aligned}
R_1&=22y^2+21z^2+23yz+2,\\
R_2&=22x^2+20z^2+21xz+2,\\
R_3&=21x^2+20y^2+19xy+2.
\end{aligned}
$$

In the open triangle the equilibrium equation is equivalent to the simultaneous vanishing of

$$
F=400x^2R_1^3-484z^2R_3^3,\qquad
G=400y^2R_2^3-441z^2R_3^3.
$$

This follows from $xR_1^{3/2}/22=yR_2^{3/2}/21=zR_3^{3/2}/20$, with all quantities positive. Take closed boxes of half-width $10^{-6}$ in each of $x,y$. Their centers, multiplied by $10^6$, are

$$
\begin{array}{rr}
27690&943504\\
31360&32078\\
214034&390190\\
350293&344308\\
361096&359305\\
377696&238632\\
949531&25021
\end{array}
$$

These boxes are disjoint and inside the open triangle. For each box with integer pair $(a,b)$, write $H(v,w)=(F,G)^T$ at $(x,y)=10^{-6}(a+v,b+w)$ for $-1\le v,w\le1$. Form the constant matrix $J$ with columns $H(1,0)-H(-1,0)$ and $H(0,1)-H(0,-1)$. The verifier checks $\det J\ne0$. Put $Y=(\det J)\operatorname{adj}(J)H$. This invertible change of outputs preserves the zeros. For each $\sigma=\pm1$, the two degree-at-most-eight polynomials

$$
\sigma Y_1(\sigma,w),\qquad \sigma Y_2(v,\sigma)
$$

have positive transformed coefficients on $[-1,1]$ by the test of Section 5. This is $7\cdot4\cdot9=252$ exact coefficient sign checks. The rectangle intermediate value theorem (Poincaré–Miranda) gives a zero in the interior of each box. Equivalently, on its boundary the transformed field can be deformed linearly to the identity without ever vanishing. The seven boxes and the upper bound prove exactly seven distinct equilibria.

This certificate concerns one example at equality. It does not exclude a larger sufficient radius.
