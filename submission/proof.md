---
title: "The leading strong-drive loss of fixed-phase qubit feedback"
author: "Xinglang Zhang and Zhiqing Cui"
date: "Physics Commons PC-3843"
---

# Results

In [PC-3843](https://openrsi.foundation/openrsi-physics/commons/p/PC-003843/) put $k=\kappa/\gamma$, $a=u_{\max}/\gamma$. Denote the locally maximizing policy's steady excitation by $P_{\rm loc}$ and the supremum over all policies of the question by $P_*$. As in our [earlier result](https://github.com/OpenRSI-Foundation/physics-commons/issues/9676) [1], write
$$
\begin{gathered}
 \alpha=\frac{1+k}{1+2k},\qquad \beta=\frac{1+k}2,\qquad
 r=\sqrt{1-y^2},\qquad p_+=\frac{1+r}2,\\
 A=r^2(p_+^2+k y^2/2),\quad n(y)=\exp\left(-\int_0^y\frac{\beta s}{A(s)}\,ds\right),\\
 Z_k=\int_{-1}^1 n/A,\qquad
 g(k)=Z_k^{-1}\int_{-1}^1 p_+ n/A,\qquad c_k=\lim_{y\uparrow1} n/r^{2\alpha}.
\end{gathered}
$$

**Theorem.** There is a positive, finite, continuous function $C(k)$, specified by a uniquely normalized planar equation below, such that as $a\to\infty$,
$$
 a^{\alpha+1/2}(g(k)-P_{\rm loc}(a,k))=C(k)+o(1)                    \tag{1}
$$
uniformly on each compact interval of $k\ge0$. For every sequence $k=k(a)\to0$, including $k\equiv0$,
$$
 a^{\alpha+1/2}(g(k)-P_*(a,k))\longrightarrow C(0).                 \tag{2}
$$
Thus the local policy is optimal through the first nonzero loss term in this regime. For instance if $k\log a\to\lambda<\infty$, both losses from $g(k)$ are asymptotic to $e^\lambda C(0)a^{-3/2}$. We also identify the limiting distribution and control in the angular region responsible for this loss for every sequence with $k\to0$ whose scaled loss tends to $C(0)$.

The earlier result [1] gives two-sided bounds up to constant factors, leaving open even the ratio of the two losses. This proof uses its stationary estimates. The comparison here does not resolve finite-drive optimality or equality of leading loss constants at fixed positive $k$. The weak-drive comparison of Qian [2] concerns a different limit. The fixed-phase feedback problem is motivated by O’Connor, Ma and Genoni [3].

**Definition of the constant.** In the $(X,Z)$ plane write $R=\sqrt{X^2+Z^2}$, $\zeta=Z/R$ away from zero and
$$
 D_k=\tfrac14\,\operatorname{diag}(1,1+2k),\qquad
 d_k(\zeta)=\tfrac14+\tfrac k2\zeta^2.
$$
There is a unique nonnegative locally finite measure $M_k$ satisfying
$$
 \int [D_k:\nabla^2 f+\operatorname{sign}(X)(X f_Z-Z f_X)]\,dM_k=0
                    \qquad (f\in C_c^\infty(\mathbb R^2)),         \tag{3}
$$
with the normalization
$$
 \lim_{S\to\infty}
 \frac{\displaystyle\int_{S\le R\le2S} d_k(\zeta)\,dM_k}
      {\displaystyle\int_S^{2S} R^{2\alpha-1}\,dR}
               =\frac{2c_k}{Z_k} .                               \tag{4}
$$
Either tie choice gives the same equation. Then
$$
 C(k)=\int (R-Z)\left(\frac12-\frac{k(1+\zeta)}{3+4k}\right)dM_k .   \tag{5}
$$
The measure includes the contributions of both poles of the uncontrolled coordinate.

# Inputs and uniform estimates

Use units $\gamma=1$. Write $(x,y,z)$ for the Bloch vector on the unit sphere, $p=(1+z)/2$, $v=-u/\gamma$ in the original units, and $w=v/a$. Local feedback is $w=\operatorname{sign}(x)$ off the tie. For any allowed policy let $\mu$ be any subsequential limit of its time-averaged joint state and control laws, and use brackets for its integrals. As in [1, Section 2], these probabilities integrate all smooth test generators to zero, and $\langle p\rangle$ is the limiting mean. For the local policy use its stationary law from [1, Section 6]. The drift is $(-\beta x-vz,-\beta y,-1-z+vx)$ and the covariance is
$$
 2p^2(I-\xi\xi^\top)+k(e_z-z\xi)(e_z-z\xi)^\top,\qquad \xi=(x,y,z).
$$

We detail the uniform versions of the estimates needed from [1, Sections 2–5]. Throughout take $k$ in a fixed compact interval and $a\ge1$. Put
$$
 B=r^2 p^2+k y^2 z^2/2,\quad G=\langle r-z\rangle .
$$
The $y$ marginal $m$ and its $B$-weighted measure $N(y)dy$ satisfy $N'=-\beta y m$ and $N\le\beta n$ with the continuous representative. In particular $\mu(r\le s)\le C_1 s^{2\alpha}$ for $0<s\le1$. With $D=A/r^2$, we have
$$
 n=c_k r^{2\alpha}(1+O(r)),\qquad d\log n/dr=\beta/(rD),
$$
uniformly, since $D$ is smooth and positive and $\beta/D(0)=2\alpha$ in the radius variable. This also proves continuity and strict positivity of $c_k,Z_k$ and continuity of $g$ by integration.

By [1, Section 3], with $\rho$ defined there,
$$
\begin{split}
 g(k)-\langle p\rangle&=\langle(r-z) J\rangle,\qquad
 J=\tfrac12-\tfrac{\rho(y)}2[r^2(p_++p)+ky^2(r+z)],\\
 0<c&\le J\le\tfrac12,\qquad
 J=\tfrac12-\frac{k(1+z/r)}{3+4k}+O(r) \quad (r\to0).             
\end{split}\tag{6}
$$
Indeed [1, Eq. (6)] gives $r\rho=2/(3+4k)+O(r)$ by substituting the preceding expansion of $n$ into the integral in the radius variable. In the interior $\rho$ varies continuously by its defining differential equation and integral, including at $y=0$. The strict positivity in [1] thus has a uniform margin.

For the local law, [1, Eq. (10)] with $0<s\le1/2$ gives
$$
 a\langle {\bf1}_{r\ge2s}(r-z)\rangle
       \le C_1\sqrt G\,s^{\alpha-3/2}.
$$
The constant is uniform since the uncontrolled coefficients are bounded and the dyadic sum of $r^{-3}$ on $r\ge s$ uses $3-2\alpha\ge1$. The omitted central part costs at most $C_1 s^{2\alpha+1}$. Taking $s=1/\sqrt a$ first for $a\ge4$ and then $s=S/(2\sqrt a)$ gives
$$
 G\le C_1 a^{-\alpha-1/2},\quad
 a^{\alpha+1/2}\langle {\bf1}_{\sqrt a r\ge S}(r-z)\rangle
       \le C_1 S^{-1/2}\qquad(S\ge1) .                             \tag{7}
$$
At $S=\sqrt a$ use $s=1/2$ and for larger $S$ the tail is zero. Increase constants for bounded $a$.

# Rescaling at both poles

Take a sequence $a\to\infty$, $k\to k_0\ge0$ and assume
$G\le C_2 a^{-\alpha-1/2}$. All exponents before passing to the limit are evaluated at the current $k$. This covers the local policy and by (6) every sequence with losses of that order. The unscaled marginals satisfy
$$
          m\ \Longrightarrow\ \frac{n(y)}{Z_{k_0} A(y)}\,dy,\qquad
          N(0)\longrightarrow 1/Z_{k_0}
$$
where the limiting coefficients use $k_0$. Indeed $A-B\le C_1 r(r-z)$, so any limiting marginal satisfies $(A m)'=-\beta y m$ at $k_0$, has no endpoint atoms by the uniform end bound and hence has this density by integration. Also $N(0)=\beta\langle|y|\rangle/2$ by the flux equation on the two halves.

Push $a^\alpha\mu$ forward by $(X,Z,w)=(\sqrt a\,x,\sqrt a\,z,w)$. On disks $R\le S$ the masses are bounded by $C_1 S^{2\alpha}$, so pass to a vague subsequential limit. Denote its planar marginal by $M$. Write $\bar w$ for the conditional mean of $w$. There is no atom at the origin. Testing with $f(X,Z)$ and dividing the generator by $a$ gives
$$
        \int [D_{k_0}:\nabla^2 f+\bar w(X f_Z-Z f_X)]\,dM=0 .         \tag{8}
$$
The coefficients before disintegrating converge uniformly on compact sets, including the control variable. Equations (6) and positivity give
$$
 \liminf a^{\alpha+1/2}(g(k)-\langle p\rangle)
 \ \ge\ \int (R-Z)\left(\frac12-\frac{k_0(1+\zeta)}{3+4k_0}\right)dM . \tag{9}
$$
Here and below this refers to the extracted subsequence. For the local law (7) gives equality and convergence by tail control.

To verify (4), the integrated flux equation on the positive half reads
$$
 \frac{N(y)}{n(y)}=N(0)-\int_{0<t<y}
            \frac{\beta t(A-B)}{A(t)n(t)}\,d\mu ,
$$
with $t$ denoting the $y$ coordinate. The negative half gives the reflected formula. Since $A-B\le C_1(r^2+kr)(r-z)$,
$$
 \left|N/n-N(0)\right|
        \le C_3 (r^{-2\alpha}+k r^{-2\alpha-1})G .                 \tag{10}
$$
On $S\le\sqrt a\,r\le2S$ for fixed $S>0$ the right side is bounded by
$C_4(a^{-1/2}S^{-2\alpha}+k S^{-2\alpha-1})$. The prelimit measure weighted by $B/r^2$ has radial marginal obtained from both halves by
$$
  a^\alpha\frac{N(y)}{r^2}\,|dy|
      =\frac{N(y)}{n(y)}\frac{n(y)}{r^{2\alpha}}
          \frac{R^{2\alpha-1}}{|y|}\,dR .
$$
The weight converges uniformly on this annulus to $d_{k_0}(\zeta)$. Passing first at fixed $S$ and then sending $S$ to infinity proves (4) at $k_0$. There is no boundary mass by the regularity argument below. If $k_0=0$, (10) gives the stronger identity
$$
             M_R(dR)=(8c_0/Z_0)R\,dR                               \tag{11}
$$
on every compact subinterval of $R>0$, by using continuous radial tests. In particular all limits are nonzero.

# Regularity and uniqueness of the planar law

We provide details for (8), since the control need only be measurable. A locally finite nonnegative solution of
$\operatorname{div}(D\nabla M-bM)=0$ with constant positive definite $D$ and locally bounded drift has a continuous locally $H^1$ density, strictly positive if nonzero.

To see this, transform linearly to $D=I$. For a smooth compact cutoff $\chi$, the Laplacian of $\chi M$ is the divergence of $(\chi b+2\nabla\chi)M$ plus $(-\nabla\chi\cdot b-\Delta\chi)M$. Convolving with the planar logarithmic fundamental solution yields the density up to a smooth harmonic summand. Both kernels (the logarithm and its first gradient) are locally in $L^{3/2}$. First obtain a local $L^{3/2}$ density from the measures, then $L^3$ by Young's inequality with a new cutoff, then continuity by translation continuity of the kernels in $L^{3/2}$. Now all sources before differentiation are locally in $L^2$. The same cutoff equation in Fourier variables gives a square-integrable gradient by dividing by the squared frequency above frequency one and using Plancherel. Finally the circular mean $m(s)$ of the density about any center satisfies $|m'(s)|\le C m(s)$ locally. Indeed the integral of the normal derivative on a circle equals the outward flux of $bM$ for almost every radius, by radial tests, or by smoothing both sides and using $|(bM)*\varphi|\le C M*\varphi$ for nonnegative mollifiers. In the latter proof the integrated two-sided bounds pass by continuity. A zero therefore forces vanishing on a neighborhood and hence everywhere.

For the local law this regularity excludes mass on $X=0$, so $\bar w=\operatorname{sign}X$ almost everywhere in (8). For uniqueness of (3)–(4) suppose that $m_1,m_2$ are two such densities at $k_0=k$. Put $m=m_1+m_2$, $h=m_1/m$ and write $\mathcal L$ for the operator of (3). Then
$$
       2\int\chi\,\nabla h^\top D_k\nabla h\,m
                     =\int h^2(\mathcal L\chi)m                   \tag{12}
$$
for smooth compactly supported $\chi$. In fact the currents $J=D_k\nabla m-bm$ and $hJ+mD_k\nabla h$ are divergence free. Test the second with $2h\chi$ and the first with $h^2\chi$, subtract and integrate by parts. These tests are legal by local $H^1$ regularity and strict positivity.

For $k>0$ take a smooth nonnegative radial cutoff equal to one up to radius $S$ and zero beyond $2S$. Its angular drift vanishes and $\mathcal L\chi=O(S^{-2})$ on the annulus. Equation (4) makes the right-hand side $O(S^{2\alpha-2})=o(1)$. At $k=0$ use $\chi=\eta(\log R/\log S)$ for $S>2$, with $\eta=1$ up to one and zero above two. Here $\mathcal L\chi=O(R^{-2}/\log^2 S)$ on $[S,S^2]$, with total cost $O(1/\log S)$ by dyadic summation of (4). Thus $h$ is constant, and the normalization fixes it. This proves uniqueness.

For every $k$ existence follows by applying the compactness argument at that fixed ratio to the local stationary laws. The integral (5) is finite by (7) and positive by positivity of the density and the bracket. Along every sequence $k\to k_0$ and $a\to\infty$ the scaled local loss converges to $C(k_0)$ by uniqueness and (9). To see continuity, given $k_j\to k_0$ choose $a_j\ge j$ making the scaled local loss at $k_j$ differ from $C(k_j)$ by at most $1/j$, possible by fixed-parameter convergence. This proves continuity and hence (1) by compactness.

# Angular comparison and optimality at vanishing monitoring ratio

Take $k_0=0$ in (8). Write $t=\log R$ and fold to $0\le\theta\le\pi$ by $Z=R\cos\theta$, $|X|=R\sin\theta$. By (11) the folded measure is
$$
            (8c_0/Z_0)e^{2t}\,dt\,f(t,\theta)\,d\theta,\qquad
             \int_0^\pi f(t,\theta)\,d\theta=1.
$$
Here $f$ is continuous and locally $H^1$ including at the two radial edges in every bounded strip, by reflection and addition of the two densities. The angular velocity is the conditional average $v$ of $-w\operatorname{sign}X$, so $v\ge-1$ and the local law gives $v=-1$. For smooth folded tests $\phi$ compactly supported in $t$ and constant in $\theta$ near either edge, (8) becomes
$$
         \int f(\phi_{tt}+\phi_{\theta\theta}+4e^{2t}v\phi_\theta)
                           \,dt\,d\theta=0 .                      \tag{13}
$$
Indeed the Laplacian contributes $e^{-2t}(\partial_t^2+\partial_\theta^2)$, cancelling the radial weight.

Let $F(t,\theta)=\int_0^\theta f(t,s)\,ds$ and denote the local counterpart by $F_0$. For an arbitrary smooth test $h$ compactly supported in the open strip, set $\phi=\int_0^\theta h(t,s)\,ds$ in (13). Integrating by parts, using $F(t,\pi)=1$ and compact support in $t$, gives in distributions
$$
 (\partial_t^2+\partial_\theta^2+4e^{2t}\partial_\theta)F
        =4e^{2t}(1+v) f\ge0 .                                     \tag{14}
$$
The right-hand side is zero for $F_0$. The bounded difference $F-F_0$ vanishes at $\theta=0,\pi$. It is nonpositive everywhere. Indeed subtract $\varepsilon(1+\pi^2+t^2/2-\theta^2)$ whose operator value is strictly negative. The positive part of the result is supported in a compact interior rectangle. Test the distributional inequality against this positive part by $H^1$ approximation. The first-order term integrates to zero as a $\theta$ derivative, so its squared gradient has integral zero. Let $\varepsilon\downarrow0$.

The conditional expectation of $1-\cos\theta$ equals $\int_0^\pi(1-F)\sin\theta\,d\theta$. Thus the right side of (9) is at least its local value $C(0)$. In particular
$$
 C(0)=\frac{4c_0}{Z_0}
        \int_{\mathbb R} e^{3t}\int_0^\pi(1-F_0(t,\theta))
                                      \sin\theta\,d\theta\,dt .
$$
To prove (2), along any sequence choose policies within $o(a^{-\alpha-1/2})$ of the supremum. The local upper bound for their losses and (6) ensure the required bound on $G$. Each subsequence admits a further limit as above, giving the lower bound, while (1) gives the upper bound.

Finally suppose the scaled loss tends to $C(0)$. Equality of the cost integrals forces $F=F_0$ by continuity and pointwise ordering. By (14) the angular velocity must equal $-1$ almost everywhere. Since $|w|\le1$, the control itself equals $\operatorname{sign}X$ almost surely in every joint limit. Uniqueness in (3)–(4) now gives the full planar marginal $M_0$. Thus the rescaled joint occupation measures converge vaguely to $M_0(dX\,dZ)\delta_{\operatorname{sign}X}(dw)$, for any choice of the time-averaged limits defining them.

# References

1. X. Zhang and Z. Cui, [A strict ceiling and a sharp strong-drive exponent for fixed-phase qubit feedback](https://github.com/DelicateNorman/pc-3843/blob/f7ec32b9628c350158a5d0814c4ca48c2b88ffe1/submission/proof.md), [submission 9676](https://github.com/OpenRSI-Foundation/physics-commons/issues/9676), Sections 2–6.
2. Q. Qian, [Local bang-bang excitation is optimal to every algebraic order at weak fixed-phase drive](https://github.com/QingyunQian/OpenProblemHunter/blob/76fb43607b19cd60a4cdf730921dc6ad11d0d5ab/problems/PC-003843-result/proof.md), [submission 6765](https://github.com/OpenRSI-Foundation/physics-commons/issues/6765).
3. E. O'Connor, H. Ma and M. G. Genoni, [Bounding fidelity in quantum feedback control: theory and applications to Dicke state preparation](https://arxiv.org/abs/2503.19151v2), Section V.
