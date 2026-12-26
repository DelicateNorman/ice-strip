# Can widening a floating strip turn off an odd edge wave?

**Deep water, a free elastic strip and a threshold test with convergent bounds**

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Equal contributions / 26 December 2026 / Newly posed problem

## 1. Question and results

Take an infinitely long floating elastic strip of half-width $a$ on otherwise open deep water. Use the reciprocal of a fixed positive alongshore wavenumber as unit of length. Write $I=(-a,a)$. Allow the surface displacement $w$ to jump at the edges:
$$
 w\in L^2(\mathbb R),\qquad w|_I\in H^2(I).
$$
All functions can be real. Write $H$ for the whole-line Fourier multiplier $(1+k^2)^{-1/2}$, and take $p>0$, $0<\nu\le1/2$, $0\le\eta<1$. Define
$$
 \begin{aligned}
 P_\nu(w)&=\int_I\left[(w''-\nu w)^2+
        2(1-\nu)(w')^2+(1-\nu^2)w^2\right]dx,\\
 E(w)&=\|w\|_2^2+pP_\nu(w),\\
 M(w)&=\langle w,Hw\rangle+p(1-\eta)\|w\|_{L^2(I)}^2 .
 \end{aligned}
$$
A guided mode here is a nonzero solution of the polarized weak equation $E(w,v)=\lambda M(w,v)$ for every admissible $v$, with $0<\lambda<1$. The number 1 is the open-water radiation threshold. Count an odd mode only when $w(-x)=-w(x)$. No solution right at threshold is counted.

**Question.** For fixed $p,\nu$ and **positive** detuning $0<\eta<1$, does existence of an odd guided mode at $a_1$ imply existence at every $a_2>a_1$? The frequency is allowed to adjust. Other parameters do not change with width.

**Results for review.** There is at most one odd mode counting multiplicity. We prove a single onset for the full nonlocal problem when $\eta=0$, derive its soft-plate asymptotic, and prove persistence for all sufficiently small positive detunings at each fixed $p,\nu$. We give converging finite tests for arbitrary detuning. The unrestricted positive-detuning question remains unresolved.

\newpage

## 2. Connection with the water-wave model

Use the linear, inviscid, infinite-depth, zero-draft model in Porter [1, (1)–(7)], with a Kirchhoff–Love plate. Let $\ell>0$ be dimensional alongshore wavenumber, $K=\omega^2/g_{\rm grav}$ the open-water wavenumber, $\beta$ the bending stiffness divided by water specific weight, and $\delta$ the mass per area divided by water density. With lengths scaled by $1/\ell$ the parameters in Section 1 are
$$
 p=\beta\ell^4,\quad p(1-\eta)=\delta\ell,\quad
 \lambda=K/\ell,\quad a=\ell\,(\text{physical half-width}).
$$
In particular $\eta=0$ is the crossing $\ell=(\delta/\beta)^{1/3}$, where the open water and a fully covered ocean have the same radiation threshold. This is a statement about the two uniform media, not the actual guided frequency. The covered-ocean squared frequency in scaled units at transverse wavenumber $k$ is
$$
 \frac{1+p(1+k^2)^2}{(1+k^2)^{-1/2}+p(1-\eta)}\ge1 .
$$

Use a velocity potential with the oscillatory alongshore and time factors removed, and let $w$ be its scaled vertical derivative at the surface (proportional to displacement). In Fourier variables in $x$, the solution decaying into $z<0$ is
$$
 \widehat\phi(k,z)=\widehat w(k)(1+k^2)^{-1/2}\exp(z\sqrt{1+k^2}).
$$
Thus $\phi(\cdot,0)=Hw$ and the integrated fluid energy per alongshore length is finite for our functions. Outside the strip the equation is $w=\lambda Hw$. Inside it is
$$
 [1+p(\partial_x^2-1)^2]w=\lambda\left[Hw+p(1-\eta)w\right].
$$
Twice integrating the plate form gives the natural edge conditions from within:
$$
            w''-\nu w=0,\qquad w'''-(2-\nu)w'=0 .
$$
Conversely the weak equation gives the interior equation in distributions. Its fourth derivative belongs to $L^2(I)$, giving $H^4(I)$ regularity and these traces. No matching of the two one-sided values of $w$ is imposed. The jump convention matters also for the reduction below.

Porter's numerical discussion for a strip uses $\ell>K$ and $K<(\delta/\beta)^{1/3}$. The present question uses the same physical equations but varies the width at **fixed** $\ell$; it does not impose the latter restriction on the eigenfrequency.

\newpage

## 3. A variational test and a single edge

Set $A(w)=\langle w,(1-H)w\rangle$. Integration by parts on the plate alone gives
$$
 Q(w)=E(w)-M(w)=A(w)+p\left\{\int_I
 [ (w'')^2+2(w')^2+\eta w^2 ]\,dx-2\nu[w'w]_{-a}^{a}\right\}. \tag{1}
$$
In either parity the boundary term is $-4p\nu w'(a)w(a)$. Suppressing the single trace $w(a)$ makes $Q$ nonnegative. Consequently each parity has negative index at most one. Since the problem commutes with reflection, this limits guided modes to one per parity: different eigenvalues give $M$-orthogonal modes and their span is negative for $Q$.

**Existence iff some $Q<0$ in that parity.** A negative trial gives $\lambda_*=\inf E/M<1$ with $\lambda_*>0$ since $M\le(1+p)\|w\|^2$. On an $M=1$ minimizing sequence $E$ bounds the Hilbert norm given by the whole-line $L^2$ norm and the plate $H^2$ norm. Pass to a weak limit. Then $E-\lambda_*M=Q+(1-\lambda_*)M$ is weakly lower semicontinuous by (1): the traces are continuous linear functionals and the other terms are nonnegative quadratic forms. The limit cannot be zero because otherwise the boundary term would tend to zero while $(1-\lambda_*)M=1-\lambda_*$ on the sequence. The limit therefore attains the infimum and supplies the eigenmode. Testing against the other parity is automatic.

**At matching, $\eta=0$.** There is always an even mode. Take an even smooth compact cutoff equal to one on a growing neighborhood of $I$, scaled from a fixed function on length $L$. Its $A$ is $O(1/L)$ since $1-(1+k^2)^{-1/2}\le k^2/2$. Add $\epsilon$ times a fixed even smooth bump with positive derivative at $a$. In the limit the cross term for $A$ vanishes by Cauchy–Schwarz. The plate part has a strictly negative linear term from the edge, whereas the interior derivatives cost only $O(\epsilon^2)$. Take $\epsilon>0$ small and then $L$ large.

The same proof gives exactly one guided mode for a single plated half-line $x>0$ at matching, without a parity constraint. Use the cutoff flat near zero, a bump with **negative** derivative at zero and the trace term $+2p\nu w'(0)w(0)$. The same weak-limit argument works on the half-line; the trace product at infinity vanishes because both factors belong to $H^1$ there. This is in contrast to the negative numerical search reported in the closing paragraph of [1]. Our assertion is for the idealized weak model above. The single-edge result is not needed for the matched-strip proof.

\newpage

## 4. Eliminating open water at the threshold

For an odd $w$ write $g=w'|_{(0,a)}$. Every $g\in H^1(0,a)$ is admissible: on the plate take the odd extension of $w(x)=\int_0^x g(s)\,ds$. Put
$$
 Jg=\int_0^a g,\quad eg=g(a),\quad D=-\partial_x^2
 \quad\text{with Neumann at zero and Dirichlet at }a .
$$
Then $\langle g,D^{-1}g\rangle$ is the integral of $w^2$ on $(0,a)$ since $(D^{-1}g)'(x)=-\int_0^x g$.

Define $Y$ by its quadratic form on functions $u\in H^1(0,a)$ vanishing at $a$. Extend evenly and then by zero past the strip, writing $u_0$ for this extension. With the unitary Fourier transform,
$$
 \langle u,Yu\rangle=\tfrac12\int_\mathbb R
 (1+k^2+\sqrt{1+k^2})|\widehat{u_0}(k)|^2\,dk .
$$
This is the zero-extension form of a whole-line multiplier, not a spectral square root on the interval. Its form is coercive; in form order $2+D\le Y\le 2+(3/2)D$.

**Claim.** The infimum of $A(w)$ over odd $L^2$ extensions of the given plate values is $2\langle g,Y^{-1}g\rangle$. Attainment at threshold is not needed.

Indeed, put $b(k)=1-(1+k^2)^{-1/2}$. The infimum is the squared distance of one extension from the exterior subspace in the norm $\|\sqrt b\,\widehat w\|_2$, allowing closure. The image of all odd functions is dense in the odd Fourier space since $b>0$ almost everywhere. For a vector perpendicular to exterior variations, multiplication by $\sqrt b$ and inverse transform gives an odd $L^2$ function supported on the closed strip. Such a function is $-u_0'$ as above: take its negative primitive from $-a$, which also vanishes at $a$. Conversely every such derivative gives a perpendicular vector by division in Fourier space by $\sqrt b$, since
$$
 k^2/b(k)=1+k^2+\sqrt{1+k^2}.
$$
Its squared norm is $2\langle u,Yu\rangle$ and its pairing with the extension is $2\langle g,u\rangle$. Taking the supremum of twice the pairing minus the squared norm proves the claim. The exterior variations used here are exactly those allowed by the absence of displacement matching.

\newpage

## 5. A scalar test and the critical trace ratio

With $\gamma=1/p$ define the positive form on $H^1(0,a)$
$$
 B(g)=\int_0^a(g'^2+2g^2)+\gamma\langle g,Y^{-1}g\rangle+
                 \eta\langle g,D^{-1}g\rangle .
$$
The infimum of $Q/(2p)$ for given $g$ is $B(g)-2\nu(eg)(Jg)$. Write $C_{ij}$ for the Gram matrix of the two functionals $J,e$ in the dual of this form space: solve $B(g_i,v)=f_i(v)$ for $f_1=J,f_2=e$ and put $C_{ij}=f_j(g_i)$. Then the exact odd-mode test is
$$
             S(a)=\nu(C_{12}+\sqrt{C_{11} C_{22}})>1 . \tag{2}
$$
Indeed the nonzero eigenvalues of the symmetric rank-two form $2\nu(eg)(Jg)$ relative to $B$ are $\nu(C_{12}\pm\sqrt{C_{11} C_{22}})$, one positive and one negative by independence. Equality in (2) with the strict sign replaced by equality does not give a subthreshold mode.

For $B_0(g)=\int(g'^2+2g^2)$ the entries in order $11,12,22$ are $a/2,1/2,\coth(\sqrt2 a)/\sqrt2$ by solving $-g''+2g$ with unit interior or boundary forcing. Replacing $B$ by $B_0$ increases the maximum quotient. Since $x\coth x$ is increasing on the positive axis, at $a\le6$ and $\nu\le1/2$ this upper bound on $S$ is below one (at 6 it is below 0.98). Also $\eta\ge\nu^2$ precludes a mode at every width by the squares in Section 1 applied to (1).

At a critical width with $S=1$ normalize a real null vector by $\nu Jg=1$. Put $t=\nu eg>0$. It solves
$$
 B(g,v)=t Jv+ev,\qquad t=\frac{\nu C_{22}}{1-\nu C_{12}} .
$$
Here $\nu C_{12}\le1/2$ by (2). Since $a>6$, comparison with $B_0$ gives $C_{22}\le\coth(6\sqrt2)/\sqrt2<0.71$, hence $0<t<0.71$.

The entries vary continuously with all positive parameters and smoothly with width. For example, rescale to a fixed interval. The multiplier form for $Y$ and its first two log-width derivatives are bounded on $H^1$ locally uniformly; invert using coercivity. The same argument works at $\eta=0$.

\newpage

## 6. One crossing at matching: reduction to a local system

We now fix $\eta=0$. For large $a$ the score exceeds one by comparison from below using the larger form $\int(g'^2+(2+\gamma/2)g^2)$, whose integral functional has squared dual norm $a/(2+\gamma/2)$ and whose edge functional has squared dual norm tending to a positive constant. It suffices to prove that $S'(a)>0$ at every equality in (2). A continuous differentiable function that crosses strictly upwards at every zero of $S-1$ cannot cross twice.

At equality put $u=Y^{-1}g$. Dilate $g$ to $g(x/s)$ on $(0,sa)$ and divide the threshold form by $s$. The product $2\nu(eg)(Jg)$ after this division is constant. Differentiating $B/s$ at $s=1$ with respect to $\ln s$ gives
$$
 -2\|g'\|^2+
 \frac{\gamma}{2}\int_\mathbb R k^2(2+1/\sqrt{1+k^2})|\widehat{u_0}|^2\,dk
 \ \le\ -2\|g'\|^2+3\gamma\|u'\|^2 .
$$
This follows by replacing $k$ by $k/s$ in the multiplier and differentiating the inverse. If the result is strictly negative the quotient on this trial function has positive derivative. Since the optimized quotient is differentiable and touches it from above, $S'(a)>0$.

Compare $Y$ with $Y_c=2+d D$, $d=5/4$. Let $g_c,u_c$ solve the same forced problem of Section 5 with the same $t$, but using $Y_c$. For $h=g-g_c$, $v=u-u_c$, subtracting the equations and testing by $h$ and $\gamma v$ yields
$$
 B_0(h)+\gamma\langle v,Y_c v\rangle
 =-\gamma\langle v,(Y-Y_c)u\rangle
 \le (\gamma/4)\|v'\|\|u'\|.
$$
Indeed the difference symbol is bounded in absolute value by $k^2/4$. Put $U=\sqrt{d\gamma}\|u'\|$. Then
$$
             \|h'\|^2+d\gamma\|v'\|^2\le U^2/25.
$$
The following estimate, proved next, suffices:
$$
            \|g_c'\|^2>\tfrac94 d\gamma\|u_c'\|^2. \tag{3}
$$
By the triangle inequality and Cauchy–Schwarz this gives $\|g'\|>(3/2-\sqrt{13}/10)U>(11/10)U$, and $(11/10)^2>3/(2d)$. This proves the necessary strict derivative sign.

\newpage

## 7. The local derivative estimate

Put $\omega_0=\sqrt{\gamma/d}$ (an auxiliary variable, not physical frequency), $r=\sqrt{4/d+\omega_0^2}$, $j=\sqrt{2+2/d+2r}$ and
$$
 M_c=\begin{pmatrix}2&\omega_0\\-\omega_0&2/d\end{pmatrix},\qquad
 R=(M_c+rI)/j,\quad s=(2/d+r)/j,\quad
 L=R/s=\begin{pmatrix}A&x\\-x&1\end{pmatrix}.
$$
Direct multiplication gives $R^2=M_c$. Here $s>5/4$ by $r\ge\sqrt{16/5}$ and monotonicity, $1\le A=(2+r)/(2/d+r)<9/8$, $0\le x=\omega_0/(2/d+r)<1$. In particular $\|L\|\le9/4$ and $\|\exp(-Ly)\|\le e^{-y}$ for $y\ge0$, from the symmetric part. All matrix norms below are Euclidean operator norms.

Let $z=(g_c',\sqrt{d\gamma}\,u_c')^t$. The forced local equations are $-g_c''+2g_c+\gamma u_c=t$, $2u_c-du_c''=g_c$, with zero derivatives at zero, $g_c'(a)=1,\ u_c(a)=0$. Consequently
$$
 z''=M_c z,\quad z(0)=0,\quad z_1(a)=1,\quad
 (\omega_0/2,1)z'(a)=-\omega_0 t/2 .
$$
In the variable $y=s(a-x_{\rm phys})$, write $b=sa>7.5$. First replace the center by infinity. The decaying solution is $z_\infty(y)=e^{-Ly}V$ with $V=(1,-\tau)^t$, where
$$
 \tau=\frac{\omega_0}{2+r}\left(1+\frac{t j}{r}\right).
$$
Indeed the edge derivative in physical coordinates is $sLV$; insert this into the last boundary equation.

**Half-line inequalities.** We claim
$$
 \tau^2<3/2,\qquad
 \int_0^\infty (z_{\infty,1}^2-\tfrac94 z_{\infty,2}^2)\,dy>1/20 . \tag{4}
$$
To compute the integral put $Z=\int_0^\infty z_\infty z_\infty^t\,dy$. Then $LZ+ZL^t=VV^t$. Section 8 verifies (4) uniformly, and Section 9 controls the finite endpoint. Since both component integrals have the same positive scaling factor on changing variables, this yields (3).

\newpage

## 8. Exact algebra for the half-line

Write $u_*=1/r$, $m=x^2$, $\tau=xP$. For this section only write $u=u_*$, so $0<u<0.56$ and
$$
 A=\frac{5+10u}{5+8u},\quad m=\frac{25-80u^2}{(5+8u)^2},
 \quad f=2u+\frac{18}5u^2,\quad P=\frac{1+t\sqrt f}{A}.
$$
Solving the two-by-two Lyapunov equation gives the diagonal entries $X/D_*,Y_*/D_*$ with
$$
 \begin{aligned}
 D_*&=2(A+1)(A+m),\\
 X&=A+1+2mP+m^2P^2+m,\\
 Y_*&=mP^2(A^2+A)-2AmP+m^2P^2+m .
 \end{aligned}
$$
The desired inequalities are $3/2-mP^2>0$ and $X-9Y_*/4-D_*/20>0$. Both are concave in $P$ since $m\ge0$. As $\sqrt f\le f+1/4$, it suffices to check
$$
 P=1/A,\qquad P=(1+(71/100)(f+1/4))/A .
$$

**Short polynomial certificate.** At each endpoint clear the positive denominator in each of the two displayed tests and call the numerator $N(u)$. For $n=\deg N$, both polynomials
$$
 N(v+1/3),\qquad (1+v)^n N\left(\frac{v}{3+3v}\right)
$$
have strictly positive coefficients. These charts cover $u\ge0$ for $v\ge0$. For reproduction, cancel common factors first and choose the denominator with positive constant term. The following are the degrees and smallest coefficients in the two charts with coprime integer normalization:

$$
\begin{array}{c|c|r|r}
 P &\text{test degree}&v+1/3 & v/(3+3v)\\\hline
 1/A &4&130760/27&275\\
 1/A &2&317/9&5\\
 (1+.71(f+.25))/A &9&4039426499765/2187&62678125\\
 (1+.71(f+.25))/A &6&2841702451/81&2269875
\end{array}
$$

The higher degree in each pair is the integral test. The accompanying symbolic script verifies the equation for $Z$ and the polynomial certificate. An independent rational calculation in 512 subintervals uses the actual endpoint $\sqrt f$ enclosed by integer roots, without the tangent bound. On the last subinterval it clips a negative lower bound for $m$ to zero. This proves (4).

\newpage

## 9. Reflection at the center

Write $E_y=e^{-Ly}$, $\epsilon=1/1600$. Since $b>7.5$, $\|E_b\|<\epsilon$; the exponential series through order 15 suffices to check this. The exact solution in the finite interval, with edge value $V_b=(1,-\tau_b)^t$, is
$$
 z_b(y)=(E_y-E_{2b-y})(I-E_{2b})^{-1}V_b,\qquad 0\le y\le b .
$$
Its physical edge derivative equals $sL_b V_b$ with
$$
 L_b=L(I+E_{2b})(I-E_{2b})^{-1},\qquad
 \|L_b-L\|\le\tfrac94\frac{2\epsilon^2}{1-\epsilon^2}<2\cdot10^{-6}.
$$
In the last boundary equation of Section 7 divide out $s$ and normalize the row $(\omega_0/2,1)$ by $1+\omega_0 x/2$. This normalized row has norm at most three: use $\omega_0\le4$ directly, and otherwise $x>1/2$. After multiplication by $L$ the second entry is exactly one. In replacing $L$ by $L_b$ the change in row norm is below $6\cdot10^{-6}$. Subtract the two scalar equations. Since $\|V\|<1.6$ by (4),
$$
 |\tau_b-\tau|\le\frac{6\cdot10^{-6}\cdot1.6}{1-6\cdot10^{-6}}<1/50000,
 \qquad \|V_b\|<1.6 .
$$

Extend $z_b$ by zero beyond $b$. Use $\|E_y\|\le e^{-y}$ separately for the first term, the reflected term and the missing tail. The resulting $L^2$ estimate is
$$
 \|z_b-z_\infty\|_2\le\frac1{\sqrt2}
 \left(1.6\frac{\epsilon^2+\epsilon}{1-\epsilon^2}
      +1/50000+1.6\epsilon\right)<1/500 .
$$
Thus the change in the signed integral in (4) is at most
$(9/4)(1/500)(3.2+1/500)<1/20$. Its sign stays positive, proving (3) and finishing the single-crossing proof.

In particular there is exactly one critical half-width $a_*(p,\nu)$ at matching, and the odd mode exists precisely for $a>a_*$. The estimates did not require the roots of the local characteristic polynomial to be distinct.

\newpage

## 10. Small positive detuning

For each fixed $p,\nu$ there is an $\eta_0>0$ such that for $0\le\eta<\eta_0$ the set of widths admitting an odd mode is again an open ray.

First, the half-line trial of Section 3 is compactly supported and strictly negative for (1) on a single edge at matching. Keep this trial fixed. Its negativity persists, with a uniform margin, for a small interval of $\eta$ by continuity. Place a reflected copy near the right edge of a wide strip, matching the plate side, and use its negative mirror near the left edge to obtain odd parity. At all sufficiently large $a$ the two supports are disjoint. Each local contribution is unchanged, and the cross pairing for $H$ tends to zero by the Riemann–Lebesgue lemma: the product of the Fourier transforms times the bounded symbol is integrable by Cauchy–Schwarz. This convergence is independent of $\eta$. Thus $S>1$ uniformly for those detunings and all $a$ above some fixed width.

Below $a=6$ we already have strict exclusion. On the intervening compact interval $S(a)-1$ at $\eta=0$ is bounded away from zero outside any small neighborhood of its unique zero. In a neighborhood of that zero $\partial_a S>0$ persists by Section 5 and the strict sign of Section 6. Shrinking the detuning range gives the result. This does not quantify a uniform $\eta_0$ across material parameters.

**Where monotonicity remains open.** For $\eta>0$ the new term
$$
 \eta\langle g,D^{-1}g\rangle=\eta\int_0^a\left|\int_0^x g\right|^2dx
$$
scales like $s^2$ after the division by length in Section 6. It adds a positive derivative, and the local system used for (3) also changes. A remote center may be important when the corresponding single edge is close to losing its mode.

The score $S$ itself need not be increasing. For example at $p=1/10,\eta=1/25,\nu=1/2$, Section 14 certifies $S(1/2)>0.405$ but $S(1)<0.357$. Both are below onset. The open question is whether an **existing** mode can be lost. Any example must have $a_1>6$ and $0<\eta<\nu^2$ by Section 5.

\newpage

## 11. The soft-plate limit at matching

For fixed $\nu$ and $\eta=0$, we obtain
$$
 a_*(p,\nu)\sim \frac{p^{-5/4}}{2\sqrt2\,\nu^2}\qquad(p\downarrow0). \tag{5}
$$
This is a dimensionless limit along the matched family. To prove it take $a=\lambda_0\gamma^{5/4}$ with $\lambda_0>0$ fixed and $\gamma=1/p\to\infty$.

Replace $Y$ by $b+dD$ temporarily, with $b,d>0$. In this section $b$ is a constant coefficient, not a width. Define
$$
 M_0=\begin{pmatrix}2&\gamma\\-1/d&b/d\end{pmatrix},\quad
 r=\sqrt{(2b+\gamma)/d},\quad j=\sqrt{2+b/d+2r},\quad
 R=(M_0+rI)/j,\quad T=R\tanh(aR).
$$
For forcing $sJ+te$ the vector $(g,u)^t$ solves $y''=M_0y-(s,0)^t$. Its constant particular solution is $s(b,1)^t/(2b+\gamma)$. Hence $y'(a)=T[y(a)-s(b,1)^t/(2b+\gamma)]$. Use $g'(a)=t,\ u(a)=0$ and integrate the differential equation once. The three entries of the comparison Gram matrix are
$$
 C_{22}=1/T_{11},\quad C_{12}=\frac{b+T_{12}/T_{11}}{2b+\gamma},\quad
 C_{11}=\frac{ba}{2b+\gamma}+\frac{d\gamma\det T}{T_{11}(2b+\gamma)^2}.
$$

For $1\le d\le3/2$ and $2\le b=O(\gamma^{1/4})$, $T$ may be replaced by $R$ with exponentially small error. Indeed conjugation by $\operatorname{diag}(1,\sqrt{d\gamma})$ makes the off-diagonals of $M_0$ skew, so the conjugated $R$ has symmetric part at least $(r/j)I$, with $r/j$ of order $\gamma^{1/4}$. The polynomial condition number of the conjugation is harmless.

Increasing the comparison multiplier increases the Gram matrix in form order. Bracket $Y$ by $2+D$ and $2+(3/2)D$. For both, $C_{11}\sim2a/\gamma$ and $C_{12}=O(\gamma^{-1/2})$. The difference of their $11$ entries is $O(\gamma^{-3/4})$ by cancellation of the identical first terms. Their $22$ entries are $O(\gamma^{-1/4})$. Positivity of the difference from the lower Gram matrix bounds the actual cross-entry correction by the geometric mean of these differences, $O(\gamma^{-1/2})$.

\newpage

## 12. Converging bounds on the nonlocal term

To finish (5), use the sharper upper comparison for the $22$ entry only:
$$
 2+D\le Y\le(2+1/(4h))+(1+h)D,\qquad h=\gamma^{-1/4}.
$$
It follows from $\sqrt{1+k^2}\le1+|k|\le1+hk^2+1/(4h)$. In both bounding problems $d\to1$, $b=O(\gamma^{1/4})$, and $C_{22}\sim\sqrt2\,\gamma^{-1/4}$ by the formula on the preceding page. Consequently $S\to\nu\sqrt{2\sqrt2\,\lambda_0}$. Comparing at any fixed $\lambda_0$ on either side of $1/(2\sqrt2\,\nu^2)$ proves (5) by single crossing.

**A separate comparison for numerical certificates.** Take $X=\sqrt{1+k^2}$, $z=\operatorname{arccoth}X$ for $X>1$, and use limits at $X=1$. For even $m\ge2$,
$$
 R_-=X\tanh(mz)\le X\le X\coth(mz)=R_+ .
$$
The gap is $2X/\sinh(2mz)\le X^2/m$ since $z\ge1/X$. Replacing $X$ in $Y$ by these functions gives comparisons $Y_-\le Y\le Y_+$ with relative gap tending uniformly to zero. The corresponding optimized scores bound $S$ in the same order and converge to it. Indeed the inverses have reversed ordering, so the denominator $B$ decreases when $Y$ increases. The variational quotient is positive at its maximum.

In either case $1+k^2+R_\pm$ equals
$$
  2+d k^2+\sum_j c_j\frac{k^2}{k^2+L_j^2},\quad
  L_j=\csc\theta_j,\quad c_j=2\cot^2\theta_j/m .
$$
For the lower bound use $d=1$ and $\theta_j=(j-1/2)\pi/m$ for $1\le j\le m/2$. For the upper bound use $d=1+1/m$ and $\theta_j=j\pi/m$ for $1\le j<m/2$.

For verification, $\exp(2z)=(X+1)/(X-1)$ makes each expression rational in $k^2$. The simple poles are at $X=i\cot\theta_j$ and their negatives; the apparent zero-angle or $X=0$ exceptions supply no finite pole. Using $dz/d(k^2)=1/(2X(1-X^2))$ gives residue $-c_j L_j^2$. Polynomial growth at infinity fixes the linear coefficient and the value at zero fixes the constant after the displayed normalization.

\newpage

## 13. A finite test for each order

For either bound in Section 12, use variables $g,u$, the primitive $v=D^{-1}g$ if $\eta>0$, and one variable $z_i$ per pole. For a forcing $sJ+te$ solve
$$
 \begin{aligned}
 g''&=2g+\gamma u+\eta v-s, & v''&=-g,\\
 d u''&=(2+\textstyle\sum c_i)u-g-\sum c_i L_i^2 z_i,
   & z_i''&=L_i^2 z_i-u .
 \end{aligned}
$$
All derivatives vanish at the center. At the edge impose
$$
             g'=t,\quad u=v=0,\quad z_i'+L_i z_i=0.
$$
Omit $v$ everywhere if $\eta=0$. These last Robin conditions are essential: each $z_i$ comes from convolving the **zero extension** of $u$ with $e^{-L_i|x|}/(2L_i)$ on the whole line. It does not have zero boundary value. These equations give the exact Gram matrices of the rational comparisons.

Write the column as $y$, so $y''=M y-s e_1$. All eigenvalues of $M$ have strictly positive real parts. Rescale $u,v,z_i$ by $\sqrt{d\gamma},\sqrt\eta,L_i\sqrt{\gamma c_i}$ respectively. The couplings to $g$ become skew. The symmetric $u,z_i$ block is positive by the Schur complement $2/d$; the only remaining possible zero direction of the symmetric part is $v$ alone, not an eigenvector. This also justifies using matrix hyperbolic functions at repeated roots.

For $y_*=s M^{-1}e_1$ write $y'(a)=T(a)(y(a)-y_*)$, with $T(a)=\sqrt M\tanh(a\sqrt M)$. Solve the endpoint conditions for the edge value, then read off $eg$ and $Jg$ using
$$
                   \int_0^a y=a y_*+M^{-1}y'(a).
$$
Invertibility of the endpoint system also follows from positivity of the corresponding form. The script obtains $T$ from the exponential of the first-order system at a short length, followed by repeated doubling
$$
                     T(2l)=2T(l)M(M+T(l)^2)^{-1}.
$$
No distinct-root assumption or numerically fitted condition at infinity enters this calculation. All decisive comparisons use ball arithmetic; an inverse that cannot be enclosed does not certify a sign. For fixed rational inputs and order, only finitely many initial subdivision counts are possible as precision increases. For each, the matrix exponentials and nonsingular solves converge as precision increases, so strict comparisons can eventually be separated.

\newpage

## 14. Benchmarks and a strict loss test

The following brackets for $S$ use order 16 in Section 12 and 1,536-bit ball arithmetic. The displayed endpoints below are rounded out, including the error in the rational comparison to the nonlocal model.

$$
 \begin{array}{c|c|c|r|c|c}
 p&\eta&\nu&a&\text{enclosure}&\text{odd mode}\\\hline
 1/40&0&0.3&449&[0.99910,0.99998]&\text{no}\\
 1/40&0&0.3&450&[1.00016,1.00104]&\text{yes}\\
 1/40&1/40000&0.3&488&[0.99833,0.99921]&\text{no}\\
 1/40&1/40000&0.3&492&[1.00158,1.00246]&\text{yes}\\
 1/10&1/25&0.5&0.5&[0.40536,0.40606]&\text{no}\\
 1/10&1/25&0.5&1&[0.35603,0.35652]&\text{no}\\
 1/10&1/25&0.5&1.5&[0.36418,0.36459]&\text{no}
 \end{array}
$$

![](width.png)

The curves are numerical plots of the order-16 bounds for $p=1/40,\nu=0.3$. Filled dots mark the relevant bounding values from the first four rows. The shaded bands are not measurement error. In panel A the analytic result proves uniqueness of the onset. In B the marked points prove existence at 492 and absence at 488; they do not establish uniqueness of onset.

**Checking a loss.** A lower score bound above one at the smaller width and an upper score bound at most one at the larger suffice. If a loss exists with exact equality at the larger, reduce $\nu$ slightly. The first inequality stays strict, and the second becomes strict since $S$ is proportional to $\nu$. Now perturb the entire tuple to rational data by continuity. The convergent bounds will decide both signs at some finite even order, with sufficient precision. This argument uses the universal question over all parameters, not a requirement to preserve a particular given $\nu$.

The accompanying code therefore gives a possible finite route to a counterexample. No bound on necessary parameters or order is asserted. The other direction needs an argument covering the continuous range, including nearly coincident signs at threshold.

\newpage

## 15. Scope, literature and reproduction

**Origin.** We pose the positive-detuning monotonicity question. We are not attributing that formulation to the papers below. This is an idealized linear hydroelastic problem. We leave out draft, compression, dissipation, finite-depth dispersion, ice fracture and additional loading. We make no claim about detectability, threshold resonances, modes embedded in radiation, or a fixed-frequency experiment.

1. R. Porter, [Trapping of waves by thin floating ice floes](https://doi.org/10.1093/qjmam/hby014), Q. J. Mech. Appl. Math. 71 (2018). [Accepted manuscript](https://research-information.bris.ac.uk/ws/files/162973701/iew_qjmam.pdf), equations (1)–(7), Section 2.1 and the end of Section 4. The institutional cover sheet uses “sheets”; the article uses “floes”. The paper computes dispersion curves for finite floes and open leads. The apparent loss of numerical resolution close to the radiation line in Figure 1(b) concerns a symmetric branch. The statement on the straight edge is a report of numerical non-detection.
2. L. D. Zeng, A. A. Korobkin, B. Y. Ni and Y. Z. Xue, [Flexural-gravity waves in ice channel with a lead](https://doi.org/10.1017/jfm.2021.335), J. Fluid Mech. (2021), [accepted manuscript](https://ueaeprints.uea.ac.uk/id/eprint/81106/1/Accepted_Manuscript.pdf). Symmetric waves with an open lead in an ice channel, a different geometry.

For a source and status record see the accompanying log. The absence of an earlier solution in our search does not establish priority. The analytic claims in this note are for review. We do not use a conclusion of a numerical paper as an assumption.

**Reproduction.** The independent algebraic and rational checks for Section 8 are in algebra.py and verify.py. The comparison test is in compare.py with its controls in audit.py. The plots, the scan in modal.py and an independent numerical displacement discretization in box.py use floating point and do not certify a crossing. See README.md for commands and expected exit codes.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with literature searches, mathematical work, code and writing. Original text and data CC BY 4.0; code Apache-2.0.
