# Exact cancellation predicts optimized magnetic ripple

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions. Physics Commons PC-90349, December 2026.

## 1. From the field to one integer

For odd $N=2M+1$ put $\lambda=\log N$, $\tau=1/4$ and $t=\tau/(2\log\lambda+b)$ with $b$ fixed. Let $s_j=tX_j$, $0\le j<N$, with independent uniforms $X_j$ on $[-1,1]$. In pitch coordinates put $x_j=j+s_j$, $\theta_n=2\pi n/N$ and
$$
 m_n(w)=N^{-1}\sum_j w_j e^{-i\theta_n x_j},\qquad
 T_n=nK_1(n)I_1(n/2).
$$
Weights are real with total $N$. At trim $\eta$ the box is $|w_j-1|\le\eta$. Let $k(\eta)$ be the largest $k\le M$ with exact cancellation $m_1=\cdots=m_k=0$ at that trim, allowing $k=0$. At trim $\tau$ define
$$
 E_N=\min_w\left(2\sum_{n\ge1}T_n^2|m_n(w)|^2\right)^{1/2},\qquad
 D_N=\frac{\lambda}{N}(M+2\log E_N),\quad
 L_N=\frac{\lambda}{N}(M-k(\tau)).
$$
The positions are the same in the two optimizations.

**Theorem.** For each fixed $b$ and sufficiently large $N$:

1. With probability $1-O((\log N)/\sqrt N)$,
$$
          k(\tau-2N^{-3})=k(\tau)=k(\tau+2N^{-3}).
$$
2. For every $v\ge0$, except on an event of probability at most $C N^{-5/2}\log N\,e^{-v}$,
$$
     cN^{-6}e^{-v} e^{-k(\tau)/2}\le E_N\le C e^{-k(\tau)/2}.    \tag{1}
$$
In particular $D_N-L_N=O(\lambda^2/N)$ almost surely for any coupling across sizes, and in every fixed finite $L^q$, $q\ge1$.
3. With the **same** $X_j$ at different parameters, deterministically on each compact $b$-interval,
$$
         L_N(b_2)\le L_N(b_1)+O(1/\log N),\qquad b_2\ge b_1.     \tag{2}
$$

This removes the relaxed box from the comparison in [the proposal][Q] and [its supporting note, §9][P]. A deterministic limit in probability for the field statistic exists exactly when it does for this one integer statistic after scaling, with the same value. Any such limit function is nonincreasing. We do **not** prove that it exists or identify the transition.

\newpage

## 2. Separating exact cancellation from near feasibility

Use real trigonometric polynomials $p$ with frequencies $\theta_n$, $|n|\le k$. Let $y=(p(j))_j$, $y_s=(p(x_j))_j$ and let $\bar p$ denote the continuous mean over a period, so $\sum y_j=N\bar p$. Vector norms are unnormalized.

A trim $\eta$ is infeasible for degree $k$ exactly when some such polynomial has
$$
 F_\eta(s,p)=\sum_j(p(x_j)-p(j))-\eta\sum_j |p(x_j)|>0.          \tag{3}
$$
Indeed the vector of moments, including the constant, varies in a translated linear image of a box. A separating real linear functional is evaluation against a polynomial, and minimizing that functional over the box gives (3), with either sign available. Thus the absolute values are taken **after** evaluation, including at points where the witness vanishes. This is the support function test in [P, §9].

Write $D$ for uniform-grid differentiation (Fourier multiplier $i\theta_n$, $|n|\le M$) and $S=\operatorname{diag}s$. By Taylor expansion the evaluation matrix is
$$
 A_s=\sum_{m\ge0}S^m D^m/m!,\qquad
 \|A_s-I\|_{2\to2}\le e^{\pi t}-1.
$$
For all sufficiently small $t$, uniform and shifted sample norms are therefore equivalent within a factor two, also for derivatives. For $z=(p'(x_j))_j$,
$$
 \sup_x|p''(x)|\le 2\pi\|z\|_2,\qquad
 \|y_s-y\|_2\le4t\|z\|_2.                                    \tag{4}
$$
The first inequality follows by summing the absolute Fourier coefficients of $p''$, using Cauchy-Schwarz over at most $N$ coefficients and Parseval for the uniform samples of $p'$. The second follows by integrating $\operatorname{diag}(s) A_{us}Dy$ over $0\le u\le1$.

Fix $1/8\le\eta<\eta+\delta\le3/8$. Consider samples infeasible at $\eta$ but feasible at $\eta+\delta$ for one degree $k$. Every witness in (3) can be normalized by $\|z\|_2=1$: otherwise before normalization a zero norm would force a constant. Then (3) and (4) give
$$
 \|y_s\|_1 \le 32 t\sqrt N.
$$
Consequently at the original point
$$
               F_{\eta+\delta}(s,p)>-32\delta t\sqrt N.        \tag{5}
$$
This estimate allows an adaptive witness, without a net over polynomials.

\newpage

## 3. Conditional intervals for the trim threshold

For $a=2^{-m}$, $0\le m\le\lceil\log_2(2\sqrt N)\rceil$, and a given $j$, consider those samples of §2 with **some** normalized witness having $a\le |z_j|\le 2a$. Call this event $B_{j,a}$. It is measurable: one can normalize the polynomial coefficients first to a unit sphere, imposing the derivative inequalities relative to $\|z\|_2$. Express the strict inequality as a countable union of closed positive-margin conditions and project compact sets. Feasibility is also a compact projection.

Condition on the other $N-1$ positions. For one successful point in this section choose a witness there. Move just $s_j$ in the direction of the sign of $z_j$. For distance $u\le c_1 a$ inside the interval $[-t,t]$, the value of this fixed polynomial increases by at least $au/2$ by (4), taking $c_1=1/(4\pi)$. The function $r\mapsto r-(\eta+\delta)|r|$ has all slopes at least $5/8$, even across zero in the secant sense. Hence (5) implies **infeasibility even at the larger trim** for distances
$$
                C_1\delta t\sqrt N/a<u\le c_1 a               \tag{6}
$$
with, for example, $C_1=128$. There is no derivative of an optimized polynomial here.

Partition $[-t,t]$ into at most $1+2t/(c_1a)$ intervals of diameter at most $c_1a$. In each part all points admitting a positive-direction witness have diameter at most $C_1\delta t\sqrt N/a$: otherwise apply (6) at the lesser point to contradict feasibility at the greater one. Negative-direction points satisfy the same bound, working from the greater point. This remains true if the short-distance cutoff exceeds the cell length. Conditional uniform density and then averaging give
$$
           \Pr(B_{j,a})\le C\delta\sqrt N (1/a+t/a^2).
$$

For a sample in the trim gap take **one** normalized witness. Coordinates below the smallest dyadic value contribute at most $1/4$ to the squared norm. Cover all others by the bins. Thus $\sum_{j,a}4a^2 [B_{j,a}]\ge3/4$ on this gap, regardless of what other witnesses occur. Taking expectations gives a single-degree bound $C\delta N^{3/2}(1+t\log N)$. A union bound yields
$$
 \Pr\{k(\eta)\ne k(\eta+\delta)\}\le
                 C\delta N^{5/2}(1+t\log N).                  \tag{7}
$$
The $k=0$ constraint is always feasible. This proves the first assertion. Using just a largest derivative and paying the union bound on its location would lose a power of $N$.

\newpage

## 4. Approximate moments and the first alias

Suppose a choice of weights in the original box gives $|m_n|\le\epsilon$ through $1\le n\le k\le M$. For every real test polynomial from §2,
$$
 F_\tau(s,p)\le\sum_j w_j p(x_j)-N\bar p
           \le N\epsilon \sum_{n\ne0}|\widehat p_n|
           \le 2N\epsilon\|y_s\|_1.
$$
The last step uses Cauchy-Schwarz, uniform-grid Parseval and norm equivalence. Thus exact cancellation through $k$ is feasible at trim $\tau+2N\epsilon$. By (7), except with probability at most $C N^{7/2}(1+t\log N)\epsilon$, no such approximate setting exists at $k(\tau)+1$ when $k(\tau)<M$. We have already taken the union over the possible random degree.

**The additional mode.** At $M+1$ we refine the interpolation argument in [P, §7] by counting all good coordinates. Let $p$ now be the complex polynomial of degree at most $M$ interpolating $e^{i\theta_{M+1}x}$ on the shifted grid. Put
$$
 g=p-e^{-i\theta_M x},\qquad h=e^{i\theta_{M+1}x}-p.
$$
The two exponentials agree at integers, so shifted samples of $g$ are bounded by $2\pi t$. Norm equivalence and Parseval give $\|\widehat g\|_2=O(t)$ and $\|\widehat h\|_1=O(\sqrt N)$. At least half the indices $j$ satisfy $\sup_{|u|\le t}|g'(j+u)|\le1$ for sufficiently small $t$. Indeed bound each supremum by $|g'(j)|+\int_{-t}^t |g''(j+u)|\,du$. At any common displacement the grid RMS of each derivative is $O(t)$ by Parseval. The RMS of these bounds is therefore $O(t)$.

Fix all shifts but $s_j$. If some value is successful through $M+1$ to precision $\epsilon$ and good at $j$, freeze its $h$. The integral mean of $h$ has magnitude at most $C\sqrt N\epsilon$, since the weighted average vanishes at that sample. At any other successful value of $s_j$ the new weighted average of this **same** $h$ is bounded by $2C\sqrt N\epsilon$, even allowing new weights. Only site $j$ contributes, and its current weight is at least $3/4$. Hence at that site $|h|\le C' N^{3/2}\epsilon$.

After rotation by $e^{-i\theta_{M+1}j}$ the imaginary derivative of the exponential difference is $2\pi+O(t^2)$ throughout this interval. Goodness bounds the correction by one. Since $h$ vanishes at the first value, all successful values are within $O(N^{3/2}\epsilon)$ of it. Thus the probability of success and goodness at $j$ is $O(N^{3/2}\epsilon/t)$. Summing over $j$ and using at least $N/2$ good indices on **each** sample gives this bound also for success alone, with no additive exceptional term.

\newpage

## 5. Two-sided comparison

Take $\epsilon=N^{-6}e^{-v}$. The combined probability of failure of the two exclusions is bounded by
$$
 C\epsilon\left(N^{7/2}(1+t\log N)+N^{3/2}/t\right)
       \le C' N^{-5/2}\log N\,e^{-v}
$$
for the given $t$. Else every admissible setting has some moment larger in magnitude than $\epsilon$ at a frequency at most $k(\tau)+1$. As in [P, §2], $T_n$ is between two positive constants times $e^{-n/2}$ for $n\ge1$, by the Bessel asymptotics. This gives the lower bound in (1), absorbing $e^{-1/2}$ in the constant. For the upper bound use exact cancellation through $k(\tau)$, positivity and total current to bound the other moments by one, and sum a geometric series.

Thus with the same probability guarantee,
$$
 -\frac{\lambda}{N}(12\log N+2v+C)
       \le D_N-L_N\le C\frac{\lambda}{N}.
$$
At $v=0$ the exceptional probabilities are summable; the first Borel-Cantelli lemma does not need independence across sizes. Integrating the exponential tail for the excess beyond the $v=0$ bound gives the claimed norm estimates. In particular this comparison neither loses a fixed fraction of the cutoff nor requires a larger current allowance.

## 6. A deterministic ordering below the last band

It is not immediate that decreasing every offset by a common factor helps the optimized field. We first order the feasibility tests, only below a cutoff. Fix $|b|\le B$ and choose
$$
 R=\lfloor c_B\lambda^2\rfloor,\qquad
 K=\lfloor N(1-1/R)/2\rfloor,
$$
where the sufficiently small positive $c_B$ is chosen below.

For real $p$ of degree at most $K$, $y_j=p(j)$, we use
$$
              \|Dy\|_1\le (2\log R+C_0)\|y\|_1,\qquad
              \|D^2\|_{1\to1}\le\pi^2.                      \tag{8}
$$
Here is the argument from [P, §3] in column norm. Replace $i\theta$ on the outer intervals of width $\pi/R$ at the ends of $[-\pi,\pi]$ by linear joins to zero. This leaves the test frequencies unchanged. Integration on the pieces gives convolution coefficients zero at zero and
$$
 \frac{(-1)^h}{h}\frac{\sin(\pi h/R)}{\pi h/R}\qquad(h\ne0).
$$
Their absolute sum is bounded by $2\log R+C_0$ by splitting at $R$. The absolutely convergent series periodizes to the exact sampled multiplier. For $-\theta^2$ the corresponding magnitudes are $\pi^2/3$ and $2/h^2$ at $h\ne0$, summing to $\pi^2$.

\newpage

Normalize $\|y\|_1=1$, fix any offsets $s$ with $\|s\|_\infty\le t_{\max}=\tau/(2\log\lambda-B)$ and write $Y(u)=A_{us}y$, $0\le u\le1$. From the Taylor series in §2 and (8),
$$
 \begin{aligned}
 \|Y(u)-y\|_1 &\le q:=t_{\max}(2\log R+C_0)+O(t_{\max}^2),\\
 \|uY'(u)-(Y(u)-y)\|_1&\le C t_{\max}^2 .
 \end{aligned}                                               \tag{9}
$$
Indeed the odd terms of order at least three cost $O(t_{\max}^3(2\log R+C_0))$ and even terms of order at least two cost $O(t_{\max}^2)$. These bounds also hold with the Taylor coefficients multiplied by their order. Choose $2\log c_B+C_0<-2B-2$. Then since $\tau=1/4$, for large $N$ we can take $q\le1/2-t_{\max}$.

Suppose a polynomial witnesses strict infeasibility at $u>0$. On any interval of strict violation, $F(u)=F_\tau(us,p)$ is absolutely continuous and satisfies almost everywhere
$$
 \begin{aligned}
 u F'(u)&\ge\sum_j (Y_j(u)-y_j)-\tau\|Y(u)-y\|_1-C t_{\max}^2\\
         &\ge \tau(1-2q)-C t_{\max}^2>0 .
 \end{aligned}
$$
The first line bounds the derivative of the absolute sum by the norm of the derivative. The second uses violation and $\|Y(u)\|_1\ge1-q$. Hence a positive value cannot later return to zero. This works with the same witness at every larger amplitude, avoiding a differentiability assumption on the optimum.

Therefore $\min(k(\tau),K)$ is nondecreasing in $b$ for each common sample. Since $\lambda(M-K)/N=O_B(1/\lambda)$, (2) follows. The restriction to the truncated band in this argument is essential to our estimate (9); we do not claim exact monotonicity of the full cutoff.

\newpage

## 7. Consequences and limits of the result

For a fixed pair $b_1\le b_2$, use the same uniforms for both. If both field statistics converge in probability to deterministic values, (1) and (2) imply $D(b_2)\le D(b_1)$. All deterministic limits are nonnegative. Thus **if** limits exist for every $b$, the outer bounds in [P, §§4–7] show that the zero set is either $[b_*,\infty)$ or $(b_*,\infty)$ for some finite $b_*$. This argument neither locates $b_*$ nor decides inclusion of the endpoint. No simultaneous convergence over uncountably many parameters is used.

There is also a direct confidence bound for a finite family of linear programs. At the prescribed trim, find the last feasible degree by binary search. For $v\ge0$ and large $N$, the residual uncertainty in $M+2\log E_N$ relative to $M-k(\tau)$ is at most $12\log N+2v+C$ with the probability in (1). This is an asymptotic bound with absolute constants, not a certified numerical tolerance for a particular solver. If the feasibility tests instead certify a bracket using trims $\tau\pm2N^{-3}$, the same integer is obtained with the first probability bound of §1.

The scale in the question is much larger than this uncertainty. In particular the difficulty left is the distribution of a **single exact bandwidth**, not the possibility that exponentially small nonzero moments invalidate that reduction. We have no matching asymptotic law for that bandwidth.

## Sources

- [PC-90349, issue #3239][Q], X. Zhang and Z. Cui. Problem statement, Bessel normalization and finite optimization criterion.
- X. Zhang and Z. Cui, [How much ripple survives current correction?][P], especially §§2–3, 7 and 9. The filtered differentiation estimates, one-extra-mode interpolation idea and two-trim comparison are from that note. The conditional intervals for the entire trim gap, the good-coordinate averaging upgrade and the ordering argument above are additional.
- For related sampling and quadrature questions see A. P. Austin and L. N. Trefethen, [Trigonometric Interpolation and Quadrature in Perturbed Points](https://arxiv.org/pdf/1612.04018v1), and A. Yu and A. Townsend, [On the stability of unevenly spaced samples for interpolation and quadrature](https://arxiv.org/pdf/2202.04722v1), especially §6.4 of the latter. We do not use a positivity theorem to infer feasibility of a current box.

[Q]: https://github.com/OpenRSI-Foundation/physics-commons/issues/3239
[P]: https://github.com/DelicateNorman/coil-ripple-trim/blob/596941300cb20a6827f54266a67572b09560cda1/proof.md
