# Stress tests and scope

**A moving separator.** Conditioning on a coil after choosing a witness would not give a uniform sample for that coil. Instead freeze the other coordinates first. For any two gap points in the same cell admitting a positive derivative in the bin, freeze a separator only at the lesser one. At the greater point feasibility is tested against all polynomials, hence also that same one. The test for a negative derivative uses the reverse order. The factor $5/8$ holds on crossing zero because $||a|-|b||\le |a-b|$. The weighted-bin sum is pointwise and uses no conditional law of a chosen witness.

**Counting powers.** With derivative norm one, sample mass is at most $32t\sqrt N$ at a strictly separating test. One bin in one coordinate costs at most a constant times
$$
 \frac{\delta t\sqrt N}{a}\,(1+t/a)\,/t.
$$
Paying for a location of a single derivative as small as $N^{-1/2}$ is too expensive at the proposed trim scale. Weighting by $a^2$ gives a geometric sum and a harmonic-scale count of bins. The two union costs after this weighting are $N$ for locations and at most $N$ for frequencies, giving $N^{5/2}$ before the logarithm and trim difference. At $\delta=4N^{-3}$ this tends to zero but need not be summable. The almost sure assertion instead uses $\delta=2N^{-5}e^{-v}$.

**Independent near-feasibility check.** For a fixed in-band degree one can alternatively put $-m_n$ and their conjugates into the nonzero low Fourier slots of a real uniform grid vector, leaving all other slots zero. Its Euclidean norm is at most $N\epsilon$. Applying the inverse transpose evaluation matrix gives an exact correction of norm at most $2N\epsilon$ preserving total current, recovering §4 without the support-function estimate. This does not work at $M+1$ because of aliasing. At zero shifts even that extra moment vanishes for equal currents, so no deterministic lower bound of the proposed size can hold for every array.

**Ordering.** No interchange of derivatives with maxima or minima is used. The absolute sum is locally Lipschitz on the path, and the derivative lower bound is only used in an open component of strict violation. Its upper endpoint cannot be a zero. If $R$ were taken of order $N$, the row-sum bound in §6 would grow too large. Truncating at $R$ of order $\log^2 N$ keeps the margin strictly positive while discarding only $O(1/\log N)$ in the scaled statistic. Fixed-parameter comparison does not imply uniform convergence in $b$.
