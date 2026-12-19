"""Small numerical diagnostics; no claim of testing a limiting distribution."""

import itertools as it
import numpy as np


def samples(x, k):
    n = len(x)
    freq = np.arange(1, k + 1) * 2 * np.pi / n
    z = np.exp(1j * np.outer(x, freq))
    a = np.column_stack([np.ones(n), z.real, z.imag])
    dz = z * (1j * freq)
    return a, np.column_stack([np.zeros(n), dz.real, dz.imag])


def primal(a):
    # Vertices of min h, a.T @ (1+e) = (N,0,...), -h <= e_i <= h.
    n, d = a.shape
    rhs = -a.sum(axis=0)
    rhs[0] += n
    active = n + 1 - d
    sig = np.asarray(list(it.product([-1.0, 1.0], repeat=active)))
    answer = np.inf
    for ix in it.combinations(range(n), active):
        rows = list(ix)
        free = [j for j in range(n) if j not in ix]
        # Project the moment equations off the free variables; then solve them.
        q, r = np.linalg.qr(a[free].T, mode="complete")
        ar = sig @ a[rows]
        good = np.abs(ar @ q[:, -1]) > 1.0e-10
        ar = ar[good]
        h = (rhs @ q[:, -1]) / (ar @ q[:, -1])
        z = (rhs - h[:, None] * ar) @ q[:, :-1]
        missing = np.linalg.solve(r[:-1], z.T).T
        possible = (h >= 0) & (np.max(np.abs(missing), axis=1) <= h + 1.0e-10)
        if np.any(possible):
            answer = min(answer, h[possible].min())
    return answer


def dual(a):
    # On each sign region of the sampled polynomial, the denominator
    # is linear. Test rays with d-1 zeros using a separate SVD.
    n, d = a.shape
    c = np.linalg.svd(a[np.array(list(it.combinations(range(n), d - 1)))])[2][:, -1, :]
    val = c @ a.T
    err = val.sum(axis=1) - n * c[:, 0]
    ratio = abs(err) / abs(val).sum(axis=1)
    i = ratio.argmax()
    return ratio[i], np.sign(err[i]) * c[i]


def test():
    rng = np.random.default_rng(349)
    tests = directions = alias = 0
    for n in (5, 7, 9):
        j = np.arange(n)
        for trial in range(5):
            t = 0.09
            s = t * rng.uniform(-1, 1, n)
            x = j + s
            for k in range(1, n // 2 + 1):
                a, da = samples(x, k)
                best, c = dual(a)
                assert abs(primal(a) - best) < 1e-9
                tests += 1
                if not 0.126 < best < 0.374:
                    continue
                c = c / np.linalg.norm(da @ c)
                for i, z in enumerate(da @ c):
                    if abs(z) < 0.1:
                        continue
                    step = abs(z) / (8 * np.pi)
                    if abs(s[i] + np.sign(z) * step) > t:
                        continue
                    shifted = x.copy()
                    shifted[i] += np.sign(z) * step
                    v = samples(shifted, k)[0] @ c
                    # At the precise threshold the value was zero.
                    assert (
                        v.sum() - n * c[0] - best * abs(v).sum()
                        >= 5 * step * abs(z) / 16 - 1.0e-11
                    )
                    directions += 1
            m = n // 2
            f = np.arange(-m, m + 1) * 2 * np.pi / n
            freq = (m + 1) * 2 * np.pi / n
            co = np.linalg.solve(np.exp(1j * np.outer(x, f)), np.exp(1j * freq * x))
            for i in j:
                u = i + np.linspace(-t, t, 65)
                dp = np.exp(1j * np.outer(u, f)) @ (1j * f * co)
                dg = dp + 1j * f[-1] * np.exp(-1j * f[-1] * u)
                if np.max(abs(dg)) <= 1:
                    dh = 1j * freq * np.exp(1j * freq * u) - dp
                    assert np.min((dh * np.exp(-1j * freq * i)).imag) > 4
                    alias += 1
    assert directions > 0 and alias > 0
    print("Matched primal/dual thresholds:", tests)
    print("One-coordinate directional growth checks:", directions)
    print("Sampled alias derivative checks:", alias)


if __name__ == "__main__":
    test()
