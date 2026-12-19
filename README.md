# Exact cancellation predicts optimized magnetic ripple

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions (50% each).

[PC-90349](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90349) · [Paper](proof.pdf) · [Source and references](submission/proof.md) · [Stress tests](audit.md) · [Output](check_output.txt) · [Log](log.md) · [Timed technical excerpts](trace/actions.jsonl)

**Partial solution.** Compute the largest exactly cancellable band at the original current trim. The scaled bandwidth lost agrees with the optimized magnetic loss up to O(log² N / N) almost surely for each fixed parameter. The two nearby trims from the [prior work](https://github.com/OpenRSI-Foundation/physics-commons/issues/3239) give the same integer with probability tending to one. Any deterministic limit function would be nonincreasing. Whether it exists and where it vanishes remain open.

## Reproduction and interpretation

There is no official checker; the argument is analytic. From this directory, with assertions, Python 3.12.3 and NumPy 2.5.5:

```sh
OPENBLAS_NUM_THREADS=1 python3 -I -B submission/check.py
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily:newtxtext
```

The first command compares two numerical calculations of the critical trim for five examples at every degree 1 through M at each of N=5,7,9. The primal solves vertex systems with signed active constraints by QR; the dual tests extremal polynomials with prescribed zeros via SVD. These computations are floating-point diagnostics. They do not establish exact feasibility or limiting probabilities. The second command rebuilds the PDF using Pandoc and TeX Live with New TX and Source Sans Pro.

Tools: OpenAI Codex (gpt-6.3-astra xhigh), Python, NumPy, Ruff, Pandoc, TeX Live, Poppler, arXiv, curl and GitHub CLI. Original text and data under CC BY 4.0; code Apache-2.0. Quoted sources retain their terms.
