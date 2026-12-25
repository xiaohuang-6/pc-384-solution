# PC-384 Solution: Optimal Three-Level Entangled Probe for One-Use Thermal-Replacer Discrimination

This repository contains a finite integer-ray probe (`submission/probe.json`) and exact verification package for the Physics Commons checker task **PC-384 (`PC-000384`)**: one-use equal-prior Helstrom discrimination between the thermal-replacer channel $\mathcal{E}_{0,\bar n}$ and the identity channel $\mathcal{E}_{1,\bar n}$ at bath mean photon number $\bar n = 0.01$ ($q_j = 100/101^{j+1}$), expected signal photon budget $\sum_{j=0}^8 j\|v_j\|^2 \le 1$, and signal Fock cutoff $8$.

## Result

| Quantity | Value |
| --- | --- |
| Registered record (`\|1⟩`, `records.json`) | `50/10201` $\approx$ `0.004901480247034604` (displayed `0.004901480247034605`) |
| Submitted probe (`d = 3`, `A = 125265518321`, `B = 883819255555`) | `p_probe` $\approx$ `0.00471304666885487892991945716704832` |
| Unmodified checker `objective` (`score`) | **`0.004713046668854881`** (`milestone: "L3"`, `improves_record: true`) |
| Exact global infimum $p^*$ (no cutoff, arbitrary $d$) | `0.00471304666885487892991945716704831990...` |
| Optimality gap $p_{\text{probe}} - p^*$ | `1.409e-51` |
| Absolute / relative error reduction vs. record | `0.000188433578179726` / **`3.844422%`** |
| Signal energy | `1` (exact) |

The submitted probe is the unnormalized orthogonal state
$$|\tilde\psi\rangle = A\,|0,0\rangle + B\,|1,1\rangle + A\,|2,2\rangle, \qquad A = 125265518321,\quad B = 883819255555,$$
zero-padded to signal levels $0,\dots,8$ with idler dimension $d = 3$ (283 bytes in `submission/probe.json`). Its exact energy numerator is $0\cdot A^2 + 1\cdot B^2 + 2\cdot A^2 = 2A^2 + B^2 = \||\tilde\psi\rangle\|^2$, so its expected signal photon number is identically `1`.

## Derivation and Global Optimality Certificate

For $|\psi\rangle = \sum_{j=0}^8 |j\rangle|v_j\rangle$ with $R = \sum_j |v_j\rangle\langle v_j|$ and $\rho_0 = \tau\otimes R$, $\rho_1 = |\psi\rangle\langle\psi|$, the rank-one difference $\rho_1 - \rho_0$ has a unique positive eigenvalue $\lambda > 0$ solving the secular equation
$$f(\lambda) = \sum_{j=0}^8 \langle v_j|(q_j R + \lambda I)^{-1}|v_j\rangle = 1,$$
with equal-prior Helstrom error $p = (1 - \lambda)/2$.

1. **Reduction to orthogonal idlers (Loewner order).** For every $j$, $R \succeq |v_j\rangle\langle v_j|$. Since inversion is operator-antitone on positive definite operators,
   $$(q_j R + \lambda I)^{-1} \preceq (q_j |v_j\rangle\langle v_j| + \lambda I)^{-1},$$
   giving $\langle v_j|(q_j R + \lambda I)^{-1}|v_j\rangle \le p_j / (q_j p_j + \lambda)$ where $p_j = \|v_j\|^2$, with equality when $\{|v_j\rangle : p_j > 0\}$ are mutually orthogonal.
2. **Concavity and KKT solution.** Each term $g_j(p_j) = p_j/(q_j p_j + \lambda)$ is strictly concave on $p_j \ge 0$, so KKT conditions are necessary and sufficient for the unique global optimum even without a Fock cutoff. For support $\{0, 1, 2\}$, $u_j = \sqrt{a + bj} = \lambda/(q_j p_j + \lambda)$ and $t_j = u_j^{-1} - 1$ satisfy $\sum_{j=0}^2 (1 - u_j)/q_j = 1$ and $t_2/q_2 = t_0/q_0$ (hence $p_0 = p_2$). Since $q_2 = q_0 / 101^2 = q_0 / 10201$, this reduces to a single monotone scalar equation in $u_0$.
3. **Global certificate.** Solving to 120 digits yields
   - $a \approx 0.9624840380986285$, $b \approx 0.0187560887067807 > 0$,
   - $a + 3b \approx 1.0187523042189705 > 1$, so $a + bj > 1 = \lambda g_j'(0)$ for **all** $j \ge 3$ (certifying strict inactivity even beyond the cutoff of 8),
   - $p_0 = p_2 \approx 0.0193120933865226$, $p_1 \approx 0.9613758132269548$.
4. **Rational ray.** Continued-fraction approximation of $\sqrt{p_0/p_1}$ within $[1, 10^{12}]$ gives $(A, B) = (125265518321, 883819255555)$, achieving $|A/B - \sqrt{p_0/p_1}| \approx 2.035\times 10^{-25}$ and $p_{\text{probe}} - p^* \approx 1.409\times 10^{-51}$. Because $p^*$ itself lies inside the same 52-step bisection interval starting from $[1 - 2\cdot(50/10201), 1]$, `0.004713046668854881` is also the exact `upper_float` objective that `check.py` returns for the continuous global infimum $p^*$.

## Checker Verdict

```json
{"valid": true, "level": "A", "milestone": "L3", "score": 0.004713046668854881, "objective": 0.004713046668854881, "improves_record": true, "error_interval": ["108261556467947225/22970609899403214848", "54130778233973625/11485304949701607424"], "signal_energy": "1", "message": "Certified strict improvement over the single-use record."}
```

## Reproduction

Requires Python 3.9+ (standard library only; verified with Python 3.13.18):

```bash
python3 -I /path/to/PC-000384/tests/verifier/check.py submission
python3 scripts/solve_and_verify.py
```

`scripts/solve_and_verify.py` re-derives $(A, B)$ from scratch, validates `submission/probe.json`, independently checks the `check_output.txt` interval via the exact rational $3\times 3$ determinant of $M(\lambda) = |\tilde u\rangle\langle\tilde u| - \mathrm{diag}(q_0 p_0, q_1 p_1, q_2 p_2) - \lambda I$ and its $2\times 2$ leading minor (certifying signature $(+, -, -)$ at $\lambda = 0$), confirms that the 52-step bisection on $p^*$ yields the same objective, and stress-tests 500 random feasible non-orthogonal complex probes ($d \in \{2, 3, 4, 9\}$).

## Relationship to Prior Work

The general analytic one-use characterization for arbitrary bath temperature, prior, and signal budget was previously established in [Physics Commons #24](https://github.com/OpenRSI-Foundation/physics-commons/issues/24) (Soga, audited `no-checker` submission; see also [Physics Commons #74](https://github.com/OpenRSI-Foundation/physics-commons/issues/74) for the broader multi-use problem and [Tej, Usha Devi and Rajagopal, arXiv:1210.0791](https://arxiv.org/abs/1210.0791) for the single-photon record `50/10201`). This submission provides the explicit certified finite integer-ray `probe.json` for the PC-000384 V3 checker, beating the registered single-photon record `50/10201` (`0.004901480247034605`) to `0.004713046668854881`.

## Files

- `submission/probe.json` — registered-format 283-byte submission file.
- `scripts/solve_and_verify.py` — pure-stdlib KKT solver and independent verifier.
- `check_output.txt` — exact stdout from running unmodified `check.py`.
- `verification_output.txt` — exact stdout from `scripts/solve_and_verify.py`.
- `log.md` — concise chronological work log.
- `LICENSE` — Apache License 2.0 (applies to code; prose and data are CC BY 4.0).

## AI Disclosure

Prepared with Google Antigravity CLI (default model) using Python 3 standard library only.
