# Work Log — PC-384 (`PC-000384`)

## 2026-12-25 (UTC)

1. **12:48–12:50 — Problem & duplicate check.**
   - Inspected `PC-000384` specification (`instruction.md`, `problem.yaml`, `records.json`, `statement.md`, `check.py`). Record: `50/10201` (`0.004901480247034605`, direction `min`).
   - Queried `OpenRSI-Foundation/physics-commons` issues for `PC-384` / `PC-000384` / `probe.json` / `0.004713`. Found:
     - `#24`, `#28`, `#74`: accepted `no-checker` submissions (no `probe.json` checker submission existed).
     - `#4636`: upheld challenge noting `run_check.py` copied minimized `score` directly to `reward` without `score_direction = "minimize"` (maintainer confirmed fix is live in the downloadable task package; `check.py` itself is sound).
   - Verified `arXiv:1210.0791` metadata (Tej, Usha Devi, Rajagopal, *Phys. Rev. A* 87, 052308 (2013), v2 26 Apr 2013) and inspected `#24`'s `README.md`, `verification.txt`, and `proof.md` (which derives the general analytic one-use secular/KKT equations and evaluates `r = 0.10, 0.50, 0.85, 0.99`, not `n_bar = 0.01, E = 1`).

2. **12:50–12:51 — First-principles derivation & KKT optimization.**
   - Derived the secular equation `sum_j <v_j|(q_j R + lambda I)^{-1}|v_j> = 1` matching `check.py`.
   - Proved orthogonal idlers maximize the secular function for fixed signal populations via Loewner monotonicity `(q_j R + lambda I)^{-1} <= (q_j |v_j><v_j| + lambda I)^{-1}`.
   - Solved the KKT system in 120-digit `Decimal` arithmetic across supports `M = 2..8`; unique global optimum sits at `M = 2` (`p_0 = p_2 = 0.0193120933865225878...`, `p_1 = 0.9613758132269548243...`), with `a + 3b = 1.0187523042189704985... > 1` and `b = 0.0187560887067806543... > 0`, certifying strict inactivity for all `j >= 3`.
   - Global infimum: `p* = 0.00471304666885487892991945716704831990...` (3.844422% below `50/10201`).

3. **12:51–12:52 — Rational ray construction & verifier checks.**
   - Computed best continued-fraction rational approximation to `sqrt(p_0 / p_1)` within `[1, 10^12]`: `A = 125265518321`, `B = 883819255555` (`|A/B - sqrt(p_0/p_1)| = 2.035e-25`, `p_probe - p* = 1.409e-51`).
   - Built 283-byte `submission/probe.json` (`d = 3`, exact energy `1`).
   - First shell run hit system Python 3.8 (missing `math.nextafter`); switched to Python 3.13.18.
   - Ran unmodified `python3 -I check.py submission`: completed in 0.081 s, returning `valid: true`, `milestone: "L3"`, `score: 0.004713046668854881`, `improves_record: true`, `signal_energy: "1"`.
   - Ran unmodified `run_check.py`: returned `{"reward": 0.004713046668854881, "valid": 1, "milestone": "L3", "score": 0.004713046668854881}`.

4. **12:52–12:54 — Independent certification.**
   - Wrote `scripts/solve_and_verify.py` (pure stdlib) and verified exact-rational 3x3 determinant bracketing, negative 2x2 leading minor at `lambda = 0`, 52-step bisection objective equivalence for `p*` (`0.004713046668854881`), and 500 random feasible non-orthogonal complex probes (`d in {2, 3, 4, 9}`, all satisfying `f(lambda*) <= 1`).
   - Checked `README.md`, `scripts/`, `log.md`, and issue draft for leaked paths, emails, tokens, or internal identifiers.
