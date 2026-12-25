# PC-13436 — Partial Computational Result (Revised)

Machine-verified partial result for Physics Commons **`PC-13436`** (*Global-string gravitational-wave spectrum at cosmological scale separation*):

- **Corrected GW normalization (`solve.cpp`):** `measure_spectra` now uses prefactor `(8 pi)^2 tau^2 / (12 a^2)` rather than legacy `(8 pi)^2 tau^2 / 6`. Raw `data/results_*.json.gz` shards are preserved verbatim from the original runs; `verify.py` rescales every `omega_gw`, `omega_gw_k`, and `gw_to_axion` entry by `1 / (2 a^2)` (`242` at `a=11`, `722` at `a=19`, `7442` at `a=61`; `50` at `a=5`, `278.48` at `a=11.8`).
- **Five setups reported separately (`16` shards, `184` realizations)** with `m_r dx <= 1.0` primary snapshots (`log(m_r/H) = 4.64` for `kappa=2`, `4.74` for `kappa=1`, and `5.50` for `kappa=0` at marginal `m_r dx = 1.00`): normalized GW/axion ratio `6.38e2`–`1.69e3` (late under-resolved diagnostics reach `log(m_r/H) = 6.22`, `m_r dx = 1.91`, shard ratios `1.18e3`–`1.71e3`).
- **Definitions:** `xi = tau sqrt(L / V)` (so `xi_GHV = L_phys t^2 / V_phys = xi^2 / 4` in radiation domination); the reported GW/axion ratio divides `Omega_GW / (G f_a^2)^2` by kinetic-only, core-masked `Omega_a / (8 pi G f_a^2)`.
- See [`proof.md`](proof.md) for all five setup tables, per-shard tables (well-resolved and under-resolved diagnostics), exact comparison with `arXiv:2101.11007`, and honest scope limits.
- Reproduce with `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` (pure Python 3 stdlib, `check_output.txt` SHA-256 `b1d04c30d05362f496017a57c61c703bf702270c2e3819a6f211b81850b809a6`, byte-identical across 2 consecutive runs, `6/6` fail-closed tamper tests rejected).
