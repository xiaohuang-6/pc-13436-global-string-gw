# PC-13436: 5-setup (16-shard) global-string GW lattice archive (corrected GW norm; `m_r dx <= 1` up to `log(m_r/H) = 4.64–5.50`)

Machine-verified **partial computational result** for Physics Commons problem **`PC-13436`** (*Global-string gravitational-wave spectrum at cosmological scale separation*).

> **Honest scope boundary:** This revision (round 2) corrects a `2 a^2` gravitational-wave normalization error from the original submission, separates all five simulation setups (which do **not** share identical baseline parameters across `kappa`), compares `kappa = 0, 1, 2` at nearly equal `log(m_r/H) = 4.49–4.74`, defines `xi` and the GW/axion ratio explicitly, restricts primary quoted results to snapshots with `m_r dx <= 1.0`, and corrects the description of `arXiv:2101.11007` (GW grids `~2500^3`, up to `3000^3` in Appendix B, `log(m_r/H) ~ 7.5`; `4500^3` belongs to the authors' earlier work `arXiv:2007.04990`). It does **not** extend `log(m_r/H)` or physical core resolution beyond `arXiv:2101.11007`, and cosmological scale separation (`log(m_r/H) ~ 60–70`) remains open.

## 1. GW Normalization Fix and Observable Definitions

1. **Exact GW normalization correction (`measure_spectra` in `data/solve.cpp.gz`):**
   - Radiation-dominated FLRW has `a(tau) = tau / tau0`, `a'/a = 1/tau`, `H = 1/(a tau)`, `t = 1/(2H) = a tau / 2`, and `rho_c = 3 / (8 pi G a^2 tau^2)`.
   - The code evolves `v_ij = a h_ij / (8 pi G f_a^2)` and forms `w_ij = v_ij' - v_ij / tau = (a / (8 pi G f_a^2)) h_ij'`.
   - From `rho_GW = <h_ij'^TT h_ij'^TT> / (32 pi G a^2)`, dividing by `rho_c` yields:
     ```
     Omega_GW(k) / (G f_a^2)^2 = (8 pi)^2 * (tau^2 / (12 a^2)) * (k^3 / (2 pi^2 V)) * (dx^6 / V) * <|w_ij^TT(k)|^2>
     ```
   - The pre-fix solver used `(8 pi)^2 * (tau^2 / 6)`, overstating every `Omega_GW`, `Omega_GW(k)` spectrum, and GW/axion ratio by **`2 a^2`** (`50` at `a=5`, `242` at `a=11`, `278.48` at `a=11.8`, `722` at `a=19`, `7442` at `a=61`).
   - `data/solve.cpp.gz` is now patched in-place (`gw_pref` uses `tau * tau / (12.0 * a * a)`), while all `16` raw `data/results_*.json.gz` shards remain untouched for provenance (pre-fix `solve.cpp.gz` SHA-256 recorded in `data/manifest.json`). Differential compilation/execution of pre-fix vs patched `solve.cpp` on a `16^3` test lattice confirmed `old/new = 2 a^2` to print precision (`12.5000000005` vs `12.5` at `a=2.5`, `max_spec_rel_err = 4.50e-10`; `xi` and `Omega_a` unchanged to `0.00`).
2. **Exact GW/axion ratio definition:**
   - `Omega_a` in the code is the **kinetic-only, core-masked (`|psi| >= 0.7`)** Goldstone energy density fraction in units of `(8 pi G f_a^2)` (`ax_pref = (tau^2 / 6) / (2 pi^2) * (dx^6 / V)` — unaffected by the GW bug).
   - The reported `GW/axion ratio` divides `Omega_GW / (G f_a^2)^2` by kinetic-only, core-masked `Omega_a / (8 pi G f_a^2)`.
   - Thus the physical ratio is `Omega_GW / Omega_a_kin = (G f_a^2 / (8 pi)) * (GW/axion ratio)`.
3. **Exact string-density parameter `xi` definition:**
   - The code defines **`xi = tau * sqrt(L / V)`**, where `L = (2/3) * dx * pierced_plaquettes` uses the isotropic cubic-lattice projection factor `2/3` and `V = (N dx)^3`.
   - In radiation domination (`H = 1/(a tau)`, `t = 1/(2H) = a tau / 2`), this equals `sqrt(L_phys / (H^2 V_phys))`, so the common literature definition `xi_GHV = L_phys t^2 / V_phys` satisfies **`xi_GHV = xi^2 / 4`**.
4. **Core-resolution parameter `m_r dx`:**
   - `m_r dx = sqrt(2 lambda0) * a^(kappa/2) * dx` and `log(m_r/H) = log(sqrt(2 lambda0) * a^(kappa/2) * tau)`.
   - Exact `m_r dx = 1` crossings: **`log(m_r/H) = 4.931`** (`a = 5.77`, `tau = 138.6`) for `kappa = 2`, **`log(m_r/H) = 4.828`** (`a = 12.5`, `tau = 125.0`) for `kappa = 1`; `kappa = 0` holds `m_r dx = 1.000` constant across all snapshots.

## 2. Primary Results: Five Setups Separately (`m_r dx <= 1.0`)

### 2a. Last `m_r dx <= 1.0` Snapshot per Setup (Different Epochs and Baseline Parameters)

Pooled across all realizations in each setup (`184` realizations total; `±` denotes sample SD with `ddof=1`). All GW columns are **corrected** by `1 / (2 a^2)`. Note that the last `m_r dx <= 1.0` snapshots fall at **different** `log(m_r/H)` (`4.644`, `4.742`, and `5.497`), and the setups differ in `tau0` and `lambda0` (with `kappa = 1` also differing in `N` and `xi0`); use **Section 2b** for the nearly equal `log(m_r/H)` comparison across `kappa = 0, 1, 2`.

| Setup | Shards (`n_real`) | `N` | `tau0` | `lambda0` | Step | `tau` (`tau/(N dx/2)`) | `a` (`2a^2`) | `log(m_r/H)` | `m_r dx` | `xi ± SD` (`xi^2/4`) | `Omega_GW^cor/(G f_a^2)^2` | `Omega_a^kin/(8pi G f_a^2)` | `Ratio^cor` | `Omega_GW/Omega_a^kin / (G f_a^2)` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `kappa = 2, xi0 = 6, m_axion = 0` | `0-3` (`40`) | `512` | `24` | `0.015` | `640` | `120` (`0.47`) | `5` (`50`) | `4.644` | `0.866` | `1.4700 ± 0.0324` (`0.540`) | `2.963e+03 ± 8.92e+01` | `4.628 ± 0.083` | `6.404e+02 ± 2.2e+01` | `25.48` |
| `kappa = 2, xi0 = 12, m_axion = 0` | `12-13` (`20`) | `512` | `24` | `0.015` | `640` | `120` (`0.47`) | `5` (`50`) | `4.644` | `0.866` | `1.3507 ± 0.0300` (`0.456`) | `1.964e+03 ± 6.64e+01` | `2.512 ± 0.073` | `7.824e+02 ± 3.2e+01` | `31.13` |
| `kappa = 2, xi0 = 6, m_axion = 0.004` | `14-15` (`20`) | `512` | `24` | `0.015` | `640` | `120` (`0.47`) | `5` (`50`) | `4.644` | `0.866` | `1.4710 ± 0.0327` (`0.541`) | `2.990e+03 ± 1.06e+02` | `4.687 ± 0.085` | `6.379e+02 ± 2.2e+01` | `25.38` |
| `kappa = 0, xi0 = 6, m_axion = 0` | `4-7` (`40`) | `512` | `4` | `0.5` | `1600` | `244` (`0.95`) | `61` (`7442`) | `5.497` | `1.000` | `1.7073 ± 0.0816` (`0.729`) | `1.200e+04 ± 6.38e+02` | `7.091 ± 0.291` | `1.693e+03 ± 6.9e+01` | `67.36` |
| `kappa = 1, xi0 = 5, m_axion = 0` | `8-11` (`64`) | `384` | `10` | `0.04` | `720` | `118` (`0.61`) | `11.8` (`278.48`) | `4.742` | `0.972` | `1.4792 ± 0.0492` (`0.547`) | `3.324e+03 ± 1.31e+02` | `3.242 ± 0.113` | `1.026e+03 ± 4.4e+01` | `40.82` |

### 2b. Comparison of `kappa = 0, 1, 2` at Nearly Equal `log(m_r/H)` (`m_axion = 0`, `m_r dx <= 1.0`)

Comparing the last `m_r dx <= 1.0` snapshots directly conflates `kappa` with a large `log(m_r/H)` gap (`5.497` vs `4.742` vs `4.644`, giving `Ratio^cor` `1.693e+03` vs `1.026e+03` vs `6.404e+02`, a `2.64×` `kappa=0`/`kappa=2` ratio). Below are archived `m_axion = 0`, `m_r dx <= 1.0` snapshots spanning `log(m_r/H) = 4.494–4.742` (`kappa = 1` brackets `4.605–4.644` at steps `600` and `720`), with all remaining parameter differences listed explicitly:

| Setup (`n_real`) | `N` | `tau0` | `lambda0` | `xi0` | Step | `tau` (`tau/(N dx/2)`) | `a` (`2a^2`) | `log(m_r/H)` | `m_r dx` | `xi ± SD` (`xi^2/4`) | `Omega_GW^cor/(G f_a^2)^2` | `Omega_a^kin/(8pi G f_a^2)` | `Ratio^cor ± SD` (`[shard min, max]`) | `phys / (G f_a^2)` | `rad frac` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `kappa = 0` (`40`) | `512` | `4` | `0.5` | `6` | `640` | `100` (`0.39`) | `25` (`1250`) | `4.605` | `1.000` | `1.4310 ± 0.0307` (`0.512`) | `3.570e+03 ± 1.04e+02` | `2.949 ± 0.072` | `1.211e+03 ± 2.86e+01` (`[1.201e+03, 1.225e+03]`) | `48.17` | `0.200` |
| `kappa = 1` (`64`) | `384` | `10` | `0.04` | `5` | `600` | `100` (`0.52`) | `10` (`200`) | `4.494` | `0.894` | `1.4166 ± 0.0386` (`0.502`) | `2.434e+03 ± 9.63e+01` | `2.645 ± 0.077` | `9.207e+02 ± 3.62e+01` (`[9.160e+02, 9.265e+02]`) | `36.63` | `0.246` |
| `kappa = 1` (`64`) | `384` | `10` | `0.04` | `5` | `720` | `118` (`0.61`) | `11.8` (`278.48`) | `4.742` | `0.972` | `1.4792 ± 0.0492` (`0.547`) | `3.324e+03 ± 1.31e+02` | `3.242 ± 0.113` | `1.026e+03 ± 4.41e+01` (`[1.018e+03, 1.035e+03]`) | `40.82` | `0.249` |
| `kappa = 2` (`40`) | `512` | `24` | `0.015` | `6` | `640` | `120` (`0.47`) | `5` (`50`) | `4.644` | `0.866` | `1.4700 ± 0.0324` (`0.540`) | `2.963e+03 ± 8.92e+01` | `4.628 ± 0.083` | `6.404e+02 ± 2.18e+01` (`[6.355e+02, 6.506e+02]`) | `25.48` | `0.303` |

For context, `kappa = 0` at `step = 800` (`log(m_r/H) = 4.820`) gives `Ratio^cor = 1.328e+03 ± 3.93e+01`; illustrative linear interpolation in `log(m_r/H)` gives `kappa = 1` `Ratio^cor ≈ 9.68e+02` at `4.605` and `≈ 9.84e+02` at `4.644`, and `kappa = 0` `Ratio^cor ≈ 1.23e+03` at `4.644` and `≈ 1.29e+03` at `4.742`. At nearly equal `log(m_r/H)`, the `kappa = 0` (`1.211e+03` at `4.605`) to `kappa = 2` (`6.404e+02` at `4.644`) ratio is **`1.89×`** (not `2.64×`), and `Omega_GW^cor` is comparable across the three (`2.434e+03–3.570e+03`) while `Omega_a^kin` is larger for `kappa = 2` (`4.628` vs `2.645–3.242` and `2.949`).

**Remaining parameter differences across `kappa = 0, 1, 2` (do not attribute the difference solely to `kappa`):**
- `tau0`: `4` (`kappa = 0`), `10` (`kappa = 1`), `24` (`kappa = 2`).
- `lambda0`: `0.5` (`kappa = 0`), `0.04` (`kappa = 1`), `0.015` (`kappa = 2`).
- `N` and `xi0`: `kappa = 1` uses `N = 384, xi0 = 5`, whereas `kappa = 0` and `kappa = 2` (`shards 0-3`) use `N = 512, xi0 = 6`.
- `m_r dx`, `tau/(N dx/2)`, and residual radial kinetic fraction `rho_rad_kin / rho_kin`: `1.000`, `0.39`, `0.200` (`kappa = 0`); `0.894–0.972`, `0.52–0.61`, `0.246–0.249` (`kappa = 1`); `0.866`, `0.47`, `0.303` (`kappa = 2`).
- All three setups use `dx = 1`, `dt = 0.15`, `m_axion = 0`, and `core_mask = 0.7`. Only the two `kappa = 2` pair comparisons (`xi0 = 6` vs `12`; `m_axion = 0` vs `0.004`) share all other simulation parameters.

**Key observations in the well-resolved (`m_r dx <= 1.0`) regime:**
- **Initial-condition transient (`xi0 = 6` vs `12` at identical `kappa = 2, N = 512, tau0 = 24, lambda0 = 0.015, m_axion = 0`):** At `log(m_r/H) = 4.644`, the `xi0 = 6` (`shards 0-3`) and `xi0 = 12` (`shards 12-13`) ensembles have not yet converged to a common attractor (`xi = 1.4700` vs `1.3507`, `Omega_GW^cor = 2.963e+03` vs `1.964e+03`, `Omega_a^kin = 4.628` vs `2.512`, ratio `6.404e+02` vs `7.824e+02`).
- **Axion-mass control (`m_axion = 0` vs `0.004` at identical `kappa = 2, N = 512, tau0 = 24, lambda0 = 0.015, xi0 = 6`):** Up to `log(m_r/H) = 4.644` (`m_a / H = 2.40`), `m_axion = 0.004` changes `xi` by `+0.06%`, `Omega_GW^cor` by `+0.90%`, and `Omega_a^kin` by `+1.29%`.
- **Core-width comparison (`kappa = 0, 1, 2` at nearly equal `log(m_r/H)`):** See **Section 2b** above (`Ratio^cor = 1.211e+03` at `4.605`, `9.207e+02–1.026e+03` at `4.494–4.742`, and `6.404e+02` at `4.644`, with remaining `tau0`, `lambda0`, `N`, `xi0`, `m_r dx`, `tau/(N dx/2)`, and `rho_rad_kin/rho_kin` differences noted explicitly).
- **Residual radial excitations & numerical caveats:** At the last `m_r dx <= 1.0` snapshots, the radial kinetic fraction `rho_rad_kin / rho_kin` is `0.30` (`kappa=2, xi0=6`), `0.32` (`kappa=2, xi0=12`), `0.30` (`kappa=2, m_axion=0.004`), `0.25` (`kappa=1`), and `0.20` (`kappa=0`). In addition, `solve.cpp` stores `v_gw, dv_gw` in single precision (`float`), evaluates `w = v' - v/tau` from leapfrog half-step `dv_gw` and integer-step `v_gw` (`dt = 0.15`), and computes the `m_axion > 0` potential diagnostic using `1 - p1/r` rather than `1 - p1` (irrelevant for `m_axion = 0` and unused in `xi`, `Omega_GW`, or `Omega_a`).

## 3. Segregated Under-Resolved Late-Time Diagnostics (Final Archived Snapshots)

The final archived snapshots for `kappa = 2` (`m_r dx = 1.905`, `tau/(N dx/2) = 1.031`) and `kappa = 1` (`m_r dx = 1.233`, `tau/(N dx/2) = 0.990`) exceed `m_r dx = 1.0` and are **excluded from the primary quoted results above**; they are listed strictly as under-resolved diagnostics and to document the `1/(2 a^2)` rescaling from the original submission (shard-mean final ratios become `1.178e3`–`1.712e3`). In `m_axion = 0.004`, the late domain-wall turn-on (`m_a/H = 11.62`: `xi` `-14.07%`, `Omega_GW^cor` `+50.14%`, `Omega_a^kin` `+63.58%` vs `m_axion = 0`) is confounded by `m_r dx > 1.0` and `tau > N dx / 2`.

| Setup | Shards (`n_real`) | Step | `tau` (`tau/(N dx/2)`) | `a` (`2a^2`) | `log(m_r/H)` | `m_r dx` status | `m_a/H` | `xi ± SD` | `Omega_GW^cor/(G f_a^2)^2` | `Omega_a^kin/(8pi G f_a^2)` | `Ratio^cor` (`[shard min, max]`) |
|---|---|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|
| `kappa = 2, xi0 = 6, m_axion = 0` | `0-3` (`40`) | `1600` | `264` (`1.03`) | `11` (`242`) | `6.221` | **under-resolved** (`1.905`) | `0.00` | `1.7513 ± 0.0868` | `1.214e+04 ± 7.84e+02` | `9.441 ± 0.408` | `1.285e+03` (`[1.248e+03, 1.308e+03]`) |
| `kappa = 2, xi0 = 12, m_axion = 0` | `12-13` (`20`) | `1600` | `264` (`1.03`) | `11` (`242`) | `6.221` | **under-resolved** (`1.905`) | `0.00` | `1.7147 ± 0.0907` | `9.548e+03 ± 6.15e+02` | `6.229 ± 0.303` | `1.533e+03` (`[1.513e+03, 1.552e+03]`) |
| `kappa = 2, xi0 = 6, m_axion = 0.004` | `14-15` (`20`) | `1600` | `264` (`1.03`) | `11` (`242`) | `6.221` | **under-resolved** (`1.905`) | `11.62` | `1.5049 ± 0.1309` | `1.822e+04 ± 1.20e+03` | `15.443 ± 0.643` | `1.180e+03` (`[1.178e+03, 1.181e+03]`) |
| `kappa = 0, xi0 = 6, m_axion = 0` | `4-7` (`40`) | `1600` | `244` (`0.95`) | `61` (`7442`) | `5.497` | marginal (`1.000`) | `0.00` | `1.7073 ± 0.0816` | `1.200e+04 ± 6.38e+02` | `7.091 ± 0.291` | `1.693e+03` (`[1.668e+03, 1.712e+03]`) |
| `kappa = 1, xi0 = 5, m_axion = 0` | `8-11` (`64`) | `1200` | `190` (`0.99`) | `19` (`722`) | `5.456` | **under-resolved** (`1.233`) | `0.00` | `1.6545 ± 0.0970` | `7.170e+03 ± 4.45e+02` | `5.444 ± 0.259` | `1.318e+03` (`[1.308e+03, 1.326e+03]`) |

## 4. What These Results Add to `arXiv:2101.11007`

- **Literature baseline:** M. Gorghetto, E. Hardy, and H. Nicolaescu, *Observing Invisible Axions with Gravitational Waves*, JCAP **06** (2021) 034 (`arXiv:2101.11007`), simulate gravitational waves from both **fat (`kappa = 0`) and physical (`kappa = 2`)** global-string networks on grids of about `2500^3` (`2500^3`–`3000^3` per Appendix B), reaching `log(m_r/H) ~ 7.5`, and establish logarithmic deviations from exact scale invariance in the GW spectrum. The larger `4500^3` grids (reaching `log(m_r/H) = 7.9`, without GW evolution) belong to the authors' earlier paper, M. Gorghetto, E. Hardy, and G. Villadoro, *More Axions from Strings*, SciPost Phys. **10**, 050 (2021) (`arXiv:2007.04990`), cited in `arXiv:2101.11007`.
- **What this submission does *not* add:** It does **not** surpass `arXiv:2101.11007` in dynamic range (`log(m_r/H)`), lattice volume (`384^3–512^3` vs `~2500^3`, up to `3000^3` in Appendix B), or physical core resolution; it does **not** introduce GW simulations of fat (`kappa = 0`) or physical (`kappa = 2`) strings (both are already simulated in `arXiv:2101.11007`); and it cannot extrapolate the GW amplitude or spectral tilt to cosmological `log(m_r/H) ~ 60–70` or LISA/PTA frequencies.
- **What this submission *does* add relative to `arXiv:2101.11007`:** (i) an open, self-contained, `184`-realization reproducible dataset (raw `16`-shard archive with full 64-bin `Omega_GW(k)` and `Omega_a(k)` spectra, solver source, and deterministic pure-stdlib verification), (ii) intermediate-scaling **`kappa = 1` runs** (`64` realizations at `384^3`, `tau0 = 10`, `lambda0 = 0.04`, `xi0 = 5`), (iii) an explicit **initial-density comparison** (`xi0 = 6` vs `12` at `kappa = 2`), and (iv) an explicit **axion-mass comparison** (`m_axion = 0` vs `0.004` at `kappa = 2`).

## 5. Per-Shard Tables (Raw vs Corrected)

Per-shard `xi_std` values in `ensemble_summary` use population SD (`ddof=0`) over each shard's `10` (or `16` for `kappa=1`) realizations.

### 5a. Last Well-Resolved Snapshot per Shard (`m_r dx <= 1.0`)

| Shard | Label | Step | `tau` | `a` | `2a^2` | `log(m_r/H)` | `m_r dx` | `xi ± std` | `Omega_GW` raw | `Omega_GW` cor | `Omega_a^kin` | Ratio raw | Ratio cor |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `results_0.json.gz` | `phys_k2_N512_xi6` | `640` | `120` | `5` | `50` | `4.644` | `0.866` | `1.4655 ± 0.0308` | `1.474e+05` | `2.949e+03` | `4.624` | `3.190e+04` | `6.379e+02` |
| `results_1.json.gz` | `phys_k2_N512_xi6` | `640` | `120` | `5` | `50` | `4.644` | `0.866` | `1.4646 ± 0.0266` | `1.482e+05` | `2.963e+03` | `4.648` | `3.189e+04` | `6.378e+02` |
| `results_2.json.gz` | `phys_k2_N512_xi6` | `640` | `120` | `5` | `50` | `4.644` | `0.866` | `1.4859 ± 0.0407` | `1.505e+05` | `3.010e+03` | `4.628` | `3.253e+04` | `6.506e+02` |
| `results_3.json.gz` | `phys_k2_N512_xi6` | `640` | `120` | `5` | `50` | `4.644` | `0.866` | `1.4641 ± 0.0211` | `1.465e+05` | `2.930e+03` | `4.612` | `3.178e+04` | `6.355e+02` |
| `results_4.json.gz` | `prs_k0_N512_xi6` | `1600` | `244` | `61` | `7442` | `5.497` | `1.000` | `1.6578 ± 0.0917` | `8.804e+07` | `1.183e+04` | `7.103` | `1.241e+07` | `1.668e+03` |
| `results_5.json.gz` | `prs_k0_N512_xi6` | `1600` | `244` | `61` | `7442` | `5.497` | `1.000` | `1.6960 ± 0.0656` | `8.827e+07` | `1.186e+04` | `7.036` | `1.254e+07` | `1.686e+03` |
| `results_6.json.gz` | `prs_k0_N512_xi6` | `1600` | `244` | `61` | `7442` | `5.497` | `1.000` | `1.7200 ± 0.0727` | `8.962e+07` | `1.204e+04` | `7.058` | `1.270e+07` | `1.706e+03` |
| `results_7.json.gz` | `prs_k0_N512_xi6` | `1600` | `244` | `61` | `7442` | `5.497` | `1.000` | `1.7554 ± 0.0542` | `9.131e+07` | `1.227e+04` | `7.166` | `1.274e+07` | `1.712e+03` |
| `results_8.json.gz` | `inter_k1_N384_xi5` | `720` | `118` | `11.8` | `278.48` | `4.742` | `0.972` | `1.4764 ± 0.0451` | `9.252e+05` | `3.322e+03` | `3.213` | `2.882e+05` | `1.035e+03` |
| `results_9.json.gz` | `inter_k1_N384_xi5` | `720` | `118` | `11.8` | `278.48` | `4.742` | `0.972` | `1.4754 ± 0.0506` | `9.120e+05` | `3.275e+03` | `3.206` | `2.847e+05` | `1.022e+03` |
| `results_10.json.gz` | `inter_k1_N384_xi5` | `720` | `118` | `11.8` | `278.48` | `4.742` | `0.972` | `1.4741 ± 0.0540` | `9.405e+05` | `3.377e+03` | `3.286` | `2.865e+05` | `1.029e+03` |
| `results_11.json.gz` | `inter_k1_N384_xi5` | `720` | `118` | `11.8` | `278.48` | `4.742` | `0.972` | `1.4909 ± 0.0429` | `9.246e+05` | `3.320e+03` | `3.264` | `2.834e+05` | `1.018e+03` |
| `results_12.json.gz` | `phys_k2_N512_xi12` | `640` | `120` | `5` | `50` | `4.644` | `0.866` | `1.3385 ± 0.0242` | `9.662e+04` | `1.932e+03` | `2.517` | `3.842e+04` | `7.684e+02` |
| `results_13.json.gz` | `phys_k2_N512_xi12` | `640` | `120` | `5` | `50` | `4.644` | `0.866` | `1.3629 ± 0.0286` | `9.976e+04` | `1.995e+03` | `2.506` | `3.982e+04` | `7.964e+02` |
| `results_14.json.gz` | `phys_k2_N512_tilt` | `640` | `120` | `5` | `50` | `4.644` | `0.866` | `1.4678 ± 0.0339` | `1.472e+05` | `2.945e+03` | `4.664` | `3.158e+04` | `6.316e+02` |
| `results_15.json.gz` | `phys_k2_N512_tilt` | `640` | `120` | `5` | `50` | `4.644` | `0.866` | `1.4741 ± 0.0293` | `1.517e+05` | `3.035e+03` | `4.711` | `3.221e+04` | `6.442e+02` |

### 5b. Final Archived Snapshot per Shard (Includes Under-Resolved Diagnostics)

| Shard | Label | Step | `tau` | `a` | `2a^2` | `log(m_r/H)` | `m_r dx` | `xi ± std` | `Omega_GW` raw | `Omega_GW` cor | `Omega_a^kin` | Ratio raw | Ratio cor |
|---|---|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|
| `results_0.json.gz` | `phys_k2_N512_xi6` | `1600` | `264` | `11` | `242` | `6.221` | `1.905` (under-resolved) | `1.7814 ± 0.0971` | `2.904e+06` | `1.200e+04` | `9.304` | `3.119e+05` | `1.289e+03` |
| `results_1.json.gz` | `phys_k2_N512_xi6` | `1600` | `264` | `11` | `242` | `6.221` | `1.905` (under-resolved) | `1.7626 ± 0.0576` | `2.938e+06` | `1.214e+04` | `9.285` | `3.164e+05` | `1.308e+03` |
| `results_2.json.gz` | `phys_k2_N512_xi6` | `1600` | `264` | `11` | `242` | `6.221` | `1.905` (under-resolved) | `1.7543 ± 0.0815` | `3.038e+06` | `1.255e+04` | `9.673` | `3.140e+05` | `1.298e+03` |
| `results_3.json.gz` | `phys_k2_N512_xi6` | `1600` | `264` | `11` | `242` | `6.221` | `1.905` (under-resolved) | `1.7068 ± 0.0835` | `2.869e+06` | `1.185e+04` | `9.501` | `3.019e+05` | `1.248e+03` |
| `results_4.json.gz` | `prs_k0_N512_xi6` | `1600` | `244` | `61` | `7442` | `5.497` | `1.000` (ok (marginal)) | `1.6578 ± 0.0917` | `8.804e+07` | `1.183e+04` | `7.103` | `1.241e+07` | `1.668e+03` |
| `results_5.json.gz` | `prs_k0_N512_xi6` | `1600` | `244` | `61` | `7442` | `5.497` | `1.000` (ok (marginal)) | `1.6960 ± 0.0656` | `8.827e+07` | `1.186e+04` | `7.036` | `1.254e+07` | `1.686e+03` |
| `results_6.json.gz` | `prs_k0_N512_xi6` | `1600` | `244` | `61` | `7442` | `5.497` | `1.000` (ok (marginal)) | `1.7200 ± 0.0727` | `8.962e+07` | `1.204e+04` | `7.058` | `1.270e+07` | `1.706e+03` |
| `results_7.json.gz` | `prs_k0_N512_xi6` | `1600` | `244` | `61` | `7442` | `5.497` | `1.000` (ok (marginal)) | `1.7554 ± 0.0542` | `9.131e+07` | `1.227e+04` | `7.166` | `1.274e+07` | `1.712e+03` |
| `results_8.json.gz` | `inter_k1_N384_xi5` | `1200` | `190` | `19` | `722` | `5.456` | `1.233` (under-resolved) | `1.6550 ± 0.0944` | `5.196e+06` | `7.196e+03` | `5.449` | `9.535e+05` | `1.321e+03` |
| `results_9.json.gz` | `inter_k1_N384_xi5` | `1200` | `190` | `19` | `722` | `5.456` | `1.233` (under-resolved) | `1.6610 ± 0.0850` | `5.095e+06` | `7.057e+03` | `5.395` | `9.447e+05` | `1.308e+03` |
| `results_10.json.gz` | `inter_k1_N384_xi5` | `1200` | `190` | `19` | `722` | `5.456` | `1.233` (under-resolved) | `1.6546 ± 0.1064` | `5.188e+06` | `7.186e+03` | `5.425` | `9.570e+05` | `1.326e+03` |
| `results_11.json.gz` | `inter_k1_N384_xi5` | `1200` | `190` | `19` | `722` | `5.456` | `1.233` (under-resolved) | `1.6476 ± 0.0974` | `5.227e+06` | `7.239e+03` | `5.508` | `9.500e+05` | `1.316e+03` |
| `results_12.json.gz` | `phys_k2_N512_xi12` | `1600` | `264` | `11` | `242` | `6.221` | `1.905` (under-resolved) | `1.6798 ± 0.0730` | `2.267e+06` | `9.368e+03` | `6.193` | `3.662e+05` | `1.513e+03` |
| `results_13.json.gz` | `phys_k2_N512_xi12` | `1600` | `264` | `11` | `242` | `6.221` | `1.905` (under-resolved) | `1.7496 ± 0.0887` | `2.354e+06` | `9.727e+03` | `6.265` | `3.756e+05` | `1.552e+03` |
| `results_14.json.gz` | `phys_k2_N512_tilt` | `1600` | `264` | `11` | `242` | `6.221` | `1.905` (under-resolved) | `1.5053 ± 0.1087` | `4.415e+06` | `1.824e+04` | `15.431` | `2.859e+05` | `1.181e+03` |
| `results_15.json.gz` | `phys_k2_N512_tilt` | `1600` | `264` | `11` | `242` | `6.221` | `1.905` (under-resolved) | `1.5044 ± 0.1439` | `4.405e+06` | `1.820e+04` | `15.456` | `2.851e+05` | `1.178e+03` |

## 6. Verification

Pure Python 3 standard library only (zero external dependencies):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verified byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `37bcdb5eff9a655dd8d2a8ce0877e92a2abbf17522e7e6f007c480b0671c4c32`).
- Verifies `18` manifest files, patched `data/solve.cpp.gz` prefactor, zero NaN/Inf, `176` ensemble snapshots (`2024` realization snapshots) for spectral-integral / `m_r dx` / `log(m_r/H)` / ratio consistency, `88` rescaled observable checks, pooled `5`-setup statistics, and the `4` equal-`log(m_r/H)` comparison snapshots across `kappa = 0, 1, 2`.
- Rejects `6/6` fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_observable`, `perturbed_gw_rescale`, `perturbed_resolution_cut`, `perturbed_flag`).
