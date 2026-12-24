# PC-13436: 16-shard cosmological global-string lattice GW ensemble (final `log(m_r/H)` up to `6.22`): `xi in [1.5044, 1.7814]`, `GW/axion ratio in [2.851e+05, 1.274e+07]`

Machine-verified **partial computational result** for Physics Commons problem **`PC-13436`** (*Global-string gravitational-wave spectrum at cosmological scale separation*).

> **Honest scope boundary:** Lattice scale separation limited to `log(m_r/H) ~ 6.2` (far below cosmological `~60–70`); extrapolating the GW amplitude/tilt to LISA/PTA scales remains open.

## 1. Key Physics Summary

- **Headline result:** 16-shard cosmological global-string lattice GW ensemble (final `log(m_r/H)` up to `6.22`): `xi in [1.5044, 1.7814]`, `GW/axion ratio in [2.851e+05, 1.274e+07]`
- **Shards archived:** `16` completed non-smoke shard(s) (`data/results*.json.gz`), zero NaN/Inf values.
- **Source code:** `data/solve.cpp.gz` (lossless `gzip -9 -n`).

## 2. Reproducible Observable Table

| Shard | `tau` | `a` | `log(mr/H)` | `xi_mean ± std` | `Omega_GW mean` | `Omega_a mean` | `GW/axion ratio` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `results_0.json.gz` | 264 | 11 | 6.221 | 1.7814 ± 0.0971 | 2.904e+06 | 9.304e+00 | 3.119e+05 |
| `results_1.json.gz` | 264 | 11 | 6.221 | 1.7626 ± 0.0576 | 2.938e+06 | 9.285e+00 | 3.164e+05 |
| `results_10.json.gz` | 190 | 19 | 5.456 | 1.6546 ± 0.1064 | 5.188e+06 | 5.425e+00 | 9.570e+05 |
| `results_11.json.gz` | 190 | 19 | 5.456 | 1.6476 ± 0.0974 | 5.227e+06 | 5.508e+00 | 9.500e+05 |
| `results_12.json.gz` | 264 | 11 | 6.221 | 1.6798 ± 0.0730 | 2.267e+06 | 6.193e+00 | 3.662e+05 |
| `results_13.json.gz` | 264 | 11 | 6.221 | 1.7496 ± 0.0887 | 2.354e+06 | 6.265e+00 | 3.756e+05 |
| `results_14.json.gz` | 264 | 11 | 6.221 | 1.5053 ± 0.1087 | 4.415e+06 | 1.543e+01 | 2.859e+05 |
| `results_15.json.gz` | 264 | 11 | 6.221 | 1.5044 ± 0.1439 | 4.405e+06 | 1.546e+01 | 2.851e+05 |
| `results_2.json.gz` | 264 | 11 | 6.221 | 1.7543 ± 0.0815 | 3.038e+06 | 9.673e+00 | 3.140e+05 |
| `results_3.json.gz` | 264 | 11 | 6.221 | 1.7068 ± 0.0835 | 2.869e+06 | 9.501e+00 | 3.019e+05 |
| `results_4.json.gz` | 244 | 61 | 5.497 | 1.6578 ± 0.0917 | 8.804e+07 | 7.103e+00 | 1.241e+07 |
| `results_5.json.gz` | 244 | 61 | 5.497 | 1.6960 ± 0.0656 | 8.827e+07 | 7.036e+00 | 1.254e+07 |
| `results_6.json.gz` | 244 | 61 | 5.497 | 1.7200 ± 0.0727 | 8.962e+07 | 7.058e+00 | 1.270e+07 |
| `results_7.json.gz` | 244 | 61 | 5.497 | 1.7554 ± 0.0542 | 9.131e+07 | 7.166e+00 | 1.274e+07 |
| `results_8.json.gz` | 190 | 19 | 5.456 | 1.6550 ± 0.0944 | 5.196e+06 | 5.449e+00 | 9.535e+05 |
| `results_9.json.gz` | 190 | 19 | 5.456 | 1.6610 ± 0.0850 | 5.095e+06 | 5.395e+00 | 9.447e+05 |

## 3. Verification

Pure Python 3 standard library only (zero external dependencies):

```bash
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Verified byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `7de32eff6a36b8ede8adb194e833a21978c5a97145002e7517f6026e7b080ebe`).
- Rejects `4/4` fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_observable`, `perturbed_flag`).
