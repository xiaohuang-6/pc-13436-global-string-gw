# Verification Log — PC-13436

- Original commit (`0bf36b168d5db8ac374c90f80fe21e70c6d5790d`): losslessly archived `problem.json`, solver source, and `16` non-smoke result shards (`184` realizations across `5` setups) with deterministic `gzip -9 -n` (`mtime=0`).
- Revision 1 (addressing issue `#6965` review):
  - Fixed GW normalization in `data/solve.cpp.gz` (`measure_spectra`): changed `gw_pref` from `(8 pi)^2 tau^2 / 6` to `(8 pi)^2 tau^2 / (12 a^2)` and differentially verified exact `2 a^2` scaling against the pre-fix solver on a `16^3` test lattice (`old/new = 12.5000000005` at `a=2.5`, `2a^2 = 12.5`; `xi` and `Omega_a` unchanged to `0.00`).
  - Kept all `16` raw `data/results_*.json.gz` shards untouched for full provenance (pre-fix `solve.cpp.gz` SHA-256 recorded in `data/manifest.json`) and rescaled all GW observables/spectra/ratios by `1 / (2 a^2)` in `verify.py` and `summary.json`.
  - Split reporting across all `5` setups separately, defined `xi = tau sqrt(L / V)` (and `xi_GHV = xi^2 / 4`) and the exact GW/axion ratio convention, added honest comparison to `arXiv:2101.11007`, and restricted primary quoted results to `m_r dx <= 1.0` with late `m_r dx > 1.0` snapshots segregated as under-resolved diagnostics.
  - Upgraded pure-stdlib `verify.py` to check `18` manifest files, `176` ensemble snapshots (`2024` realization snapshots), `88` rescaled observable checks, pooled `5`-setup means, patched `solve.cpp.gz`, and `6/6` fail-closed tamper tests (`bad_manifest_sha`, `perturbed_shard_count`, `perturbed_observable`, `perturbed_gw_rescale`, `perturbed_resolution_cut`, `perturbed_flag`).
- Confirmed byte-identical `verify.sh` output across two consecutive runs (`b1d04c30d05362f496017a57c61c703bf702270c2e3819a6f211b81850b809a6`).
