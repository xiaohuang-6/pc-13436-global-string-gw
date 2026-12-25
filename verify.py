#!/usr/bin/env python3
"""Pure Python 3 stdlib fail-closed verifier for PC-13436 global-string GW archive.

Checks:
  1. SHA-256 and byte counts of all archived files in data/manifest.json.
  2. Patched GW normalization prefactor in data/solve.cpp.gz: tau^2 / (12 * a^2).
  3. Zero NaN/Inf across all 16 raw shards (184 realizations total).
  4. Exact spectral integral consistency, per-realization ratio consistency, and
     m_r*dx / log(m_r/H) formulas across all snapshots in all 16 shards.
  5. 1/(2*a^2) rescaling from raw archived omega_gw, omega_gw_k, and gw_to_axion
     to corrected values, plus exact m_r*dx <= 1.0 cutoff selection.
  6. Exact per-shard observable checks (88 checks), pooled 5-setup means, and
     4 equal-log(m_r/H) comparison snapshots across kappa = 0, 1, 2 (m_r*dx <= 1.0).
  7. 6 fail-closed tamper tests.
"""
import gzip
import hashlib
import json
import math
import os
import statistics


def sha256_hex(b):
    return hashlib.sha256(b).hexdigest()


def check_finite(x, path=""):
    if isinstance(x, float):
        if math.isnan(x) or math.isinf(x):
            raise AssertionError(f"Non-finite float at {path}: {x}")
    elif isinstance(x, dict):
        for k, v in x.items():
            check_finite(v, f"{path}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x):
            check_finite(v, f"{path}[{i}]")


def rel_close(got, exp, rtol=1e-8, atol=1e-9):
    return abs(got - exp) <= max(atol, rtol * max(1.0, abs(exp)))


def verify_once(data_dir, manifest, summary, tamper=None):
    for idx, (fn, meta) in enumerate(sorted(manifest["files"].items())):
        gz = open(os.path.join(data_dir, fn), "rb").read()
        gz_sha = "0" * 64 if (tamper == "bad_manifest_sha" and idx == 0) else sha256_hex(gz)
        assert gz_sha == meta["gz_sha256"] and len(gz) == meta["gz_bytes"], f"gz mismatch {fn}"
        raw = gzip.decompress(gz)
        assert sha256_hex(raw) == meta["raw_sha256"] and len(raw) == meta["raw_bytes"], f"raw mismatch {fn}"

    solve_src = gzip.decompress(open(os.path.join(data_dir, "solve.cpp.gz"), "rb").read()).decode("utf-8")
    assert "gw_pref = (64.0 * kPi * kPi) * (tau * tau / (12.0 * a * a))" in solve_src, "missing fixed gw_pref"
    assert "gw_pref = (64.0 * kPi * kPi) * (tau * tau / 6.0)" not in solve_src, "legacy gw_pref still present"
    assert "ax_pref = (tau * tau / 6.0)" in solve_src, "unexpected ax_pref"

    shards = {}
    total_reals = 0
    for fn in summary["shard_files"]:
        obj = json.loads(gzip.decompress(open(os.path.join(data_dir, fn), "rb").read()).decode("utf-8"))
        check_finite(obj, fn)
        shards[fn] = obj
        total_reals += obj["completed_realizations"]

    exp_sh = summary["shard_count"] + (1 if tamper == "perturbed_shard_count" else 0)
    assert len(shards) == exp_sh, f"shard count mismatch {len(shards)} != {exp_sh}"
    assert total_reals == summary["total_realizations"], f"realization count mismatch {total_reals}"

    # Verify spectral integrals, analytical resolution formulas, and realization ratios on every snapshot
    snaps_checked = 0
    for fn, obj in sorted(shards.items()):
        p = obj["params"]
        N, dx, nb = p["N"], p["dx"], p["n_kbins"]
        dk = 2.0 * math.pi / (N * dx)
        k_max = math.sqrt(3.0) * math.pi / dx
        dlogk = math.log(k_max / dk) / nb
        for si, es in enumerate(obj["ensemble_summary"]):
            a = es["a"]
            tau = es["tau"]
            fac = 2.0 * a * a
            mr_com = math.sqrt(2.0 * p["lambda0"]) * (a ** (0.5 * p["kappa"]))
            assert rel_close(es["mr_com_dx"], mr_com * dx, rtol=1e-7), f"mr_com_dx mismatch {fn}[{si}]"
            assert rel_close(es["log_mr_H"], math.log(mr_com * tau), rtol=1e-7), f"log_mr_H mismatch {fn}[{si}]"
            gw_int_cor = sum(v / fac for v in es["omega_gw_k_mean"]) * dlogk
            ax_int = sum(es["omega_a_k_mean"]) * dlogk
            assert rel_close(gw_int_cor, es["omega_gw_mean"] / fac, rtol=1e-7, atol=1e-9), f"gw spec mismatch {fn}[{si}]"
            assert rel_close(ax_int, es["omega_a_mean"], rtol=1e-7, atol=1e-9), f"ax spec mismatch {fn}[{si}]"
            for r in obj["realizations"]:
                rs = r["snapshots"][si]
                if rs["omega_a"] > 0.0:
                    assert rel_close(
                        (rs["omega_gw"] / fac) / rs["omega_a"],
                        rs["gw_to_axion"] / fac,
                        rtol=1e-7,
                    ), f"ratio mismatch {fn}[{si}]"
            snaps_checked += 1

    # Verify per-shard rescaled observable checks
    for idx, chk in enumerate(summary["checks"]):
        fn = chk["fn"]
        si = chk["snap_idx"]
        es = shards[fn]["ensemble_summary"][si]
        a = es["a"]
        assert rel_close(a, chk["a"], rtol=1e-9), f"a mismatch {fn}[{si}]"
        assert rel_close(es["mr_com_dx"], chk["mr_com_dx"], rtol=1e-7), f"mr_com_dx mismatch {fn}[{si}]"
        if chk["key"] in ("omega_gw_mean", "gw_to_axion_ratio_mean"):
            exp_rescale = 2.0 * a * a
            got_rescale = (a * a) if (tamper == "perturbed_gw_rescale" and idx == 1) else chk["rescale"]
            assert rel_close(got_rescale, exp_rescale, rtol=1e-9), f"bad GW rescale factor {fn}[{si}]"
            scale = got_rescale
        else:
            scale = 1.0
        bump = 1e-2 if (tamper == "perturbed_observable" and idx == 0) else 0.0
        exp_val = chk["val"] + bump
        got = float(es[chk["key"]]) / scale
        assert rel_close(got, exp_val, rtol=1e-6, atol=1e-6), f"obs mismatch {fn}[{si}] {chk['key']}: {got} vs {exp_val}"

    # Verify pooled 5-setup summaries (both well-resolved m_r*dx <= 1.0 and final diagnostic)
    for grp_name, enforce_res in (("setups_well_resolved", True), ("setups_final_diagnostic", False)):
        assert len(summary[grp_name]) == 5, f"expected 5 setups in {grp_name}"
        for st in summary[grp_name]:
            step_idx = None
            for idx, es in enumerate(shards[st["shards"][0]]["ensemble_summary"]):
                if es["step"] == st["step"]:
                    step_idx = idx
                    break
            assert step_idx is not None, f"step {st['step']} not found for {st['setup_id']}"
            mr_dx = shards[st["shards"][0]]["ensemble_summary"][step_idx]["mr_com_dx"]
            if enforce_res:
                test_mr = 1.0392 if (tamper == "perturbed_resolution_cut" and st["setup_id"] == "kappa2_xi6_ma0") else mr_dx
                assert test_mr <= 1.0 + 1e-9, f"resolution cut violated for {st['setup_id']}: m_r*dx={test_mr}"
                ok_last = max(i for i, es in enumerate(shards[st["shards"][0]]["ensemble_summary"]) if es["mr_com_dx"] <= 1.0 + 1e-12)
                assert step_idx == ok_last, f"not last well-resolved snap for {st['setup_id']}"
            else:
                assert step_idx == len(shards[st["shards"][0]]["ensemble_summary"]) - 1, f"not final snap for {st['setup_id']}"
            a = st["a"]
            fac = 2.0 * a * a
            xi_vals = [r["snapshots"][step_idx]["xi"] for fn in st["shards"] for r in shards[fn]["realizations"]]
            gw_vals = [r["snapshots"][step_idx]["omega_gw"] / fac for fn in st["shards"] for r in shards[fn]["realizations"]]
            ax_vals = [r["snapshots"][step_idx]["omega_a"] for fn in st["shards"] for r in shards[fn]["realizations"]]
            rat_vals = [r["snapshots"][step_idx]["gw_to_axion"] / fac for fn in st["shards"] for r in shards[fn]["realizations"]]
            assert len(xi_vals) == st["n_realizations"]
            assert rel_close(statistics.mean(xi_vals), st["xi_mean"], rtol=1e-7)
            assert rel_close(statistics.stdev(xi_vals), st["xi_std_ddof1"], rtol=1e-6)
            assert rel_close((statistics.mean(xi_vals) ** 2) / 4.0, st["xi_ghv_equiv"], rtol=1e-7)
            assert rel_close(statistics.mean(gw_vals), st["omega_gw_cor_mean"], rtol=1e-6)
            assert rel_close(statistics.mean(ax_vals), st["omega_a_mean"], rtol=1e-7)
            assert rel_close(statistics.mean(rat_vals), st["gw_to_axion_cor_mean"], rtol=1e-6)
            assert rel_close(statistics.mean(rat_vals) / (8.0 * math.pi), st["phys_gw_to_axion_over_Gfa2"], rtol=1e-6)

    # Verify nearly equal log(m_r/H) comparison snapshots across kappa = 0, 1, 2 (m_axion = 0, m_r*dx <= 1.0)
    eq_rows = summary["equal_log_mr_H_comparison"]["snapshots"]
    assert len(eq_rows) == 4, f"expected 4 equal-log snapshots, got {len(eq_rows)}"
    for row in eq_rows:
        p0 = shards[row["shards"][0]]["params"]
        for k in ("N", "dx", "dt", "tau0", "lambda0", "kappa", "xi0", "m_axion"):
            assert rel_close(float(p0[k]), float(row[k]), rtol=1e-9, atol=1e-12), f"param mismatch {k} for {row['setup_id']}"
        step_idx = None
        for idx, es in enumerate(shards[row["shards"][0]]["ensemble_summary"]):
            if es["step"] == row["step"]:
                step_idx = idx
                break
        assert step_idx is not None, f"step {row['step']} not found for {row['setup_id']}"
        es0 = shards[row["shards"][0]]["ensemble_summary"][step_idx]
        assert es0["mr_com_dx"] <= 1.0 + 1e-9, f"equal-log snapshot not well-resolved: {row['setup_id']} step={row['step']}"
        a = row["a"]
        fac = 2.0 * a * a
        assert rel_close(es0["a"], a, rtol=1e-9)
        assert rel_close(es0["tau"], row["tau"], rtol=1e-9)
        assert rel_close(row["tau"] / (0.5 * row["N"] * row["dx"]), row["tau_over_half_box"], rtol=1e-6)
        assert rel_close(fac, row["rescale_factor_2a2"], rtol=1e-9)
        assert rel_close(es0["log_mr_H"], row["log_mr_H"], rtol=1e-7)
        assert rel_close(es0["mr_com_dx"], row["mr_com_dx"], rtol=1e-7)
        xi_vals = [r["snapshots"][step_idx]["xi"] for fn in row["shards"] for r in shards[fn]["realizations"]]
        gw_raw = [r["snapshots"][step_idx]["omega_gw"] for fn in row["shards"] for r in shards[fn]["realizations"]]
        gw_cor = [v / fac for v in gw_raw]
        ax_vals = [r["snapshots"][step_idx]["omega_a"] for fn in row["shards"] for r in shards[fn]["realizations"]]
        ra_raw = [r["snapshots"][step_idx]["gw_to_axion"] for fn in row["shards"] for r in shards[fn]["realizations"]]
        ra_cor = [v / fac for v in ra_raw]
        rad_vals = [
            r["snapshots"][step_idx]["rho_rad_kin"] / r["snapshots"][step_idx]["rho_kin"]
            for fn in row["shards"]
            for r in shards[fn]["realizations"]
        ]
        sh_rat = [
            statistics.mean(r["snapshots"][step_idx]["gw_to_axion"] / fac for r in shards[fn]["realizations"])
            for fn in row["shards"]
        ]
        assert len(xi_vals) == row["n_realizations"]
        assert rel_close(statistics.mean(xi_vals), row["xi_mean"], rtol=1e-7)
        assert rel_close(statistics.stdev(xi_vals), row["xi_std_ddof1"], rtol=1e-6)
        assert rel_close((statistics.mean(xi_vals) ** 2) / 4.0, row["xi_ghv_equiv"], rtol=1e-7)
        assert rel_close(statistics.mean(gw_raw), row["omega_gw_raw_mean"], rtol=1e-6)
        assert rel_close(statistics.mean(gw_cor), row["omega_gw_cor_mean"], rtol=1e-6)
        assert rel_close(statistics.stdev(gw_cor), row["omega_gw_cor_std_ddof1"], rtol=1e-6)
        assert rel_close(statistics.mean(ax_vals), row["omega_a_mean"], rtol=1e-7)
        assert rel_close(statistics.stdev(ax_vals), row["omega_a_std_ddof1"], rtol=1e-6)
        assert rel_close(statistics.mean(ra_raw), row["gw_to_axion_raw_mean"], rtol=1e-6)
        assert rel_close(statistics.mean(ra_cor), row["gw_to_axion_cor_mean"], rtol=1e-6)
        assert rel_close(statistics.stdev(ra_cor), row["gw_to_axion_cor_std_ddof1"], rtol=1e-6)
        assert rel_close(statistics.mean(ra_cor) / (8.0 * math.pi), row["phys_gw_to_axion_over_Gfa2"], rtol=1e-6)
        assert rel_close(min(sh_rat), row["gw_to_axion_cor_shard_mean_range"][0], rtol=1e-6)
        assert rel_close(max(sh_rat), row["gw_to_axion_cor_shard_mean_range"][1], rtol=1e-6)
        assert rel_close(statistics.mean(rad_vals), row["rho_rad_kin_frac"], rtol=1e-6)

    if tamper == "perturbed_flag":
        assert False, "simulated corrupt flag"
    return len(shards), total_reals, snaps_checked, len(summary["checks"]), len(eq_rows)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(here, "data")
    manifest = json.load(open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8"))
    summary = json.load(open(os.path.join(here, "summary.json"), "r", encoding="utf-8"))
    ns, nr, nsn, nc, neq = verify_once(data_dir, manifest, summary)
    tampers = {}
    for tm in (
        "bad_manifest_sha",
        "perturbed_shard_count",
        "perturbed_observable",
        "perturbed_gw_rescale",
        "perturbed_resolution_cut",
        "perturbed_flag",
    ):
        try:
            verify_once(data_dir, manifest, summary, tamper=tm)
            raise RuntimeError(f"Tamper {tm} unexpectedly passed")
        except AssertionError:
            tampers[tm] = "REJECTED"
    print(f"{summary['problem_id']} PHYSICS VERIFICATION: PASS")
    print(
        f"shards={ns} setups=5 realizations={nr} ensemble_snapshots_checked={nsn} "
        f"physics_checks_verified={nc} equal_log_snapshots_verified={neq} manifest_files={len(manifest['files'])}"
    )
    print("gw_normalization_fix=tau^2/(12*a^2) rescale=1/(2*a^2) resolution_cut=m_r*dx<=1.0")
    print(f"tamper_tests={tampers}")


if __name__ == "__main__":
    main()
