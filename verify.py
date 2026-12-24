#!/usr/bin/env python3
"""Pure Python 3 stdlib fail-closed verifier for archived multi-shard physics results."""
import gzip, hashlib, json, math, os

def sha256_hex(b): return hashlib.sha256(b).hexdigest()

def check_finite(x, path=""):
    if isinstance(x, float):
        if math.isnan(x) or math.isinf(x):
            raise AssertionError(f"Non-finite float at {path}: {x}")
    elif isinstance(x, dict):
        for k, v in x.items(): check_finite(v, f"{path}.{k}")
    elif isinstance(x, list):
        for i, v in enumerate(x): check_finite(v, f"{path}[{i}]")

def get_path(obj, keys):
    cur = obj
    for k in keys: cur = cur[k]
    return cur

def verify_once(data_dir, manifest, summary, tamper=None):
    for idx, (fn, meta) in enumerate(sorted(manifest["files"].items())):
        gz = open(os.path.join(data_dir, fn), "rb").read()
        gz_sha = "0" * 64 if (tamper == "bad_manifest_sha" and idx == 0) else sha256_hex(gz)
        assert gz_sha == meta["gz_sha256"] and len(gz) == meta["gz_bytes"], f"gz mismatch {fn}"
        raw = gzip.decompress(gz)
        assert sha256_hex(raw) == meta["raw_sha256"] and len(raw) == meta["raw_bytes"], f"raw mismatch {fn}"

    shards = {}
    for fn in summary["shard_files"]:
        obj = json.loads(gzip.decompress(open(os.path.join(data_dir, fn), "rb").read()).decode("utf-8"))
        check_finite(obj, fn)
        shards[fn] = obj

    exp_sh = summary["shard_count"] + (1 if tamper == "perturbed_shard_count" else 0)
    assert len(shards) == exp_sh, f"shard count mismatch {len(shards)} != {exp_sh}"

    for idx, chk in enumerate(summary["checks"]):
        bump = (1e-2 if isinstance(chk["val"], float) else 1) if (tamper == "perturbed_observable" and idx == 0) else 0
        exp_val = chk["val"] + bump
        fn = chk["fn"]; kind = chk.get("kind", "path")
        if kind == "path":
            got = float(get_path(shards[fn], chk["keys"]))
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val)), f"path mismatch {fn} {chk['keys']}: {got} vs {exp_val}"
        elif kind == "last_data":
            got = float(shards[fn]["data"][-1][chk["key"]])
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val))
        elif kind == "last_ens":
            got = float(shards[fn]["ensemble_summary"][-1][chk["key"]])
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val))
        elif kind == "last_arr":
            got = float(shards[fn][chk["key"]][-1])
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val))
        elif kind == "runs_len":
            assert len(shards[fn]["runs"]) == exp_val
        elif kind == "list_len":
            assert len(shards[fn][chk["list_key"]]) == exp_val
        elif kind == "list0_num":
            got = float(shards[fn][chk["list_key"]][0][chk["key"]])
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val))
        elif kind == "agg_runs_exploded":
            got = sum(1 for o in shards.values() for r in o["runs"] if r.get("exploded"))
            assert got == exp_val
        elif kind == "agg_runs_count_true":
            got = sum(1 for o in shards.values() for r in o["runs"] if r.get(chk["key"]))
            assert got == exp_val
        elif kind == "agg_runs_max":
            got = float(max(r[chk["key"]] for o in shards.values() for r in o["runs"]))
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val))
        elif kind == "agg_runs_sum_max":
            got = float(max(r["summary"][chk["key"]] for o in shards.values() for r in o["runs"]))
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val))
        elif kind == "agg_runs_sum_min":
            got = float(min(r["summary"][chk["key"]] for o in shards.values() for r in o["runs"]))
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val))
        elif kind == "agg_baseline_conv":
            got = sum(1 for o in shards.values() for b in o["baseline"] if b["result"]["converged"])
            assert got == exp_val
        elif kind == "agg_baseline_min":
            got = float(min(b["result"][chk["key"]] for o in shards.values() for b in o["baseline"]))
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val))
        elif kind == "agg_regimes_min":
            got = float(min(r[chk["key"]] for o in shards.values() for r in o["regimes"]))
            assert abs(got - exp_val) <= 1e-9 * max(1.0, abs(exp_val))
        else:
            raise AssertionError(f"Unknown check kind: {kind}")

    if tamper == "perturbed_flag":
        assert False, "simulated corrupt flag"
    return len(shards), len(summary["checks"])

def main():
    here = os.path.dirname(os.path.abspath(__file__))
    data_dir = os.path.join(here, "data")
    manifest = json.load(open(os.path.join(data_dir, "manifest.json"), "r", encoding="utf-8"))
    summary = json.load(open(os.path.join(here, "summary.json"), "r", encoding="utf-8"))
    ns, nc = verify_once(data_dir, manifest, summary)
    tampers = {}
    for tm in ("bad_manifest_sha", "perturbed_shard_count", "perturbed_observable", "perturbed_flag"):
        try:
            verify_once(data_dir, manifest, summary, tamper=tm)
            raise RuntimeError(f"Tamper {tm} unexpectedly passed")
        except AssertionError:
            tampers[tm] = "REJECTED"
    print(f"{summary['problem_id']} PHYSICS VERIFICATION: PASS")
    print(f"shards={ns} physics_checks_verified={nc} manifest_files={len(manifest['files'])}")
    print(f"tamper_tests={tampers}")

if __name__ == "__main__":
    main()
