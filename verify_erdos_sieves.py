#!/usr/bin/env python3
"""Compile and verify C11 sieves for Erdos Problem #945, prime gaps, and Carmichael totients."""

from __future__ import annotations

import argparse
import ctypes
import datetime as dt
import hashlib
import json
import subprocess
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent
BUILD_DIR = ROOT / "build"
RESULTS_DIR = ROOT / "results"


def ensure_built() -> tuple[Path, Path]:
    BUILD_DIR.mkdir(parents=True, exist_ok=True)
    e945_so = BUILD_DIR / "erdos945_sieve.so"
    pg_so = BUILD_DIR / "prime_gap_kernel.so"
    e945_src = ROOT / "src" / "erdos945_sieve.c"
    pg_src = ROOT / "src" / "prime_gap_kernel.c"

    if not e945_so.exists() or e945_so.stat().st_mtime < e945_src.stat().st_mtime:
        subprocess.run(
            ["gcc", "-O3", "-march=native", "-std=c11", "-shared", "-fPIC", str(e945_src), "-o", str(e945_so), "-lm", "-lpthread"],
            check=True,
        )
    if not pg_so.exists() or pg_so.stat().st_mtime < pg_src.stat().st_mtime:
        subprocess.run(
            ["gcc", "-O3", "-march=native", "-std=c11", "-shared", "-fPIC", str(pg_src), "-o", str(pg_so), "-lm"],
            check=True,
        )
    return e945_so, pg_so


def run_erdos945(e945_so: Path, n_max: int, threads: int = 8) -> dict[str, Any]:
    lib = ctypes.CDLL(str(e945_so))
    lib.erdos945_scan_f.restype = ctypes.c_int
    lib.erdos945_scan_f.argtypes = [
        ctypes.c_uint64,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint16),
    ]
    best_k = ctypes.c_uint64()
    best_n = ctypes.c_uint64()
    max_tau = ctypes.c_uint16()
    t0 = time.perf_counter()
    rc = lib.erdos945_scan_f(n_max, threads, ctypes.byref(best_k), ctypes.byref(best_n), ctypes.byref(max_tau))
    elapsed_s = round(time.perf_counter() - t0, 6)
    if rc != 0:
        raise RuntimeError(f"erdos945_scan_f failed with rc={rc}")
    return {
        "n_max": n_max,
        "threads": threads,
        "F_exact": int(best_k.value),
        "witness_n": int(best_n.value),
        "max_tau": int(max_tau.value),
        "elapsed_s": elapsed_s,
    }


def run_prime_and_carmichael(pg_so: Path, prime_limit: int = 1_000_000, carmichael_n: int = 100_000, carmichael_m: int = 1_000_000) -> dict[str, Any]:
    lib = ctypes.CDLL(str(pg_so))
    lib.count_primes.restype = ctypes.c_uint64
    lib.count_primes.argtypes = [ctypes.c_uint64, ctypes.c_uint64]
    lib.carmichael_scan.restype = ctypes.c_int64
    lib.carmichael_scan.argtypes = [
        ctypes.c_uint64,
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.POINTER(ctypes.c_uint64),
        ctypes.c_uint64,
        ctypes.POINTER(ctypes.c_uint64),
    ]

    t0 = time.perf_counter()
    pi_n = int(lib.count_primes(1, prime_limit))
    pi_elapsed_s = round(time.perf_counter() - t0, 6)

    nchk, mwn, mwm, nh = (ctypes.c_uint64() for _ in range(4))
    hard = (ctypes.c_uint64 * 64)()
    t1 = time.perf_counter()
    unresolved = int(
        lib.carmichael_scan(
            carmichael_n,
            carmichael_m,
            ctypes.byref(nchk),
            ctypes.byref(mwn),
            ctypes.byref(mwm),
            hard,
            32,
            ctypes.byref(nh),
        )
    )
    carm_elapsed_s = round(time.perf_counter() - t1, 6)
    return {
        "prime_count": {
            "limit": prime_limit,
            "pi_n": pi_n,
            "elapsed_s": pi_elapsed_s,
        },
        "carmichael_totient": {
            "n_checked": int(nchk.value),
            "partner_bound_m": carmichael_m,
            "unresolved_count": unresolved,
            "largest_smallest_partner": {"n": int(mwn.value), "m": int(mwm.value)},
            "elapsed_s": carm_elapsed_s,
        },
    }


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify Welthus Erdos C11 Sieves")
    ap.add_argument("--n-max", type=int, default=50_000_000, help="Upper bound N for Erdos #945")
    ap.add_argument("--threads", type=int, default=8, help="Worker thread count")
    ap.add_argument("--write-proof", action="store_true", help="Write JSON receipt to results/")
    args = ap.parse_args()

    e945_so, pg_so = ensure_built()
    res_200k = run_erdos945(e945_so, 200_000, threads=args.threads)
    res_main = run_erdos945(e945_so, args.n_max, threads=args.threads)
    res_aux = run_prime_and_carmichael(pg_so)

    payload: dict[str, Any] = {
        "schema": "welthus_erdos_sieves_proof.v1",
        "ts_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "erdos_945_200k": res_200k,
        "erdos_945_main": res_main,
        "auxiliary_sieves": res_aux,
        "source_sha256": {
            "erdos945_sieve.c": hashlib.sha256((ROOT / "src" / "erdos945_sieve.c").read_bytes()).hexdigest(),
            "prime_gap_kernel.c": hashlib.sha256((ROOT / "src" / "prime_gap_kernel.c").read_bytes()).hexdigest(),
        },
    }
    raw = json.dumps(payload, sort_keys=True).encode("utf-8")
    payload["receipt_sha256"] = hashlib.sha256(raw).hexdigest()

    if args.write_proof:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        out_path = RESULTS_DIR / "erdos_sieves_proof.json"
        out_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    print(json.dumps(payload, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
