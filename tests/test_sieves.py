"""Cross-verification tests for C11 Erdos #945, prime-count, and Carmichael sieves."""

from __future__ import annotations

import ctypes
from pathlib import Path

from verify_erdos_sieves import ensure_built, run_erdos945, run_prime_and_carmichael


def _python_tau_table(n_max: int) -> list[int]:
    t = [0] * (n_max + 1)
    for d in range(1, n_max + 1):
        for m in range(d, n_max + 1, d):
            t[m] += 1
    return t


def test_c11_tau_matches_exact_python() -> None:
    e945_so, _ = ensure_built()
    lib = ctypes.CDLL(str(e945_so))
    lib.erdos945_compute_tau.restype = ctypes.c_int
    lib.erdos945_compute_tau.argtypes = [
        ctypes.c_uint64,
        ctypes.c_int,
        ctypes.POINTER(ctypes.c_uint16),
    ]

    n_max = 5000
    buf = (ctypes.c_uint16 * (n_max + 1))()
    rc = lib.erdos945_compute_tau(n_max, 2, buf)
    assert rc == 0

    expected = _python_tau_table(n_max)
    actual = [int(buf[i]) for i in range(n_max + 1)]
    assert actual == expected


def test_erdos945_exact_pinned_values() -> None:
    e945_so, _ = ensure_built()
    pins = {100: 6, 1000: 7, 200_000: 10}
    for n_max, expected_f in pins.items():
        res = run_erdos945(e945_so, n_max, threads=4)
        assert res["F_exact"] == expected_f
    res_200k = run_erdos945(e945_so, 200_000, threads=4)
    assert res_200k["witness_n"] == 95498


def test_prime_count_and_carmichael_totient() -> None:
    _, pg_so = ensure_built()
    aux = run_prime_and_carmichael(pg_so, prime_limit=1_000_000, carmichael_n=20_000, carmichael_m=100_000)
    assert aux["prime_count"]["pi_n"] == 78498
    assert aux["carmichael_totient"]["unresolved_count"] == 0
