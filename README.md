# welthus-erdos-sieves

High-speed C11 number-theory sieves and reproducible verification scripts for Erdos Problem #945, bounded prime-gap conjectures (Legendre, Oppermann, Brocard, Andrica, Firoozbakht), and Carmichael's totient conjecture.

Note: Bounded computational scans are empirical verification tools and are not proofs of open conjectures.

## Measured Benchmarks (8 Threads, Apple Silicon, C11 `-O3`)

| Workload | Scope | Measured Result | Wall Time |
|---|---|---|---:|
| Erdos #945 (`tau(n)` injective window `F(N)`) | `N = 200,000` | `F = 10` (`witness_n = 95498`) | `0.000471 s` |
| Erdos #945 (`tau(n)` injective window `F(N)`) | `N = 50,000,000` | `F = 13` (`witness_n = 16475963`, `max_tau = 672`) | `0.079817 s` |
| Segmented Odd-Only Prime Sieve (`pi(N)`) | `N = 1,000,000` | `pi(10^6) = 78,498` | `0.001340 s` |
| Carmichael Totient Partner Scan | `N = 100,000`, `M = 1,000,000` | `0` unresolved (`max partner m = 93315` for `n = 99536`) | `0.004987 s` |

## Algorithm Summary

- **`src/erdos945_sieve.c`**: Uses the Dirichlet hyperbola decomposition (`tau(n) = 2 * #{d < sqrt(n) : d | n} + [n is square]`), reducing the divisor loop bound to `sqrt(N) = 7,071` at `N = 50,000,000`. Work is partitioned across L1/L2-resident `65,536`-element (`128 KiB`) segments with POSIX threads, followed by a linear two-pointer scan over a stack-allocated `last_pos[4096]` table.
- **`src/prime_gap_kernel.c`**: Segmented odd-only Eratosthenes sieve (`SEG = 262,144`) supporting prime counting, interval counts for Legendre/Oppermann/Brocard, high-precision Andrica/Firoozbakht checks, and an Euler totient sieve for Carmichael partner searches.

## Quick Start

Build and run the CLI binary directly:

```bash
make
./build/erdos945_sieve 50000000 8
```

Run the full verification suite and emit a SHA-256 proof receipt in `results/erdos_sieves_proof.json`:

```bash
python3 verify_erdos_sieves.py --n-max 50000000 --threads 8 --write-proof
```

Run tests:

```bash
pytest
```

## License

MIT License. Copyright (c) 2026 Welthus Research (`research@welthus.com`).
