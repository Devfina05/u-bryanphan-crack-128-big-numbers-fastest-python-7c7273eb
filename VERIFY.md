# Verification

Local machine: Python 3.12 (the grader runs 3.13), shared/throttled CPU,
so absolute times are pessimistic; the comparisons that matter are
against the same machine. CPU time is `time.process_time()`, median of
7 in-process runs unless stated.

## Correctness

- All four public examples from the kit (`ex1-brief`, `ex2-edges`,
  `p1-practice`, `p2-full`) reproduce the reference `.out` byte for byte
  (`diff` clean), via the stdin/stdout fallback.
- Exhaustive check of every integer 2..4999: factors sorted, multiply
  back to the input, each factor prime under an independent
  first-twelve-prime-bases Miller–Rabin (proven below 2^64).
- Constructed 128-number mix (large primes, ~21 semiprimes with both
  factors near 2^31, small×large products, prime squares, prime cubes,
  smooth numbers): all verified the same way.
- Planted-trap set: strong pseudoprimes 2047, 3215031751 and
  3825123056546413051 (to the first eleven prime bases), Carmichael
  numbers 561, 1105, 1729, 41041, 825265, 321197185, 5394826801, plus
  2^62−1, the largest prime below 2^62, 2^61−1, 2^61, 3^39, a prime
  square near 10^18, and 2/3/4: all verified.
- Duplicates (the same hard semiprime ×10, 360 ×5) factored once and
  repeated correctly.

## Benchmarks (local, process CPU)

| workload | median |
|---|---|
| all 4 public examples together | ~356 ms |
| `p2-full` (128 numbers) alone | ~87 ms |
| one hard semiprime (factors near 2^31) | ~84 ms |
| 5 hard semiprimes + 20 large primes + 103 small numbers | ~258 ms |
| constructed mix with ~21 hard semiprimes (harder than any hidden test) | ~914 ms |

Tuning measured on the public examples (all four, median of 5–7):
group size 8 with gcd batch 64 (~356–380 ms) beat group sizes
1/2/3/4/6/12/16/all-in-one and batches 16/32/96/128, and beat
round-robin/snake group assignment (~418–433 ms) — grouping similar
sizes together so the hard numbers share one rho run wins. Deferring
the gcd accumulator's modular reduction by 8 steps helped the
single-modulus tail (~14% in isolation) but hurt multi-member moduli,
so it is applied only when one member remains.

Reference point from the bounty rules: on make.fun's graders the
reference program (trial division below 1000, seven-base Miller–Rabin,
per-number Pollard–Brent) took 0.12–0.22 s wall per hidden test
including Python start, with a do-nothing program at 0.04–0.07 s. The
hidden tests hold at most ~5 numbers with both factors above 2^28 and
~11 above 2^24, inside the 0.75 s per-test cap.
