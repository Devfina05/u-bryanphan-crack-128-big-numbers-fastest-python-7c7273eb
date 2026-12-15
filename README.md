# u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Devfina05/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Devfina05/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

**Batch Pollard–Brent Factorer** — factors up to 128 integers below 2^62
into primes in pure Python (`main.py`, standard library only), reading
`/input/<id>.in` and writing `/output/<id>.out`, one line of
space-separated prime factors per input number. With no `/input`
directory it reads stdin and writes stdout, for the brief's sample check:

```sh
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py
# 2 2 2 3 3 5
# 999999937
# 1000000007 1000000009
```

## How it is fast

1. **Primorial gcd stripping.** Every prime factor ≤ 1000 is removed with
   one C-implemented `gcd(x, primorial)` instead of 168 Python trial
   divisions. Only a nontrivial gcd triggers the walk over small primes
   that recovers factors and multiplicities.
2. **Deterministic Miller–Rabin.** Proven small base sets below their
   thresholds (31/73; 2/7/61; first five primes; first seven primes) and
   Jim Sinclair's seven bases, proven for all n < 2^64, above them. A
   remainder below 1009² with no factor ≤ 1000 is prime outright. This
   rejects the strong pseudoprimes and Carmichael numbers the tests plant
   (e.g. 3825123056546413051, a strong pseudoprime to the first eleven
   prime bases).
3. **Batch Pollard–Brent rho.** Remaining composites are sorted and run
   in groups of eight through their *product modulus*: one Python loop
   advances the rho sequence modulo every prime factor in the group at
   once, in C big-integer arithmetic, with a batched gcd every 64 steps.
   Whichever member collides first is split off and the same sequence,
   reduced modulo the smaller product, continues for the rest — so
   iterations track the hardest member of a group, not the sum. When one
   member is left, the gcd accumulator's reduction is deferred eight
   steps at a time.
4. **Perfect powers** (squares via `isqrt`, cubes via a verified rounded
   cube root) are recognised directly and never reach rho; duplicates
   are factored once.

Everything is deterministic: fixed polynomial, fixed start, fixed order,
so repeated runs write identical bytes.

See [VERIFY.md](VERIFY.md) for correctness and benchmark evidence.
