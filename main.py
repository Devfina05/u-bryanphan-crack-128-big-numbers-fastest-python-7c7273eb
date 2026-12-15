"""Factor up to 128 integers below 2^62 into primes, fast in pure Python.

Strategy
--------
1. Strip every prime factor <= 1000 with a single gcd against the primorial
   (the product of those primes), computed in C, instead of trial-dividing
   by each prime in a Python loop.  Only when the gcd is nontrivial do we
   walk the small primes to recover the factors and their multiplicities.
2. Decide primality of what is left with deterministic Miller-Rabin:
   small base sets with proven thresholds for smaller remainders, and the
   seven-base set of Jim Sinclair that is proven for every n < 2^64.
   A remainder below 1009^2 with no factor <= 1000 is already prime.
3. Factor the remaining composites with Pollard's rho (Brent's cycle
   search, batched gcd) run *simultaneously* on groups of up to eight
   numbers through their product modulus.  One Python loop then advances
   the rho sequence modulo every prime factor in the group at once, in
   C-implemented big-integer arithmetic; a batched gcd reveals whichever
   component collided first, that component is split off, and the same
   sequence (reduced modulo the smaller product) keeps going for the
   rest.  Total iterations track the hardest number in a group rather
   than the sum over its members.
4. Perfect squares and cubes are recognised directly (isqrt / a rounded
   cube root, verified exactly), so prime powers never reach rho.

Everything is deterministic: fixed polynomial, fixed start, fixed order.
The integer 1 has no prime factors, so it produces an empty output line.
Input:  /input/<id>.in   (line 1 is N, then N integers)
Output: /output/<id>.out (one line of prime factors per integer)
With no /input directory it falls back to stdin/stdout for local checks.
"""

import os
from math import gcd, isqrt, prod

# All 168 primes <= 1000.
PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223,
    227, 229, 233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293,
    307, 311, 313, 317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383,
    389, 397, 401, 409, 419, 421, 431, 433, 439, 443, 449, 457, 461, 463,
    467, 479, 487, 491, 499, 503, 509, 521, 523, 541, 547, 557, 563, 569,
    571, 577, 587, 593, 599, 601, 607, 613, 617, 619, 631, 641, 643, 647,
    653, 659, 661, 673, 677, 683, 691, 701, 709, 719, 727, 733, 739, 743,
    751, 757, 761, 769, 773, 787, 797, 809, 811, 821, 823, 827, 829, 839,
    853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919, 929, 937, 941,
    947, 953, 967, 971, 977, 983, 991, 997,
)
PRIMORIAL = prod(PRIMES)

# Deterministic Miller-Rabin base sets (proven thresholds):
#   n < 9,080,191              -> bases 31, 73
#   n < 4,759,123,141          -> bases 2, 7, 61
#   n < 1,152,302,898,747      -> bases 2, 3, 5, 7, 11
#   n < 341,550,071,728,321    -> bases 2, 3, 5, 7, 11, 13, 17
#   n < 2^64                   -> Sinclair's seven bases
_BASES_SMALL = (31, 73)
_BASES_32 = (2, 7, 61)
_BASES_MID = (2, 3, 5, 7, 11)
_BASES_BIG = (2, 3, 5, 7, 11, 13, 17)
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)

# A remainder with no prime factor <= 1000 and below 1009^2 is prime.
_PRIME_BELOW = 1009 * 1009


def is_prime(n):
    """Deterministic primality for n < 2^64.

    Callers guarantee n has no prime factor <= 1000 (so n is odd, > 1000,
    and no base below is a multiple of n).
    """
    if n < _PRIME_BELOW:
        return True
    if n < 9080191:
        bases = _BASES_SMALL
    elif n < 4759123141:
        bases = _BASES_32
    elif n < 1152302898747:
        bases = _BASES_MID
    elif n < 341550071728321:
        bases = _BASES_BIG
    else:
        bases = _BASES_64
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    nm1 = n - 1
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == nm1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == nm1:
                break
        else:
            return False
    return True


def strip_small(x, out):
    """Append every prime factor <= 1000 of x to out; return the rest."""
    g = gcd(x, PRIMORIAL)
    if g == 1:
        return x
    # g is the squarefree kernel of the small part: factor it by trial
    # division, stopping once the leftover must be prime.
    for p in PRIMES:
        if p * p > g:
            break
        if g % p == 0:
            while x % p == 0:
                x //= p
                out.append(p)
            while g % p == 0:
                g //= p
            if g == 1:
                return x
    if g > 1:  # leftover g is a prime <= 1000
        while x % g == 0:
            x //= g
            out.append(g)
    return x


def classify(n, out, pending, mult=1):
    """Record n's prime factors into out, or queue n for rho.

    n has no prime factor <= 1000.  pending items are [n, out, mult]:
    prime factors found for such an item are appended mult times (used
    for perfect powers, whose root is factored once).
    """
    if is_prime(n):
        out.extend([n] * mult)
        return
    r = isqrt(n)
    if r * r == n:
        classify(r, out, pending, mult * 2)
        return
    # Cube check: a rounded float cube root, adjusted and verified
    # exactly, so a wrong float can never give a wrong answer.
    c = round(n ** (1.0 / 3.0))
    while (c + 1) * (c + 1) * (c + 1) <= n:
        c += 1
    while c * c * c > n:
        c -= 1
    if c * c * c == n:
        classify(c, out, pending, mult * 3)
        return
    pending.append([n, out, mult])


def rho_group(group, batch=64):
    """Factor every [n, out, mult] in group (all composite) in place.

    Brent's rho on the product modulus N of the group.  The anchor x
    teleports to y every r steps (r doubling); q accumulates the product
    of (x - y) and a gcd every `batch` steps reveals a collision modulo
    some prime factor of some member.  Split members leave the group,
    composite parts rejoin it, and the sequence continues reduced
    modulo the new product, so no iteration is thrown away.
    """
    c = 1
    y = 2
    x = 2
    r = 1          # steps left in the current anchor block
    block = 1      # current block length
    q = 1
    while group:
        modulus = prod(item[0] for item in group)
        y %= modulus
        x %= modulus
        small = modulus.bit_length() <= 64
        # Advance until a batched gcd finds a nontrivial divisor.
        while True:
            ys = y
            step = batch if batch < r else r
            if small:
                # One member left: defer q's reduction for 8 steps at a
                # time; the product stays under ~600 bits and the saved
                # divisions are worth more than the wider multiplies.
                left = step
                while left:
                    take = 8 if left >= 8 else left
                    for _ in range(take):
                        y = (y * y + c) % modulus
                        q *= x - y
                    q %= modulus
                    left -= take
            else:
                for _ in range(step):
                    y = (y * y + c) % modulus
                    q = q * (x - y) % modulus
            r -= step
            g = gcd(q, modulus)
            if g > 1:
                break
            if r == 0:
                x = y
                block <<= 1
                r = block
        # Split the group by g.  If g swallows some member whole (both
        # its factors collided inside one batch), first backtrack the
        # batch step by step to isolate the earliest collision.
        while True:
            splits = []
            whole = False
            for n, out, mult in group:
                d = gcd(g, n)
                if d == n:
                    whole = True
                splits.append(d)
            if not whole:
                break
            # Backtrack from ys, the state at the batch start.
            gg = 1
            yy = ys
            for _ in range(step):
                yy = (yy * yy + c) % modulus
                gg = gcd(x - yy, modulus)
                if gg > 1:
                    break
            if gg == 1 or gg == g:
                break  # cannot refine; handled below
            g = gg
        new_group = []
        split_any = False
        for (n, out, mult), d in zip(group, splits):
            if d == 1 or d == n:
                new_group.append([n, out, mult])
            else:
                split_any = True
                classify(d, out, new_group, mult)
                classify(n // d, out, new_group, mult)
        if not split_any:
            # This polynomial/anchor cannot split what is left (a whole
            # member collided at a single step).  Restart deterministically
            # with the next polynomial.
            c += 1
            y = x = 2 + c
            block = r = 1
            q = 1
            continue
        group = new_group
        q = 1
        if r == 0:
            block <<= 1
            r = block
            x = y


def solve(numbers, group_size=8, batch=64):
    """Return one 'p p p' string per input number, in input order."""
    answers = {}
    pending = []
    for x in dict.fromkeys(numbers):
        factors = []
        rest = strip_small(x, factors)
        if rest > 1:
            classify(rest, factors, pending)
        answers[x] = factors
    if pending:
        # Similar sizes together: the hard numbers share one rho run,
        # and easy groups finish without a huge product modulus.
        pending.sort(key=lambda item: item[0])
        for i in range(0, len(pending), group_size):
            rho_group(pending[i:i + group_size], batch)
    return [" ".join(map(str, sorted(answers[x]))) for x in numbers]


def main():
    try:
        names = [name for name in os.listdir("/input") if name.endswith(".in")]
    except OSError:
        names = []
    if names:
        name = sorted(names)[0]
        with open("/input/" + name, "rb") as handle:
            data = handle.read()
        numbers = list(map(int, data.split()))
        lines = solve(numbers[1:1 + numbers[0]]) if numbers else []
        try:
            out = open("/output/" + name[:-3] + ".out", "w")
        except OSError:
            os.makedirs("/output", exist_ok=True)
            out = open("/output/" + name[:-3] + ".out", "w")
        with out:
            out.write("\n".join(lines))
            if lines:
                out.write("\n")
    else:
        # Local sample check: stdin in, stdout out.
        import sys
        numbers = list(map(int, sys.stdin.buffer.read().split()))
        lines = solve(numbers[1:1 + numbers[0]]) if numbers else []
        sys.stdout.write("\n".join(lines))
        if lines:
            sys.stdout.write("\n")


if __name__ == "__main__":
    main()
