# Divisor Sum Sprint: Fastest Python

![make.fun competition](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/jinan86/divisor-sum-sprint-dec16/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/jinan86/divisor-sum-sprint-dec16/reward.svg)

Entry for the make.fun bounty
[u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3):
given N (1 to 128) and N integers X (2 to 2^62-1), print sigma(X), the
exact sum of all positive divisors of each X, one decimal per line,
inside a 1.4 second wall cap per test including interpreter start.
Ranking is by CPU time among entries that pass every hidden test.

## Approach

`main.py` (Python 3.13, standard library only) factors each X and
multiplies out the product over prime powers of (p^(e+1)-1)/(p-1) in
exact integer arithmetic, so sums past 2^64 stay correct:

- prime factors below 1000 are stripped with batch gcd against
  primorial chunks whose products fit in 62 bits, so smooth inputs cost
  a few C-level gcd calls instead of a Python trial-division loop;
- a perfect-square check with `isqrt` splits prime squares instantly,
  which rho would otherwise need about sqrt(p) steps for;
- deterministic Miller-Rabin with the 7 bases proven for all n < 2^64
  recognises large primes (and rejects Carmichael numbers and strong
  pseudoprimes) with a few C-level `pow` calls;
- Pollard-Brent rho with one gcd per 128 steps, backtracking when a
  batch gcd swallows n whole, and deterministic restarts with the next
  polynomial constant, splits the remaining semiprimes;
- results are cached per X, so repeated values are factored once.

It reads the single `.in` file in `/input` (`MAKEFUN_INPUT_DIR`
overrides) and writes the matching `.out` file in `/output`
(`MAKEFUN_OUTPUT_DIR` overrides).

## Tests

- All four public examples from the kit match byte for byte, twice.
- Brute-force comparison for every X in 2..2999 and 3000 random
  X below 10^7 against a trial-division reference.
- Constructed cases: semiprime and prime square near 2^31, prime cube,
  Carmichael 561, pseudoprimes 2047, 3215031751 and
  3825123056546413051, 2^62-1, 2^61, 3^39, a prime near 2^62, and
  divisor sums above 2^64.
- A synthetic hard batch of 128 numbers (semiprimes with factors above
  2^28 and 2^24, large primes, prime cubes, smooth numbers) factors
  well inside the cap on the build machine.

## License

MIT, see `LICENSE`.
