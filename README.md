[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Richat1801/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Richat1801/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

# Crack 128 Big Numbers: Fastest Python Factorer

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb): factor batches of up to 128 integers up to 2^62 − 1 into primes in pure Python — least CPU time wins.

## How it works

`main.py` (Python 3.13, standard library only, deterministic) reads the case from `/input/<id>.in` and writes one line of space-separated prime factors per number to `/output/<id>.out`.

- **Trial division by primorial gcd.** One C `gcd` against the product of the primes below 1000 replaces 168 Python-level modulo operations. When the gcd is nontrivial it is exactly the product of the distinct small primes dividing the number, so factoring that gcd (walking the prime list only up to the square root of what remains) names them, and each is divided out with its full multiplicity.
- **Deterministic Miller-Rabin, cheapest proven bases per size.** Two bases below 9,080,191, the (2, 7, 61) set below 4,759,123,141, small prime bases below their proven bounds, and the seven-base set proven for every n < 2^64 above that — so strong pseudoprimes to small base sets and Carmichael numbers are still caught. Composites usually fail the first base; only primes pay for every base.
- **Pollard-Brent rho for hard leftovers**, with a gcd every 128 steps and the difference product reduced modulo n only every 8 steps (one C multiply chain plus one mod beats eight separate mods). An exact integer square/cube check runs first, so prime powers never reach rho; a cache factors each repeated input once.

Variants that measured slower and were rejected: trial division to larger bounds, single-sequence Brent teleporting, batch rho over a product modulus, and a Pollard p−1 pre-stage.

## Local results

All 4 public examples pass byte-for-byte (brief, edges, practice 89 numbers, full 128 numbers), each whole run including Python startup in 61–84 ms locally (Python 3.12; the grader runs 3.13) against the 0.75 s cap. Correctness cross-checked on every integer from 2 to 1999, random small numbers, the published smallest strong pseudoprimes to the first 1–11 prime bases (including 3825123056546413051), Carmichael numbers, 2^62 − 1, the largest prime below 2^62, and a product of two primes just below 2^31. On synthetic hidden-test-shaped batches respecting the stated caps (at most ~5 semiprimes with both factors above 2^28, ~11 above 2^24), it runs about 1.1–1.2× faster than a reference-style implementation (trial division below 1000, seven-base Miller-Rabin, plain Pollard-Brent).

```sh
python3 -P -s main.py
cat /output/*.out
```
