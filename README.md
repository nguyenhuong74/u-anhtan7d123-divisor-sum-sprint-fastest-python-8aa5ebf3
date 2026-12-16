# Divisor Sum Sprint: Fastest Python

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![make.fun rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/nguyenhuong74/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![make.fun reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/nguyenhuong74/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Computes sigma(X), the sum of all positive divisors of X, for up to 128
integers X with 2 <= X <= 2^62 - 1, exactly, in a single Python 3.13
standard-library file.

## Algorithm

- Small prime factors (primes up to 100) are stripped with one gcd
  against their primorial; the small primes are only walked when that
  gcd is nontrivial, extracting exact exponents for smooth numbers.
- The remaining cofactor is tested with a deterministic Miller-Rabin
  test: the known 7-base set that decides every integer below 2^64,
  with smaller proven base sets below their published thresholds.
  Strong pseudoprimes to small bases and Carmichael numbers are
  therefore judged correctly.
- Composite cofactors are split with Pollard's rho in Brent's form,
  batching 128 steps per gcd. The polynomial constant and start are
  derived deterministically from the number itself (never the classic
  x^2 + 1 from 2, whose failure cases are a known trap), and a cycle
  that closes without a factor retries with the next constant.
  Perfect squares are split by an exact integer square root before
  rho ever sees them, so prime squares and prime powers are cheap.
- sigma is the product over prime powers p^e of (p^(e+1) - 1) / (p - 1)
  in exact Python integers, so sums past 2^63 and 2^64 stay exact.
- Duplicate inputs are answered from a cache, input is read as bytes
  in one pass, and output is joined and written in one write. The
  program is fully deterministic.

## Run

The program reads the only `.in` file in `/input` (first line N, then
N lines each holding one X) and writes one sigma value per line, in
input order, to the matching `.out` file in `/output`. The directories
can be overridden with the `MAKEFUN_INPUT_DIR` and
`MAKEFUN_OUTPUT_DIR` environment variables.

```
python3 -P -s main.py
```

## License

MIT. See [LICENSE](LICENSE).
