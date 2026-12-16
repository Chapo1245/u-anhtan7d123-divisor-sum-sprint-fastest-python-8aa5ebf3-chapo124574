# Divisor Sum Sprint — fastest Python

Exact sum of divisors for up to 128 integers below 2^62, built for the
make.fun bounty
[u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3).

![bounty](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)
![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Chapo1245/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-chapo124574/rank.svg)
![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/Chapo1245/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3-chapo124574/reward.svg)

## How it works

`main.py` (Python 3.13, standard library only) reads `/input/<id>.in`
and writes one exact divisor sum per line to `/output/<id>.out`.
Cheapest test first:

1. Prime factors up to 1000 are stripped with primorial gcd chunks —
   one C-level gcd tests a whole chunk of primes at once.
2. Deterministic Miller–Rabin (exact below 2^64) settles prime
   remainders; a square remainder is reduced to its root.
3. Surviving composite remainders are factored together: one
   Pollard–Brent walk modulo the product of a small group of them
   advances every number in the group per Python-level step, and a
   batched gcd reveals which numbers just split. The Brent snapshot
   is kept across extractions so no progress is thrown away.

Everything is deterministic — fixed polynomial, fixed seeds — so
repeated runs write identical bytes.

## Run locally

```sh
printf '3\n2\n12\n28\n' | python3 main.py
# 3
# 28
# 56
```

(With no `/input` directory present, the program falls back to
stdin/stdout for local testing; the grader always uses the files.)

## License

MIT — see `LICENSE`.
