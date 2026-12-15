# Crack 128 Big Numbers: Fastest Python Factorer

![make.fun competition](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)
![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/af3r/crack-128-factorer/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/af3r/crack-128-factorer/reward.svg)

An entry for [Crack 128 Big Numbers: Fastest Python Factorer](https://make.fun/c/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) on make.fun
(also listed at https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb).

`main.py` (Python 3.13, standard library only, no network) reads a batch
of up to 128 integers, each between 2 and 2^62 - 1, from `<input>/<id>.in`
— the input directory is taken from the sandbox's `MAKEFUN_INPUT_DIR`,
falling back to `/input` — and writes one line per integer to
`<output>/<id>.out` (`MAKEFUN_OUTPUT_DIR`, falling back to `/output`):
its prime factors in non-decreasing order, each repeated as often as it
divides the integer, separated by single spaces. If no `.in` file is
present it reads stdin and writes stdout, so the listing's free-sample
check works too.

How it is fast:

- Small factors come out with a single gcd against the primorial of the
  primes below 1000; numbers with no small factor skip trial division
  entirely, and when the gcd does hit, only that small gcd value itself
  is factored to learn which primes divide the number.
- Exact square and cube checks (integer square root, and a float cube
  root whose candidates are verified exactly) dispose of prime powers
  without a search.
- Primality is a deterministic Miller-Rabin test for numbers below
  2^64, with smaller proven base sets for smaller numbers, so strong
  pseudoprimes and Carmichael numbers are still judged composite.
- What remains is split by Pollard's rho with Brent's cycle search and
  batched gcd; the inner loops are unrolled eight steps at a time and
  the gcd product is reduced modulo n only every eighth step.
- Hard remainders from one batch are split together in packs of up to
  twelve: one rho walk modulo the product of the pack's moduli advances
  every walk at once, since the residue modulo each modulus follows its
  own walk, and a single gcd against the product detects a collision
  modulo any factor of any modulus in the pack. A modulus that splits
  leaves the pack and the walk continues modulo the smaller product.
- Repeated integers in a batch are factored once.

Licensed under the MIT License.
