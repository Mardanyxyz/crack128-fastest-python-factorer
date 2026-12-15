# crack128-fastest-python-factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Mardanyxyz/crack128-fastest-python-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Mardanyxyz/crack128-fastest-python-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Factors up to 128 integers below 2^62 in pure Python 3.13 (standard
library only): bit-trick stripping of twos, one batch gcd against the
primorial of the primes below 1000, tiered deterministic Miller-Rabin
(the seven magic bases decide everything below 2^64), perfect-square
and cube shortcuts, then Pollard's rho with Brent's cycle search — a
gcd every 128 steps, the difference product reduced mod n only every
8 steps, unrolled. Reads `/input/<id>.in`, writes `/output/<id>.out`,
one line of space-separated prime factors per number.

## Run it

```sh
python3 -P -s main.py   # reads the only file in /input, writes /output
printf '3\n360\n999999937\n1000000016000000063\n' | python3 main.py  # local check
```

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
