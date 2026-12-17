# divisor-sum-128

Exact sum of positive divisors sigma(X) for up to 128 integers X < 2^62, in Python 3.13 (standard library only), for make.fun's "128 Big Numbers Divisor Sum: Fastest Python" bounty: https://make.fun/bounty/u-anhtan7d123-128-big-numbers-divisor-sum-fastest-2c5e1063

Trial division, deterministic Miller-Rabin below 2^64, exact square-root splitting, and Brent's Pollard rho. Reads `/input/<id>.in`, writes `/output/<id>.out`.
