"""Divisor sums for up to 128 integers below 2^62.

Candidates considered in this session:
1. Trial division toward 2^31: exact, but far too slow in Python.
2. Pollard p-1 with B=2000 before Brent: locally it split only 20 of
   128 hard semiprimes while adding about 0.076s, so it was rejected.
3. Chosen: trial division by primes to 1000, deterministic
   Miller-Rabin for 64-bit integers, a perfect-square shortcut, and
   batched Pollard-Brent. The brief ranks equal scores by compressed
   repository size, so this stays lean while keeping Brent's speed.
"""
import glob
import os
import sys
from math import gcd, isqrt


def small_primes():
    sieve = bytearray(b"\x01") * 1001
    primes = []
    for value in range(2, 1001):
        if sieve[value]:
            primes.append(value)
            sieve[value * value::value] = b"\x00" * ((1000 - value * value) // value + 1)
    return primes


SMALL = small_primes()
BASES = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(number):
    if number < 2:
        return False
    for prime in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if number % prime == 0:
            return number == prime
    odd = number - 1
    shifts = 0
    while odd % 2 == 0:
        odd //= 2
        shifts += 1
    for base in BASES:
        if base % number == 0:
            continue
        value = pow(base % number, odd, number)
        if value == 1 or value == number - 1:
            continue
        for _ in range(shifts - 1):
            value = value * value % number
            if value == number - 1:
                break
        else:
            return False
    return True


def brent(number):
    if number % 2 == 0:
        return 2
    constant = 1
    while True:
        y = 2
        batch = 128
        divisor = 1
        span = 1
        product = 1
        saved = 2
        while divisor == 1 and span <= 1 << 21:
            x = y
            for _ in range(span):
                y = (y * y + constant) % number
            done = 0
            while done < span and divisor == 1:
                saved = y
                limit = batch if batch < span - done else span - done
                for _ in range(limit):
                    y = (y * y + constant) % number
                    product = product * (x - y) % number
                divisor = gcd(product, number)
                done += batch
            span *= 2
        if divisor == 1:
            constant += 1
            continue
        if divisor == number:
            divisor = 1
            while divisor == 1:
                saved = (saved * saved + constant) % number
                divisor = gcd(x - saved, number)
            if divisor == number:
                constant += 1
                continue
        return divisor


def factor(number, factors):
    if number == 1:
        return
    for prime in SMALL:
        if prime * prime > number:
            break
        while number % prime == 0:
            factors[prime] = factors.get(prime, 0) + 1
            number //= prime
        if number == 1:
            return
    if is_prime(number):
        factors[number] = factors.get(number, 0) + 1
        return
    root = isqrt(number)
    if root * root == number:
        part = {}
        factor(root, part)
        for prime, exponent in part.items():
            factors[prime] = factors.get(prime, 0) + 2 * exponent
        return
    divisor = brent(number)
    factor(divisor, factors)
    factor(number // divisor, factors)


def divisor_sum(number):
    if number == 1:
        return 1
    factors = {}
    factor(number, factors)
    result = 1
    for prime, exponent in factors.items():
        result *= (prime ** (exponent + 1) - 1) // (prime - 1)
    return result


def solve(text):
    values = [int(token) for token in text.split()]
    if not values:
        return ""
    count = values[0]
    numbers = values[1:1 + count]
    if len(numbers) < count:
        numbers = values[1:]
    return "\n".join(str(divisor_sum(number)) for number in numbers) + "\n"


def main():
    args = sys.argv[1:]
    if args:
        with open(args[0], encoding="utf-8") as handle:
            output = solve(handle.read())
        if len(args) > 1:
            with open(args[1], "w", encoding="utf-8") as handle:
                handle.write(output)
        else:
            sys.stdout.write(output)
        return
    inputs = sorted(glob.glob("/input/*.in"))
    if inputs:
        os.makedirs("/output", exist_ok=True)
        for path in inputs:
            with open(path, encoding="utf-8") as handle:
                output = solve(handle.read())
            name = os.path.splitext(os.path.basename(path))[0] + ".out"
            with open(os.path.join("/output", name), "w", encoding="utf-8") as handle:
                handle.write(output)
        return
    sys.stdout.write(solve(sys.stdin.read()))


if __name__ == "__main__":
    main()
