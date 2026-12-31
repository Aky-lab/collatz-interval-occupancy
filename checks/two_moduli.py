"""Exact certificate for the binary and ternary fourth-moment estimate.

The large transform is pure integer C. Set CC to a C compiler, or use the
pinned Lean toolchain. Only the standard libraries
are needed. A compiler supporting unsigned __int128 is required.
"""
import os
import re
import shutil
import subprocess
import tempfile
from fractions import Fraction as F
from itertools import product
from math import gcd, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE / "primitive_trits.c"
Z = F(83251,50000)
P = F(5, 8)
LAMBDA = F(25099,25000)


def certificate():
    with tempfile.TemporaryDirectory(prefix="collatz-trits-") as tmp:
        binary = Path(tmp) / ("cert.exe" if os.name == "nt" else "cert")
        if "CC" in os.environ:
            driver = [os.environ["CC"]]
        elif shutil.which("lake"):
            driver = ["lake", "env", "leanc"]
        else:
            driver = ["cc"]
        subprocess.run(driver + ["-O3", "-o", str(binary), str(SOURCE)],
                       cwd=HERE.parent, check=True)
        return subprocess.check_output([str(binary)], text=True).splitlines()


def ternary_primes():
    text = SOURCE.read_text(encoding="utf-8").split("primes[] = {", 1)[1]
    primes = list(map(int, re.findall(r"(\d+)ULL", text.split("}", 1)[0])))
    assert len(set(primes)) == len(primes) == 4
    for p in primes:
        # The order of 2 at every prime divisor is a multiple of 3^20.
        assert (p-1) % (3**20) == 0 and p < min(3**40, 2**62)
        assert pow(2, p-1, p) == 1
        assert gcd(pow(2, (p-1)//3, p)-1, p) == 1
    print("order-certified primes", *primes)
    return primes


def rounded_law(k, scale):
    v = [1 << scale]
    for j in range(1, k+1):
        n = 3**j
        w = [0]*n
        t = pow(2, 80, n)
        val = 0
        for i in range(80+2*n//3):
            add = v[(t-1)//3] if t % 3 == 1 else 0
            val = (5*add+3*val)//8
            t = t*pow(2, -1, n) % n
            if i >= 80:
                w[t] = val
        v = w
    return v


def direct_primitive(a):
    n = len(a)
    w = [sum(x*a[(j-i) % n] for i, x in enumerate(a)) for j in range(n)]
    m = n//3
    return n*sum(x*x for x in w)-m*sum(sum(w[j::m])**2 for j in range(m))


def check_ternary():
    primes = ternary_primes()
    depths = []
    for line in certificate():
        tag, *items = line.split()
        assert tag == "T"
        k, a, b, scale, mass, *rems = map(int, items)
        depths.append(k)
        assert (a, b, scale) == (5, 8, 48) and len(rems) == 4
        n = 3**k
        r = 0
        m = 1
        for p, v in zip(primes, rems):
            assert 0 <= v < p
            r += m * ((v-r) * pow(m, -1, p) % p)
            m *= p
        assert 0 <= mass <= 1 << scale and r <= n*mass**4 < m
        if k <= 6:
            v = rounded_law(k, scale)
            assert sum(v) == mass and r == direct_primitive(v)
        print(line)
        if k == 15:
            print("primitive integer value", r)
            # Fourth-root triangle inequality, entirely in rationals.
            assert F(r, 2**(4*scale)) < F(2541, 10000)**4
            assert n*F(2**scale-mass, 2**scale)**4 < F(1, 10000)**4
            assert F(2542, 10000)**4 < (LAMBDA-1)*LAMBDA**14
    assert depths == [3, 6, 15]


def shortcut(x, n):
    k = w = 0
    for i in range(n):
        if x % 2:
            x = 3*x+1
            w = 3*w+2**i
            k += 1
        x //= 2
    return x, k, w


def check_binary():
    weights = [Z**shortcut(x, 3)[1] for x in range(8)]
    q = sum(weights[a]*weights[b]*weights[c]*weights[(a+b-c) % 8]
            for a, b, c in product(range(8), repeat=3))
    assert q < (F(8, 3)**4 / 2)**3
    print("binary Q3", q)


def check_constants():
    assert Z*(1-P)/P == F(249753,250000)
    assert (Z*(1-P)/P)**4 * LAMBDA < 1
    assert 83251**1851 > 3**859 * 50000**1851
    assert 8**665 < 2**941 * 3**665
    sigma = (4*F(941,665)-1-4*F(859,1851))/3
    assert sigma < F(934619,1000000)
    print("exponent",sigma, "below 0.934619")

def check_cuts():
    checked = 0
    for d in range(1, 11):
        for x in range(2**d):
            y, r, w = shortcut(x, d)
            for a in range(d+1):
                t, k, u = shortcut(x, a)
                z, s, v = shortcut(t, d-a)
                assert (z, k+s, 3**s*u+2**a*v) == (y, r, w)
                assert (w+3**r*x) % 2**a == 0
                bits = []
                for i in range(d-a):
                    bits.append(t % 2)
                    t = shortcut(t, 1)[0]
                gaps = [i+1 for i, b in enumerate(reversed(bits)) if b]
                modulus = 3**s
                inv = sum(3**j * pow(2, -h, modulus) for j, h in enumerate(gaps))
                assert (w-2**d*inv) % modulus == 0
                checked += 1
    print(checked, "prefix and suffix cuts checked")


if __name__ == "__main__":
    check_constants()
    check_binary()
    check_cuts()
    check_ternary()
