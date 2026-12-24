"""Exact polynomial certificates for the qutrit constants. Python 3.8+."""
from fractions import Fraction as F
from math import comb


def tests(t):
    z = 1 + 9*t/8
    num = 280 + 153*t
    den = 128 + 136*t
    c = F(13, 25) - t/10
    p = den*(1-c*t)**2 - z*t*num
    d = z*den
    r = 1 + 5*t/4
    return (num - 8*den*c*c, F(201, 2500)*d - 5*t*p/4,
            (2-r*r)*d - p*r, p/d)


def bernstein(fn, lo, hi, n):
    # Interpolate f(lo + h*(hi-lo)) from n+1 samples using forward
    # differences and the polynomials (n*h choose j).
    row = [fn(lo + (hi-lo)*i/n) for i in range(n+1)]
    a = [F(0)]*(n+1)
    basis = [F(1)]
    for j in range(n+1):
        for i, v in enumerate(basis):
            a[i] += row[0]*v
        row = [y-x for x,y in zip(row, row[1:])]
        basis = [(n*v-j*w)/(j+1) for v,w in zip([F(0)]+basis, basis+[F(0)])]
    return [sum(a[i]*F(comb(j,i),comb(n,i)) for i in range(j+1))
            for j in range(n+1)]


def main():
    end = F(3,10)
    if tests(F(0))[3] != 1 or tests(end)[3] >= 0:
        raise ArithmeticError("coverage")
    print("b(0) = 1, b(3/10) =", tests(end)[3])
    for k,n in enumerate([3,6,6]):
        coefs = [v for j in range(64)
                 for v in bernstein(lambda t: tests(t)[k],
                                    end*j/64, end*(j+1)/64,n)]
        if k == 2:
            if coefs.pop(0) != 0:
                raise ArithmeticError("left endpoint")
        if min(coefs) <= 0:
            raise ArithmeticError(k)
        print("polynomial", k+1, "minimum checked coefficient", min(coefs))


if __name__ == "__main__":
    main()
