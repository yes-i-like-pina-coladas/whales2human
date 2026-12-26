"""Exact planning examples on the binary endpoint in next-test.md. No recorded outcomes."""

from fractions import Fraction as Q
from math import comb


def threshold(n):
    """Minimum wins with null upper tail no greater than 1/40."""
    ways = 0
    for k in range(n, -1, -1):
        ways += comb(n, k)
        if ways * 40 > 2**n:
            return k + 1


def tail(n, k, p):
    return sum(comb(n, i) * p**i * (1 - p) ** (n - i) for i in range(k, n + 1))


def evaluate(n, p):
    k = threshold(n)
    assert tail(n, k, Q(1, 2)) <= Q(1, 40) < tail(n, k - 1, Q(1, 2))
    return tail(n, k, p)


if __name__ == "__main__":
    probabilities = [Q(1, 2), Q(3, 5), Q(7, 10), Q(3, 4), Q(4, 5)]
    print("Fixed eligible group count. Conditional probability of passing the stated decision.")
    print("groups  wins     p=.50    p=.60    p=.70    p=.75    p=.80")
    for n in (1, 5, 6, 8, 10, 20, 30, 40, 50, 60, 80, 100):
        k = threshold(n)
        probs = " ".join(f"{float(evaluate(n, p)):8.4f}" for p in probabilities)
        print(f"{n:6}  {str(k) if k <= n else 'none':>4}  {probs}")
    print("Illustrative loss on 40 groups. Assume independent loss and conditional success .75.")
    for loss in (Q(0), Q(1, 10), Q(1, 5)):
        p = Q(3, 4) * (1 - loss)
        print(f"{float(loss):.0%} lost   p={float(p):.3f}   pass={float(evaluate(40, p)):.4f}")
