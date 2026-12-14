"""Check the sharp five-cycle and the 79/97 cases in note 201."""
from math import isqrt


def check():
    # The two degree-two maps agree as inverses on exactly five points.
    def forward(x):
        return (x*x + 3) % 13

    def backward(x):
        return (10*x*x + 7*x + 6) * pow(3*x*x + x + 1, -1, 13) % 13

    cycle = [0, 3, 12, 4, 6]
    for x, y in zip(cycle, cycle[1:] + cycle[:1]):
        assert forward(x) == y and backward(y) == x
    assert 13*(13**2 - 1) % 5
    # Infinity goes to infinity then 10/3, so it is not fixed.
    fixed = []
    for x in range(13):
        y = forward(x)
        if (3*y*y + y + 1) % 13 and backward(y) == x:
            fixed.append(x)
    assert sorted(cycle) == fixed

    for p, q in ((79, 97), (97, 79)):
        assert p*(p*p - 1) % q
        if q > p+1:
            print(p, q, "too few labels")
        else:
            print(p, q, "max degree at least", isqrt(q-2)+1)
            assert 8**2 + 1 < q <= 9**2 + 1


if __name__ == "__main__":
    check()
