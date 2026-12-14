"""Exact certificates for the statistical RIP separation and its appendix.

Run python -B -I verify_separation.py with Python 3.9 or newer.
All inputs are finite decimals interpreted as rational numbers.
"""
from fractions import Fraction as F
from itertools import product
from math import comb


def check(ok, label):
    if not ok:
        raise ArithmeticError(label)


def fracs(spec):
    return tuple(F(t) for t in spec.split())


def inverse(A):
    """Invert a symmetric positive definite matrix and check each pivot."""
    n = len(A)
    check(all(A[i][j] == A[j][i] for i in range(n) for j in range(i)), "symmetry")
    B = [row + [F(i == j) for j in range(n)] for i, row in enumerate(A)]
    for i in range(n):
        d = B[i][i]
        check(d > 0, "positive pivot")
        B[i] = [x/d for x in B[i]]
        for j in range(n):
            if j != i:
                B[j] = [x - B[j][i]*y for x, y in zip(B[j], B[i])]
    return [row[n:] for row in B]


def block(q, mask, H, L, e, w):
    """Evaluate the lower trace on the group by direct matrix inversion."""
    S = [i for i, x in enumerate(mask) if x]
    j = len(S)
    inv = inverse([[(H-e)*(a == b) + (L-H)/q for b in S] for a in S])
    W = [[F(i == a) - F(1, q) for a in S] for i in range(q)]
    def entry(i, k):
        return H*sum((W[i][a]*inv[a][b]*W[k][b] for a in range(j)
                      for b in range(j)), F(0))
    B = [[entry(i, k) for k in range(q)] for i in range(q)]
    R = inverse([[F(i == k)-w*B[i][k] for k in range(q)] for i in range(q)])
    # The full-space inverse contributes 1 along the group constant.
    trace = sum(R[i][i] for i in range(q))-1
    eig = [H/(H-e)] * max(j-1, 0)
    if 0 < j < q:
        eig.append(H*(q-j)/((H-e)*(q-j)+(L-e)*j))
    eig.extend([F(0)] * (q-1-len(eig)))
    check(len(eig) == q-1 and all(0 <= w*x < 1 for x in eig), "eigenvalues")
    check(trace == sum(1/(1-w*x) for x in eig), "local inverse trace")
    return (1-w)*trace/(q-1)


def projection(f, g, r, w):
    check(0 < f < 1 and 0 < g < 1 and 0 < w < r < 1, "projection inputs")
    return 1 - f - (1 - w) * (1 + g * w / (r - w))


def tight(p, gamma, delta, gap):
    check(0 < p < gamma < F(1, 2), "ratios")
    c = 1 / gamma
    offset = p * (c - 2)
    check(0 < offset < delta < delta + gap < 1, "tight sign before squaring")
    check((delta + gap - offset)**2 < 4 * p * (1-p) * (c-1)
          < (1 - offset)**2, "strict separation and delta_star < 1")


# p, gamma, delta_0, gap, L, e, w_+, w_-, two margin floors, rounded delta_*
CASES = (
    ("A", 4, ".46 .49916497 .9992 .0007999 1.99817 .000804 .90736 .989 1.25e-4 9e-5 .99999998865"),
    ("B", 3, ".387 .4927 .9965 .00342 1.99645 .00351 .71203 .982 9.76e-6 9.70e-5 .99992274581"),
    ("C", 4, ".4 .4973 .9887 .00074 1.9886 .0115 .82379 .959 1.35e-5 4.06e-4 .98944461249"),
    ("D", 4, ".385 .497 .98367 .000025 1.983664 .01638 .805 .952 6.40e-6 1.20e-4 .98369528292"),
)


def grouped(label, q, spec):
    p, gamma, delta, gap, L, e, wp, wm, floor_p, floor_m, rounded = fracs(spec)
    tight(p, gamma, delta, gap)
    offset, rad = p*(1/gamma-2), 4*p*(1-p)*(1/gamma-1)
    left, right = rounded-offset-F("5e-12"), rounded-offset+F("5e-12")
    check(left > 0 and left**2 < rad < right**2, "rounded threshold")
    b = (q * gamma - 1) / (q - 1)
    H = (q - L) / (q * gamma - 1)
    check(0 < e < L < 1 / gamma < H and 0 < b < 1, label + " row spectrum")
    check(L/q + H*b*(q-1)/q == 1, label + " column norm limit")
    pi = [comb(q, j) * p**j * (1-p)**(q-j) for j in range(q+1)]
    check(sum(pi) == 1 and all(t > 0 for t in pi), "group probabilities")
    u = (q*p - p**q) / (q-1)
    d = (q*p - 1 + (1-p)**q) / (q-1)
    check(u == sum(min(j, q-1) * t for j, t in enumerate(pi))/(q-1), "image")
    check(d == sum(max(j-1, 0) * t for j, t in enumerate(pi))/(q-1), "intersection")
    upper = projection(b, u, L/H, wp)
    h = H * (1-wm) - e
    check(0 < wm < 1 and h > 0, label + " positive weight")
    tail = sum(pi[j]*(q-j)/(h*(q-j)+(L-e)*j) for j in range(1, q))/(q-1)
    lower = b - (1-wm) * (1 + wm*H*(d/h + tail))

    total = 0
    for mask in product(range(2), repeat=q):
        j = sum(mask)
        total += p**j*(1-p)**(q-j)*block(q, mask, H, L, e, wm)
    check(b-total == lower, label + " global trace formula")
    check(upper > floor_p and lower > floor_m, label + " escape margins")
    eta = F("1e-7")
    check(1-delta < e/(1+eta) and L/(1-eta) < 1+delta, label + " normalized strip")
    if label == "B":
        A = F(".0027")
        check(projection(1-b, d, 1-A, F(".97171")) > F(".00056"), "simple lower test")
        lo = 1 / (q/L + (1/H + (q-1)/L)/A)
        check(lo > F(".00182") and lo/(1+eta) > F(".0018"), "second lower proof")
        tight(p, gamma, F(".9982"), F(".00172"))
    print(label, "margins >", floor_p, floor_m, "gap >", gap)


def grouped_limit():
    """Check the bounds for the full intervals in the appendix."""
    z, r = fracs("1.98 .401")
    check(4*r*(1-r) > (z-1)**2, "r ceiling")
    check(z + (1-z/5)*r**4 < 2 and z+r**5 < 2, "exclude q >= 5")
    for q, params in [(3, ".353 .0092 .262 .274 .290"),
                      (4, ".3819 .0097 .334 .337 .342")]:
        p, lam, *targets = fracs(params)
        right = (q-2)*p**(q-1)/(q-p**(q-1))
        check(1-right > 0 and (1-right)**2 > 4*p*(1-p), "p floor")
        c1 = z+(1-z/q)*r**(q-1)
        b0, bmax = (q/c1-1)/(q-1), F(q-2, 2*(q-1))
        u0 = (q*p-p**q)/(q-1)
        check(0 < b0 < bmax and 0 < u0 < 1-b0, "angle range")
        x = 99*lam - (b0 + u0 - 2*b0*u0)
        check(x > 0 and x*x < 4*b0*u0*(1-b0)*(1-u0), "lambda floor")
        d = (q*p - 1 + (1-p)**q)/(q-1)
        pi = [comb(q, j)*p**j*(1-p)**(q-j) for j in range(q+1)]
        B = d*lam*(1-lam)
        left = lam
        for T, floor in zip([F(".07"), F(".1"), bmax], targets):
            m = 1-d+(1-T)/(q-1)*sum(
                pi[j]*(q-j)/((T-lam)*(q-j)+(1-lam)*j) for j in range(1, q))
            check(floor > bmax and m > 0 and T > left, "interval scope")
            if left == lam:
                residual = floor - d*(1-lam) - m*lam
                check(residual > 0 and residual**2 < 4*m*B, "first interval")
            else:
                check(m*(left-lam)**2 > B, "positive derivative")
                check(d*(1-lam) + m*left + B/(left-lam) > floor, "endpoint")
            left = T
        print("Interval bounds passed for q =", q)


if __name__ == "__main__":
    for case in CASES:
        grouped(*case)
    grouped_limit()
    print("All exact comparisons passed.")
