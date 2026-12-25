# Naive reference: p_n by trial-division primality scan of n*k+1;
# m_n by scanning m = 1,2,3,... and computing phi(m) by trial-division factorization.
import sys
N = int(sys.argv[1])
def isprime(x):
    if x < 2: return False
    d = 2
    while d*d <= x:
        if x % d == 0: return False
        d += 1
    return True
def phi(m):
    r, x, d = m, m, 2
    while d*d <= x:
        if x % d == 0:
            while x % d == 0: x //= d
            r -= r // d
        d += 1
    if x > 1: r -= r // x
    return r
P = []
for n in range(1, N+1):
    k = 1
    while not isprime(n*k+1): k += 1
    P.append(n*k+1)
B = max(P)
ph = [0] + [phi(m) for m in range(1, B+1)]   # phi(m) for m<=B, each by trial division
out = sys.stdout
for n in range(1, N+1):
    m = 1
    while ph[m] % n: m += 1          # guaranteed to stop at m <= p_n <= B
    out.write(f"{n} {m} {P[n-1]}\n")
