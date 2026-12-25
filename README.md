# Erdős Problem #456: m_n and p_n computed exactly for every n ≤ 10^7

For n ≥ 1 let **p_n** be the least prime ≡ 1 (mod n) (OEIS A034694) and **m_n** the least m with n | φ(m) (OEIS A061026). Always m_n ≤ p_n. Erdős asked three questions:
1. Is m_n < p_n for almost all n?
2. Does p_n/m_n → ∞ for almost all n?
3. Are there infinitely many primes p that occur as m_n only for n = p − 1?

D. Turturean (github davidturturean/erdos-456) proved that m_n = p_n on a set of positive lower density, so the answer to questions 1 and 2 is no. Question 3 has a sieve-based claim (erdosproblemaday submission 4e3kt8).

OEIS lists m_n and p_n for n ≤ 10^4 (A061026 and A034694 b-files), A402157 (the n with m_n < p_n) through n = 34,727, and A398758 (primes that occur exactly once as m_n) through 1321.

**This repository does not settle anything new.** It extends all of these data by a factor of 1000 and gives the numerical picture behind the three questions.

## Results (exact, all 1 ≤ n ≤ 10^7)

| N | #{n ≤ N : m_n < p_n} | fraction m_n < p_n | fraction p_n/m_n ≥ 2 | fraction p_n/m_n ≥ 10 | max p_n/m_n |
|---|---|---|---|---|---|
| 10^4 | 2,696 | 0.2696 | 0.1323 | 0.0024 | 19.7 |
| 10^5 | 30,525 | 0.3053 | 0.1679 | 0.0063 | 35.9 |
| 10^6 | 339,389 | 0.3394 | 0.1966 | 0.0112 | 56.8 |
| 10^7 | 3,645,924 | 0.3646 | 0.2201 | 0.0164 | 84.5 (n = 8,167,708) |

* **Equality is still the majority.** m_n = p_n holds for 63.5 % of n ≤ 10^7. In the block 9·10^6 < n ≤ 10^7 the fraction with m_n < p_n is 0.374. It grows by roughly 0.03 per decade, consistent with a lower density of equality that is positive but approached slowly.
* **Largest p_n.** The largest p_n for n ≤ 10^7 is 1,819,109,239 = 258·7,050,811 + 1.
* **Question 3 data.** Exactly **90,420 primes p ≤ 10^7 + 1** occur as m_n for exactly one n (`results/once_primes_le_1e7.txt`). This extends A398758 from 55 to 90,420 terms. In **every** case the single n is p − 1. So up to 10^7, "occurs exactly once" and "occurs only for n = p − 1" coincide, and about 13.6 % of the primes below 10^7 have this property. (A prime p can equal m_n only if n | p − 1, so for p ≤ 10^7 + 1 every relevant n ≤ 10^7 is covered.)

## Method (exact)

Write p_n = k_n·n + 1. If m < p_n and n | φ(m), then for m > 1 we have φ(m) = c·n with c ≤ (m−1)/n < k_n. Hence

  m_n = min(p_n, min_{1 ≤ c < k_n} least preimage of c·n under φ),

and every preimage that matters is ≤ P = max p_n.

1. p_n is found with deterministic 64-bit Miller–Rabin.
2. A segmented sieve computes φ(m) for every m ≤ P = 1.82·10^9 and records the least m for each totient value.
3. The minimum above is then evaluated for each n.

This takes 43 s on 4 cores and about 8 GB. The full table (10^7 lines, about 85 MB compressed) is reproducible with `src/e456b.c`. Its SHA-256 is in `results/SHA256_full_1e7.txt`, and `results/m_p_n_le_1e6.txt.gz` holds the first 10^6 lines.

## Checks

* **OEIS:** m_n and p_n agree with the OEIS b-files for all n ≤ 10^4, A402157 agrees with all 10,000 of its listed terms (through n = 34,727), and A398758 agrees with all 55 listed terms.
* **Blind referee** (a second Claude instance that did not see our code):
  * a naive brute force in Python for n ≤ 10^4, byte-identical to ours;
  * an independent C program: deterministic Miller–Rabin with bases 2, 7, 61, a bitset of queried values, and a division-free segmented φ sieve, checked by recovering π(10^9) = 50,847,534.
  * Its full 10^7-line file has **the same SHA-256** as ours. It also confirmed every count, the maximum of p_n and the list of 90,420 primes byte for byte.
  * Its code is in `review/`.
* No human check. Computations done with Claude (Anthropic).

## Second session (independent recheck, 25 Dec 2026)

A separate session, on another machine, computed m_n (by a plain φ sieve) and p_n (by trial division) for every n ≤ 3000 with its own Python code: all 3000 lines of `results/m_p_n_le_1e6.txt.gz` match. From that file it recounted #{n ≤ N : m_n < p_n} = 2,696 / 30,525 / 339,389 for N = 10^4 / 10^5 / 10^6 and the fraction 0.1966 with p_n/m_n ≥ 2 at 10^6, as in the table. It did not rerun the 10^7 computation. In this repository `review/` holds the referee's Python brute force and its output; the referee's C program is not included.
