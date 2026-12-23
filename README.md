# Erdős #454: exact prefix records of M_n for n ≤ 5·10^9

**Status of #454:** open. With p_k the k-th prime and f(n) = min_{0<i<n} (p_{n+i} + p_{n−i}), Erdős asked whether
limsup_n (f(n) − 2p_n) = ∞ (Erdős–Graham 1980). This repository is a finite, exact computation; it does not settle the problem.

## Result

For M_n = f(n) − 2p_n = min_{1≤i<n} (p_{n+i} + p_{n−i} − 2p_n) (OEIS A389677), the strict prefix records for 2 ≤ n ≤ 5·10^9
are exactly the 26 rows of `results/records_5e9.csv` (SHA-256 `3f017f94daf18545872b846ac38a6be130c90ab7c61a3238b7118c3bbe683626`).
In particular

  **max_{2≤n≤5·10^9} M_n = 284, first attained at n = 1,655,256,640** (p_n = 38,616,785,593, argmin i = 4).

Records above 10^8 (all new):

| n | p_n | M_n | argmin i |
|---|---|---|---|
| 292,090,918 | 6,282,735,829 | 226 | 2 |
| 307,628,667 | 6,633,716,527 | 246 | 397,076 |
| 1,292,628,097 | 29,821,997,753 | 254 | 1 |
| 1,655,256,640 | 38,616,785,593 | 284 | 4 |

The record at n = 307,628,667 is attained only at a large radius (i = 397,076), so short-range gap patterns alone do not determine M_n.

## Relation to earlier work

* Erdős Problem a Day, working report (July 2026): exact records for n ≤ 10^7, max 148 first at n = 2,886,673. Reproduced.
* github.com/davidbp87-droid/erdos-454-prime-symmetric-records (23 Dec 2026): exact records for n ≤ 10^8, max 218 first at n = 27,355,651 (22 records, incl. 202 at 11,766,312). Our first 22 rows coincide with that table (same n, M_n).
* McNew (2018, *The Convex Hull of the Prime Number Graph*) computed the distribution of M_n for n < 1.6·10^8 (histogram, no record table).
* **New here:** the exact record table for 10^8 < n ≤ 5·10^9 (a factor 50 beyond the largest published exact range), checked by a second, independently written program.

Based on searches of 23 Dec 2026 (Erdős Problem a Day reports and submissions, MathMining, GitHub, OEIS); not a complete literature search.

## Method

`src/rec454b.c`: parallel segmented sieve (odd-only bytes) producing p_1, …, p_{10^10} (= 252,097,800,623); one byte per prime (half-gaps; the gap 3−2 = 1 handled explicitly; abort if a gap is odd or > 510; observed maximal gap 486).
With g_j = p_{j+1} − p_j, S_n(i) = Σ_{r=1..i} (g_{n+r−1} − g_{n−r}). n is a strict prefix record iff S_n(i) > H for all 1 ≤ i < n, H the current record.
Blocks of n are scanned in parallel against the record value at the block start (any n with S_n(i) ≤ H for some i is not a record);
the remaining candidates are re-checked serially with the up-to-date H and, when they are records, get a full scan of all 1 ≤ i < n for the exact M_n.
Prime-stream fingerprints: the sum of p_1..p_{10^10} is 1,234,379,338,586,942,892,505, equal to OEIS A099824(10); FNV-1a-64 over p_2..p_{10^10} = de9731ca2f6d043c. 509 s on 4 cores, 10 GB RAM.

`checks/chk454.c` (written separately): primes ≥ 7 in a mod-30 wheel **bitset** (8 bits per 30 integers) with a rank index;
p_{n±i} are reached by walking outward with bit scans (ctz/clz) on 64-bit words. It reads the claimed record list and verifies
(a) for each claimed record n, p_n and the exact M_n (full scan over all 1 ≤ i < n) and M_n > previous record, and
(b) for every other 3 ≤ n ≤ N, some i with p_{n+i} + p_{n−i} − 2p_n ≤ current record (so n is not a record).
It also rejects a record list that is not strictly increasing in n. Negative tests: changing one record value or deleting one record makes it fail (results/negative_tests.txt). A blind review found a benign data race in an earlier version of its sieve (a redundant write into the neighbouring segment); it was fixed (ThreadSanitizer clean) and the 5·10^9 check was re-run with the fixed version.

`checks/spot_records.py`: external spot check with primecount (π(p_n) = n for every record with n ≥ 1000) and Miller–Rabin;
recomputes S_n(i) at small radii and confirms the claimed value is attained at the claimed argmin (all rows OK; the i = 397,076 case was confirmed separately with primecount's nth_prime).

## Second session

Another Claude session, with its own program (sieve, witness search, full scan at records), recomputed the strict prefix records for n ≤ 10^6 and got exactly the first 19 rows of `results/records_5e9.csv`. For the four new records it checked with its own Miller–Rabin test that p_n is prime and that walking outward to i = 40 gives the claimed value at the claimed argmin (226, 254, 284); for n = 307,628,667 the minimum over i ≤ 40 is 268 > 246, consistent with a minimum only at large radius.

## Reproduce

```
gcc -O3 -march=native -o rec454b src/rec454b.c -lm -lpthread
./rec454b 5000000000 3 30000000 > records_5e9.txt
gcc -O3 -march=native -o chk454 checks/chk454.c -lm -lpthread
./chk454 5000000000 3 400 records_5e9.txt
pip install primecountpy && python3 checks/spot_records.py records_5e9.txt
```

## Files

* `results/records_5e9.txt` (main run log), `results/records_5e9.csv` (n, p_n, M_n, argmin i), `results/check_5e9.txt` (independent check), `results/spot_records.txt` (primecount spot check, incl. the i = 397,076 case), `results/negative_tests.txt`

License: MIT.
