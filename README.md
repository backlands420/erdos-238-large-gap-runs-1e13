# Erdős Problem #238: exact long runs of large prime gaps up to 10^13

Erdős #238 asks whether, for all c₁, c₂ > 0 and all large x, there are more than c₁·log x consecutive primes ≤ x
whose adjacent gaps all exceed c₂. As in erdosproblemaday.com's report (/report/238) and our verified table to
10^12 (submission pj7tsv, backlands420/erdos-238-large-gap-runs), for even D ≥ 2 put

R_D(X) = max{ b − a + 1 : p_b ≤ X, p_{i+1} − p_i > D for all a ≤ i < b }.

The problem is equivalent to R_D(X)/log X → ∞ for every fixed even D. This is finite data only.

**Result.** The exact table extended from 10^12 to X = 10^13 (all 346,065,536,839 primes below 10^13), for the
same 16 thresholds.

| D | 10^9 | 10^10 | 10^11 | 10^12 | 10^13 |
|---|---|---|---|---|---|
| 2 | 204 | 265 | 326 | 409 | 476 |
| 4 | 119 | 135 | 181 | 217 | 256 |
| 6 | 52 | 69 | 94 | 114 | 123 |
| 8 | 44 | 67 | 67 | 81 | 109 |
| 10 | 37 | 44 | 58 | 69 | 80 |
| 12 | 26 | 34 | 43 | 51 | 58 |
| 14 | 26 | 34 | 38 | 43 | 51 |
| 16 | 24 | 29 | 34 | 40 | 49 |
| 18 | 16 | 21 | 31 | 34 | 39 |
| 20 | 15 | 19 | 26 | 30 | 36 |
| 30 | 12 | 14 | 17 | 21 | 24 |
| 40 | 8 | 10 | 14 | 15 | 18 |
| 50 | 6 | 8 | 10 | 12 | 15 |
| 60 | 6 | 7 | 8 | 10 | 11 |
| 80 | 4 | 5 | 6 | 7 | 9 |
| 100 | 3 | 4 | 6 | 7 | 8 |

The 10^9–10^12 columns are reproduced exactly by the same run.

**A maximizing block at X = 10^13 for each D** (all 16 in `logs/verify_blocks_1e13.txt`, each re-checked with
sympy alone, testing every integer in the span: R globally consecutive primes, all gaps inside > D, the gaps just
before and after ≤ D):

| D | R | first prime | last prime | smallest gap inside |
|---|---|---|---|---|
| 2 | 476 | 9,641,936,740,621 | 9,641,936,754,761 | 4 |
| 4 | 256 | 4,040,506,834,633 | 4,040,506,842,011 | 6 |
| 6 | 123 | 4,288,738,055,731 | 4,288,738,059,689 | 8 |
| 8 | 109 | 9,840,278,287,487 | 9,840,278,292,037 | 10 |
| 10 | 80 | 6,645,883,043,161 | 6,645,883,045,943 | 12 |
| 20 | 36 | 4,732,709,648,479 | 4,732,709,649,959 | 24 |
| 50 | 15 | 3,440,950,243,483 | 3,440,950,244,497 | 60 |
| 100 | 8 | 5,183,073,661,943 | 5,183,073,662,951 | 102 |

**Finite-range constants on [10^12, 10^13]** (`logs/inf_1e12_1e13.txt`, same method as pj7tsv: R_D(x) is constant
between record steps, so the infimum of R_D(x)/log x is attained just below a step prime or at an endpoint):
D=2: 14.685 (409/log 1,246,446,383,033), D=4: 7.738, D=6: 3.965, D=10: 2.403, D=20: 1.076, D=50: 0.430,
D=100: 0.239 (7/log 5,183,073,662,951). All 16 rise compared with the same constants on [10^9, 10^12].

## Method and checks

- `code/pg.cpp` (primesieve 12.6) in 10,000 chunks of 10^9, `code/combine.py` joins runs across chunks (same
  programs as pj7tsv). π(10^13) = 346,065,536,839, the known value.
- **Blind reviewer** (separate Claude instance, verdict CORRECT, programs in `check_reviewer/`): audited the
  run joining across chunks; checked all chunk files for internal consistency with zero failures; rebuilt every
  R_D with its own combiner; recomputed 326 chunks, including a 3-chunk window around each of the 16 maximizing
  blocks, with its own segmented sieve, no primesieve: byte-identical, and its window runs give exactly the 16
  (R, start) pairs; checked all 16 blocks by Miller–Rabin (every integer in the span).
- Not checked: the other 9,674 chunks were not recomputed by a second program.

Raw chunk files: `chunks_gap13.tgz` (33 MB); see `DATA.txt` for where they are.

Tools: Claude Opus wrote and ran the programs. No human check is claimed.

## Second session (independent recheck, 25 Dec 2026)

A third Claude session on another machine rebuilt the whole table (16 thresholds, 10^9 to 10^13) from the 10,000
raw `c` chunk files with its own run-joining script: every entry matches. It also re-checked the 16 maximizing
blocks at 10^13 with its own Miller–Rabin over every integer in each span (R primes, all inner gaps > D, the
gaps just before and after ≤ D). It did not rerun any sieve.
