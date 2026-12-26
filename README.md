# Erdős Problem #454: Independent Dual-Engine Confirmation of Strict Records of $M_n = \min_{0 < i < n}(p_{n+i} + p_{n-i} - 2p_n)$ through $n = 2 \times 10^{10}$

**Status of Erdős Problem #454:** Open (`erdosproblems.com/454`, OEIS `A389677`). This repository provides an **independent dual-engine confirmation** of the complete table of **29 strict prefix records** of $M_n$ through $n = 2 \times 10^{10}$ (max $M_n = 388$). The last three records ($298$, $314$, and $388$) match, entry for entry, those submitted by **Juan Beltran** on 24 December 2026 on Erdős Problem a Day; they are not new, and this repository independently confirms the entire $2 \times 10^{10}$ table with two distinct unconditional C++20 engines.

## Problem Statement

Let $p_k$ denote the $k$-th prime ($p_1 = 2, p_2 = 3, \dots$) and define for $n \ge 2$:

$$M_n := \min_{0 < i < n} \bigl(p_{n+i} + p_{n-i} - 2p_n\bigr).$$

Erdős Problem #454 asks whether $\limsup_{n \to \infty} M_n = \infty$.

## Main Result

Exhaustively over all $2 \le n \le 20{,}000{,}000{,}000$ ($p_{2 \times 10^{10}} = 518{,}649{,}879{,}439$, sieving all $41{,}447{,}637{,}317$ primes up to $p_{4 \times 10^{10}} > 1.07 \times 10^{12}$), there are **exactly 29 strict prefix records** of $M_n$:
- All 20 records $\le 10^7$ match the Erdős Problem a Day working report (max $148$).
- All 22 records $\le 10^8$ match David Balsa (`erdosproblemaday.com/submission/i14fdu`, `davidbp87-droid/erdos-454-prime-symmetric-records`, max $218$).
- All 26 records $\le 5 \times 10^9$ independently confirm and dual-verify `backlands420` (`erdosproblemaday.com/submission/xa34hr`, `backlands420/erdos-454-records-5e9`, max $284$).
- All 3 records in $(5 \times 10^9,\; 2 \times 10^{10}]$ ($298$, $314$, and $388$) match, entry for entry, those submitted by **Juan Beltran** on 24 December 2026 on Erdős Problem a Day, and are independently confirmed here by both unconditional engines:

| Rank | $n$ | $p_n$ | $M_n$ | Attaining $i$ | Status |
|---:|---:|---:|---:|---:|---|
| 22 | $27{,}355{,}651$ | $520{,}058{,}533$ | $218$ | $1$ | Verified baseline (`i14fdu`) |
| 23 | $292{,}090{,}918$ | $6{,}282{,}735{,}829$ | $226$ | $2$ | Confirmed (`xa34hr`) |
| 24 | $307{,}628{,}667$ | $6{,}633{,}716{,}527$ | $246$ | $397{,}076$ | Confirmed (`xa34hr`) |
| 25 | $1{,}292{,}628{,}097$ | $29{,}821{,}997{,}753$ | $254$ | $1$ | Confirmed (`xa34hr`) |
| 26 | $1{,}655{,}256{,}640$ | $38{,}616{,}785{,}593$ | $284$ | $4$ | Confirmed (`xa34hr`) |
| 27 | $5{,}353{,}210{,}078$ | $131{,}460{,}832{,}753$ | $298$ | $5$ | Independent confirmation (Juan Beltran, 24 Dec 2026) |
| 28 | $9{,}339{,}028{,}614$ | $234{,}768{,}456{,}199$ | $314$ | $2$ | Independent confirmation (Juan Beltran, 24 Dec 2026) |
| 29 | $14{,}839{,}749{,}733$ | $380{,}215{,}809{,}577$ | $388$ | $2$ | Independent confirmation (Juan Beltran, 24 Dec 2026) |

The complete 29-row table is stored in `data/results.json`.

## Exact Unconditional Verification Method

Both engines use an exact, zero-heuristic **Prime-Monotonicity Block Bound**: because $p_k$ is strictly increasing in $k$, for any offset interval $i \in [L, U] \subseteq [1, n-1]$,

$$\min_{L \le i \le U} \bigl(p_{n+i} + p_{n-i} - 2p_n\bigr) \;\ge\; p_{n+L} + p_{n-U} - 2p_n.$$

During a single parallel segmented sieve of all primes up to $2N$ ($41{,}447{,}637{,}317$ primes), exact prime subsamples are stored at regular index strides (`SUB = 4096` in Engine A, `SUB = 8192` in Engine B), yielding exact brackets $p_{\text{lower}}(k) \le p_k \le p_{\text{upper}}(k)$ for every $k \le 2N$. For every candidate passing the local window check ($\min_{1 \le i \le W} > T$), every offset block $[L, U] \subseteq (W, n-1]$ whose exact lower bound $p_{\text{lower}}(n+L) + p_{\text{lower}}(n-U) - 2p_n$ does not strictly exceed the current minimum is evaluated explicitly prime-by-prime. No analytic PNT or prime-gap assumption is used anywhere.

## Dual Independent Implementations

| Metric | Engine A (`src/engine_a.cpp`) | Engine B (`src/engine_b.cpp`) |
|---|---|---|
| Sieve wheel | Incremental Wheel-30 (pre-sieved $7,11,13$) | Incremental Wheel-6 (pre-sieved $5,7,11,13$) |
| Bucket cutoff / chunk | $p < 65{,}536$, 480M-int chunks | $p < 32{,}768$, 432M-int chunks |
| Subsample stride `SUB` | $4{,}096$ | $8{,}192$ |
| Local filter `(LOCAL_WIN, T)` | $(2048,\; 218)$ | $(4096,\; 200)$ |
| Exact verification block `B` | $65{,}536$ | $32{,}768$ |
| Total primes sieved | $41{,}447{,}637{,}317$ | $41{,}447{,}637{,}317$ |
| $p_{2 \times 10^{10}}$ | $518{,}649{,}879{,}439$ | $518{,}649{,}879{,}439$ |
| Runtime (2 CPU cores) | $406.042\text{ s}$ | $594.211\text{ s}$ |
| Strict records output | **29 exact matches** | **29 exact matches** |

## Reproduction

```bash
# Fast stdlib-only deterministic verifier (< 2 seconds)
python3 verify.py
python3 verify.py --self-test

# Build and run both independent C++20 engines (example: N = 20,000,000,000)
g++ -O3 -march=native -pthread -std=c++20 src/engine_a.cpp -o engine_a
g++ -O3 -march=native -pthread -std=c++20 src/engine_b.cpp -o engine_b
./engine_a 20000000000
./engine_b 20000000000
```
