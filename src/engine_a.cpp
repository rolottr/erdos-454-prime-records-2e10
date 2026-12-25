#include <algorithm>
#include <atomic>
#include <chrono>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <thread>
#include <vector>
using namespace std;
using u64 = uint64_t;
using i64 = int64_t;

// Engine A for Erdos #454:
// Incremental Wheel-30 segmented sieve (ZERO divisions inside tile loop, 512 KB L2 tiles).
// Pre-sieved pattern for primes 7, 11, 13 (period 1001 bytes).
// Fast upper-half 64-bit popcount counting without full prime extraction.
// Exact prime subsamples every SUB = 4096 primes up to 2*N_TARGET.
// Exact monotonicity block bound: min_{i in [L,U]} (p_{n+i} + p_{n-i} - 2p_n) >= p_{n+L} + p_{n-U} - 2p_n.

static constexpr int W[8] = {1, 7, 11, 13, 17, 19, 23, 29};
static constexpr int NEXT_DIFF[8] = {6, 4, 2, 4, 2, 4, 6, 2};
static constexpr int SUB = 4096;
static constexpr int LOCAL_WIN = 2048;

struct Wheel30Sieve {
    vector<uint32_t> small_primes;
    vector<uint8_t> base_pat;
    int w_idx[30];

    void init(u64 x_max) {
        memset(w_idx, -1, sizeof(w_idx));
        for (int i = 0; i < 8; ++i) w_idx[W[i]] = i;

        u64 lim = (u64)sqrtl((long double)x_max) + 100;
        vector<uint8_t> comp(lim + 1, 0);
        for (u64 i = 2; i * i <= lim; ++i)
            if (!comp[i])
                for (u64 j = i * i; j <= lim; j += i) comp[j] = 1;
        small_primes.clear();
        for (u64 i = 17; i <= lim; ++i)
            if (!comp[i]) small_primes.push_back((uint32_t)i);

        base_pat.assign(1001, 0);
        for (int p : {7, 11, 13}) {
            for (int byte_i = 0; byte_i < 1001; ++byte_i) {
                int base = byte_i * 30;
                uint8_t m = 0;
                for (int b = 0; b < 8; ++b) {
                    if ((base + W[b]) % p == 0) m |= (1u << b);
                }
                base_pat[byte_i] |= m;
            }
        }
    }

    struct PrimeState {
        uint32_t p;
        uint32_t off[8]; // byte offset relative to chunk start (lo_blk)
        uint8_t bit[8];
    };

    // Prepare incremental states once for [lo_blk, hi_blk)
    void init_chunk_states(u64 lo_blk, u64 hi_blk, vector<PrimeState>& states,
                           vector<vector<pair<uint32_t, uint8_t>>>& buckets, u64 tile_sz, u64 n_tiles) const {
        u64 seg_lo = lo_blk * 30;
        u64 seg_hi = hi_blk * 30;
        u64 sqrt_hi = (u64)sqrtl((long double)seg_hi) + 1;
        u64 total_bytes = hi_blk - lo_blk;
        states.clear();
        for (auto& bk : buckets) bk.clear();

        for (uint32_t p : small_primes) {
            if (p > sqrt_hi) break;
            u64 p2 = (u64)p * p;
            u64 start = max(p2, ((seg_lo + p - 1) / p) * p);
            u64 m = start / p;
            u64 m_blk = m / 30;
            int m_rem = (int)(m % 30);
            int wi = 0;
            while (wi < 8 && W[wi] < m_rem) ++wi;
            if (wi == 8) { ++m_blk; wi = 0; }
            u64 phase_val = (m_blk * 30 + W[wi]) * p;
            int phase_wi = wi;

            if (p < 65536) {
                PrimeState st;
                st.p = p;
                for (int k = 0; k < 8; ++k) {
                    if (phase_val < seg_hi) {
                        u64 rel = phase_val - seg_lo;
                        st.off[k] = (uint32_t)(rel / 30);
                        st.bit[k] = (uint8_t)(1u << w_idx[rel % 30]);
                    } else {
                        st.off[k] = (uint32_t)total_bytes;
                        st.bit[k] = 0;
                    }
                    phase_val += (u64)NEXT_DIFF[phase_wi] * p;
                    phase_wi = (phase_wi + 1) & 7;
                }
                states.push_back(st);
            } else {
                // Large prime: bucket all hits directly into tile buckets (few hits per chunk!)
                for (int k = 0; k < 8 && phase_val < seg_hi; ++k) {
                    u64 rel = phase_val - seg_lo;
                    u64 bi = rel / 30;
                    uint8_t bit = (uint8_t)(1u << w_idx[rel % 30]);
                    while (bi < total_bytes) {
                        u64 tid = bi / tile_sz;
                        buckets[tid].push_back({(uint32_t)(bi - tid * tile_sz), bit});
                        bi += p;
                    }
                    phase_val += (u64)NEXT_DIFF[phase_wi] * p;
                    phase_wi = (phase_wi + 1) & 7;
                }
            }
        }
    }

    template <typename Fn>
    void run_chunk(u64 lo_blk, u64 hi_blk, Fn&& on_tile) const {
        if (lo_blk >= hi_blk) return;
        const u64 TILE = 262144; // 256 KB L2 tile -> 7.86M integers
        u64 total_bytes = hi_blk - lo_blk;
        u64 n_tiles = (total_bytes + TILE - 1) / TILE;

        vector<PrimeState> states;
        states.reserve(6600);
        vector<vector<pair<uint32_t, uint8_t>>> buckets(n_tiles);
        init_chunk_states(lo_blk, hi_blk, states, buckets, TILE, n_tiles);

        vector<uint8_t> buf(TILE);
        for (u64 t = 0; t < n_tiles; ++t) {
            u64 rel0 = t * TILE;
            u64 b0 = lo_blk + rel0;
            u64 len = min(TILE, total_bytes - rel0);
            u64 rel_end = rel0 + len;

            // Pre-sieved 7, 11, 13 pattern
            u64 off = b0 % 1001;
            u64 pos = 0;
            while (pos < len) {
                u64 chunk = min(len - pos, (u64)(1001 - off));
                memcpy(buf.data() + pos, base_pat.data() + off, chunk);
                pos += chunk;
                off = 0;
            }
            if (b0 == 0) buf[0] |= 1;

            // Small primes (< 65536): incremental, ZERO divisions!
            uint8_t* bd = buf.data();
            for (auto& st : states) {
                uint32_t p = st.p;
                for (int k = 0; k < 8; ++k) {
                    uint32_t idx = st.off[k];
                    if (idx < rel_end) {
                        uint8_t bit = st.bit[k];
                        uint8_t* ptr = bd + (idx - rel0);
                        uint8_t* end = bd + len;
                        while (ptr < end) {
                            *ptr |= bit;
                            ptr += p;
                        }
                        st.off[k] = (uint32_t)(rel0 + (u64)(ptr - bd));
                    }
                }
            }
            // Large primes (>= 65536): drain bucket!
            for (auto [bi, bit] : buckets[t]) bd[bi] |= bit;

            on_tile(b0, len, bd);
        }
    }

    void sieve_range(u64 lo_blk, u64 hi_blk, vector<u64>& out) const {
        out.clear();
        if (lo_blk >= hi_blk) return;
        if (lo_blk == 0) {
            out.push_back(2); out.push_back(3); out.push_back(5);
            out.push_back(7); out.push_back(11); out.push_back(13);
        }
        run_chunk(lo_blk, hi_blk, [&](u64 b0, u64 len, const uint8_t* buf) {
            for (u64 i = 0; i < len; ++i) {
                uint8_t inv = (uint8_t)(~buf[i]);
                u64 base = (b0 + i) * 30;
                while (inv) {
                    int b = __builtin_ctz(inv);
                    u64 val = base + W[b];
                    if (b0 > 0 || val > 13) out.push_back(val);
                    inv &= (inv - 1);
                }
            }
        });
    }

    void count_and_subsample(u64 lo_blk, u64 hi_blk, u64& out_cnt, vector<u64>& sub, u64& out_hash) const {
        out_cnt = 0;
        sub.clear();
        u64 h = 14695981039346656037ULL;
        u64 last_p = 0;
        run_chunk(lo_blk, hi_blk, [&](u64 b0, u64 len, const uint8_t* buf) {
            u64 i = 0;
            while (i < len) {
                u64 rem_to_sub = (out_cnt % SUB == 0) ? 0 : (SUB - (out_cnt % SUB));
                if (rem_to_sub > 64 && i + 8 <= len) {
                    u64 w;
                    memcpy(&w, buf + i, 8);
                    int pc = __builtin_popcountll(~w);
                    if ((u64)pc < rem_to_sub) {
                        out_cnt += (u64)pc;
                        i += 8;
                        continue;
                    }
                }
                uint8_t inv = (uint8_t)(~buf[i]);
                u64 base = (b0 + i) * 30;
                while (inv) {
                    int b = __builtin_ctz(inv);
                    u64 val = base + W[b];
                    if (out_cnt % SUB == 0) {
                        sub.push_back(val);
                        h ^= val;
                        h *= 1099511628211ULL;
                    }
                    last_p = val;
                    ++out_cnt;
                    inv &= (inv - 1);
                }
                ++i;
            }
            if (b0 + len == hi_blk && out_cnt > 0) {
                for (i64 j = (i64)len - 1; j >= 0; --j) {
                    uint8_t inv = (uint8_t)(~buf[j]);
                    if (inv) {
                        int b = 31 - __builtin_clz((unsigned)inv);
                        last_p = (b0 + (u64)j) * 30 + W[b];
                        break;
                    }
                }
            }
        });
        if (out_cnt > 0) sub.push_back(last_p);
        out_hash = h;
    }
};

struct Cand {
    u64 n, pn;
    i64 local_min;
    u64 local_i;
};

int main(int argc, char** argv) {
    u64 N_TARGET = (argc > 1) ? strtoull(argv[1], nullptr, 10) : 100000000ULL;
    u64 K_MAX = 2 * N_TARGET + 100000;
    long double lk = logl((long double)K_MAX);
    u64 X_MAX = (u64)((long double)K_MAX * (lk + logl(lk) + 0.05L)) + 1000000ULL;
    long double ln = logl((long double)N_TARGET);
    u64 X_SCAN = (u64)((long double)N_TARGET * (ln + logl(ln) + 0.05L)) + 5000000ULL;

    auto t0 = chrono::steady_clock::now();
    Wheel30Sieve sieve;
    sieve.init(X_MAX);

    u64 total_blks_max = (X_MAX + 29) / 30 + 1;
    u64 scan_blks = (X_SCAN + 29) / 30 + 1;
    const u64 CHUNK_BLKS = 16000000ULL; // 480M integers per chunk
    const u64 HALO_BLKS = 12000ULL;

    u64 n_chunks = (total_blks_max + CHUNK_BLKS - 1) / CHUNK_BLKS;
    vector<u64> chunk_cnt(n_chunks, 0);
    vector<vector<u64>> chunk_sub(n_chunks);
    vector<vector<Cand>> chunk_cands(n_chunks);
    vector<u64> chunk_hash(n_chunks, 0);

    atomic<u64> next_chunk{0};
    auto worker = [&]() {
        vector<u64> primes;
        primes.reserve(24000000);
        while (true) {
            u64 cid = next_chunk.fetch_add(1);
            if (cid >= n_chunks) break;
            u64 b_lo = cid * CHUNK_BLKS;
            u64 b_hi = min(total_blks_max, b_lo + CHUNK_BLKS);
            bool need_scan = (b_lo < scan_blks);
            if (!need_scan && b_lo > 0) {
                sieve.count_and_subsample(b_lo, b_hi, chunk_cnt[cid], chunk_sub[cid], chunk_hash[cid]);
                continue;
            }
            u64 x_lo = b_lo * 30;
            u64 x_hi = b_hi * 30;
            u64 s_lo = (b_lo >= HALO_BLKS) ? (b_lo - HALO_BLKS) : b_lo;
            u64 s_hi = min(total_blks_max, b_hi + HALO_BLKS);

            sieve.sieve_range(s_lo, s_hi, primes);
            size_t idx_lo = lower_bound(primes.begin(), primes.end(), x_lo) - primes.begin();
            size_t idx_hi = lower_bound(primes.begin(), primes.end(), x_hi) - primes.begin();
            u64 cnt = (u64)(idx_hi - idx_lo);
            chunk_cnt[cid] = cnt;

            auto& sub = chunk_sub[cid];
            sub.reserve(cnt / SUB + 2);
            u64 h = 14695981039346656037ULL;
            for (size_t k = idx_lo; k < idx_hi; k += SUB) {
                sub.push_back(primes[k]);
                h ^= primes[k];
                h *= 1099511628211ULL;
            }
            if (cnt > 0) sub.push_back(primes[idx_hi - 1]);
            chunk_hash[cid] = h;

            if (cid >= 2) {
                const i64 T = 218;
                auto& out = chunk_cands[cid];
                for (size_t k = idx_lo; k < idx_hi; ++k) {
                    u64 pk = primes[k];
                    i64 two_p = (i64)(2 * pk);
                    i64 d1 = (i64)(primes[k + 1] + primes[k - 1]) - two_p;
                    if (d1 <= T) continue;
                    i64 best = d1;
                    u64 best_i = 1;
                    bool ok = true;
                    size_t max_i = min((size_t)LOCAL_WIN, min(k, primes.size() - 1 - k));
                    if (max_i < (size_t)LOCAL_WIN) {
                        cerr << "FATAL: halo too small at cid=" << cid << "\n";
                        exit(2);
                    }
                    for (size_t i = 2; i <= max_i; ++i) {
                        i64 val = (i64)(primes[k + i] + primes[k - i]) - two_p;
                        if (val <= T) { ok = false; break; }
                        if (val < best) { best = val; best_i = i; }
                    }
                    if (ok) out.push_back({(u64)(k - idx_lo), pk, best, best_i});
                }
            }
        }
    };

    thread th0(worker), th1(worker);
    th0.join(); th1.join();

    auto t1 = chrono::steady_clock::now();
    vector<u64> pref(n_chunks + 1, 0);
    u64 global_hash = 14695981039346656037ULL;
    for (u64 c = 0; c < n_chunks; ++c) {
        pref[c + 1] = pref[c] + chunk_cnt[c];
        global_hash ^= chunk_cnt[c] ^ chunk_hash[c];
        global_hash *= 1099511628211ULL;
    }
    cerr << "Engine A sieve done: total_primes=" << pref[n_chunks] << " target=" << N_TARGET
         << " chunks=" << n_chunks << " sieve_s=" << fixed << setprecision(3)
         << chrono::duration<double>(t1 - t0).count() << "\n";
    if (pref[n_chunks] < 2 * N_TARGET) {
        cerr << "ERROR: X_MAX too small! got " << pref[n_chunks] << " < " << 2 * N_TARGET << "\n";
        return 1;
    }

    auto p_lower = [&](u64 k) -> u64 {
        u64 cid = (u64)(lower_bound(pref.begin() + 1, pref.end(), k) - (pref.begin() + 1));
        u64 off = k - pref[cid] - 1;
        return chunk_sub[cid][off / SUB];
    };
    auto p_upper = [&](u64 k) -> u64 {
        u64 cid = (u64)(lower_bound(pref.begin() + 1, pref.end(), k) - (pref.begin() + 1));
        u64 off = k - pref[cid] - 1;
        size_t blk = off / SUB + 1;
        if (blk < chunk_sub[cid].size()) return chunk_sub[cid][blk];
        return chunk_sub[cid].back();
    };
    auto get_exact_primes = [&](u64 k_lo, u64 k_hi, vector<u64>& dst) {
        u64 x_lo = p_lower(k_lo);
        u64 x_hi = p_upper(k_hi);
        u64 b_lo = x_lo / 30;
        u64 b_hi = x_hi / 30 + 2;
        vector<u64> tmp;
        sieve.sieve_range(b_lo, b_hi, tmp);
        u64 cid = (u64)(lower_bound(pref.begin() + 1, pref.end(), k_lo) - (pref.begin() + 1));
        u64 off_lo = k_lo - pref[cid] - 1;
        u64 anchor_idx = (off_lo / SUB) * SUB;
        u64 anchor_p = chunk_sub[cid][off_lo / SUB];
        size_t pos = lower_bound(tmp.begin(), tmp.end(), anchor_p) - tmp.begin();
        if (pos >= tmp.size() || tmp[pos] != anchor_p) {
            cerr << "FATAL: anchor mismatch!\n"; exit(3);
        }
        size_t start = pos + (off_lo - anchor_idx);
        u64 want = k_hi - k_lo + 1;
        if (start + want > tmp.size()) {
            cerr << "FATAL: slice overrun!\n"; exit(4);
        }
        dst.assign(tmp.begin() + start, tmp.begin() + start + want);
    };

    struct Record { u64 n, pn, arg_i; i64 M; };
    vector<Record> records;
    i64 cur_R = INT64_MIN;
    {
        vector<u64> p0;
        u64 n_lim = min(N_TARGET, pref[min((u64)2, n_chunks)]);
        u64 x_need = p_upper(2 * n_lim);
        sieve.sieve_range(0, x_need / 30 + 2, p0);
        for (u64 n = 2; n <= n_lim; ++n) {
            u64 pn = p0[n - 1];
            i64 two_p = (i64)(2 * pn);
            i64 d1 = (i64)(p0[n] + p0[n - 2]) - two_p;
            if (d1 <= cur_R) continue;
            i64 mn = d1;
            u64 best_i = 1;
            for (u64 i = 2; i < n; ++i) {
                i64 v = (i64)(p0[n - 1 + i] + p0[n - 1 - i]) - two_p;
                if (v < mn) {
                    mn = v; best_i = i;
                    if (mn <= cur_R) break;
                }
            }
            if (mn > cur_R) {
                cur_R = mn;
                records.push_back({n, pn, best_i, mn});
            }
        }
    }
    if (N_TARGET >= 30000000 && cur_R < 218) {
        cerr << "ERROR: expected cur_R >= 218 after cid 0..1, got " << cur_R << "\n";
        return 1;
    }

    u64 total_cands = 0, exact_checked = 0;
    vector<u64> left_p, right_p;
    for (u64 cid = 2; cid < n_chunks; ++cid) {
        for (const auto& c : chunk_cands[cid]) {
            u64 n = pref[cid] + c.n + 1;
            if (n > N_TARGET) break;
            ++total_cands;
            if (c.local_min <= cur_R) continue;
            ++exact_checked;

            u64 pn = c.pn;
            i64 two_p = (i64)(2 * pn);
            i64 best = c.local_min;
            u64 best_i = c.local_i;
            bool killed = false;

            const u64 B = 65536;
            for (u64 L = LOCAL_WIN + 1; L < n; L += B) {
                u64 U = min(n - 1, L + B - 1);
                i64 lb = (i64)(p_lower(n + L) + p_lower(n - U)) - two_p;
                if (lb > best) continue;
                get_exact_primes(n - U, n - L, left_p);
                get_exact_primes(n + L, n + U, right_p);
                u64 cnt = U - L + 1;
                for (u64 j = 0; j < cnt; ++j) {
                    u64 i = L + j;
                    u64 p_plus = right_p[j];
                    u64 p_minus = left_p[cnt - 1 - j];
                    i64 v = (i64)(p_plus + p_minus) - two_p;
                    if (v < best) {
                        best = v;
                        best_i = i;
                        if (best <= cur_R) { killed = true; break; }
                    }
                }
                if (killed) break;
            }
            if (!killed && best > cur_R) {
                cur_R = best;
                records.push_back({n, pn, best_i, best});
            }
        }
    }

    vector<u64> p_last;
    get_exact_primes(N_TARGET, N_TARGET, p_last);
    auto t2 = chrono::steady_clock::now();
    cout << "ENGINE=A N=" << N_TARGET << " p_N=" << p_last[0] << " records=" << records.size()
         << " total_cands=" << total_cands << " exact_checked=" << exact_checked
         << " hash=" << hex << global_hash << dec
         << " elapsed_s=" << fixed << setprecision(3) << chrono::duration<double>(t2 - t0).count() << "\n";
    for (size_t idx = 0; idx < records.size(); ++idx) {
        const auto& r = records[idx];
        cout << "REC " << (idx + 1) << " " << r.n << " " << r.pn << " " << r.M << " " << r.arg_i << "\n";
    }
    return 0;
}
