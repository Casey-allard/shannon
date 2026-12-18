#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/*
 * Fast bitset-based Maximum Independent Set (MIS) solver for N <= 2048:
 *   - Bitset adjacency matrix: adj[v][w] (1 iff v and w are adjacent).
 *   - Supports:
 *       1) Random/degree-biased greedy construction
 *       2) Exhaustive 0-for-1 addition & 1-for-2 swaps (plateau moves + improving swaps)
 *       3) Iterated Local Search (ILS): drop 1..3 vertices, force a free/low-conflict vertex,
 *          and greedily refill + 1-for-2 swap.
 */

static inline uint64_t xorshift64(uint64_t *state) {
    uint64_t x = *state;
    x ^= x << 13;
    x ^= x >> 7;
    x ^= x << 17;
    *state = x;
    return x;
}

static int find_free_and_fill(
    int N, int W, const uint64_t *adj,
    uint8_t *in_S, int *conf, int *S_list, int S_len, uint64_t *rng
) {
    while (1) {
        int cands[2048];
        int nc = 0;
        for (int v = 0; v < N; v++) {
            if (!in_S[v] && conf[v] == 0) {
                cands[nc++] = v;
            }
        }
        if (nc == 0) break;
        int pick = cands[xorshift64(rng) % (uint64_t)nc];
        in_S[pick] = 1;
        S_list[S_len++] = pick;
        const uint64_t *row = adj + (size_t)pick * W;
        for (int w = 0; w < W; w++) {
            uint64_t m = row[w];
            while (m) {
                int bit = __builtin_ctzll(m);
                conf[w * 64 + bit]++;
                m &= (m - 1);
            }
        }
    }
    return S_len;
}

static void add_vertex(int W, const uint64_t *adj, uint8_t *in_S, int *conf, int v) {
    in_S[v] = 1;
    const uint64_t *row = adj + (size_t)v * W;
    for (int w = 0; w < W; w++) {
        uint64_t m = row[w];
        while (m) {
            int bit = __builtin_ctzll(m);
            conf[w * 64 + bit]++;
            m &= (m - 1);
        }
    }
}

static void remove_vertex(int W, const uint64_t *adj, uint8_t *in_S, int *conf, int v) {
    in_S[v] = 0;
    const uint64_t *row = adj + (size_t)v * W;
    for (int w = 0; w < W; w++) {
        uint64_t m = row[w];
        while (m) {
            int bit = __builtin_ctzll(m);
            conf[w * 64 + bit]--;
            m &= (m - 1);
        }
    }
}

static int local_search_12(
    int N, int W, const uint64_t *adj,
    uint8_t *in_S, int *conf, uint64_t *rng, int max_plateau
) {
    int S_list[2048];
    int S_len = 0;
    for (int v = 0; v < N; v++) if (in_S[v]) S_list[S_len++] = v;

    S_len = find_free_and_fill(N, W, adj, in_S, conf, S_list, S_len, rng);

    int plateau = 0;
    while (1) {
        int improved = 0;
        /* Collect 1-conflict vertices outside S */
        int one_conf[2048];
        int n1 = 0;
        for (int v = 0; v < N; v++) {
            if (!in_S[v] && conf[v] == 1) {
                one_conf[n1++] = v;
            }
        }
        /* For each u in S, check how many non-adjacent pairs exist in one_conf adjacent to u */
        /* First map each v in one_conf to its unique neighbor u in S */
        int bucket_u[2048];
        for (int i = 0; i < n1; i++) {
            int v = one_conf[i];
            const uint64_t *row = adj + (size_t)v * W;
            int found_u = -1;
            for (int j = 0; j < S_len; j++) {
                int u = S_list[j];
                if ((row[u >> 6] >> (u & 63)) & 1ULL) {
                    found_u = u;
                    break;
                }
            }
            bucket_u[i] = found_u;
        }
        /* Check if any u has a non-adjacent pair in its bucket (1-for-2 swap!) */
        for (int j = 0; j < S_len && !improved; j++) {
            int u = S_list[j];
            int cands[512];
            int nc = 0;
            for (int i = 0; i < n1; i++) {
                if (bucket_u[i] == u && nc < 512) cands[nc++] = one_conf[i];
            }
            if (nc < 2) continue;
            for (int a = 0; a < nc && !improved; a++) {
                int va = cands[a];
                const uint64_t *ra = adj + (size_t)va * W;
                for (int b = a + 1; b < nc; b++) {
                    int vb = cands[b];
                    if (!((ra[vb >> 6] >> (vb & 63)) & 1ULL)) {
                        /* Perform 1-for-2 swap: remove u, add va and vb! */
                        remove_vertex(W, adj, in_S, conf, u);
                        add_vertex(W, adj, in_S, conf, va);
                        add_vertex(W, adj, in_S, conf, vb);
                        S_len = 0;
                        for (int v = 0; v < N; v++) if (in_S[v]) S_list[S_len++] = v;
                        S_len = find_free_and_fill(N, W, adj, in_S, conf, S_list, S_len, rng);
                        improved = 1;
                        plateau = 0;
                        break;
                    }
                }
            }
        }
        if (improved) continue;

        /* Optional 1-for-1 plateau move to escape */
        if (n1 > 0 && plateau < max_plateau) {
            int idx = (int)(xorshift64(rng) % (uint64_t)n1);
            int v = one_conf[idx];
            int u = bucket_u[idx];
            remove_vertex(W, adj, in_S, conf, u);
            add_vertex(W, adj, in_S, conf, v);
            S_len = 0;
            for (int z = 0; z < N; z++) if (in_S[z]) S_list[S_len++] = z;
            int new_len = find_free_and_fill(N, W, adj, in_S, conf, S_list, S_len, rng);
            if (new_len > S_len) {
                S_len = new_len;
                plateau = 0;
                continue;
            }
            S_len = new_len;
            plateau++;
            continue;
        }
        break;
    }
    return S_len;
}

int run_mis_ils(
    int N, int W, const uint64_t *adj,
    int n_restarts, int n_ils_iters, uint64_t seed,
    int *out_best_verts
) {
    uint64_t rng = seed ? seed : 0x123456789ABCDEFULL;
    uint8_t in_S[2048];
    uint8_t best_in_S[2048];
    int conf[2048];
    int best_sz = 0;

    for (int r = 0; r < n_restarts; r++) {
        memset(in_S, 0, (size_t)N);
        memset(conf, 0, (size_t)N * sizeof(int));

        /* Randomized greedy initial independent set */
        int cur_sz = find_free_and_fill(N, W, adj, in_S, conf, out_best_verts, 0, &rng);
        cur_sz = local_search_12(N, W, adj, in_S, conf, &rng, 40);

        uint8_t cur_best[2048];
        memcpy(cur_best, in_S, (size_t)N);
        int cur_best_sz = cur_sz;
        if (cur_sz > best_sz) {
            best_sz = cur_sz;
            memcpy(best_in_S, in_S, (size_t)N);
        }

        /* Iterated Local Search: perturb k = 2..4 vertices and re-optimize */
        for (int it = 0; it < n_ils_iters; it++) {
            memcpy(in_S, cur_best, (size_t)N);
            memset(conf, 0, (size_t)N * sizeof(int));
            int s_arr[2048], s_len = 0;
            for (int v = 0; v < N; v++) {
                if (in_S[v]) {
                    s_arr[s_len++] = v;
                    const uint64_t *row = adj + (size_t)v * W;
                    for (int w = 0; w < W; w++) {
                        uint64_t m = row[w];
                        while (m) {
                            int bit = __builtin_ctzll(m);
                            conf[w * 64 + bit]++;
                            m &= (m - 1);
                        }
                    }
                }
            }

            /* Perturbation: force 1 or 2 non-S vertices with low conflict (removing their conflicts) */
            int n_force = 1 + (int)(xorshift64(&rng) % 2);
            for (int f = 0; f < n_force; f++) {
                int v_pick = -1;
                int best_c = 9999;
                for (int tries = 0; tries < 24; tries++) {
                    int cand = (int)(xorshift64(&rng) % (uint64_t)N);
                    if (!in_S[cand] && conf[cand] <= 3) {
                        if (conf[cand] < best_c || (conf[cand] == best_c && (xorshift64(&rng) & 1))) {
                            best_c = conf[cand];
                            v_pick = cand;
                        }
                    }
                }
                if (v_pick >= 0) {
                    const uint64_t *row = adj + (size_t)v_pick * W;
                    for (int v = 0; v < N; v++) {
                        if (in_S[v] && ((row[v >> 6] >> (v & 63)) & 1ULL)) {
                            remove_vertex(W, adj, in_S, conf, v);
                        }
                    }
                    add_vertex(W, adj, in_S, conf, v_pick);
                }
            }
            /* Also randomly drop 1..2 vertices */
            int n_drop = 1 + (int)(xorshift64(&rng) % 2);
            for (int d = 0; d < n_drop; d++) {
                s_len = 0;
                for (int v = 0; v < N; v++) if (in_S[v]) s_arr[s_len++] = v;
                if (s_len > 0) {
                    int u = s_arr[xorshift64(&rng) % (uint64_t)s_len];
                    remove_vertex(W, adj, in_S, conf, u);
                }
            }

            int sz = local_search_12(N, W, adj, in_S, conf, &rng, 50);
            if (sz >= cur_best_sz) {
                if (sz > cur_best_sz) {
                    cur_best_sz = sz;
                    memcpy(cur_best, in_S, (size_t)N);
                } else if ((xorshift64(&rng) % 3) == 0) {
                    memcpy(cur_best, in_S, (size_t)N);
                }
                if (sz > best_sz) {
                    best_sz = sz;
                    memcpy(best_in_S, in_S, (size_t)N);
                }
            }
        }
    }

    int k = 0;
    for (int v = 0; v < N; v++) {
        if (best_in_S[v]) out_best_verts[k++] = v;
    }
    return k;
}

int run_mis_from_seed(
    int N, int W, const uint64_t *adj,
    const int *seed_verts, int seed_len,
    int n_ils_iters, uint64_t rng_seed,
    int *out_best_verts
) {
    uint64_t rng = rng_seed ? rng_seed : 0x9E3779B97F4A7C15ULL;
    uint8_t in_S[2048];
    uint8_t cur_best[2048];
    int conf[2048];
    memset(in_S, 0, (size_t)N);
    memset(conf, 0, (size_t)N * sizeof(int));
    for (int i = 0; i < seed_len; i++) {
        int v = seed_verts[i];
        if (!in_S[v] && conf[v] == 0) {
            add_vertex(W, adj, in_S, conf, v);
        }
    }
    int cur_best_sz = local_search_12(N, W, adj, in_S, conf, &rng, 60);
    memcpy(cur_best, in_S, (size_t)N);

    uint8_t best_in_S[2048];
    memcpy(best_in_S, in_S, (size_t)N);
    int best_sz = cur_best_sz;

    for (int it = 0; it < n_ils_iters; it++) {
        memcpy(in_S, cur_best, (size_t)N);
        memset(conf, 0, (size_t)N * sizeof(int));
        for (int v = 0; v < N; v++) {
            if (in_S[v]) {
                const uint64_t *row = adj + (size_t)v * W;
                for (int w = 0; w < W; w++) {
                    uint64_t m = row[w];
                    while (m) {
                        int bit = __builtin_ctzll(m);
                        conf[w * 64 + bit]++;
                        m &= (m - 1);
                    }
                }
            }
        }
        int n_force = 1 + (int)(xorshift64(&rng) % 2);
        for (int f = 0; f < n_force; f++) {
            int v_pick = -1, best_c = 9999;
            for (int tries = 0; tries < 24; tries++) {
                int cand = (int)(xorshift64(&rng) % (uint64_t)N);
                if (!in_S[cand] && conf[cand] <= 3) {
                    if (conf[cand] < best_c) { best_c = conf[cand]; v_pick = cand; }
                }
            }
            if (v_pick >= 0) {
                const uint64_t *row = adj + (size_t)v_pick * W;
                for (int v = 0; v < N; v++) {
                    if (in_S[v] && ((row[v >> 6] >> (v & 63)) & 1ULL)) {
                        remove_vertex(W, adj, in_S, conf, v);
                    }
                }
                add_vertex(W, adj, in_S, conf, v_pick);
            }
        }
        int sz = local_search_12(N, W, adj, in_S, conf, &rng, 60);
        if (sz >= cur_best_sz) {
            if (sz > cur_best_sz || (xorshift64(&rng) % 3) == 0) {
                cur_best_sz = sz;
                memcpy(cur_best, in_S, (size_t)N);
            }
            if (sz > best_sz) {
                best_sz = sz;
                memcpy(best_in_S, in_S, (size_t)N);
            }
        }
    }

    int k = 0;
    for (int v = 0; v < N; v++) {
        if (best_in_S[v]) out_best_verts[k++] = v;
    }
    return k;
}
