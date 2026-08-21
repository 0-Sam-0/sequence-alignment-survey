/* alignment_bench.c
 *
 * Timing benchmark: Needleman-Wunsch, Hirschberg, Smith-Waterman.
 * Writes CSV (key,m,n,time_sec) to stdout. Progress to stderr.
 *
 * Build:  gcc -O2 -o alignment_bench alignment_bench.c
 * Run:    ./alignment_bench > results/grid_timings.csv
 *
 * Memory strategy:
 *   NW-LCS          : 2-row rolling  → O(n) space, no matrix needed
 *   Hirschberg      : O(m+n) internally (divide-and-conquer)
 *   SW              : full H matrix via malloc per test (max ~5 MB at threshold)
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifdef _WIN32
#include <windows.h>
static double now(void) {
    LARGE_INTEGER freq, cnt;
    QueryPerformanceFrequency(&freq);
    QueryPerformanceCounter(&cnt);
    return (double)cnt.QuadPart / (double)freq.QuadPart;
}
#else
#include <time.h>
static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + ts.tv_nsec * 1e-9;
}
#endif

/* ── Sequences ────────────────────────────────────────────────────────── */
#define MAXLEN 1000000000  /* 1B — covers all cells where m*n <= NW_MAX_MN */

static char *SA;
static char *SB;

static void gen_seq(char *buf, int len, unsigned seed) {
    static const char alpha[4] = {'A','C','G','T'};
    unsigned s = seed;
    for (int i = 0; i < len; i++) {
        s = s * 1664525u + 1013904223u;
        buf[i] = alpha[(s >> 16) & 3];
    }
    buf[len] = '\0';
}

/* ── Helpers ──────────────────────────────────────────────────────────── */
static inline int imax(int a, int b) { return a > b ? a : b; }

/* ── NW-LCS  O(mn) time, O(n) space  (2-row rolling) ─────────────────── */
static double time_nw_lcs(int m, int n) {
    int *K_prev = (int*)calloc(n+1, sizeof(int));
    int *K_curr = (int*)calloc(n+1, sizeof(int));
    if (!K_prev || !K_curr) { free(K_prev); free(K_curr); return -1.0; }

    double t0 = now();
    /* K_prev = row 0 = all zeros (calloc) */
    for (int i = 1; i <= m; i++) {
        K_curr[0] = 0;
        for (int j = 1; j <= n; j++) {
            int d = K_prev[j-1] + (SA[i-1] == SB[j-1]);
            int u = K_prev[j];
            int l = K_curr[j-1];
            K_curr[j] = imax(d, imax(u, l));
        }
        int *tmp = K_prev; K_prev = K_curr; K_curr = tmp;
    }
    double elapsed = now() - t0;
    free(K_prev); free(K_curr);
    return elapsed;
}

/* ── Hirschberg  O(mn) time, O(m+n) space ────────────────────────────── */
static void alg_b(int m, int n, const char *A, const char *B, int *LL) {
    int *K0 = (int*)calloc(n+1, sizeof(int));
    int *K1 = (int*)calloc(n+1, sizeof(int));
    if (!K0 || !K1) { free(K0); free(K1); return; }
    for (int i = 1; i <= m; i++) {
        /* swap instead of copying the row: K1[j] is written before it is read
           again at j+1, so whatever the buffer held two rows ago is harmless
           once the sentinel K1[0] is reset */
        int *tmp = K0; K0 = K1; K1 = tmp;
        K1[0] = 0;
        for (int j = 1; j <= n; j++)
            K1[j] = (A[i-1]==B[j-1]) ? K0[j-1]+1 : imax(K1[j-1], K0[j]);
    }
    memcpy(LL, K1, (n+1) * sizeof(int));
    free(K0); free(K1);
}

static int alg_c(int m, int n, const char *A, const char *B, char *out) {
    if (n == 0) return 0;
    if (m == 1) {
        for (int j = 0; j < n; j++)
            if (A[0] == B[j]) { out[0] = A[0]; return 1; }
        return 0;
    }
    int half = m / 2;
    int  *L1 = (int* )calloc(n+1,     sizeof(int));
    int  *L2 = (int* )calloc(n+1,     sizeof(int));
    char *Ar = (char*)malloc(m-half+1);
    char *Br = (char*)malloc(n+1);
    if (!L1||!L2||!Ar||!Br) { free(L1);free(L2);free(Ar);free(Br); return 0; }

    alg_b(half, n, A, B, L1);
    for (int i = 0; i < m-half; i++) Ar[i] = A[m-1-i];
    Ar[m-half] = '\0';
    for (int j = 0; j < n; j++) Br[j] = B[n-1-j];
    Br[n] = '\0';
    alg_b(m-half, n, Ar, Br, L2);
    free(Ar); free(Br);

    int k = 0, best = L1[0] + L2[n];
    for (int j = 1; j <= n; j++)
        if (L1[j] + L2[n-j] > best) { best = L1[j] + L2[n-j]; k = j; }
    free(L1); free(L2);

    int len1 = alg_c(half,     k,     A,        B,     out);
    int len2 = alg_c(m-half,   n-k,   A+half,   B+k,   out+len1);
    return len1 + len2;
}

static double time_hirschberg(int m, int n) {
    char *out = (char*)malloc(imax(m,n) + 1);
    if (!out) return -1.0;
    double t0 = now();
    int len = alg_c(m, n, SA, SB, out);
    (void)len;
    double elapsed = now() - t0;
    free(out);
    return elapsed;
}

/* ── Smith-Waterman  O(mn(m+n)) ──────────────────────────────────────── */
#define SW_MATCH  1.0
#define SW_MISS  (-1.0/3.0)
#define SW_GBASE  1.0
#define SW_GEXT  (1.0/3.0)

static double time_sw(int m, int n) {
    double *H = (double*)calloc((size_t)(m+1)*(n+1), sizeof(double));
    if (!H) return -1.0;
    double t0 = now();
    for (int i = 1; i <= m; i++)
        for (int j = 1; j <= n; j++) {
            double s   = (SA[i-1]==SB[j-1]) ? SW_MATCH : SW_MISS;
            double val = H[(i-1)*(n+1)+(j-1)] + s;
            for (int k = 1; k <= i; k++) {
                double v = H[(i-k)*(n+1)+j] - (SW_GBASE + SW_GEXT*k);
                if (v > val) val = v;
            }
            for (int l = 1; l <= j; l++) {
                double v = H[i*(n+1)+(j-l)] - (SW_GBASE + SW_GEXT*l);
                if (v > val) val = v;
            }
            H[i*(n+1)+j] = val > 0.0 ? val : 0.0;
        }
    double elapsed = now() - t0;
    free(H);
    return elapsed;
}

/* ── Scale ───────────────────────────────────────────────────────────── */
static int SCALE[60];
static int NSCALE;

static void make_scale(void) {
    static const int F[] = {1, 2, 3, 4, 5, 9};
    int n = 0;
    for (long long b = 1; b < 1000000000LL; b *= 10)
        for (int f = 0; f < 6; f++)
            SCALE[n++] = (int)(b * F[f]);
    SCALE[n++] = 1000000000;
    NSCALE = n;  /* 55 */
}

/* ── Thresholds ──────────────────────────────────────────────────────── */

/* 2-D grid mode */
#define NW_MAX_MN    1000000000LL   /*   1B → ~1s/cell,  diag up to n≈31k */
#define SW_MAX_COST  20000000000LL   /*   20B → ~5s/cell,  diag up to n≈1350 */

/* diagonal mode  (fewer cells → larger per-cell budget) */
#define DIAG_NW_MAX_MN   10000000000LL   /*  10B → ~10s/cell, up to n=100k  */
#define DIAG_SW_MAX_COST 200000000000LL  /* 200B → ~40s/cell, up to n≈4600  */

/* ── Main ────────────────────────────────────────────────────────────── */
typedef double (*bench_fn)(int, int);

int main(int argc, char *argv[]) {
    int diagonal = 0;
    const char *only_keys[3];   /* one slot per algorithm */
    int nonly = 0;
    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--diagonal") == 0) diagonal = 1;
        else if (strcmp(argv[i], "--algo") == 0 && i+1 < argc) {
            if (nonly == 3) {
                fprintf(stderr, "at most 3 --algo flags\n");
                return 1;
            }
            only_keys[nonly++] = argv[++i];
        }
    }

    SA = (char*)malloc((size_t)MAXLEN + 1);
    SB = (char*)malloc((size_t)MAXLEN + 1);
    if (!SA || !SB) { fprintf(stderr, "OOM allocating sequences\n"); return 1; }
    gen_seq(SA, MAXLEN, 42);
    gen_seq(SB, MAXLEN, 137);
    make_scale();

    const char *keys[] = { "nw_lcs", "hirschberg", "sw" };
    bench_fn    fns [] = { time_nw_lcs, time_hirschberg, time_sw };
    int nalgo = 3;

    printf("key,m,n,time_sec\n");

    if (diagonal) {
        /* ── diagonal mode: only m = n ─────────────────────────────── */
        for (int a = 0; a < nalgo; a++) {
            if (nonly > 0) {
                int found = 0;
                for (int k = 0; k < nonly; k++)
                    if (strcmp(keys[a], only_keys[k]) == 0) { found = 1; break; }
                if (!found) continue;
            }
            fprintf(stderr, "  %s  [diagonal]\n", keys[a]);
            for (int i = 0; i < NSCALE; i++) {
                int n = SCALE[i];

                int skip;
                if (a == 3)
                    skip = (long long)n * n * (2*n) > DIAG_SW_MAX_COST;
                else
                    skip = (long long)n * n > DIAG_NW_MAX_MN;

                double t = skip ? -1.0 : fns[a](n, n);

                if (t < 0.0)
                    printf("%s,%d,%d,nan\n", keys[a], n, n);
                else
                    printf("%s,%d,%d,%.9f\n", keys[a], n, n, t);

                fprintf(stderr, "\r  [%d/%d]  n=%-6d", i+1, NSCALE, n);
                fflush(stderr);
                fflush(stdout);
            }
            fprintf(stderr, "\n");
        }
    } else {
        /* ── full 2-D grid mode ─────────────────────────────────────── */
        for (int a = 0; a < nalgo; a++) {
            if (nonly > 0) {
                int found = 0;
                for (int k = 0; k < nonly; k++)
                    if (strcmp(keys[a], only_keys[k]) == 0) { found = 1; break; }
                if (!found) continue;
            }
            fprintf(stderr, "  %s\n", keys[a]);
            for (int i = 0; i < NSCALE; i++) {
                int m = SCALE[i];
                for (int j = 0; j < NSCALE; j++) {
                    int n = SCALE[j];

                    int skip;
                    if (a == 3)
                        skip = (long long)m * n * (m + n) > SW_MAX_COST;
                    else
                        skip = (long long)m * n > NW_MAX_MN;

                    double t = skip ? -1.0 : fns[a](m, n);

                    if (t < 0.0)
                        printf("%s,%d,%d,nan\n", keys[a], m, n);
                    else
                        printf("%s,%d,%d,%.9f\n", keys[a], m, n, t);
                }
                fprintf(stderr, "\r  [%d/%d]  m=%-6d", i+1, NSCALE, m);
                fflush(stderr);
                fflush(stdout);
            }
            fprintf(stderr, "\n");
        }
    }

    return 0;
}
