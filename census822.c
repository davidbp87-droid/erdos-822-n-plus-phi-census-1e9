// Erdős #822 finite census: distinct values <= X of n+phi(n), n+sigma(n),
// n+tau(n), n+omega(n), for X = 10^k, plus longest run of missing integers
// in [1,X]. Segmented factorisation; exact integer arithmetic only.
//
// Usage: census822 N [block] [checkpoint_file] [max_blocks]
//   N            final bound (values <= N are counted; n ranges 1..N-1,
//                since n+f(n) > n for f in {phi,sigma,tau} and for
//                omega when n>1; n=1 gives omega value 1)
//   block        segment size (default 1<<20)
//   checkpoint   file for atomic checkpoint/resume ("-" for none).
//                If the file exists and matches N, resume from it.
//   max_blocks   stop after this many blocks (for checkpoint testing);
//                0 = run to completion.
//
// Checkpoints X=10^k (k>=3, X<=N) are reported when the sweep passes X:
// every value v<=X comes from n<v<=X, so the bitmap prefix is final then.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static uint64_t N;
static uint32_t BLOCK;
static uint8_t *bits[4];          // bitmaps, bit v set iff v represented
static uint64_t nbytes;
static const char *names[4] = {"phi", "sigma", "tau", "omega"};
static uint64_t sums[4];          // sum of f(n) over swept n
static uint64_t next_n;           // next n to process
static int next_k;                // next checkpoint exponent to report

static void die(const char *m) { fprintf(stderr, "error: %s\n", m); exit(1); }

static void setbit(int f, uint64_t v) {
    if (v <= N) bits[f][v >> 3] |= (uint8_t)(1u << (v & 7));
}

// count represented values in [1,X] and longest missing run there
static void report(uint64_t X) {
    for (int f = 0; f < 4; f++) {
        uint64_t cnt = 0, run = 0, best = 0, best_end = 0;
        uint64_t full = X >> 3;
        for (uint64_t i = 0; i < full; i++) {
            uint8_t b = bits[f][i];
            cnt += __builtin_popcount(b);
            if (b == 0xFF) { run = 0; continue; }
            for (int j = 0; j < 8; j++) {
                if (b & (1u << j)) run = 0;
                else { run++; if (run > best) { best = run; best_end = i * 8 + j; } }
            }
        }
        for (uint64_t v = full * 8; v <= X; v++) {
            if (v == 0) continue;
            if (bits[f][v >> 3] & (1u << (v & 7))) { cnt++; run = 0; }
            else { run++; if (run > best) { best = run; best_end = v; } }
        }
        printf("%s X=%llu count=%llu density=%.8f longest_missing=%llu ending=%llu starting=%llu\n",
               names[f], (unsigned long long)X, (unsigned long long)cnt,
               (double)cnt / (double)X, (unsigned long long)best,
               (unsigned long long)best_end,
               (unsigned long long)(best ? best_end - best + 1 : 0));
    }
    fflush(stdout);
}

// FNV-1a 64 over bitmap prefix bytes [0, ceil((X+1)/8))
static uint64_t hash_prefix(int f, uint64_t X) {
    uint64_t h = 1469598103934665603ULL;
    uint64_t nb = (X + 8) / 8;
    for (uint64_t i = 0; i < nb; i++) { h ^= bits[f][i]; h *= 1099511628211ULL; }
    return h;
}

static void save_checkpoint(const char *path) {
    char tmp[1024];
    snprintf(tmp, sizeof tmp, "%s.tmp", path);
    FILE *fp = fopen(tmp, "wb");
    if (!fp) die("cannot open checkpoint tmp");
    uint64_t hdr[8] = {0x822C822ULL, N, next_n, (uint64_t)next_k,
                       sums[0], sums[1], sums[2], sums[3]};
    if (fwrite(hdr, 8, 8, fp) != 8) die("checkpoint write");
    for (int f = 0; f < 4; f++)
        if (fwrite(bits[f], 1, nbytes, fp) != nbytes) die("checkpoint write");
    if (fclose(fp) != 0) die("checkpoint close");
    if (rename(tmp, path) != 0) die("checkpoint rename");
}

static int load_checkpoint(const char *path) {
    FILE *fp = fopen(path, "rb");
    if (!fp) return 0;
    uint64_t hdr[8];
    if (fread(hdr, 8, 8, fp) != 8) die("checkpoint read hdr");
    if (hdr[0] != 0x822C822ULL || hdr[1] != N) die("checkpoint mismatch");
    next_n = hdr[2]; next_k = (int)hdr[3];
    for (int f = 0; f < 4; f++) sums[f] = hdr[4 + f];
    for (int f = 0; f < 4; f++)
        if (fread(bits[f], 1, nbytes, fp) != nbytes) die("checkpoint read bits");
    fclose(fp);
    printf("resumed at n=%llu\n", (unsigned long long)next_n);
    return 1;
}

int main(int argc, char **argv) {
    if (argc < 2) die("usage: census822 N [block] [checkpoint|-] [max_blocks]");
    N = strtoull(argv[1], NULL, 10);
    BLOCK = argc > 2 ? (uint32_t)strtoul(argv[2], NULL, 10) : (1u << 20);
    const char *ckpt = argc > 3 ? argv[3] : "-";
    uint64_t max_blocks = argc > 4 ? strtoull(argv[4], NULL, 10) : 0;
    if (N < 10 || BLOCK < 16) die("bad args");
    nbytes = (N + 8) / 8;
    for (int f = 0; f < 4; f++) {
        bits[f] = calloc(nbytes, 1);
        if (!bits[f]) die("alloc bitmap");
    }
    next_n = 1; next_k = 3;
    memset(sums, 0, sizeof sums);
    if (strcmp(ckpt, "-") != 0) load_checkpoint(ckpt);

    // primes up to sqrt(N)
    uint32_t LIM = 1;
    while ((uint64_t)(LIM + 1) * (LIM + 1) <= N) LIM++;
    uint8_t *comp = calloc(LIM + 1, 1);
    uint32_t *primes = malloc((LIM + 1) * sizeof(uint32_t));
    int np = 0;
    for (uint32_t i = 2; i <= LIM; i++) if (!comp[i]) {
        primes[np++] = i;
        if ((uint64_t)i * i <= LIM)
            for (uint32_t j = i * i; j <= LIM; j += i) comp[j] = 1;
    }

    uint32_t *rem = malloc(BLOCK * sizeof(uint32_t));
    uint32_t *phi = malloc(BLOCK * sizeof(uint32_t));
    uint64_t *sigma = malloc(BLOCK * sizeof(uint64_t));
    uint16_t *tau = malloc(BLOCK * sizeof(uint16_t));
    uint8_t *omega = malloc(BLOCK);
    if (!rem || !phi || !sigma || !tau || !omega) die("alloc block");

    uint64_t blocks_done = 0;
    uint64_t since_ckpt = 0;
    while (next_n < N) {
        uint64_t lo = next_n;
        uint64_t hi = lo + BLOCK - 1;
        if (hi >= N) hi = N - 1;
        uint32_t m = (uint32_t)(hi - lo + 1);
        for (uint32_t i = 0; i < m; i++) {
            uint32_t n = (uint32_t)(lo + i);
            rem[i] = n; phi[i] = n; sigma[i] = 1; tau[i] = 1; omega[i] = 0;
        }
        for (int pi = 0; pi < np; pi++) {
            uint32_t p = primes[pi];
            uint64_t start = (lo + p - 1) / p * (uint64_t)p;
            if (start < (uint64_t)p) start = p;  // n>=p for p|n, n>1 handled: n=p ok; n=0 none
            for (uint64_t x = start; x <= hi; x += p) {
                uint32_t i = (uint32_t)(x - lo);
                phi[i] -= phi[i] / p;
                omega[i]++;
                uint32_t r = rem[i];
                uint64_t pw = 1, fac = 1;
                int e = 0;
                while (r % p == 0) { r /= p; pw *= p; fac += pw; e++; }
                rem[i] = r;
                sigma[i] *= fac;
                tau[i] = (uint16_t)(tau[i] * (e + 1));
            }
        }
        for (uint32_t i = 0; i < m; i++) {
            uint64_t n = lo + i;
            uint32_t r = rem[i];
            if (r > 1) {  // remaining prime factor (r prime, or r = q^2 with q>LIM impossible since q^2<=N)
                phi[i] -= phi[i] / r;
                omega[i]++;
                sigma[i] *= (uint64_t)(r + 1);
                tau[i] = (uint16_t)(tau[i] * 2);
            }
            if (n == 1) { phi[i] = 1; sigma[i] = 1; tau[i] = 1; omega[i] = 0; }
            sums[0] += phi[i]; sums[1] += sigma[i];
            sums[2] += tau[i]; sums[3] += omega[i];
            setbit(0, n + phi[i]);
            setbit(1, n + sigma[i]);
            setbit(2, n + tau[i]);
            setbit(3, n + omega[i]);
        }
        next_n = hi + 1;
        blocks_done++; since_ckpt += m;
        // report checkpoints X=10^k now final (next_n > X)
        for (;;) {
            uint64_t X = 1;
            for (int k = 0; k < next_k; k++) X *= 10;
            if (X <= N && next_n >= X) { report(X); next_k++; }
            else break;
        }
        if (strcmp(ckpt, "-") != 0 && since_ckpt >= 50000000ULL && next_n < N) {
            save_checkpoint(ckpt); since_ckpt = 0;
            printf("checkpoint at n=%llu\n", (unsigned long long)next_n);
            fflush(stdout);
        }
        if (max_blocks && blocks_done >= max_blocks) {
            if (strcmp(ckpt, "-") != 0) save_checkpoint(ckpt);
            printf("stopped after %llu blocks at n=%llu (checkpoint saved)\n",
                   (unsigned long long)blocks_done, (unsigned long long)next_n);
            return 0;
        }
    }
    // final bound may not be a power of ten
    {
        uint64_t X = 1; int ispow = 0;
        for (int k = 0; k <= 18; k++) { if (X == N) ispow = 1; if (X > N / 10) break; X *= 10; }
        if (!ispow) report(N);
    }
    for (int f = 0; f < 4; f++)
        printf("%s bitmap_fnv1a=%016llx sum_f=%llu\n", names[f],
               (unsigned long long)hash_prefix(f, N),
               (unsigned long long)sums[f]);
    printf("DONE N=%llu\n", (unsigned long long)N);
    return 0;
}
