# How the counterexample was produced: the exact scripts

The original computation used Python 3.12 and GCC 15 with `-O3 -march=native -pthread`. The build and verification stages also depended on an external `checker` module for finite-field arithmetic. The two records below are compressed with zlib and encoded as base64.

## build.py - the code, replicating the checker arithmetic

```python
#!/usr/bin/env python3
"""Build the ternary cyclic code at n=109 with DFT support C_1 ∪ C_{-1} (the QR pair),
replicating the checker's exact GF(3^f) construction, and emit a systematic generator.

Outputs code_<n>_<tag>.json with:
  n, f, r, cosets, support cosets, zero coset reps, info columns, parity columns,
  P[m][p]  (= -R[p][m] mod 3): parity coordinate p of the codeword whose message is
  the m-th unit vector, so codeword(x) has parity coords y_p = sum_m x_m * P[m][p].
"""
import json
import sys

# Supply the original checker module on the Python import path.
import checker as CK


def rref(rows, n, mod=3):
    """RREF of rows (list of lists) mod 3. Returns (rref_rows, pivot_cols)."""
    A = [r[:] for r in rows]
    pivots = []
    row = 0
    for col in range(n):
        piv = None
        for i in range(row, len(A)):
            if A[i][col] % mod:
                piv = i
                break
        if piv is None:
            continue
        A[row], A[piv] = A[piv], A[row]
        inv = 1 if A[row][col] % mod == 1 else 2
        A[row] = [(v * inv) % mod for v in A[row]]
        for i in range(len(A)):
            if i != row and A[i][col] % mod:
                factor = A[i][col] % mod
                A[i] = [(a - factor * b) % mod for a, b in zip(A[i], A[row])]
        pivots.append(col)
        row += 1
        if row == len(A):
            break
    return A[:row], pivots


def build(n, support_reps):
    f = CK.order_of_3(n)
    assert f % 2 == 1, f'ord_{n}(3) = {f} is even'
    r = (n - 1) // f
    coset_of = [0] * n
    cosets = []
    for j in range(1, n):
        if coset_of[j]:
            continue
        idx = len(cosets) + 1
        members, x = [], j
        while not coset_of[x]:
            coset_of[x] = idx
            members.append(x)
            x = x * 3 % n
        cosets.append(members)
    assert len(cosets) == r

    chosen = set()
    for x in support_reps:
        assert x % n != 0, '0 in support'
        chosen.add(coset_of[x % n])
    assert len(chosen) == len(support_reps)
    t = len(chosen)
    # negation pairing of the support (must be nonempty for a live refutation)
    neg_free = all(coset_of[(-c) % n if (-c) % n else n] not in chosen for c in chosen)

    mod = CK.find_modulus(f)
    q1 = 3 ** f - 1
    zeta = None
    for code in range(3, 3 ** f):
        g = [(code // 3 ** i) % 3 for i in range(f)]
        while g and g[-1] == 0:
            g.pop()
        z = CK.ppow(g, q1 // n, mod)
        if z != [1]:
            zeta = z
            break
    assert CK.ppow(zeta, n, mod) == [1]
    powers = [[1]]
    for _ in range(n - 1):
        powers.append(CK.pmul(powers[-1], zeta, mod))

    zero_reps = [m[0] for idx, m in enumerate(cosets, 1) if idx not in chosen]
    # H rows: 2f from zero cosets (f rows per coset rep), 1 from j = 0
    rows = []
    for j in zero_reps:
        ev = [powers[(i * j) % n] for i in range(n)]
        for u in range(f):
            rows.append([ev[i][u] if u < len(ev[i]) else 0 for i in range(n)])
    rows.append([1] * n)
    assert len(rows) == n - t * f

    R, piv = rref(rows, n)
    assert len(piv) == len(rows), f'rank {len(piv)} < {len(rows)}'
    parity = piv
    info = [c for c in range(n) if c not in set(piv)]
    assert len(info) == t * f
    # RREF gives  c_parity + R * c_info = 0  =>  parity_p = -sum_m R[p][info[m]] c_info_m
    P = [[(-R[p][info[m]]) % 3 for p in range(len(parity))] for m in range(len(info))]
    return dict(n=n, f=f, r=r, t=t, cosets=cosets, coset_of=coset_of,
                support_cosets=sorted(chosen), negation_free=neg_free,
                zero_coset_reps=zero_reps, parity_cols=parity, info_cols=info, P=P,
                modulus=mod, zeta=zeta)


def codeword_of(code, x):
    n, info, par, P = code['n'], code['info_cols'], code['parity_cols'], code['P']
    assert len(x) == len(info)
    c = [0] * n
    for m, col in enumerate(info):
        c[col] = x[m]
    for p, col in enumerate(par):
        s = 0
        for m in range(len(info)):
            s += x[m] * P[m][p]
        c[col] = s % 3
    return c


def spectrum(code, c):
    """c(zeta^j) for all j, as F_3 coefficient vectors (empty when zero)."""
    CK_mod, zeta = code['modulus'], code['zeta']
    n, f = code['n'], code['f']
    powers = [[1]]
    for _ in range(n - 1):
        powers.append(CK.pmul(powers[-1], zeta, CK_mod))
    out = []
    for j in range(n):
        acc = [0] * f
        for i, v in enumerate(c):
            if v:
                for u, w in enumerate(powers[(i * j) % n]):
                    if w:
                        acc[u] = (acc[u] + v * w) % 3
        while acc and acc[-1] == 0:
            acc.pop()
        out.append(acc)
    return out


def verify_generator(code):
    """Every unit message gives a codeword whose spectrum vanishes on the zero set."""
    n, info = code['n'], code['info_cols']
    zero_js = set()
    for rep in code['zero_coset_reps']:
        for m in code['cosets'][code['coset_of'][rep] - 1]:
            zero_js.add(m)
    zero_js.add(0)
    for m in range(len(info)):
        x = [1 if k == m else 0 for k in range(len(info))]
        c = codeword_of(code, x)
        spec = spectrum(code, c)
        for j in zero_js:
            assert spec[j] == [], f'row {m} fails at zeta^{j}'
    return True


if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 109
    tag = sys.argv[2] if len(sys.argv) > 2 else 'pair1'
    if n == 109 and tag == 'pair1':
        reps = [1, n - 1]
    else:
        raise SystemExit('unknown target')
    code = build(n, reps)
    print(f"n={n} f={code['f']} r={code['r']} t={code['t']} "
          f"support cosets {code['support_cosets']} negation_free={code['negation_free']} "
          f"zero reps {code['zero_coset_reps']}")
    ok = verify_generator(code)
    print('generator rows verified on zero set:', ok)
    out = {k: code[k] for k in ('n', 'f', 'r', 't', 'cosets', 'support_cosets',
                                'negation_free', 'zero_coset_reps',
                                'parity_cols', 'info_cols', 'P', 'modulus', 'zeta')}
    path = f'./code_{n}_{tag}.json'
    with open(path, 'w') as fh:
        json.dump(out, fh)
    print('wrote', path)
```

## dump.py - systematic form to search input

```python
#!/usr/bin/env python3
"""Dump a search input file for search.c from a code JSON."""
import json
import sys


def dump(code_path, out_path):
    code = json.load(open(code_path))
    k, parn = len(code['info_cols']), len(code['parity_cols'])
    free = k - 1                       # coord 0 is normalized to 1
    inner = min(5, free)
    prefix = min(3, free - inner)
    outer = free - inner - prefix
    assert outer >= 0 and 1 + prefix + outer + inner == k
    with open(out_path, 'w') as fh:
        fh.write(f"{code['n']} {k} {parn} {prefix} {outer} {inner}\n")
        P = code['P']
        for m in range(k):
            fh.write(' '.join(str(P[m][p]) for p in range(parn)) + '\n')
        fh.write(' '.join(map(str, code['info_cols'])) + '\n')
        fh.write(' '.join(map(str, code['parity_cols'])) + '\n')
    print(f'dumped {out_path}: n={code["n"]} k={k} parn={parn} prefix={prefix} outer={outer} inner={inner}')


if __name__ == '__main__':
    dump(sys.argv[1], sys.argv[2])
```

## search.c - the SIMD Gray-code walk

```c
/* Gray-code full-weight search for a ternary cyclic code given a systematic form.
 *
 * Input file (see dump below): message x in {1,2}^k (x[0] = 1 normalized), codeword = (x | y),
 * y_p = sum_m x_m P[m][p] mod 3. Full weight <=> all y_p != 0. Walks ALL patterns:
 * prefix bits across threads, a reflected Gray walk over 'outer' coords, and 2^'inner'
 * lane patterns checked SIMD-wise (32 byte lanes) per outer state.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <unistd.h>
#include <pthread.h>
#include <time.h>

typedef unsigned char v32 __attribute__((vector_size(32)));

#define MAXK 64
#define MAXP 64

static int n, k, parn, prefix, outer, inner, lanes;
static unsigned char Pp[MAXK][MAXP], Pm[MAXK][MAXP];
static int info_cols[MAXK], parity_cols[MAXP];
static v32 Uv[MAXP];                     /* Uv[p] lane l = inner contribution mod 3 */
static const v32 v_zero = {0};
static v32 v_three;

static inline v32 bcast(unsigned char v) { v32 r; for (int i = 0; i < 32; i++) r[i] = v; return r; }
#define UV(p, l) (((unsigned char *)&Uv[p])[l])

static volatile uint32_t found = 0;
static char result_path[512];
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static double t0;
static uint64_t deadline_sec = 100000000;
static char stop_path[512];

static double now_sec(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

typedef struct { int t; } targ_t;

static void report_candidate(int t, uint64_t s, int lane,
                             const unsigned char *y0, const unsigned char *xmsg) {
    unsigned char par[MAXP];
    int ok = 1;
    for (int p = 0; p < parn; p++) {
        par[p] = (y0[p] + UV(p, lane)) % 3;
        if (!par[p]) ok = 0;
    }
    if (!ok) return;
    unsigned char x[MAXK];
    memcpy(x, xmsg, k);
    for (int j = 0; j < inner; j++) x[k - inner + j] = 1 + ((lane >> j) & 1);
    int c[128];
    for (int m = 0; m < k; m++) c[info_cols[m]] = x[m];
    for (int p = 0; p < parn; p++) c[parity_cols[p]] = par[p];
    int sum = 0, full = 1;
    for (int i = 0; i < n; i++) { sum += c[i]; if (!c[i]) full = 0; }
    pthread_mutex_lock(&mu);
    if (found) { pthread_mutex_unlock(&mu); return; }
    FILE *f = fopen(result_path, "w");
    fprintf(f, "{\"n\": %d, \"thread\": %d, \"outer_step\": %llu, \"lane\": %d, "
               "\"full\": %d, \"sum_mod3\": %d, \"x\": [", n, t,
            (unsigned long long)s, lane, full, sum % 3);
    for (int m = 0; m < k; m++) fprintf(f, "%d%s", x[m], m + 1 < k ? "," : "");
    fprintf(f, "], \"codeword\": [");
    for (int i = 0; i < n; i++) fprintf(f, "%d%s", c[i], i + 1 < n ? "," : "");
    fprintf(f, "]}\n");
    fclose(f);
    found = 1;
    pthread_mutex_unlock(&mu);
    fprintf(stderr, "FOUND thread %d outer_step %llu lane %d full=%d sum=%d\n",
            t, (unsigned long long)s, lane, full, sum % 3);
}

static void *worker(void *arg) {
    int t = ((targ_t *)arg)->t;
    unsigned char y0[MAXP], xmsg[MAXK];
    for (int p = 0; p < parn; p++) y0[p] = Pp[0][p];       /* x[0] = 1 */
    memset(xmsg, 1, k);
    for (int i = 0; i < prefix; i++) {
        int m = 1 + i, v = 1 + ((t >> i) & 1);
        xmsg[m] = v;
        for (int p = 0; p < parn; p++) y0[p] = (y0[p] + (v == 1 ? Pp[m][p] : Pm[m][p])) % 3;
    }
    /* the outer walk coords start at 1, contributing their Pp row */
    for (int i = 0; i < outer; i++) {
        int m = 1 + prefix + i;
        for (int p = 0; p < parn; p++) y0[p] = (y0[p] + Pp[m][p]) % 3;
    }
    uint64_t patterns = 0, next_report = 2000000000ULL;
    for (uint64_t s = 0;; s++) {
        if (found) break;
        if (s > 0) {
            int cbit = __builtin_ctzll(s);
            if ((uint64_t)cbit >= (uint64_t)outer) break;
            int m = 1 + prefix + cbit;
            unsigned char up = (xmsg[m] == 1);
            xmsg[m] = up ? 2 : 1;
            for (int p = 0; p < parn; p++) y0[p] = (y0[p] + (up ? Pp[m][p] : Pm[m][p])) % 3;
        }
        v32 acc = v_zero;
        for (int p = 0; p < parn; p++) {
            v32 b = Uv[p] + bcast(y0[p]);
            v32 z = (b == v_zero) | (b == v_three);
            acc |= z;
        }
        const unsigned char *a = (const unsigned char *)&acc;
        for (int l = 0; l < lanes; l++)
            if (!a[l]) report_candidate(t, s, l, y0, xmsg);
        patterns += lanes;
        if (patterns >= next_report) {
            next_report = patterns + 2000000000ULL;
            fprintf(stderr, "t=%d s=%llu patterns=%.3e elapsed=%.1f rate=%.3e/s\n",
                    t, (unsigned long long)s, (double)patterns, now_sec() - t0,
                    patterns / (now_sec() - t0));
            if (access(stop_path, F_OK) == 0) break;
            if (now_sec() - t0 > (double)deadline_sec) break;
        }
    }
    fprintf(stderr, "t=%d done: patterns=%.3e elapsed=%.1f\n", t, (double)patterns,
            now_sec() - t0);
    return NULL;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: %s <input> <result.json> [deadline_sec]\n", argv[0]); return 1; }
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror("input"); return 1; }
    if (fscanf(f, "%d %d %d %d %d %d", &n, &k, &parn, &prefix, &outer, &inner) != 6) {
        fprintf(stderr, "bad header\n"); return 1;
    }
    for (int m = 0; m < k; m++)
        for (int p = 0; p < parn; p++) { int v; if (fscanf(f, "%d", &v) != 1) return 1; Pp[m][p] = v; }
    for (int m = 0; m < k; m++) { int v; if (fscanf(f, "%d", &v) != 1) return 1; info_cols[m] = v; }
    for (int p = 0; p < parn; p++) { int v; if (fscanf(f, "%d", &v) != 1) return 1; parity_cols[p] = v; }
    fclose(f);
    for (int m = 0; m < k; m++)
        for (int p = 0; p < parn; p++) Pm[m][p] = (3 - Pp[m][p]) % 3;
    lanes = 1 << inner;
    for (int p = 0; p < parn; p++)
        for (int l = 0; l < 32; l++) {
            int acc = 0;
            for (int j = 0; j < inner; j++) {
                int v = 1 + ((l >> j) & 1), m = k - inner + j;
                acc += (v == 1 ? Pp[m][p] : Pm[m][p]);
            }
            UV(p, l) = acc % 3;
        }
    for (int i = 0; i < 32; i++) ((unsigned char *)&v_three)[i] = 3;
    snprintf(result_path, sizeof result_path, "%s", argv[2]);
    snprintf(stop_path, sizeof stop_path, "%s.stop", argv[1]);
    if (argc > 3) deadline_sec = strtoull(argv[3], NULL, 10);
    int nt = 1 << prefix;
    if (nt > 64) nt = 64;
    fprintf(stderr, "n=%d k=%d parn=%d prefix=%d outer=%d inner=%d lanes=%d threads=%d\n",
            n, k, parn, prefix, outer, inner, lanes, nt);
    t0 = now_sec();
    pthread_t th[64];
    targ_t ta[64];
    for (int i = 0; i < nt; i++) { ta[i].t = i; pthread_create(&th[i], NULL, worker, &ta[i]); }
    for (int i = 0; i < nt; i++) pthread_join(th[i], NULL);
    printf(found ? "FOUND %s\n" : "NOT FOUND (space exhausted or stopped) %s\n", result_path);
    return found ? 0 : 3;
}
```

## verify.py - independent verification and claim emission

```python
#!/usr/bin/env python3
"""Independent verification of a found full-weight codeword at n=109, support reps [1, 108].

Rebuilds the code from the checker's own construction, recomputes the codeword from the
message, checks the full spectrum at every j in Z/n, and emits claim.json + report.json.
"""
import json
import sys

# Keep build.py in the same directory.
from build import build, codeword_of, spectrum

found = json.load(open('./found109_pair1.json'))
x, c_found = found['x'], found['codeword']
code = build(109, [1, 108])

report = {}
report['structure'] = dict(n=109, f=code['f'], r=code['r'], t=code['t'],
                           support_cosets=code['support_cosets'],
                           negation_free=code['negation_free'],
                           zero_coset_reps=code['zero_coset_reps'])

# 1. message -> codeword, independent of the C program
c = codeword_of(code, x)
assert c == c_found, 'C codeword differs from Python recomputation'
report['message_recomputation_matches'] = True

# 2. full weight
assert len(c) == 109 and all(v in (1, 2) for v in c)
report['full_weight'] = True
report['weight'] = 109
report['sum_mod3'] = sum(c) % 3

# 3. full spectrum
spec = spectrum(code, c)
zero_js = {0}
for rep in code['zero_coset_reps']:
    for m in code['cosets'][code['coset_of'][rep] - 1]:
        zero_js.add(m)
supp_js = set()
for rep in (1, 108):
    for m in code['cosets'][code['coset_of'][rep] - 1]:
        supp_js.add(m)
bad = [j for j in zero_js if spec[j] != []]
nonzero_on_support = sorted(j for j in supp_js if spec[j] != [])
report['vanishes_on_zero_set'] = not bad
report['all_zero_js_checked'] = len(zero_js)
report['spectrum_nonzero_on'] = nonzero_on_support  # expect ALL support positions
assert not bad
assert set(nonzero_on_support) == supp_js, 'support should be exactly the two cosets'
report['support_exact'] = True

# 4. claimed support reps and counts
report['t'] = 2
report['r_half'] = code['r'] / 2
assert 2 * 2 <= code['r'] and code['r'] != 2

claim = {"program": "cyclic-full-weight", "field": "F_3-cyclic-codes",
         "instance": "li-yuan-3.2", "value": 1, "claims": "new",
         "artifact": {"n": 109, "support": [1, 108], "codeword": c}}
json.dump(claim, open('./claim.json', 'w'), indent=1)
json.dump(report, open('./verify_report.json', 'w'), indent=1)
print(json.dumps(report, indent=1))
print('claim.json written')
```

## Theorem 4.3 non-coverage - the exact count

The paper's Theorem 4.3 needs, for every nonempty union T of cosets inside the support,
either T ∩ (−T) = ∅ or a nonzero ℓ with a unique unordered representation ℓ = a + b,
a, b ∈ T. This script counts the representations for T = S = C_1 ∪ C_108 at n = 109:

```python
import sys
from collections import Counter
# Keep build.py in the same directory.
from build import build

code = build(109, [1, 108])
cosets, coset_of, n = code['cosets'], code['coset_of'], 109
S = sorted(cosets[0] + cosets[coset_of[108] - 1])
assert len(set(S) & {-x % n for x in S}) == 54   # T = S meets its negation: (1) fails
rep = Counter()
for i, a in enumerate(S):
    for b in S[i:]:                              # unordered pairs, a = b allowed
        if (a + b) % n:
            rep[(a + b) % n] += 1
assert min(rep.values()) == 13 and max(rep.values()) == 14
assert sum(1 for c in rep.values() if c == 13) == 54
assert sum(1 for c in rep.values() if c == 14) == 54
assert not [l for l, c in rep.items() if c == 1]  # no unique representation: (2) fails
print('Theorem 4.3 does not cover S = C_1 ∪ C_108 at n = 109')
```

Its output: `Theorem 4.3 does not cover S = C_1 ∪ C_108 at n = 109`. Every nonzero
ℓ mod 109 is represented 13 or 14 times (54 values of ℓ each), so condition (2) fails
for T = S, and condition (1) fails there as well.

## Search output

```
n=109 k=54 parn=55 prefix=3 outer=45 inner=5 lanes=32 threads=8
FOUND thread 5 outer_step 9058516 lane 21 full=1 sum=0
t=5 done: patterns=2.899e+08 elapsed=0.9
t=3 done: patterns=2.874e+08 elapsed=0.9
t=6 done: patterns=2.881e+08 elapsed=0.9
t=2 done: patterns=1.677e+08 elapsed=0.9
t=0 done: patterns=1.678e+08 elapsed=0.9
t=7 done: patterns=1.693e+08 elapsed=0.9
t=4 done: patterns=1.691e+08 elapsed=0.9
t=1 done: patterns=2.850e+08 elapsed=0.9
FOUND found109_pair1.json
```

## The found-word record (compressed; base64 of one zlib stream)

sha256 of the record's bytes: 0c4b813989216e3dd92205ba615c90df85562a2eeaea056f4a0fa88280db1a61

    eNqrVspTslIwNLDUUVAqyShKTUwBck2BnPzSktSi+OKS1AKggKWBqYWpoRlQOCcxLxUoYGQIZKeV5uSANAOZxaW58bn5KcZArgGQWwGkow11jHRgGAYhfHQSJmcIp4mDcPNjgXYm56eklucXpcCsRlhohKTBCI1lhORIVFVGKA5EsQ7NY/T0aC0XAJ0LWRY=

## The independent verification report (compressed; base64 of one zlib stream)

    eNpNUstuwyAQvPsrkM9VhR/BuL9SRQgRnKS1jQW4rRrl37vMtlUuyzI7O/uAWyXqlOPu8h59/SJulRD1Sk4jx6fiT+S3A9xIbg8vFxBe2rctxGxcSD4ngl8JFU2JiY7MEazVn22+htVM0Zcqk52TR+Tbx8DJJvrtXwDiQheBStzpUi8+JXv2xHJh2fbMeovN7uJLGs1QFOtpn2fz6a/nS35A/wEei9pezBJOHSGy3D/sek0kZEgTLVFDD+mWNAG/JUP13Ls/UfRwgNTmHfEWs4YVnLD+ToEtdMVga4UtsElstsGMDdBGFdtKWKS1iLaIthxFaqthodBxAYh3YHZgduD0XBl4D7xnHLkKtRQUFJgKOgrMAfgAfAA+cPdQ0MjV4Gj0qcHUYGr0qZmJWiOiI6Ijoo2UfPAOZM8H70IqPuj1j/xW/MX8l3WPj/L3CetoLnbGP32W1f0Hv1yjIA==
