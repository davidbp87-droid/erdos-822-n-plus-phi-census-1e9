#!/usr/bin/env python3
"""Independent Python checks for the Erdős #822 census package.

- Brute/sieve recomputation of counts and longest missing runs to 10^6
  (simple multiplicative sieves, unrelated to the C segmented code),
  compared against results.txt checkpoint rows.
- OEIS initial values: A121048 a(n)=n+phi(n), A155085 a(n)=n+sigma(n),
  first 20 terms as read from OEIS on 2026-12-29.
- Internal consistency of results.txt (density, run start/end/length).
- Negative control: a tampered copy of the results must be rejected.
"""
import re
import sys

OEIS_PHI = [2,3,5,6,9,8,13,12,15,14,21,16,25,20,23,24,33,24,37,28]      # A121048
OEIS_SIGMA = [2,5,7,11,11,18,15,23,22,28,23,40,27,38,39,47,35,57,39,62]  # A155085
NAMES = ["phi", "sigma", "tau", "omega"]


def sieve_values(N):
    phi = list(range(N + 1))
    sigma = [1] * (N + 1)
    tau = [1] * (N + 1)
    omega = [0] * (N + 1)
    comp = [False] * (N + 1)
    for p in range(2, N + 1):
        if comp[p]:
            continue
        for m in range(p, N + 1, p):
            comp[m] = True
            phi[m] -= phi[m] // p
            omega[m] += 1
    # sigma/tau via divisor enumeration (independent of the phi sieve)
    sigma = [0] * (N + 1)
    tau = [0] * (N + 1)
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            sigma[m] += d
            tau[m] += 1
    phi[1] = 1
    return phi, sigma, tau, omega


def census(N):
    funcs = sieve_values(N)
    out = {}
    for name, f in zip(NAMES, funcs):
        seen = bytearray(N + 1)
        for n in range(1, N):
            v = n + f[n]
            if v <= N:
                seen[v] = 1
        cnt = sum(seen[1:])
        run = best = best_end = 0
        for v in range(1, N + 1):
            if seen[v]:
                run = 0
            else:
                run += 1
                if run > best:
                    best, best_end = run, v
        out[name] = (cnt, best, best_end)
    return out, funcs


def parse_results(text):
    rows = {}
    for line in text.splitlines():
        m = re.match(r"(phi|sigma|tau|omega) X=(\d+) count=(\d+) density=([\d.]+) "
                     r"longest_missing=(\d+) ending=(\d+) starting=(\d+)", line)
        if m:
            name, X, cnt, dens, best, end, start = m.groups()
            rows[(name, int(X))] = (int(cnt), float(dens), int(best), int(end), int(start))
    return rows


def check(text):
    rows = parse_results(text)
    if not rows:
        return "no result rows parsed"
    for (name, X), (cnt, dens, best, end, start) in rows.items():
        if abs(dens - cnt / X) > 5e-9:
            return f"density mismatch {name} X={X}"
        if best and end - best + 1 != start:
            return f"run start/end mismatch {name} X={X}"
        if not (0 < cnt <= X):
            return f"count out of range {name} X={X}"
    # monotonicity in X per function
    for name in NAMES:
        xs = sorted(X for (nm, X) in rows if nm == name)
        counts = [rows[(name, X)][0] for X in xs]
        if counts != sorted(counts):
            return f"counts not monotone for {name}"
    return None


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "results.txt"
    text = open(path).read()
    err = check(text)
    if err:
        print("FAIL:", err)
        return 1
    rows = parse_results(text)

    # OEIS initial values + brute census to 10^6
    got, funcs = census(10**6)
    phi, sigma = funcs[0], funcs[1]
    assert [n + phi[n] for n in range(1, 21)] == OEIS_PHI, "A121048 mismatch"
    assert [n + sigma[n] for n in range(1, 21)] == OEIS_SIGMA, "A155085 mismatch"
    for name in NAMES:
        cnt, best, end = got[name]
        row = rows.get((name, 10**6))
        if row is None:
            print(f"FAIL: missing row {name} X=1000000")
            return 1
        if (row[0], row[2], row[3]) != (cnt, best, end):
            print(f"FAIL: brute mismatch {name}: results={row} brute={(cnt,best,end)}")
            return 1
    print("brute census to 10^6 matches results.txt; OEIS A121048/A155085 initial values match")

    # negative control: tamper one count, checker must reject via density
    tampered = re.sub(r"count=(\d+)", lambda m: f"count={int(m.group(1))+1}", text, count=1)
    if check(tampered) is None:
        print("FAIL: negative control not rejected")
        return 1
    print("negative control (tampered count) correctly rejected")
    print("ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    sys.exit(main())
