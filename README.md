# Erdős Problem #822 — exact density census for n+phi(n) and variants to 10^9

**Author:** David Balsa <davidbp87@gmail.com>
**Date:** 2026-12-29
**Consent to publish:** yes
**AI disclosure:** prepared with Muse (Meta) Spark 1.3. David Balsa
authorised publication and did not personally check the mathematics.
No peer review.
**Outcome class:** PARTIAL (finite advance). This does not solve Erdős
Problem #822, proves no density theorem, and is not eligible for any
prize (the problem carries no prize; it is already proved in substance,
see below).

## Problem

Erdős Problem #822 asks whether the set {n + phi(n) : n >= 1} has
positive lower density. Gabdullin–Iudelevich–Luca (2024) proved that it
does, and also treated n + tau(n) and n + omega(n); n + sigma(n) is the
analogous variant noted on the problem page. The community database
(teorth/erdosproblems, via the Erdős Problem a Day board of 2026-12-28)
records #822 as PROVED (Lean). This package is finite data only: exact
counts of distinct represented values up to 10^9, extending the author's
own census to 10^8 (repository `erdos-822-n-plus-phi-census-1e8`,
EPAD submission x6nhd3, VERIFIED 2026-12-26) by a factor of 10.

## Result

For f in {phi, sigma, tau, omega} and X = 10^k, `results.txt` gives the
exact number of integers v <= X of the form v = n + f(n), the density
count/X, and the longest run of consecutive integers in [1, X] that are
not represented (start and end inclusive). Headline values at X = 10^9:

- phi:   448,994,114 values, density 0.44899411,
         longest missing run 34, from 868,121,769 to 868,121,802
- sigma: 310,453,471 values, density 0.31045347,
         longest missing run 54, from 302,793,787 to 302,793,840
- tau:   666,247,466 values, density 0.66624747,
         longest missing run 12, from 92,243,457 to 92,243,468
         (unchanged from X = 10^8)
- omega: 689,360,729 values, density 0.68936073,
         longest missing run 5, from 20,698,315 to 20,698,319
         (unchanged from X = 10^8)

Checkpoint rows for X = 10^3 .. 10^9 are in `results.txt`. The rows up to
10^8 reproduce the earlier census exactly (counts 44,969,470 /
31,013,417 / 66,738,236 / 69,238,638 at 10^8); note that the earlier
package's "maxgap ending" figure was the first represented integer after
the run, i.e. one more than the inclusive end reported here.

Bitmap fingerprints (FNV-1a 64 over the represented-value bitmaps,
bit v for v <= 10^9) and summatory checksums sum_{n<10^9} f(n):

- phi:   fnv1a=61dca8b12874df10 sum=303963550773008414
- sigma: fnv1a=b19669869d03dd8a sum=822467031614802290
- tau:   fnv1a=22e6bb70da9ed5a5 sum=20877697534
- omega: fnv1a=2b93883abe0fe5f5 sum=3271067966

## Method and exactness

`census822.c` sweeps n = 1 .. 10^9 - 1 in segments, factorising each
segment by the primes up to sqrt(10^9) (a leftover remainder > 1 is
prime), computing phi, sigma, tau, omega exactly in integer arithmetic
and marking n + f(n) in four bitmaps. Every value v <= X comes from
n < v <= X (for omega, n = 1 gives v = 1), so each checkpoint row is
final once the sweep passes X. Checkpoint/resume is atomic
(write-temp-then-rename) every 5*10^7 values of n. Runs use `nice -n 10`.

## Verification (adversarial)

`./run.sh` reproduces everything (about 10 minutes on one shared core;
needs about 500 MB of free disk for the checkpoint file and about
600 MB of RAM for the bitmaps):

1. Checkpoint/resume test at 10^7 (stop after 3 blocks, resume) gives
   bitmap hashes identical to a direct run.
2. `verify2.c trial 10000000`: an independent per-n trial-division
   census to 10^7 gives identical bitmap hashes, counts, longest
   missing runs and sums.
3. Main census to 10^9, then a rerun with a different block size
   (999983 instead of 1048576): byte-identical output.
4. `verify2.c sums 999999999`: summatory values by unrelated formulas —
   Du Jiao sieve for phi, divisor-summatory grouping for sigma and tau,
   segmented prime sieve sum_p floor(M/p) for omega — match the census
   sums exactly.
5. `verify.py`: independent Python sieves reproduce the 10^6 checkpoint
   rows; OEIS A121048 (n+phi(n), b-file n=1..1000) and A155085
   (n+sigma(n), b-file n=1..20000) initial values match; a tampered
   results file is rejected (negative control).

## Novelty check (2026-12-29, before computing and before publishing)

- EPAD: only the author's own x6nhd3 (to 10^8, VERIFIED 2026-12-26)
  located for #822; board records PROVED (Lean), no prize.
- OEIS A121048 and A155085 entries, b-files and Links inspected
  2026-12-29: no distinct-value census; b-files end at n=1000 / 20000.
- Zenodo API query "Erdos 822": 0 records. DataCite API title query
  "Erdos 822": 0 records. GitHub repository search "erdos-822": only the
  author's own 10^8 repository.
- Web searches for the 10^8 counts and, after computing, for the new
  10^9 counts 448994114 / 310453471: no other census located.
A negative search is not a priority proof. The density question itself
is settled by others; the claim here is only the exact finite table
above, in particular the four counts and longest missing runs at 10^9.

## Files

- `census822.c` — main segmented census (checkpoint/resume)
- `verify2.c` — independent trial-division census + summatory checks
- `verify.py` — Python brute check to 10^6, OEIS values, negative control
- `results.txt` — checkpoint table X = 10^3 .. 10^9
- `census-1e9.log` — main run log (with checkpoint lines)
- `run.sh` — full reproduction
- `SHA256SUMS` — file hashes

Signed: David Balsa <davidbp87@gmail.com>. Consent to publish: yes.
AI disclosure: Muse (Meta) Spark 1.3; David authorised publication and
did not personally check the mathematics; no peer review.
