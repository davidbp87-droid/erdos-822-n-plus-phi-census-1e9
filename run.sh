#!/bin/sh
# Full reproduction: main census to 10^9 (checkpointed), adversarial rerun
# with a different block size, independent trial-division census to 10^7,
# summatory checks, checkpoint/resume test, and Python verification.
# Expected wall time: roughly 10 minutes on one shared core (nice -n 10).
set -eu
cd "$(dirname "$0")"
gcc -O3 -Wall -Wextra -o census822 census822.c
gcc -O3 -Wall -Wextra -o verify2 verify2.c

# checkpoint/resume test at 10^7: stop after 3 blocks, resume, compare
rm -f ckpt-test.bin
nice -n 10 ./census822 10000000 100000 ckpt-test.bin 3 > ckpt-test-1.log
nice -n 10 ./census822 10000000 100000 ckpt-test.bin > ckpt-test-2.log
nice -n 10 ./census822 10000000 999983 - > direct-1e7.log
grep -E 'bitmap_fnv1a|DONE' ckpt-test-2.log > ckpt-test.hash
grep -E 'bitmap_fnv1a|DONE' direct-1e7.log > direct-1e7.hash
diff ckpt-test.hash direct-1e7.hash
echo "checkpoint/resume test: PASS"
rm -f ckpt-test.bin

# independent trial-division census to 10^7; hashes must match direct run
nice -n 10 ./verify2 trial 10000000 > trial-1e7.log
for f in phi sigma tau omega; do
  h1=$(grep "^$f bitmap" direct-1e7.log | sed 's/.*bitmap_fnv1a=\([0-9a-f]*\).*/\1/')
  h2=$(grep "^$f X=" trial-1e7.log | sed 's/.*bitmap_fnv1a=\([0-9a-f]*\).*/\1/')
  [ "$h1" = "$h2" ] || { echo "hash mismatch $f: $h1 vs $h2"; exit 1; }
done
echo "trial-division census to 10^7: PASS"

# main census to 10^9 with checkpointing
rm -f checkpoint822.bin
nice -n 10 ./census822 1000000000 1048576 checkpoint822.bin > census-1e9.log
cat census-1e9.log
rm -f checkpoint822.bin

# adversarial rerun, different block size, no checkpoint: identical output
nice -n 10 ./census822 1000000000 999983 - > census-1e9-rerun.log
grep -v '^checkpoint' census-1e9.log > census-1e9.clean
diff census-1e9.clean census-1e9-rerun.log
echo "different-block rerun to 10^9: PASS (identical)"

# summatory checks: sum_{n<=10^9-1} f(n) by unrelated formulas
nice -n 10 ./verify2 sums 999999999 > sums.log
cat sums.log
for f in phi sigma tau omega; do
  s1=$(grep "^$f bitmap" census-1e9.log | sed 's/.*sum_f=\([0-9]*\)/\1/')
  s2=$(grep "^sum_$f(" sums.log | sed 's/.*=//')
  [ "$s1" = "$s2" ] || { echo "sum mismatch $f: $s1 vs $s2"; exit 1; }
done
echo "summatory checks: PASS"

# results.txt must equal the checkpoint rows of the main run
grep -E '^(phi|sigma|tau|omega) X=' census-1e9.log > results.from-run
diff results.txt results.from-run
python3 verify.py results.txt
echo "ALL DONE"
