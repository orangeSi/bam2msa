set -eu
cd "$(dirname "$0")"

BIN=${BAM2MSA:-../bin/bam2msa}
OLD=${OLD_BAM2MSA:-}
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

python3 - "$TMP" <<'PY'
import random, sys
out = sys.argv[1]
random.seed(1)
for n in (25000, 50000, 100000, 200000):
    seq = ''.join(random.choice('ACGT') for _ in range(n))
    with open(f'{out}/ref{n}.fa', 'w') as f:
        f.write(f'>chr1\n{seq}\n')
    with open(f'{out}/r{n}.sam', 'w') as f:
        f.write(f'r1\t0\tchr1\t1\t60\t{n}M\t*\t0\t0\t{seq}\t*\n')
PY

printf '%-10s %10s %10s\n' 'read_bp' 'new_s' 'old_s'
for n in 25000 50000 100000 200000; do
  new_t=$( { /usr/bin/time -f '%e' "$BIN" "$TMP/ref$n.fa" STDIN "chr1:1-$n" < "$TMP/r$n.sam" > /dev/null; } 2>&1 )
  if [ -n "$OLD" ] && [ -x "$OLD" ]; then
    old_t=$( { /usr/bin/time -f '%e' "$OLD" "$TMP/ref$n.fa" STDIN "chr1:1-$n" < "$TMP/r$n.sam" > /dev/null; } 2>&1 )
  else
    old_t='-'
  fi
  printf '%-10s %10s %10s\n' "$n" "$new_t" "$old_t"
done
