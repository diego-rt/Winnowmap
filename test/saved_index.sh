#!/bin/bash
# Checks that a saved index (-d) gives the same alignments as the sequences it was built from,
# and that unsuitable index files are refused.
# Usage: test/saved_index.sh [winnowmap]    (needs python3, takes about a minute)
wm=$(realpath "${1:-$(dirname "$0")/../bin/winnowmap}")
dir=$(mktemp -d); trap 'rm -rf "$dir"' EXIT; cd "$dir" || exit 1
fail=0

# a genome with tandem and dispersed repeats, a sequence without repeats, short and empty-ish
# sequences and a long name; reads and pieces of the genome with errors; the most frequent k-mers
python3 -I - <<'PY'
import random
from collections import Counter
random.seed(7)
rnd = lambda n: ''.join(random.choices('ACGT', k=n))
def mut(s, e):
    out = []
    for c in s:
        r = random.random()
        if r < e/3: continue
        if r < 2*e/3: out.append(random.choice('ACGT'))
        out.append(random.choice('ACGT') if 2*e/3 <= r < e else c)
    return ''.join(out)
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
unit, te = rnd(171), rnd(6000)
def chrom(n):
    p = []
    for i in range(n):
        p += [rnd(40000), mut(te, .05), rnd(20000), ''.join(mut(unit, .01) for _ in range(120))]
    return ''.join(p)
g = {'chr1': chrom(12), 'chr2': rnd(300000) + 'N'*1000 + chrom(6), 'short': rnd(100), 'tiny': 'ACGT', 'n'*300: rnd(50000), 'chr3': chrom(8)}
with open('ref.fa', 'w') as f:
    for k, s in g.items(): f.write('>%s some comment\n%s\n' % (k, s))
big = [k for k in g if len(g[k]) > 40000]
with open('reads.fq', 'w') as f:
    for i in range(40):
        s = g[random.choice(big)]; n = min(len(s), random.randint(1000, 20000)); st = random.randint(0, len(s) - n)
        r = mut(s[st:st+n], random.choice([.001, .01, .08]))
        if i % 2: r = rc(r)
        f.write('@r%d\n%s\n+\n%s\n' % (i, r, 'I'*len(r)))
with open('asm.fa', 'w') as f:
    f.write('>q1\n%s\n>q2\n%s\n' % (mut(g['chr1'][100000:400000], .002), rc(g['chr3'][50000:200000])))
for k in (15, 19):
    c = Counter()
    for s in g.values():
        for i in range(len(s) - k + 1):
            m = s[i:i+k]
            if 'N' not in m: c[min(m, rc(m))] += 1
    with open('rep%d.txt' % k, 'w') as f:
        for m, n in c.most_common(2000): f.write('%s\t%d\n' % (m, n))
    with open('other%d.txt' % k, 'w') as f:
        for m, n in c.most_common(1999): f.write('%s\t%d\n' % (m, n))
PY

# same <label> <query> <index options> -- <mapping options>
same() {
	local label=$1 query=$2; shift 2
	local io=(); while [ "$1" != -- ]; do io+=("$1"); shift; done; shift
	"$wm" "${io[@]}" -d x.wmi ref.fa 2> dump.log || { echo "FAIL $label: -d"; fail=1; return; }
	"$wm" "${io[@]}" "$@" ref.fa "$query" 2> /dev/null | grep -v '^@PG' > direct.out
	"$wm" "${io[@]}" "$@" x.wmi "$query" 2> load.log | grep -v '^@PG' > saved.out
	"$wm" "${io[@]}" "$@" -d y.wmi ref.fa "$query" 2> /dev/null | grep -v '^@PG' > both.out
	if [ -s direct.out ] && cmp -s direct.out saved.out && cmp -s direct.out both.out && cmp -s x.wmi y.wmi; then
		echo "ok   $label ($(grep -vc '^@' direct.out) lines, $(grep -c 'wrote part' dump.log) part(s))"
	else echo "FAIL $label"; fail=1; fi
}
same "asm5 SAM"              asm.fa   -x asm5 -I 100G -t 3 -- -a -L
same "asm5 PAF, k-mer list"  asm.fa   -x asm5 -W rep19.txt -t 3 -- -c --cs
same "map-ont, k-mer list"   reads.fq -x map-ont -W rep15.txt -t 4 -- -a -Y
same "map-pb, k-mer list"    reads.fq -x map-pb -W rep15.txt -t 4 -- -a
same "map-pb, no CIGAR"      reads.fq -x map-pb -W rep15.txt -t 1 -- -f 0.001
same "map-pb-clr"            reads.fq -x map-pb-clr -t 2 -- -c
same "homopolymers, -w 10"   reads.fq -x map-pb -H -w 10 -t 2 -- -c
same "splice"                reads.fq -x splice -t 2 -- -a
same "multi-part"            reads.fq -x map-pb -W rep15.txt -I 1M -K 100k -t 3 -- -a
same "multi-part, merged"    reads.fq -x map-pb -W rep15.txt -I 1M -t 3 -- -a --split-prefix tmp

# refused <label> <text of the error> <arguments>
refused() {
	local label=$1 text=$2; shift 2
	"$wm" "$@" > out.txt 2> err.txt; local e=$?
	if [ $e -eq 1 ] && [ ! -s out.txt ] && grep -q "ERROR.*$text" err.txt; then echo "ok   refused: $label"
	else echo "FAIL refused: $label (exit code $e): $(tail -n 1 err.txt)"; fail=1; fi
}
"$wm" -x map-pb -W rep15.txt -d x.wmi ref.fa 2> /dev/null
"$wm" -x map-pb -I 1M -d parts.wmi ref.fa 2> /dev/null
size=$(stat -c %s x.wmi)
refused "other preset"             "same preset"         -x asm5 -c x.wmi asm.fa
refused "other -w"                 "same preset"         -x map-pb -w 20 x.wmi reads.fq
refused "other -H"                 "same preset"         -x map-pb -H x.wmi reads.fq
refused "other k-mer list"         "another list"        -x map-pb -W other15.txt x.wmi reads.fq
refused "missing k-mer list, load" "list of k-mers"      -x map-pb -W missing.txt x.wmi reads.fq
refused "missing k-mer list, save" "list of k-mers"      -x map-pb -W missing.txt -d z.wmi ref.fa
refused "other -I, several parts"  "leave out -I"        -x map-pb -I 100G parts.wmi reads.fq
refused "-d on an index"           "needs the sequences" -x map-pb -d z.wmi x.wmi
refused "-d on its input"          "overwrite the input" -x map-pb -d ref.fa ref.fa
refused "folder of -d is missing"  "for writing"         -x map-pb -d no/such/z.wmi ref.fa
[ "$(uname)" = Linux ] && refused "full disk" "failed to write" -x map-pb -d /dev/full ref.fa
head -c $((size - 1)) x.wmi > cut.wmi
refused "file one byte short"      "copied completely"   -x map-pb cut.wmi reads.fq
{ head -c 12 x.wmi; printf '\0\0\0\0'; tail -c +17 x.wmi; } > open.wmi
refused "interrupted run"          "incomplete"          -x map-pb open.wmi reads.fq
printf 'MMI\2%0100d' 0 > mm2.mmi
refused "index of minimap2"        "minimap2"            -x map-pb mm2.mmi reads.fq
"$wm" -x map-pb --idx-no-seq -d noseq.wmi ref.fa 2> /dev/null
refused "CIGAR without sequences"  "contain sequences"   -x map-pb -c noseq.wmi reads.fq
exit $fail
