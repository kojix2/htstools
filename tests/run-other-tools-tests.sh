#!/bin/sh

set -u

LC_ALL=C
export LC_ALL

DNAFRAGS=${1:-./dnafrags}
PPFLAG_FIXER=${2:-./ppflag-fixer}
SAMTOOLS=${SAMTOOLS:-samtools}

case "$DNAFRAGS" in
	/*) ;;
	*) DNAFRAGS=$(cd "$(dirname "$DNAFRAGS")" && pwd)/$(basename "$DNAFRAGS") ;;
esac
case "$PPFLAG_FIXER" in
	/*) ;;
	*) PPFLAG_FIXER=$(cd "$(dirname "$PPFLAG_FIXER")" && pwd)/$(basename "$PPFLAG_FIXER") ;;
esac

for command in "$SAMTOOLS" awk diff grep mktemp; do
	if ! command -v "$command" >/dev/null 2>&1; then
		echo "Required command not found: $command" >&2
		exit 1
	fi
done
if [ ! -x "$DNAFRAGS" ] || [ ! -x "$PPFLAG_FIXER" ]; then
	echo "dnafrags and ppflag-fixer executables are required" >&2
	exit 1
fi

TEST_TMP=$(mktemp -d "${TMPDIR:-/tmp}/htstools-other-tests.XXXXXX") || exit 1
trap 'rm -rf "$TEST_TMP"' EXIT HUP INT TERM
PASS_COUNT=0
FAIL_COUNT=0

make_bam() {
	"$SAMTOOLS" view -b -o "$2" "$1"
}

expect_failure() {
	if "$@" >"$TEST_TMP/stdout" 2>"$TEST_TMP/stderr"; then
		echo "Command unexpectedly succeeded: $*" >&2
		return 1
	fi
}

run_test() {
	TEST_NAME=$1
	TEST_FUNCTION=$2
	TEST_INDEX=$((PASS_COUNT + FAIL_COUNT + 1))
	(set -e; "$TEST_FUNCTION")
	if [ "$?" -eq 0 ]; then
		PASS_COUNT=$((PASS_COUNT + 1))
		printf 'ok %d - %s\n' "$TEST_INDEX" "$TEST_NAME"
	else
		FAIL_COUNT=$((FAIL_COUNT + 1))
		printf 'not ok %d - %s\n' "$TEST_INDEX" "$TEST_NAME"
	fi
}

test_dnafrags_empty_input() {
	D=$TEST_TMP/dna-empty
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
EOF
	cat >"$D/expected.csv" <<'EOF'
Midpoint,Reads,Median length,Chromosome
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	"$DNAFRAGS" -m0 -o "$D/output.csv" "$D/input.bam" >/dev/null
	diff -u "$D/expected.csv" "$D/output.csv"
}

test_dnafrags_fill_and_sort() {
	D=$TEST_TMP/dna-fill
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
p1	97	chr1	1	60	10M	=	251	260	AAAAAAAAAA	IIIIIIIIII
p1	145	chr1	251	60	10M	=	1	-260	TTTTTTTTTT	IIIIIIIIII
p2	97	chr1	301	60	10M	=	351	60	AAAAAAAAAA	IIIIIIIIII
p2	145	chr1	351	60	10M	=	301	-60	TTTTTTTTTT	IIIIIIIIII
EOF
	cat >"$D/expected.csv" <<'EOF'
Midpoint,Reads,Median length,Chromosome
120,1,260.0,1
150,0,0,1
180,0,0,1
210,0,0,1
240,0,0,1
270,0,0,1
300,0,0,1
330,1,60.0,1
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	"$DNAFRAGS" -m0 -b30 -f -o "$D/output.csv" "$D/input.bam" >/dev/null
	diff -u "$D/expected.csv" "$D/output.csv"

	cat >"$D/nonmonotonic.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
long	97	chr1	1	60	10M	=	591	600	AAAAAAAAAA	IIIIIIIIII
short	97	chr1	101	60	10M	=	151	60	AAAAAAAAAA	IIIIIIIIII
short	145	chr1	151	60	10M	=	101	-60	TTTTTTTTTT	IIIIIIIIII
long	145	chr1	591	60	10M	=	1	-600	TTTTTTTTTT	IIIIIIIIII
EOF
	make_bam "$D/nonmonotonic.sam" "$D/nonmonotonic.bam"
	"$DNAFRAGS" -m0 -b0 -o "$D/sorted.csv" "$D/nonmonotonic.bam" >/dev/null
	awk -F, 'NR == 2 { first=$1 } NR == 3 { if (first >= $1) exit 1 } END { if (NR != 3) exit 1 }' "$D/sorted.csv"

	"$DNAFRAGS" -m0 -b3 -o "$D/odd-bin.csv" "$D/nonmonotonic.bam" >/dev/null
	awk -F, 'NR == 2 && $1 != 129 { exit 1 } END { if (NR != 3) exit 1 }' "$D/odd-bin.csv"
}

test_dnafrags_argument_validation() {
	D=$TEST_TMP/dna-args
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	expect_failure "$DNAFRAGS" -b0 -f "$D/input.bam"
	grep -F -- "--fill-in requires" "$TEST_TMP/stderr" >/dev/null
	expect_failure "$DNAFRAGS" -m invalid "$D/input.bam"
	grep -F -- "--mapq-min must be" "$TEST_TMP/stderr" >/dev/null
	expect_failure "$DNAFRAGS" -l 100 -L 50 "$D/input.bam"
}

test_ppflag_orientation() {
	D=$TEST_TMP/ppflag
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
fr	97	chr1	101	60	10M	=	151	60	AAAAAAAAAA	IIIIIIIIII
fr	145	chr1	151	60	10M	=	101	-60	TTTTTTTTTT	IIIIIIIIII
rr	113	chr1	201	60	10M	=	251	60	AAAAAAAAAA	IIIIIIIIII
rr	177	chr1	251	60	10M	=	201	-60	TTTTTTTTTT	IIIIIIIIII
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	"$PPFLAG_FIXER" "$D/input.bam" "$D/output.bam" >/dev/null
	"$SAMTOOLS" view "$D/output.bam" | awk '
		NR == 1 && $2 != 99 { exit 1 }
		NR == 2 && $2 != 147 { exit 1 }
		NR == 3 && $2 != 113 { exit 1 }
		NR == 4 && $2 != 177 { exit 1 }
		END { if (NR != 4) exit 1 }
	'
}

test_ppflag_argument_validation() {
	D=$TEST_TMP/ppflag-args
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	expect_failure "$PPFLAG_FIXER" "$D/input.bam" "$D/output.bam" extra
	expect_failure "$PPFLAG_FIXER" -m invalid "$D/input.bam" "$D/output.bam"
	grep -F -- "--max-tlen must be" "$TEST_TMP/stderr" >/dev/null
	expect_failure "$PPFLAG_FIXER" "$D/input.bam" "$D/input.bam"
	grep -F "must be different" "$TEST_TMP/stderr" >/dev/null
}

run_test "dnafrags handles an empty alignment" test_dnafrags_empty_input
run_test "dnafrags fills arbitrary bin sizes and sorts fragment midpoints" test_dnafrags_fill_and_sort
run_test "dnafrags rejects invalid numeric and fill options" test_dnafrags_argument_validation
run_test "ppflag-fixer marks FR pairs but not same-strand pairs" test_ppflag_orientation
run_test "ppflag-fixer rejects extra, invalid, and identical paths" test_ppflag_argument_validation

TOTAL_COUNT=$((PASS_COUNT + FAIL_COUNT))
printf '1..%d\n' "$TOTAL_COUNT"
printf '%d passed; %d failed\n' "$PASS_COUNT" "$FAIL_COUNT"
test "$FAIL_COUNT" -eq 0
