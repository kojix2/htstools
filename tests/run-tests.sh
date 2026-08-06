#!/bin/sh

# Minimal integration test harness for snp-pileup. It uses only POSIX shell,
# standard Unix tools, and samtools. Each test creates its own temporary data.

set -u

LC_ALL=C
export LC_ALL

BIN=${1:-./snp-pileup}
SAMTOOLS=${SAMTOOLS:-samtools}

case "$BIN" in
	/*) ;;
	*) BIN=$(cd "$(dirname "$BIN")" && pwd)/$(basename "$BIN") ;;
esac

for required_command in "$SAMTOOLS" awk cmp dd diff gzip grep mktemp wc; do
	if ! command -v "$required_command" >/dev/null 2>&1; then
		echo "Required command not found: $required_command" >&2
		exit 1
	fi
done

if [ ! -x "$BIN" ]; then
	echo "snp-pileup executable not found: $BIN" >&2
	exit 1
fi

TEST_TMP=$(mktemp -d "${TMPDIR:-/tmp}/snp-pileup-tests.XXXXXX") || exit 1
trap 'rm -rf "$TEST_TMP"' EXIT HUP INT TERM

PASS_COUNT=0
FAIL_COUNT=0
CAPTURE_OUT=$TEST_TMP/stdout
CAPTURE_ERR=$TEST_TMP/stderr
CAPTURE_STATUS=0

fail() {
	echo "$*" >&2
	return 1
}

capture() {
	set +e
	"$@" >"$CAPTURE_OUT" 2>"$CAPTURE_ERR"
	CAPTURE_STATUS=$?
	set -e
}

expect_success() {
	capture "$@"
	if [ "$CAPTURE_STATUS" -ne 0 ]; then
		echo "Command failed with status $CAPTURE_STATUS: $*" >&2
		sed 's/^/  stdout: /' "$CAPTURE_OUT" >&2
		sed 's/^/  stderr: /' "$CAPTURE_ERR" >&2
		return 1
	fi
}

expect_failure() {
	capture "$@"
	if [ "$CAPTURE_STATUS" -eq 0 ]; then
		echo "Command unexpectedly succeeded: $*" >&2
		return 1
	fi
}

assert_file_equals() {
	if ! diff -u "$1" "$2"; then
		return 1
	fi
}

assert_contains() {
	if ! grep -F -e "$2" "$1" >/dev/null; then
		echo "Expected '$2' in $1" >&2
		return 1
	fi
}

assert_not_exists() {
	if [ -e "$1" ]; then
		echo "Path should not exist: $1" >&2
		return 1
	fi
}

make_bam() {
	"$SAMTOOLS" view -b -o "$2" "$1"
}

make_cram() {
	"$SAMTOOLS" view -C -T "$REFERENCE" -o "$2" "$1"
}

run_test() {
	TEST_NAME=$1
	TEST_FUNCTION=$2
	TEST_INDEX=$((PASS_COUNT + FAIL_COUNT + 1))
	(set -e; "$TEST_FUNCTION")
	TEST_STATUS=$?
	if [ "$TEST_STATUS" -eq 0 ]; then
		PASS_COUNT=$((PASS_COUNT + 1))
		printf 'ok %d - %s\n' "$TEST_INDEX" "$TEST_NAME"
	else
		FAIL_COUNT=$((FAIL_COUNT + 1))
		printf 'not ok %d - %s\n' "$TEST_INDEX" "$TEST_NAME"
	fi
}

REFERENCE=$TEST_TMP/reference.fa
awk 'BEGIN {
	print ">chr1";
	for (i = 0; i < 200; i++) printf "A";
	printf "\n>chr2\n";
	for (i = 0; i < 200; i++) printf "A";
	printf "\n";
}' >"$REFERENCE"
"$SAMTOOLS" faidx "$REFERENCE" || exit 1

test_basic_csv_and_gzip() {
	D=$TEST_TMP/basic
	mkdir "$D"
	cat >"$D/normal.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
normal-ref	0	chr1	1	60	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
normal-alt	0	chr1	1	60	20M	*	0	0	AAAACAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/tumor.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
tumor-alt-1	0	chr1	1	60	20M	*	0	0	AAAACAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
tumor-alt-2	0	chr1	1	60	20M	*	0	0	AAAACAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	C	.	.	.
EOF
	cat >"$D/expected.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D,File2R,File2A,File2E,File2D
chr1,5,A,C,1,1,0,0,0,2,0,0
EOF
	make_bam "$D/normal.sam" "$D/normal.bam"
	make_bam "$D/tumor.sam" "$D/tumor.bam"

	expect_success "$BIN" "$D/input.vcf" "$D/output.csv" "$D/normal.bam" "$D/tumor.bam"
	assert_file_equals "$D/expected.csv" "$D/output.csv"

	expect_success "$BIN" -t2 -g "$D/input.vcf" "$D/compressed.csv" "$D/normal.bam" "$D/tumor.bam"
	gzip -cd "$D/compressed.csv.gz" >"$D/decompressed.csv"
	assert_file_equals "$D/expected.csv" "$D/decompressed.csv"

	expect_failure "$BIN" "$D/input.vcf" "$D/output.csv" "$D/normal.bam" "$D/tumor.bam"
	assert_file_equals "$D/expected.csv" "$D/output.csv"
}

test_vcf_order_contigs_and_alleles() {
	D=$TEST_TMP/vcf-order
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
@SQ	SN:chr2	LN:200
chr1-c	0	chr1	1	60	20M	*	0	0	AAAACAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
chr1-g	0	chr1	1	60	20M	*	0	0	AAAAGAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
chr2-c	0	chr2	1	60	20M	*	0	0	AAAACAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=2,length=200>
##contig=<ID=1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
2	5	.	a	c	.	.	.
1	5	.	a	c	.	.	.
1	5	.	a	g	.	.	.
1	6	.	A	*	.	.	.
EOF
	cat >"$D/expected.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
chr1,5,A,C,0,1,1,0
chr1,5,A,G,0,1,1,0
chr2,5,A,C,0,1,0,0
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	expect_success "$BIN" "$D/input.vcf" "$D/output.csv" "$D/input.bam"
	assert_file_equals "$D/expected.csv" "$D/output.csv"
}

test_mapping_and_base_quality() {
	D=$TEST_TMP/qualities
	mkdir "$D"
	cat >"$D/mapq.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
mapq-zero	0	chr1	1	0	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
mapq-high	0	chr1	1	60	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/baseq.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
baseq-zero	0	chr1	1	60	20M	*	0	0	AAAACAAAAAAAAAAAAAAA	IIII!IIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	C	.	.	.
EOF
	cat >"$D/mapq-zero.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
chr1,5,A,C,2,0,0,0
EOF
	cat >"$D/mapq-one.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
chr1,5,A,C,1,0,0,0
EOF
	cat >"$D/header-only.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
EOF
	cat >"$D/baseq-included.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
chr1,5,A,C,0,1,0,0
EOF
	make_bam "$D/mapq.sam" "$D/mapq.bam"
	make_bam "$D/baseq.sam" "$D/baseq.bam"

	expect_success "$BIN" -q0 "$D/input.vcf" "$D/mapq0.csv" "$D/mapq.bam"
	assert_file_equals "$D/mapq-zero.csv" "$D/mapq0.csv"
	expect_success "$BIN" -q1 "$D/input.vcf" "$D/mapq1.csv" "$D/mapq.bam"
	assert_file_equals "$D/mapq-one.csv" "$D/mapq1.csv"

	expect_success "$BIN" -Q0 "$D/input.vcf" "$D/baseq-default.csv" "$D/baseq.bam"
	assert_file_equals "$D/header-only.csv" "$D/baseq-default.csv"
	expect_success "$BIN" -x -Q0 "$D/input.vcf" "$D/baseq-x.csv" "$D/baseq.bam"
	assert_file_equals "$D/baseq-included.csv" "$D/baseq-x.csv"
}

test_overlapping_read_pairs() {
	D=$TEST_TMP/overlap
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
pair	99	chr1	1	60	20M	=	1	20	AAAACAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
pair	147	chr1	1	60	20M	=	1	-20	AAAACAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	C	.	.	.
EOF
	cat >"$D/one-fragment.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
chr1,5,A,C,0,1,0,0
EOF
	cat >"$D/two-reads.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
chr1,5,A,C,0,2,0,0
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	expect_success "$BIN" "$D/input.vcf" "$D/overlap-on.csv" "$D/input.bam"
	assert_file_equals "$D/one-fragment.csv" "$D/overlap-on.csv"
	expect_success "$BIN" -x "$D/input.vcf" "$D/overlap-off.csv" "$D/input.bam"
	assert_file_equals "$D/two-reads.csv" "$D/overlap-off.csv"
}

test_minimum_reads_after_filtering() {
	D=$TEST_TMP/min-reads
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
high-quality	0	chr1	1	60	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
low-quality	0	chr1	1	60	20M	*	0	0	AAAACAAAAAAAAAAAAAAA	IIII!IIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	C	.	.	.
EOF
	cat >"$D/header-only.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
EOF
	cat >"$D/one-read.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
chr1,5,A,C,1,0,0,0
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	expect_success "$BIN" -Q1 -r2 "$D/input.vcf" "$D/min-two.csv" "$D/input.bam"
	assert_file_equals "$D/header-only.csv" "$D/min-two.csv"
	expect_success "$BIN" -Q1 -r1 "$D/input.vcf" "$D/min-one.csv" "$D/input.bam"
	assert_file_equals "$D/one-read.csv" "$D/min-one.csv"
}

test_pseudo_snps_after_vcf_and_skips() {
	D=$TEST_TMP/pseudo
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
normal	0	chr1	1	60	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
deletion	0	chr1	5	60	5M1D10M	*	0	0	AAAAAAAAAAAAAAA	IIIIIIIIIIIIIII
refskip	0	chr1	5	60	5M1N10M	*	0	0	AAAAAAAAAAAAAAA	IIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	C	.	.	.
EOF
	cat >"$D/expected.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
chr1,5,A,C,3,0,0,0
chr1,10,.,.,1,0,0,0
chr1,20,.,.,3,0,0,0
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	expect_success "$BIN" -P10 "$D/input.vcf" "$D/output.csv" "$D/input.bam"
	assert_file_equals "$D/expected.csv" "$D/output.csv"
}

test_deletion_only_snp_and_reference_skip() {
	D=$TEST_TMP/deletion
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
deletion	0	chr1	5	60	5M1D5M	*	0	0	AAAAAAAAAA	IIIIIIIIII
refskip	0	chr1	5	60	5M1N5M	*	0	0	AAAAAAAAAA	IIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	10	.	A	C	.	.	.
EOF
	cat >"$D/expected.csv" <<'EOF'
Chromosome,Position,Ref,Alt,File1R,File1A,File1E,File1D
chr1,10,A,C,0,0,0,1
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	expect_success "$BIN" "$D/input.vcf" "$D/output.csv" "$D/input.bam"
	assert_file_equals "$D/expected.csv" "$D/output.csv"
}

test_cram_reference_and_bam_behavior() {
	D=$TEST_TMP/cram
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
ref	0	chr1	1	60	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
alt	0	chr1	1	60	20M	*	0	0	AAAACAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	C	.	.	.
EOF
	make_bam "$D/input.sam" "$D/input.bam"
	make_cram "$D/input.sam" "$D/input.cram"

	expect_success "$BIN" "$D/input.vcf" "$D/bam.csv" "$D/input.bam"
	expect_success "$BIN" -t2 -R "$REFERENCE" "$D/input.vcf" "$D/cram.csv" "$D/input.cram"
	assert_file_equals "$D/bam.csv" "$D/cram.csv"

	expect_failure "$BIN" "$D/input.vcf" "$D/missing-reference.csv" "$D/input.cram"
	assert_contains "$CAPTURE_ERR" "requires a reference FASTA"
	assert_not_exists "$D/missing-reference.csv"

	expect_success "$BIN" -R "$D/does-not-exist.fa" "$D/input.vcf" "$D/bam-with-reference.csv" "$D/input.bam"
	assert_file_equals "$D/bam.csv" "$D/bam-with-reference.csv"
}

test_reference_dictionary_mismatch() {
	D=$TEST_TMP/dictionary
	mkdir "$D"
	cat >"$D/one.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
one	0	chr1	1	60	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/two.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
@SQ	SN:chr2	LN:200
two	0	chr1	1	60	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	C	.	.	.
EOF
	make_bam "$D/one.sam" "$D/one.bam"
	make_bam "$D/two.sam" "$D/two.bam"
	expect_failure "$BIN" "$D/input.vcf" "$D/output.csv" "$D/one.bam" "$D/two.bam"
	assert_contains "$CAPTURE_OUT" "reference sequence dictionary"
	assert_not_exists "$D/output.csv"
}

test_command_line_validation() {
	D=$TEST_TMP/options
	mkdir "$D"
	cat >"$D/input.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
read	0	chr1	1	60	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	C	.	.	.
EOF
	make_bam "$D/input.sam" "$D/input.bam"

	expect_failure "$BIN" --max-depth=-1 "$D/input.vcf" "$D/depth.csv" "$D/input.bam"
	assert_contains "$CAPTURE_ERR" "--max-depth must be a non-negative integer, not '-1'"
	assert_contains "$CAPTURE_ERR" "Usage:"
	expect_failure "$BIN" --pseudo-snps=0 "$D/input.vcf" "$D/pseudo.csv" "$D/input.bam"
	assert_contains "$CAPTURE_ERR" "--pseudo-snps must be a positive integer, not '0'"
	assert_contains "$CAPTURE_ERR" "Usage:"
	expect_failure "$BIN" --min-base-quality=nope "$D/input.vcf" "$D/quality.csv" "$D/input.bam"
	assert_contains "$CAPTURE_ERR" "--min-base-quality must be a non-negative integer, not 'nope'"
	assert_contains "$CAPTURE_ERR" "Usage:"
	expect_failure "$BIN" --threads=-1 "$D/input.vcf" "$D/threads.csv" "$D/input.bam"
	assert_contains "$CAPTURE_ERR" "--threads must be a non-negative integer, not '-1'"
	assert_contains "$CAPTURE_ERR" "Usage:"
	expect_failure "$BIN" -r1,2 "$D/input.vcf" "$D/counts.csv" "$D/input.bam"
	assert_contains "$CAPTURE_ERR" "--min-read-counts has 2 values, but only 1 alignment file was provided"
	assert_contains "$CAPTURE_ERR" "Usage:"
	expect_failure "$BIN" -r1 -r2 "$D/input.vcf" "$D/repeated-counts.csv" "$D/input.bam"
	assert_contains "$CAPTURE_ERR" "--min-read-counts may only be specified once"
	assert_contains "$CAPTURE_ERR" "Usage:"
	expect_failure "$BIN" -R "$REFERENCE" -R "$REFERENCE" "$D/input.vcf" "$D/repeated-reference.csv" "$D/input.bam"
	assert_contains "$CAPTURE_ERR" "--reference may only be specified once"
	assert_contains "$CAPTURE_ERR" "Usage:"
}

test_help_and_argument_errors() {
	expect_success "$BIN" --help
	assert_contains "$CAPTURE_OUT" "Usage:"
	assert_contains "$CAPTURE_OUT" "VCF OUTPUT ALIGNMENT..."
	assert_contains "$CAPTURE_OUT" "Input and output:"
	assert_contains "$CAPTURE_OUT" "Read filtering:"
	assert_contains "$CAPTURE_OUT" "Pileup and output selection:"
	assert_contains "$CAPTURE_OUT" "--threads=THREADS"
	assert_contains "$CAPTURE_OUT" "Arguments:"
	assert_contains "$CAPTURE_OUT" "Examples:"
	if ! awk 'length($0) > 80 { exit 1 }' "$CAPTURE_OUT"; then
		fail "--help contains a line longer than 80 characters"
	fi
	if [ -s "$CAPTURE_ERR" ]; then
		fail "--help wrote unexpected text to stderr"
	fi

	expect_failure "$BIN" --definitely-invalid
	assert_contains "$CAPTURE_ERR" "--definitely-invalid"
	assert_contains "$CAPTURE_ERR" "Usage:"
	assert_contains "$CAPTURE_ERR" "Input and output:"

	expect_failure "$BIN"
	assert_contains "$CAPTURE_ERR" "missing VCF input file"
	assert_contains "$CAPTURE_ERR" "Usage:"

	expect_failure "$BIN" input.vcf
	assert_contains "$CAPTURE_ERR" "missing output file"
	assert_contains "$CAPTURE_ERR" "Usage:"

	expect_failure "$BIN" input.vcf output.csv
	assert_contains "$CAPTURE_ERR" "at least one BAM or CRAM input file is required"
	assert_contains "$CAPTURE_ERR" "Usage:"

	expect_failure "$BIN" --reference
	assert_contains "$CAPTURE_ERR" "--reference"
	assert_contains "$CAPTURE_ERR" "requires an argument"
	assert_contains "$CAPTURE_ERR" "Usage:"
}

test_corrupt_inputs_and_output_open_failure() {
	D=$TEST_TMP/errors
	mkdir "$D"
	cat >"$D/base.sam" <<'EOF'
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:200
read	0	chr1	1	60	20M	*	0	0	AAAAAAAAAAAAAAAAAAAA	IIIIIIIIIIIIIIIIIIII
EOF
	cat >"$D/input.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	5	.	A	C	.	.	.
EOF
	cat >"$D/malformed.vcf" <<'EOF'
##fileformat=VCFv4.2
##contig=<ID=chr1,length=200>
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO
chr1	bad	.	A	C	.	.	.
EOF
	make_bam "$D/base.sam" "$D/base.bam"

	expect_failure "$BIN" "$D/malformed.vcf" "$D/malformed.csv" "$D/base.bam"
	assert_not_exists "$D/malformed.csv"

	{
		printf '@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:200\n'
		i=1
		while [ "$i" -le 5000 ]; do
			printf 'read%s\t0\tchr1\t1\t60\t20M\t*\t0\t0\tAAAAAAAAAAAAAAAAAAAA\tIIIIIIIIIIIIIIIIIIII\n' "$i"
			i=$((i + 1))
		done
	} >"$D/large.sam"
	make_bam "$D/large.sam" "$D/large.bam"
	BAM_SIZE=$(wc -c <"$D/large.bam")
	dd if="$D/large.bam" of="$D/truncated.bam" bs=1 count=$((BAM_SIZE - 100)) 2>/dev/null
	expect_failure "$BIN" -t2 "$D/input.vcf" "$D/truncated.csv" "$D/truncated.bam"
	assert_not_exists "$D/truncated.csv"

	expect_failure "$BIN" "$D/input.vcf" "$D/missing/output.csv" "$D/base.bam"
	assert_not_exists "$D/missing/output.csv"
	expect_failure "$BIN" -g "$D/input.vcf" "$D/missing/compressed.csv" "$D/base.bam"
	assert_not_exists "$D/missing/compressed.csv.gz"
}

run_test "basic CSV schema, BGZF output, and overwrite protection" test_basic_csv_and_gzip
run_test "VCF chromosome order, chr prefixes, colocated records, allele case, and non-SNP filtering" test_vcf_order_contigs_and_alleles
run_test "mapping-quality and base-quality thresholds" test_mapping_and_base_quality
run_test "overlapping paired-end reads count one DNA fragment" test_overlapping_read_pairs
run_test "minimum read counts are applied after quality filtering" test_minimum_reads_after_filtering
run_test "pseudo-SNPs continue after the VCF and exclude deletions and reference skips" test_pseudo_snps_after_vcf_and_skips
run_test "deletion-only SNPs are emitted and reference skips are ignored" test_deletion_only_snp_and_reference_skip
run_test "CRAM reference handling and unchanged BAM behavior" test_cram_reference_and_bam_behavior
run_test "mismatched BAM reference dictionaries fail" test_reference_dictionary_mismatch
run_test "numeric and repeated command-line options are rejected" test_command_line_validation
run_test "help is structured and argument errors include full help" test_help_and_argument_errors
run_test "malformed input, truncated BAM, and output-open failures are reported" test_corrupt_inputs_and_output_open_failure

TOTAL_COUNT=$((PASS_COUNT + FAIL_COUNT))
printf '1..%d\n' "$TOTAL_COUNT"
printf '%d passed; %d failed\n' "$PASS_COUNT" "$FAIL_COUNT"

if [ "$FAIL_COUNT" -ne 0 ]; then
	exit 1
fi
