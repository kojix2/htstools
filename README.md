# htstools 
Contains three tools (dnafrags, ppflag-fixer, snp-pileup) written by Alex Studer to process bam files for downstream copy number analysis. 

## Installation
First, HTSlib must be installed on your system. To do that, [download](http://www.htslib.org/download/) it and follow the "Building and installing" instructions on that page.

Then, download this code, extract it, `cd` to where you extracted it, and run the following:
```shell
g++ -std=c++11 snp-pileup.cpp -lhts -o snp-pileup     # for snp-pileup
```
when htslib is available systemwide, or
```shell
g++ -std=c++11 -I/path/htslib/include snp-pileup.cpp -L/path/htslib/lib -lhts -Wl,-rpath=/path/htslib/lib -o snp-pileup 
```
when it is installed locally and `path` is the location where it is available. The other two tools `ppflag-fixer` and `dnafrags` can be compiled likewise.

The included Makefile uses `pkg-config` to find HTSlib:

```shell
make
```

On systems where argp is a separate library, pass its compiler and linker
flags with `ARGP_CPPFLAGS` and `ARGP_LDLIBS`.

## Testing

The integration tests require `samtools` in addition to the build dependencies.

```shell
make test
```

## snp-pileup
This application will, given a VCF file containing SNP locations, output for each SNP the counts of the reference nucleotide, alternative nucleotide, errors, and deletions.

### Usage
`snp-pileup <vcf file> <output file> <sequence files...>`

Usage of snp-pileup requires a VCF file and one or more sorted BAM or CRAM files. CRAM input requires a reference FASTA specified with `-R` or `--reference`. The reference option is ignored for BAM input. VCF records must be sorted by position within each chromosome, but the chromosomes themselves may appear in any order.

For CRAM input:
```shell
snp-pileup -R reference.fa <vcf file> <output file> <sequence files...>
```

### Parameters
Here is a list of all parameters `snp-pileup` accepts and information about what they do. Some of them, such as `-q`, `-Q`, `-A`, and `-x`, are the same as their equivalent in `samtools mpileup`, and are used the same way.

* `-A, --count-orphans`
This option will enable counting reads that are not properly paired.
* `-d, --max-depth=DEPTH`
This option will set the maximum number of reads per position&mdash;after `DEPTH` many reads, no more reads will be counted. Default is 4000.
* `-p, --progress`
This option will display a progress bar displaying the percentage of SNPs completed.
* `-P, --pseudo-snps=MULTIPLE`
This option will insert a record every `MULTIPLE` positions that will count how many bases are at that position, even if there is no SNP already there.
* `-R, --reference=FASTA`
This option sets the reference FASTA used to decode CRAM input. It is required when any sequence file is in CRAM format and is ignored for BAM input. The FASTA must match the reference used to create the CRAM file.
* `-t, --threads=THREADS`
This option uses a shared pool of HTSlib worker threads to decompress BAM or CRAM input and to compress BGZF output created with `-g`. The main pileup calculation remains single-threaded. The default is 0, which does not create worker threads.
* `-q, --min-map-quality=QUALITY`
This option sets a minimum threshold for the mapping quality of a read. Reads with a mapping quality below `QUALITY` will be ignored. Default is 0.
* `-Q, --min-base-quality=QUALITY`
This option sets a minimum threshold for the quality of a nucleotide. Bases with a quality below `QUALITY` will be ignored. When overlap detection is enabled, bases with quality 0 are also ignored because HTSlib uses quality 0 to mark one copy of an overlapping base. Use `-x -Q 0` to include bases whose original quality is 0. Default is 0.
* `-r, --min-read-counts=READS`
This option will the minimum read count for a SNP to be written to the output file. `READS` is a comma separated list of minimum read counts for each file. For example, setting `READS` to `25,20,10,0` would make a SNP require 25 reads in file 1, 20 reads in file 2, 10 reads in file 3, and 0 reads in file 4&mdash;SNPs that don't meet these requirements would be ignored. Default is 0 for all files.
* `-v, --verbose`
This option enables detailed messages.
* `-x, --ignore-overlaps`
By default, snp-pileup will try to detect where paired reads overlap and count those overlaps as a single read, instead of two different reads that are from the same fragment. This option will disable that detection.

You can view this list at any time by using `--help`.

### FACETS compatibility

FACETS can read the CSV output with `readSnpMatrix`. For a matched sample, give
the normal BAM file first and the tumor BAM file second. For example:

```shell
snp-pileup -g -q15 -Q20 -P100 -r25,0 variants.vcf output.csv.gz normal.bam tumor.bam
```

FACETS calculates normal read depth (`DP`) as `File1R + File1A`. It calculates
tumor read depth as `File2R + File2A`. It uses the reference and alternate read
counts to calculate the variant allele fraction (`VAF`), which is the fraction
of REF+ALT reads that support the alternate allele. FACETS does not directly
use the text in the `Ref` and `Alt` columns.

| Behavior or change | Effect on FACETS |
| --- | --- |
| CSV column names and order | The column names and their order have not changed. The first columns are `Chromosome`, `Position`, `Ref`, and `Alt`. Four columns follow for each sequence file: `File#R`, `File#A`, `File#E`, and `File#D`. |
| Order of the normal and tumor files | The order is important. FACETS treats file 1 as the normal sample and file 2 as the tumor sample. |
| Overlap detection for paired-end reads | Overlap detection is enabled by default. It prevents one DNA fragment from being counted twice when the two reads from that fragment cover the same position. FACETS treats the DNA fragment as the independent observation and expects this behavior. Do not use `-x` for the usual FACETS analysis. |
| Lowercase alleles in the VCF | Lowercase REF and ALT bases are changed to uppercase before reads are counted. Without this change, valid lowercase alleles could be counted as errors. The CSV format does not change. |
| VCF records that are not biallelic SNPs | These records are ignored. Examples include multiallelic records, symbolic alleles, and the `*` allele for a spanning deletion. FACETS expects biallelic SNP positions. |
| Mapping quality (`MAPQ`) 0 reads | `MAPQ` describes confidence in the read alignment. Reads with `MAPQ` 0 are included when `-q0` is used. There is no change when `-q15` is used. `-q15` is commonly used with FACETS. |
| Base quality (`BaseQ`) 0 bases | `BaseQ` describes confidence in an individual base call. BaseQ 0 bases are excluded when overlap detection is enabled. HTSlib gives quality 0 to one base when paired reads overlap, so excluding that base prevents double counting. BaseQ 0 bases are included when `-x -Q0` is used. There is no change when `-Q20` is used. `-Q20` is commonly used with FACETS. |
| Minimum read count (`-r`) | The minimum is checked after base-quality filtering and after reference skips have been removed. A reference skip is a pileup entry for a region skipped by the read alignment, such as a CIGAR `N` operation. As a result, the new version may omit a position that an older version included. Consider the common settings `-r25,0` and the FACETS default `ndepth=35`. Any normal position that passes `ndepth=35` has at least 35 REF+ALT reads. It therefore also passes the normal minimum of 25. A larger `-r` value or a tumor minimum greater than zero can change which positions are available to FACETS. |
| Pseudo-SNPs (`-P`) | A pseudo-SNP is a regularly spaced depth measurement at a position that is not a real SNP. FACETS uses pseudo-SNP depth to calculate `logR`, the normalized log ratio of tumor depth to normal depth, and to estimate total copy number. Pseudo-SNPs provide depth measurements in regions with few real SNPs. A pseudo-SNP has no alternate read count. It is therefore not treated as a heterozygous position and does not provide `logOR`, the allele-specific log odds ratio. |
| Pseudo-SNPs after the last VCF record | The program now continues to create pseudo-SNPs after the last VCF record, until it reaches the end of the BAM pileup. Older versions omitted these positions. The additional depth measurements can change segmentation and copy-number estimates in this part of the genome. |
| Deletions and reference skips at pseudo-SNPs | A deletion is a CIGAR `D` operation. A reference skip is usually a CIGAR `N` operation. Neither is included in the pseudo-SNP REF count. FACETS calculates read depth from REF+ALT and stores deletion counts separately. The new behavior follows this definition. Some local depth values can be lower than values from older versions. |
| SNP positions with only deletion reads | The program can write these positions with the deletion count in `File#D`. FACETS does not include deletion counts in REF+ALT depth. The `del.thresh` option of `readSnpMatrix` can remove positions with many deletions. |
| More than one VCF record at the same position | The program processes every valid record at that position with the same pileup data. Duplicate or conflicting records can add extra rows to the output. Normalize or remove duplicates from the VCF if these extra rows are not wanted. |
| Order of chromosomes in the VCF | The chromosome order can differ from the order in the BAM header. Output follows the reference order in the BAM header. Positions remain sorted within each chromosome. |
| BAM reference sequence dictionaries | The reference sequence dictionary is the ordered list of reference names and lengths in the BAM header. All input BAM files must have identical dictionaries. The program stops with an error if they differ. This prevents numeric reference IDs from identifying different chromosomes in the normal and tumor files. |
| Input and output errors | The program stops with a nonzero exit status for truncated input, invalid VCF data, write errors, and similar failures. It does not silently accept a partial result. These checks do not change the output of a successful run. |
| Memory use | The program uses buffering: it stores valid SNP records in memory before it processes the pileup. This allows the chromosome order in the VCF to differ from the BAM order. A very large VCF can use more memory than the older streaming method, which processed records as they were read. |

These changes can affect individual counts and the set of positions in the
output. Therefore, output from the new version may not be identical to output
from an older version. The output fields that FACETS uses have not changed. The
new behavior follows the FACETS definitions of read depth and DNA fragment
counting more closely.

### Limitations
SNPs where there are multiple nucleotides changing will be ignored, and all minimum thresholds (except for the minimum read count) apply equally to all files&mdash;there is no way to set them on a per-file basis.
