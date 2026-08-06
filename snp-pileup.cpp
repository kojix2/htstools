#include <argp.h>
#include <cstdarg>
#include <cctype>
#include <cerrno>
#include <climits>
#include <ctime>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#include "htslib/bgzf.h"
#include "htslib/hfile.h"
#include "htslib/hts.h"
#include "htslib/sam.h"
#include "htslib/synced_bcf_reader.h"
#include "htslib/thread_pool.h"
#include "htslib/vcf.h"

using std::cout;
using std::ostringstream;
using std::string;
using std::vector;

struct arguments {
	vector<char *> args;
	bool count_orphans = false;
	bool gzipped = false;
	bool ignore_overlaps = false;
	int min_base_quality = 0;
	int min_map_quality = 0;
	vector<int> min_read_counts;
	int max_depth = 4000;
	bool progress = false;
	int pseudo_snps = 0;
	const char * reference_path = nullptr;
	int threads = 0;
	bool verbose = false;
};

struct mplp_aux_t {
	samFile *fp;
	const arguments *conf;
	bam_hdr_t *h;
	int read_error;
};

static char args_doc[] = "VCF OUTPUT ALIGNMENT...";

static char program_doc[] =
	"Count reference and alternate alleles at SNP positions from a VCF file "
	"and one or more coordinate-sorted BAM or CRAM files."
	"\v"
	"Arguments:\n"
	"  VCF        Input VCF file containing the SNP positions to count.\n"
	"  OUTPUT     Output CSV file.\n"
	"  ALIGNMENT  Input BAM or CRAM file. At least one is required.\n"
	"\n"
	"Examples:\n"
	"  snp-pileup variants.vcf counts.csv normal.bam tumor.bam\n"
	"  snp-pileup -R reference.fa variants.vcf counts.csv sample.cram";

enum { OPT_USAGE = 1000 };

static struct argp_option options[] = {
	{0, 0, 0, OPTION_DOC, "Input and output:", 1},
	{"gzip", 'g', 0, 0, "Write BGZF-compressed output and add the .gz suffix.", 1},
	{"reference", 'R', "FASTA", 0, "Use FASTA to decode CRAM input. This option is not used for BAM input.", 1},
	{"threads", 't', "THREADS", 0, "Use THREADS worker threads for alignment input and BGZF output. Default: 0.", 1},

	{0, 0, 0, OPTION_DOC, "Read filtering:", 2},
	{"count-orphans", 'A', 0, 0, "Include reads from anomalous pairs.", 2},
	{"ignore-overlaps", 'x', 0, 0, "Disable read-pair overlap detection.", 2},
	{"min-base-quality", 'Q', "QUALITY", 0,
		"Require at least this base quality. Quality 0 is excluded unless -x is used. Default: 0.", 2},
	{"min-map-quality", 'q', "QUALITY", 0, "Require at least this mapping quality. Default: 0.", 2},

	{0, 0, 0, OPTION_DOC, "Pileup and output selection:", 3},
	{"max-depth", 'd', "DEPTH", 0, "Process at most DEPTH reads per position and input file. Default: 4000.", 3},
	{"min-read-counts", 'r', "READS", 0,
		"Require these comma-separated read counts for the input files. Default: 0 for each file.", 3},
	{"pseudo-snps", 'P', "MULTIPLE", 0,
		"Add a blank record with the total count every MULTIPLE positions when no SNP is present.", 3},

	{0, 0, 0, OPTION_DOC, "Reporting:", 4},
	{"progress", 'p', 0, 0, "Show a progress bar.", 4},
	{"verbose", 'v', 0, 0, "Show detailed messages.", 4},

	{0, 0, 0, OPTION_DOC, "Help:", 5},
	{"help", '?', 0, 0, "Show this help and exit.", 5},
	{"usage", OPT_USAGE, 0, 0, "Show a short usage message and exit.", 5},
	{0, 0, 0, 0, 0, 0}
};

static const unsigned argument_error_help_flags =
	ARGP_HELP_SHORT_USAGE | ARGP_HELP_LONG | ARGP_HELP_DOC | ARGP_HELP_BUG_ADDR | ARGP_HELP_EXIT_ERR;

static void argument_error(struct argp_state * state, const char * format, ...) {
	FILE * stream = state->err_stream ? state->err_stream : stderr;
	fprintf(stream, "%s: ", state->name);
	va_list arguments;
	va_start(arguments, format);
	vfprintf(stream, format, arguments);
	va_end(arguments);
	fputs("\n\n", stream);
	argp_state_help(state, stream, argument_error_help_flags);
	exit(argp_err_exit_status ? argp_err_exit_status : EXIT_FAILURE);
}

static int parse_integer_option(char * value, int minimum, const char * option, struct argp_state * state) {
	errno = 0;
	char * end = nullptr;
	long parsed = strtol(value, &end, 10);
	if (errno == ERANGE || end == value || *end != '\0' || parsed > INT_MAX || parsed < minimum) {
		const char * requirement = minimum == 0 ? "a non-negative integer" : "a positive integer";
		argument_error(state, "%s must be %s, not '%s'", option, requirement, value);
		return minimum;
	}
	return static_cast<int>(parsed);
}

static error_t parse_opt (int key, char *arg, struct argp_state *state) {
	struct arguments *arguments = static_cast<struct arguments *>(state->input);

	switch (key) {
	case 'A':
		arguments->count_orphans = true;
		break;

	case 'd':
		arguments->max_depth = parse_integer_option(arg, 0, "--max-depth", state);
		break;

	case 'g':
		arguments->gzipped = true;
		break;

	case 'P':
		arguments->pseudo_snps = parse_integer_option(arg, 1, "--pseudo-snps", state);
		break;

	case 'R':
		if (arguments->reference_path) {
			argument_error(state, "--reference may only be specified once");
			break;
		}
		arguments->reference_path = arg;
		break;

	case 't':
		arguments->threads = parse_integer_option(arg, 0, "--threads", state);
		break;

	case 'p':
		arguments->progress = true;
		break;

	case 'r': {
		if (!arguments->min_read_counts.empty()) {
			argument_error(state, "--min-read-counts may only be specified once");
			break;
		}
		char * token = arg;
		while (token) {
			char * comma = strchr(token, ',');
			if (comma) *comma = '\0';
			arguments->min_read_counts.push_back(parse_integer_option(token, 0, "--min-read-counts", state));
			token = comma ? comma + 1 : nullptr;
		}
		break;
	}

	case 'Q':
		arguments->min_base_quality = parse_integer_option(arg, 0, "--min-base-quality", state);
		break;

	case 'q':
		arguments->min_map_quality = parse_integer_option(arg, 0, "--min-map-quality", state);
		break;

	case 'x':
		arguments->ignore_overlaps = true;
		break;

	case 'v':
		arguments->verbose = true;
		break;

	case '?':
		argp_state_help(state, state->out_stream, ARGP_HELP_STD_HELP);
		exit(EXIT_SUCCESS);

	case OPT_USAGE:
		argp_state_help(state, state->out_stream, ARGP_HELP_USAGE);
		exit(EXIT_SUCCESS);

	case ARGP_KEY_ARG:
		arguments->args.push_back(arg);
		break;

	case ARGP_KEY_END:
		if (state->arg_num < 3) {
			if (state->arg_num == 0) {
				argument_error(state, "missing VCF input file");
			} else if (state->arg_num == 1) {
				argument_error(state, "missing output file");
			} else {
				argument_error(state, "at least one BAM or CRAM input file is required");
			}
		}
		{
			size_t sequence_file_count = state->arg_num - 2;
			if (arguments->min_read_counts.size() > sequence_file_count) {
				argument_error(state, "--min-read-counts has %zu values, but only %zu alignment %s %s provided",
					arguments->min_read_counts.size(), sequence_file_count,
					sequence_file_count == 1 ? "file" : "files",
					sequence_file_count == 1 ? "was" : "were");
			}
			arguments->min_read_counts.resize(sequence_file_count, 0);
		}
		break;

	default:
		return ARGP_ERR_UNKNOWN;
	}
	return 0;
}

static struct argp argp = {options, parse_opt, args_doc, program_doc, 0, 0, 0};

static int mplp_func(void *data, bam1_t *b) {
	mplp_aux_t *ma = static_cast<mplp_aux_t *>(data);
	int ret;
	while ((ret = sam_read1(ma->fp, ma->h, b)) >= 0) {
		uint16_t flag = b->core.flag;
		if (flag & (BAM_FQCFAIL | BAM_FSECONDARY | BAM_FDUP | BAM_FUNMAP)) continue;
		if (b->core.tid < 0 || b->core.qual < ma->conf->min_map_quality) continue;
		if (!ma->conf->count_orphans && (flag & BAM_FPAIRED) && !(flag & BAM_FPROPER_PAIR)) continue;
		return ret;
	}
	// -1 is normal end-of-file. Values below -1 indicate a read error.
	if (ret < -1) ma->read_error = ret;
	return ret;
}

static const char * without_chr_prefix(const char * chromosome) {
	return strncmp(chromosome, "chr", 3) == 0 ? chromosome + 3 : chromosome;
}

static int vcf_chr_to_bam(const char * chromosome, char ** bam_chrs, int32_t n_targets) {
	// Prefer an exact match so headers containing both "1" and "chr1" are
	// handled predictably.
	for (int i = 0; i < n_targets; i++) {
		if (strcmp(bam_chrs[i], chromosome) == 0) return i;
	}

	const char * normalized_chromosome = without_chr_prefix(chromosome);
	for (int i = 0; i < n_targets; i++) {
		if (strcmp(without_chr_prefix(bam_chrs[i]), normalized_chromosome) == 0) return i;
	}
	return -1;
}

static bool is_exact_snp(bcf1_t * record) {
#if defined(HTS_VERSION) && HTS_VERSION >= 101600
	return bcf_has_variant_types(record, VCF_SNP, bcf_match_exact) > 0;
#else
	return bcf_get_variant_types(record) == VCF_SNP;
#endif
}

static int detect_format(hFILE * file, const char * filename, htsFormat * format) {
#if defined(HTS_VERSION) && HTS_VERSION >= 101500
	return hts_detect_format2(file, filename, format);
#else
	(void) filename;
	return hts_detect_format(file, format);
#endif
}

struct snp_info {
	hts_pos_t pos;
	char ref;
	char alt;
};

struct file_info {
	int refs;
	int alts;
	int errors;
	int deletions;
};

static bool ends_with(const string & value, const string & ending) {
	return ending.size() <= value.size() &&
		value.compare(value.size() - ending.size(), ending.size(), ending) == 0;
}

struct program_resources {
	explicit program_resources(int file_count) :
		n(file_count),
		iter(nullptr),
		plp(static_cast<const bam_pileup1_t **>(calloc(file_count, sizeof(bam_pileup1_t *)))),
		n_plp(static_cast<int *>(calloc(file_count, sizeof(int)))),
		data(static_cast<mplp_aux_t **>(calloc(file_count, sizeof(mplp_aux_t *)))),
		vcf_reader(nullptr) {
		thread_pool.pool = nullptr;
		thread_pool.qsize = 0;
	}
	program_resources(const program_resources &) = delete;
	program_resources & operator=(const program_resources &) = delete;

	~program_resources() {
		if (iter) bam_mplp_destroy(iter);
		if (data) {
			for (int i = 0; i < n; ++i) {
				if (!data[i]) continue;
				if (data[i]->h) bam_hdr_destroy(data[i]->h);
				if (data[i]->fp) sam_close(data[i]->fp);
				free(data[i]);
			}
		}
		if (vcf_reader) bcf_sr_destroy(vcf_reader);
		free(data);
		free(n_plp);
		free(plp);
		if (thread_pool.pool) hts_tpool_destroy(thread_pool.pool);
	}

	int n;
	bam_mplp_t iter;
	const bam_pileup1_t ** plp;
	int * n_plp;
	mplp_aux_t ** data;
	bcf_srs_t * vcf_reader;
	htsThreadPool thread_pool;
};

static int program_main(const arguments & arguments) {
	clock_t start = clock();

	int n = static_cast<int>(arguments.args.size() - 2);
	program_resources resources(n);
	if (!resources.plp || !resources.n_plp || !resources.data) {
		fprintf(stderr, "Failed to allocate memory for %d sequence file(s).\n", n);
		return 1;
	}
	if (arguments.threads > 0) {
		resources.thread_pool.pool = hts_tpool_init(arguments.threads);
		if (!resources.thread_pool.pool) {
			fprintf(stderr, "Failed to create an HTSlib thread pool with %d worker threads.\n", arguments.threads);
			return 1;
		}
	}
	bam_mplp_t & iter = resources.iter;
	const bam_pileup1_t ** plp = resources.plp;
	int * n_plp = resources.n_plp;
	mplp_aux_t ** data = resources.data;
	hts_verbose = 1;

	resources.vcf_reader = bcf_sr_init();
	bcf_srs_t * vcfReader = resources.vcf_reader;
	if (!vcfReader) {
		fprintf(stderr, "Failed to allocate memory for the VCF reader.\n");
		return 1;
	}
	if (!bcf_sr_add_reader(vcfReader, arguments.args[0])) {
		printf("Failed to read VCF file: %s\n", bcf_sr_strerror(vcfReader->errnum));
		return 1;
	}
	bcf_hdr_t * vcfHdr = vcfReader->readers[0].header;

	for (int file_index = 0; file_index < n; ++file_index) {
		data[file_index] = static_cast<mplp_aux_t *>(calloc(1, sizeof(mplp_aux_t)));
		if (!data[file_index]) {
			fprintf(stderr, "Failed to allocate memory for sequence file %d (%s).\n",
				file_index + 1, arguments.args[file_index + 2]);
			return 1;
		}

		hFILE *hfp = hopen(arguments.args[file_index + 2], "r");
		htsFormat fmt;

		if (!hfp) {
			printf("Failed to read sequence file %s (%s).\n", arguments.args[file_index + 2], strerror(errno));
			return 1;
		}

		if (detect_format(hfp, arguments.args[file_index + 2], &fmt) < 0) {
			printf("Failed to detect the format of sequence file %s.\n", arguments.args[file_index + 2]);
			if (hclose(hfp) < 0) {
				fprintf(stderr, "Failed to close sequence file %s.\n", arguments.args[file_index + 2]);
			}
			return 1;
		}

		if (arguments.verbose) {
			char * description = hts_format_description(&fmt);
			printf("Detected format for file %d: %s\n", file_index + 1, description ? description : "unknown");
			free(description);
		}

		data[file_index]->fp = hts_hopen(hfp, arguments.args[file_index + 2], "rb");
		if (!data[file_index]->fp) {
			printf("Couldn't open sequence file %s! (%s)\n", arguments.args[file_index + 2], strerror(errno));
			if (hclose(hfp) < 0) {
				fprintf(stderr, "Failed to close sequence file %s.\n", arguments.args[file_index + 2]);
			}
			return 1;
		}
		if (resources.thread_pool.pool &&
			hts_set_thread_pool(data[file_index]->fp, &resources.thread_pool) < 0) {
			fprintf(stderr, "Failed to enable multithreaded reading for sequence file %s.\n",
				arguments.args[file_index + 2]);
			return 1;
		}

		if (fmt.format == cram) {
			if (!arguments.reference_path) {
				fprintf(stderr, "CRAM sequence file %s requires a reference FASTA specified with -R or --reference.\n",
					arguments.args[file_index + 2]);
				return 1;
			}
			if (hts_set_fai_filename(data[file_index]->fp, arguments.reference_path) < 0) {
				fprintf(stderr, "Failed to load reference FASTA %s for CRAM sequence file %s.\n",
					arguments.reference_path, arguments.args[file_index + 2]);
				return 1;
			}
		}

		if (hts_set_opt(data[file_index]->fp, CRAM_OPT_DECODE_MD, 0) < 0) {
			printf("Failed to configure sequence file %s.\n", arguments.args[file_index + 2]);
			return 1;
		}

		data[file_index]->conf = &arguments;
		data[file_index]->h = sam_hdr_read(data[file_index]->fp);
		if (!data[file_index]->h) {
			printf("Failed to read the header from sequence file %s.\n", arguments.args[file_index + 2]);
			return 1;
		}
	}

	bam_hdr_t * hdr = data[0]->h;

	// bam_mplp_auto merges records by numeric target ID, so every input
	// must use the same reference sequence dictionary in the same order.
	for (int file_index = 1; file_index < n; ++file_index) {
		bam_hdr_t * other_hdr = data[file_index]->h;
		if (other_hdr->n_targets != hdr->n_targets) {
			printf("Sequence file %d (%s) has a reference sequence dictionary that does not match "
				"sequence file 1 (%s): different number of reference sequences.\n",
				file_index + 1, arguments.args[file_index + 2], arguments.args[2]);
			return 1;
		}

		for (int target = 0; target < hdr->n_targets; ++target) {
			if (strcmp(other_hdr->target_name[target], hdr->target_name[target]) != 0 ||
				other_hdr->target_len[target] != hdr->target_len[target]) {
				printf("Sequence file %d (%s) has a reference sequence dictionary that does not match "
					"sequence file 1 (%s): reference sequence %d differs.\n",
					file_index + 1, arguments.args[file_index + 2], arguments.args[2], target + 1);
				return 1;
			}
		}
	}

	// Group SNPs by the BAM reference sequence order. VCF records may use a
	// different chromosome order, but positions within each chromosome must
	// still be sorted.
	vector<vector<snp_info> > snps_by_target(hdr->n_targets);
	uint64_t count = 0;
	while (bcf_sr_next_line(vcfReader)) {
		bcf1_t * line = vcfReader->readers[0].buffer[0];
		if (line->n_allele != 2 || strlen(line->d.allele[0]) != 1 || strlen(line->d.allele[1]) != 1 ||
			!is_exact_snp(line)) {
			continue;
		}

		const char * chromosome = vcfHdr->id[BCF_DT_CTG][line->rid].key;
		int vcf_tid = vcf_chr_to_bam(chromosome, hdr->target_name, hdr->n_targets);
		if (vcf_tid < 0) {
			if (arguments.verbose) {
				printf("Skipping VCF record %s:%lld because the reference sequence is not present in the BAM files.\n",
					chromosome, static_cast<long long>(line->pos) + 1);
			}
			continue;
		}

		vector<snp_info> & target_snps = snps_by_target[vcf_tid];
		if (!target_snps.empty() && line->pos < target_snps.back().pos) {
			printf("VCF records for reference sequence %s are not sorted by position: "
				"position %lld appears after position %lld.\n",
				chromosome, static_cast<long long>(line->pos) + 1,
				static_cast<long long>(target_snps.back().pos) + 1);
			return 1;
		}

		snp_info snp = {
			line->pos,
			static_cast<char>(toupper(static_cast<unsigned char>(line->d.allele[0][0]))),
			static_cast<char>(toupper(static_cast<unsigned char>(line->d.allele[1][0])))
		};
		target_snps.push_back(snp);
		count++;
	}
	if (vcfReader->errnum) {
		fprintf(stderr, "Failed while reading VCF file %s: %s\n",
			arguments.args[0], bcf_sr_strerror(vcfReader->errnum));
		enum htsLogLevel previous_log_level = hts_get_log_level();
		hts_set_log_level(HTS_LOG_OFF);
		bcf_sr_destroy(vcfReader);
		resources.vcf_reader = nullptr;
		hts_set_log_level(previous_log_level);
		return 1;
	}
	bcf_sr_destroy(vcfReader);
	resources.vcf_reader = nullptr;

	iter = bam_mplp_init(n, mplp_func, reinterpret_cast<void **>(data));
	if (!iter) {
		fprintf(stderr, "Failed to initialize the pileup engine.\n");
		return 1;
	}
	if (!arguments.ignore_overlaps) {
		if (bam_mplp_init_overlaps(iter) < 0) {
			fprintf(stderr, "Failed to initialize read-pair overlap detection.\n");
			return 1;
		}
	}
	bam_mplp_set_maxcnt(iter, arguments.max_depth);

	if (arguments.verbose) {
		printf("Max per-file depth set to %d.\n", arguments.max_depth);
	}

	string fname = string(arguments.args[1]);
	if (arguments.gzipped && !ends_with(fname, ".gz")) {
		fname += ".gz";
	}
	if (FILE * existing_output = fopen(fname.c_str(), "r")) {
		printf("Output file %s already exists!\n", fname.c_str());
		fclose(existing_output);
		return 1;
	}
	FILE * output_file = nullptr;
	BGZF * compressed_output = nullptr;
	if (arguments.gzipped) {
		compressed_output = bgzf_open(fname.c_str(), "w+");
		if (!compressed_output) {
			printf("Failed to open output file %s for writing: %s\n", fname.c_str(), strerror(errno));
			return 1;
		}
		if (resources.thread_pool.pool && bgzf_thread_pool(compressed_output,
			resources.thread_pool.pool, 0) < 0) {
			fprintf(stderr, "Failed to enable multithreaded BGZF output for %s.\n", fname.c_str());
			bgzf_close(compressed_output);
			remove(fname.c_str());
			return 1;
		}
	} else {
		output_file = fopen(fname.c_str(), "w+");
		if (!output_file) {
			printf("Failed to open output file for writing: %s\n", strerror(errno));
			return 1;
		}
	}
	bool output_failed = false;
	int output_error = 0;
	auto write_output = [&](const string & text) {
		if (output_failed) return false;
		errno = 0;
		bool success;
		if (compressed_output) {
			success = bgzf_write(compressed_output, text.data(), text.size()) ==
				static_cast<ssize_t>(text.size());
		} else {
			success = fwrite(text.data(), 1, text.size(), output_file) == text.size();
		}
		if (!success) {
			output_failed = true;
			output_error = errno;
			return false;
		}
		return true;
	};

	ostringstream output;
	output << "Chromosome,Position,Ref,Alt";
	for (int file_index = 0; file_index < n; ++file_index) {
		output << ",File" << (file_index + 1) << "R,File" << (file_index + 1)
			<< "A,File" << (file_index + 1) << "E,File" << (file_index + 1) << "D";
	}
	output << "\n";
	write_output(output.str());

	int tid, pos;
	uint64_t current_count = 0;
	int last_progress_percent = -1;

	auto update_progress = [&]() {
		current_count++;
		int progress_percent = count == 0 ? 100 :
			static_cast<int>(100.0 * static_cast<double>(current_count) / static_cast<double>(count));
		if (arguments.progress && last_progress_percent != progress_percent) {
			const int barWidth = 70;
			cout << "[";
			int progress_pos = barWidth * progress_percent / 100;
			for (int progress_index = 0; progress_index < barWidth; ++progress_index) {
				if (progress_index < progress_pos) cout << "=";
				else if (progress_index == progress_pos) cout << ">";
				else cout << " ";
			}
			cout << "] " << progress_percent << " %\r";
			cout.flush();
			last_progress_percent = progress_percent;
		}
	};

	auto passes_base_quality = [&](const bam_pileup1_t * p) {
		if (p->qpos < 0 || p->qpos >= p->b->core.l_qseq) return false;
		int quality = bam_get_qual(p->b)[p->qpos];
		if (quality < arguments.min_base_quality) return false;
		// HTSlib marks one copy of an overlapping base as quality 0.
		return quality != 0 || arguments.ignore_overlaps;
	};

	auto write_snp = [&](const snp_info & snp) {
		vector<file_info> f_info;
		f_info.reserve(n);
		bool is_not_zero = false;
		bool fails_min = false;
		for (int file_index = 0; file_index < n; ++file_index) {
			file_info this_file = {};
			int usable_reads = 0;
			for (int pileup_index = 0; pileup_index < n_plp[file_index]; ++pileup_index) {
				const bam_pileup1_t *p = plp[file_index] + pileup_index;
				if (p->is_refskip) continue;
				if (!passes_base_quality(p)) continue;
				usable_reads++;
				if (p->is_del) {
					this_file.deletions++;
				} else if (seq_nt16_str[bam_seqi(bam_get_seq(p->b), p->qpos)] == snp.ref) {
					this_file.refs++;
				} else if (seq_nt16_str[bam_seqi(bam_get_seq(p->b), p->qpos)] == snp.alt) {
					this_file.alts++;
				} else {
					this_file.errors++;
				}
			}
			if (usable_reads < arguments.min_read_counts[file_index]) fails_min = true;
			if (this_file.refs != 0 || this_file.alts != 0 ||
				this_file.errors != 0 || this_file.deletions != 0) {
				is_not_zero = true;
			}
			f_info.push_back(this_file);
		}

		if (is_not_zero && !fails_min) {
			output.str("");
			output.clear();
			output << hdr->target_name[tid] << "," << (snp.pos + 1) << "," << snp.ref << "," << snp.alt;
			for (int file_index = 0; file_index < n; ++file_index) {
				output << "," << f_info[file_index].refs << "," << f_info[file_index].alts
					<< "," << f_info[file_index].errors << "," << f_info[file_index].deletions;
			}
			output << "\n";
			write_output(output.str());
		}
	};

	auto write_pseudo_snp = [&]() {
		if (!arguments.pseudo_snps || ((pos + 1) % arguments.pseudo_snps) != 0) return;
		vector<file_info> f_info;
		f_info.reserve(n);
		bool is_not_zero = false;
		bool fails_min = false;
		for (int file_index = 0; file_index < n; ++file_index) {
			file_info this_file = {};
			int usable_reads = 0;
			for (int pileup_index = 0; pileup_index < n_plp[file_index]; ++pileup_index) {
				const bam_pileup1_t *p = plp[file_index] + pileup_index;
				if (p->is_del || p->is_refskip) continue;
				if (!passes_base_quality(p)) continue;
				usable_reads++;
				this_file.refs++;
			}
			if (usable_reads < arguments.min_read_counts[file_index]) fails_min = true;
			if (this_file.refs != 0) is_not_zero = true;
			f_info.push_back(this_file);
		}

		if (is_not_zero && !fails_min) {
			output.str("");
			output.clear();
			output << hdr->target_name[tid] << "," << (pos + 1) << ",.,.";
			for (int file_index = 0; file_index < n; ++file_index) {
				output << "," << f_info[file_index].refs << ",0,0,0";
			}
			output << "\n";
			write_output(output.str());
		}
	};

	bool have_pileup = false;
	bool pileup_finished = false;
	bool pileup_failed = false;
	int pileup_error = 0;
	bool current_pileup_is_snp = false;
	auto advance_pileup = [&]() {
		if (have_pileup && !current_pileup_is_snp) write_pseudo_snp();
		if (output_failed) return;
		int ret = bam_mplp_auto(iter, &tid, &pos, n_plp, plp);
		for (int file_index = 0; file_index < n; ++file_index) {
			if (data[file_index]->read_error < -1) pileup_failed = true;
		}
		if (ret < 0) {
			pileup_failed = true;
			pileup_error = ret;
		}
		if (pileup_failed) {
			have_pileup = false;
			pileup_finished = true;
			return;
		}
		if (ret <= 0) {
			have_pileup = false;
			pileup_finished = true;
			return;
		}
		have_pileup = true;
		current_pileup_is_snp = false;
	};

	for (int vcf_tid = 0; vcf_tid < hdr->n_targets && !output_failed; ++vcf_tid) {
		for (size_t snp_index = 0; snp_index < snps_by_target[vcf_tid].size() && !output_failed;) {
			const snp_info & first_snp = snps_by_target[vcf_tid][snp_index];
			size_t group_end = snp_index + 1;
			while (group_end < snps_by_target[vcf_tid].size() && snps_by_target[vcf_tid][group_end].pos == first_snp.pos) {
				group_end++;
			}

			while (!pileup_finished && !output_failed &&
				(!have_pileup || tid < vcf_tid || (tid == vcf_tid && pos < first_snp.pos))) {
				advance_pileup();
			}

			bool pileup_matches = have_pileup && tid == vcf_tid && pos == first_snp.pos;
			for (size_t record = snp_index; record < group_end && !output_failed; ++record) {
				update_progress();
				if (pileup_matches) write_snp(snps_by_target[vcf_tid][record]);
			}
			if (pileup_matches) current_pileup_is_snp = true;
			snp_index = group_end;
		}
	}
	if (arguments.pseudo_snps && !output_failed) {
		while (!pileup_finished && !output_failed) advance_pileup();
	}

	errno = 0;
	int close_result;
	if (arguments.gzipped) {
		close_result = bgzf_close(compressed_output);
	} else {
		close_result = fclose(output_file);
	}
	bool output_close_failed = close_result != 0;
	int output_close_error = errno;

	if (pileup_failed || output_failed || output_close_failed) {
		bool reported_input = false;
		for (int file_index = 0; file_index < n; ++file_index) {
			if (data[file_index]->read_error < -1) {
				fprintf(stderr, "Failed to read sequence file %d (%s): HTSlib returned error %d.\n",
					file_index + 1, arguments.args[file_index + 2], data[file_index]->read_error);
				reported_input = true;
			}
		}
		if (!reported_input) {
			if (pileup_failed) fprintf(stderr, "Failed while generating the pileup: HTSlib returned error %d.\n", pileup_error);
		}
		if (output_failed) {
			fprintf(stderr, "Failed to write output file %s%s%s.\n", fname.c_str(),
				output_error ? ": " : "", output_error ? strerror(output_error) : "");
		}
		if (output_close_failed) {
			fprintf(stderr, "Failed to finish output file %s%s%s.\n", fname.c_str(),
				output_close_error ? ": " : "", output_close_error ? strerror(output_close_error) : "");
		}
		if (remove(fname.c_str()) != 0) {
			fprintf(stderr, "Failed to remove incomplete output file %s: %s\n", fname.c_str(), strerror(errno));
		} else {
			fprintf(stderr, "Removed incomplete output file %s.\n", fname.c_str());
		}
		return 1;
	}

	double duration = static_cast<double>(clock() - start) / CLOCKS_PER_SEC;
	printf("Finished in %f seconds.\n", duration);

	return 0;
}

int main(int argc, char ** argv) {
	if (!getenv("ARGP_HELP_FMT")) {
		setenv("ARGP_HELP_FMT", "opt-doc-col=36,rmargin=80", 0);
	}

	struct arguments arguments;

	error_t parse_result = argp_parse(&argp, argc, argv, ARGP_NO_EXIT | ARGP_NO_HELP, 0, &arguments);
	if (parse_result != 0) {
		fputc('\n', stderr);
		argp_help(&argp, stderr,
			ARGP_HELP_SHORT_USAGE | ARGP_HELP_LONG | ARGP_HELP_DOC | ARGP_HELP_BUG_ADDR,
			argv[0]);
		return argp_err_exit_status ? argp_err_exit_status : EXIT_FAILURE;
	}

	return program_main(arguments);
}
