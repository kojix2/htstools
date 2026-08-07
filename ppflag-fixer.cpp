#include "ppflag-fixer.h"

#include <argp.h>
#include <cerrno>
#include <climits>
#include <cstring>

static char args_doc[] = "<input file> <output file>";

static int64_t parse_nonnegative_length(char * value, struct argp_state * state) {
	errno = 0;
	char * end = NULL;
	long long parsed = strtoll(value, &end, 10);
	if (errno == ERANGE || end == value || *end != '\0' || parsed < 0) {
		argp_error(state, "--max-tlen must be a non-negative integer, not '%s'", value);
	}
	return static_cast<int64_t>(parsed);
}

static struct argp_option options[] = {
	{"max-tlen", 'm', "LENGTH", 0, "Sets a maximum bound of LENGTH on all fragments; any greater and they won't be marked as proper pair.", 0},
	{"progress", 'p', 0, 0, "Keep track of progress through the file. This requires the file to be indexed.", 0},
	{0, 0, 0, 0, 0, 0}
};

static error_t parse_opt (int key, char *arg, struct argp_state *state) {
	struct arguments *arguments = (struct arguments*) state->input;

	switch (key) {
	case 'm':
		arguments->max_tlen = parse_nonnegative_length(arg, state);
		break;
		
	case 'p':
		arguments->progress = true;
		break;

	case ARGP_KEY_ARG:
		if (state->arg_num >= 2) {
			// Too many arguments.
			argp_usage (state);
		}
		arguments->args.push_back(arg);
		break;

	case ARGP_KEY_END:
		if (state->arg_num < 2) {
			// Not enough arguments.
			argp_usage (state);
		}
		break;
		
	default:
		return ARGP_ERR_UNKNOWN;
	}
	return 0;
}

static struct argp argp = {options, parse_opt, args_doc, 0, 0, 0, 0};


int program_main(arguments arguments) {
	clock_t start = clock();

	if (strcmp(arguments.args[0], arguments.args[1]) == 0) {
		fprintf(stderr, "Input and output files must be different.\n");
		return 1;
	}

	// try to load sequence file
	hFILE *in_hfp = hopen(arguments.args[0], "r");
	
	if (!in_hfp) {
		fprintf(stderr, "Failed to read sequence file %s.\n", arguments.args[0]);
		return 1;
	}
	
	samFile *in = hts_hopen(in_hfp, arguments.args[0], "r");
	if (!in) {
		fprintf(stderr, "Failed to read file. Is it corrupt?\n");
		if (hclose(in_hfp) < 0) fprintf(stderr, "Failed to close input file %s.\n", arguments.args[0]);
		return 1;
	}

	// try to open output file
	hFILE *out_hfp = hopen(arguments.args[1], "w");
	
	if (!out_hfp) {
		fprintf(stderr, "Failed to open output file %s.\n", arguments.args[1]);
		hts_close(in);
		return 1;
	}
	
	samFile *out = hts_hopen(out_hfp, arguments.args[1], "wbz");
	if (!out) {
		fprintf(stderr, "Failed to initialize output file %s.\n", arguments.args[1]);
		if (hclose(out_hfp) < 0) fprintf(stderr, "Failed to close output file %s.\n", arguments.args[1]);
		hts_close(in);
		return 1;
	}

	// write out header
	bam_hdr_t *hdr = sam_hdr_read(in);
	if (!hdr) {
		fprintf(stderr, "Failed to read header of input file. Is it corrupt?\n");
		hts_close(out);
		hts_close(in);
		return 1;
	}
	if (sam_hdr_write(out, hdr) != 0) {
		fprintf(stderr, "Failed to write header to output file.\n");
		bam_hdr_destroy(hdr);
		hts_close(out);
		hts_close(in);
		return 1;
	}

	// read index totals
	hts_idx_t* idx = NULL;
	if (arguments.progress) {
		idx = sam_index_load(in, arguments.args[0]);
		if (!idx) {
			fprintf(stderr, "Failed to read index, and --progress is set.\n");
			bam_hdr_destroy(hdr);
			hts_close(out);
			hts_close(in);
			remove(arguments.args[1]);
			return 1;
		}
	}

	// loop over everything
	bam1_t *b = bam_init1();
	if (!b) {
		fprintf(stderr, "Failed to allocate an alignment record.\n");
		if (idx) hts_idx_destroy(idx);
		bam_hdr_destroy(hdr);
		hts_close(out);
		hts_close(in);
		remove(arguments.args[1]);
		return 1;
	}
	int r;
	uint64_t total = 0;
	uint64_t edited = 0;
	uint64_t index_total = 0;
	float last_progress = 0.0;

	if (arguments.progress) {
		for (int i = 0; i < hdr->n_targets; ++i) {
			uint64_t u, v; 
			hts_idx_get_stat(idx, i, &u, &v);
			index_total += u;
			index_total += v;
		}
		index_total += hts_idx_get_n_no_coor(idx);
		hts_idx_destroy(idx);
		idx = NULL;
		printf("Reading %" PRIu64 "read(s).\n", index_total);
	}
	
	while ((r = sam_read1(in, hdr, b)) >= 0) {
		total++;

		bam1_core_t *c = &b->core;

		// edit the flags
		const bool forward_reverse_orientation =
			(c->isize > 0 && !(c->flag & READ_REVERSE_STRAND) && (c->flag & MATE_REVERSE_STRAND)) ||
			(c->isize < 0 && (c->flag & READ_REVERSE_STRAND) && !(c->flag & MATE_REVERSE_STRAND));
		const uint64_t tlen_magnitude = c->isize < 0
			? static_cast<uint64_t>(-(c->isize + 1)) + 1
			: static_cast<uint64_t>(c->isize);
		if ((arguments.max_tlen < 0 || tlen_magnitude <= static_cast<uint64_t>(arguments.max_tlen)) &&
			(c->mtid == c->tid) && // check if rnext is = 
			(c->flag & READ_PAIRED) && 
			(!(c->flag & READ_UNMAPPED)) && 
			(!(c->flag & MATE_UNMAPPED)) && 
			(!(c->flag & READ_SUPPLEMENTARY)) && 
			(!(c->flag & READ_SECONDARY_ALIGNMENT)) && 
			(!(c->flag & READ_MAPPED_PROPER_PAIR)) &&
				forward_reverse_orientation
			) {
			c->flag |= READ_MAPPED_PROPER_PAIR;
			edited++;
		}
		
		if (sam_write1(out, hdr, b) < 0) {
			fprintf(stderr, "Failed to write record, aborting.\n");
			bam_destroy1(b);
			bam_hdr_destroy(hdr);
			hts_close(out);
			hts_close(in);
			remove(arguments.args[1]);
			return 1;
		}

		if (arguments.progress && index_total > 0) {
			float progress = static_cast<float>(total) / index_total;
			if ((int)(last_progress*100) != (int)(progress*100)) {
			int barWidth = 70;
			
			std::cout << "[";
			int pos = barWidth * progress;
			for (int i = 0; i < barWidth; ++i) {
				if (i < pos) std::cout << "=";
				else if (i == pos) std::cout << ">";
				else std::cout << " ";
			}
			std::cout << "] " << int(progress * 100.0) << " %\r";
			std::cout.flush();

				last_progress = progress;
			}
		}
	}
	if (r < -1) {
		fprintf(stderr, "Failed while reading input file.\n");
		bam_destroy1(b);
		bam_hdr_destroy(hdr);
		hts_close(out);
		hts_close(in);
		remove(arguments.args[1]);
		return 1;
	}
	bam_destroy1(b);

	bool close_failed = false;
	if (hts_close(out) < 0) {
		fprintf(stderr, "Failed to close output file %s.\n", arguments.args[1]);
		close_failed = true;
	}
	bam_hdr_destroy(hdr);
	if (hts_close(in) < 0) {
		fprintf(stderr, "Failed to close input file %s.\n", arguments.args[0]);
		close_failed = true;
	}
	if (close_failed) {
		remove(arguments.args[1]);
		return 1;
	}
	/*if (!hclose(out_hfp)) {
		// I don't really care if this fails
		// This is just here so g++ doesn't get mad
		}*/

	printf("%" PRIu64 " reads were changed.\n", edited);
	
	double duration = ( clock() - start ) / (double) CLOCKS_PER_SEC;
	printf("Finished in %f seconds.\n", duration);

	return 0;
}

int main(int argc, char ** argv) {
	struct arguments arguments;

	arguments.args = vector<char *>();
	arguments.max_tlen = -1;
	arguments.progress = false;

	argp_parse (&argp, argc, argv, 0, 0, &arguments);

	return program_main(arguments);
}
