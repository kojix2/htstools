#include <algorithm>
#include <iostream>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <cerrno>
#include <climits>
#include <ctype.h>
#include <inttypes.h>
#include <map>
#include <stdint.h>
#include <string>
#include <vector>

#include <argp.h>

#include "dnafrags.h"

using namespace std;

static char args_doc[] = "<sequence file>";

static int parse_nonnegative_integer(char * value, const char * option, struct argp_state * state) {
	errno = 0;
	char * end = NULL;
	long parsed = strtol(value, &end, 10);
	if (errno == ERANGE || end == value || *end != '\0' || parsed < 0 || parsed > INT_MAX) {
		argp_error(state, "%s must be a non-negative integer, not '%s'", option, value);
	}
	return static_cast<int>(parsed);
}

static struct argp_option options[] = {
  {"include-all", 'i', 0, 0,  "Include all reads, even if they fail the vendor's quality check or are duplicates.", 0 },
  {"verbose", 'v', 0, 0, "Show detailed messages.", 0},
  {"bin-size", 'b', "SIZE", 0, "Bins reads into bins of SIZE bases. Set to 0 to disable. (default: 50)", 0 },
  {"mapq-min", 'm', "QUALITY", 0, "Discards all reads with a MAPQ less than QUALITY. (default: 50)", 0 },
  {"length-min", 'l', "LENGTH", 0, "Discards all reads with a length less than LENGTH. (default: none)", 0 },
  {"length-max", 'L', "LENGTH", 0, "Discards all reads with a length greater than LENGTH. (default: none)", 0 },
  {"output", 'o', "FILE", 0, "If specified, will output all data in CSV format to the given file path. (default: none)", 0 },
  {"reads-min", 'R', "READS", 0, "Discard all bins with less than READS reads. (default: 0)", 0 },
  {"fill-in", 'f', 0, 0, "Fill in the spots between data points with 0 values.", 0},
  {"rnext-ineq", 'r', 0, 0, "Include reads where RNEXT is not '='.", 0},
  {"progress", 'p', 0, 0, "Keep track of progress through the file. This requires the file to be indexed.", 0},
  {0, 0, 0, 0, 0, 0}
};

static error_t parse_opt (int key, char *arg, struct argp_state *state) {
	struct arguments *arguments = (struct arguments*) state->input;

	switch (key) {
	case 'i':
		arguments->include_all = true;
		break;

	case 'v':
		arguments->verbose = true;
		break;

	    case 'm':
			arguments->mapq_min = parse_nonnegative_integer(arg, "--mapq-min", state);
		break;

    case 'l':
			arguments->length_min = parse_nonnegative_integer(arg, "--length-min", state);
		break;

    case 'L':
			arguments->length_max = parse_nonnegative_integer(arg, "--length-max", state);
		break;

    case 'R':
			arguments->reads_min = parse_nonnegative_integer(arg, "--reads-min", state);
		break;

    case 'o':
		arguments->output = arg;
		break;

	case 'f':
		arguments->fill_in = true;
		break;

	case 'r':
		arguments->rnext_ineq = true;
		break;

	case 'p':
		arguments->progress = true;
		break;

    case 'b':
			arguments->bin_size = parse_nonnegative_integer(arg, "--bin-size", state);
		break;

	case ARGP_KEY_ARG:
		if (state->arg_num >= 1) {
			// Too many arguments.
			argp_usage (state);
		}
		
		arguments->args[state->arg_num] = arg;
		
		break;
		
	case ARGP_KEY_END:
		if (state->arg_num < 1) {
			// Not enough arguments.
				argp_usage (state);
			}
			if (arguments->fill_in && arguments->bin_size == 0) {
				argp_error(state, "--fill-in requires a positive --bin-size");
			}
			if (arguments->length_min >= 0 && arguments->length_max >= 0 &&
				arguments->length_min > arguments->length_max) {
				argp_error(state, "--length-min cannot be greater than --length-max");
			}
			break;
		
	default:
		return ARGP_ERR_UNKNOWN;
	}
	return 0;
}

static struct argp argp = {options, parse_opt, args_doc, 0, 0, 0, 0};

uint64_t roundPosition(uint64_t numToRound, uint64_t bin_size, uint64_t /* bin_size_half */) {
	uint64_t remainder = numToRound % bin_size;
	if (remainder == 0) {
		return numToRound;
	}

	if (remainder * 2 < bin_size) {
		// then round down
		return numToRound - remainder;
	} else {
		// round up
		return numToRound + bin_size - remainder;
	}
}

double calcMedian(vector<uint64_t> lengths) {
	// get median
	double median = 0.0;
	sort(lengths.begin(), lengths.end());
	uint64_t median_index = (lengths.size() / 2);
	if (lengths.size() == 0) {
		median = 0.0;
	} else if (lengths.size() % 2 == 0) {
		median = lengths[median_index] / 2.0 + lengths[median_index - 1] / 2.0;
	} else {
		median = lengths[median_index];
	}
	return median;
}

bool flushOut(const arguments & arguments, FILE * output_file, const map<uint64_t, position_info> & positions, vector<uint64_t> position_keys, bam_hdr_t *hdr, int32_t current_chromosome) {
	if (current_chromosome < 0 || current_chromosome >= hdr->n_targets) return true;
	sort(position_keys.begin(), position_keys.end());
	position_keys.erase(unique(position_keys.begin(), position_keys.end()), position_keys.end());
	char * chr_name = hdr->target_name[current_chromosome];
	if (!strncmp("chr", chr_name, 3)) {
		chr_name += 3;
	}
	bool have_last_position = false;
	uint64_t last_position = 0;
	for (uint64_t i = 0; i < position_keys.size(); i++) {
		uint64_t position_key = position_keys[i];
		map<uint64_t, position_info>::const_iterator found = positions.find(position_key);
		if (found == positions.end()) continue;
		const position_info & info = found->second;
		double median = calcMedian(info.lengths);
		if (info.reads < static_cast<uint64_t>(arguments.reads_min)) {
			continue; // skip it
		}
		if (arguments.output) {
			if (arguments.fill_in && have_last_position) {
				for (uint64_t wrote_pos = last_position + arguments.bin_size;
					wrote_pos < position_key && wrote_pos > last_position;
					wrote_pos += arguments.bin_size) {
					if (fprintf(output_file, "%" PRIu64 ",0,0,%s\n", wrote_pos, chr_name) < 0) return false;
				}
			}
			// output it to the csv
			if (fprintf(output_file, "%" PRIu64 ",%" PRIu64 ",%.1f,%s\n", position_key, info.reads, median, chr_name) < 0) return false;
		} else {
			printf("%" PRIu64 " in chromosome %s had %" PRIu64 " segment(s), with a median length of %.1f.\n", position_key, chr_name, info.reads, median);
		}
		have_last_position = true;
		last_position = position_key;
	}
	return true;
}

int program_main(const arguments & arguments) {
	clock_t start = clock();
	hFILE * hfp = hopen(arguments.args[0], "r");
	if (!hfp) {
		fprintf(stderr, "Failed to read sequence file %s.\n", arguments.args[0]);
		return 1;
	}

	htsFormat fmt;
	if (hts_detect_format(hfp, &fmt) < 0) {
		fprintf(stderr, "Failed to detect the format of sequence file %s.\n", arguments.args[0]);
		if (hclose(hfp) < 0) fprintf(stderr, "Failed to close sequence file %s.\n", arguments.args[0]);
		return 1;
	}
	if (arguments.verbose) {
		char * description = hts_format_description(&fmt);
		printf("Detected format: %s\n", description ? description : "unknown");
		free(description);
	}

	samFile * in = hts_hopen(hfp, arguments.args[0], "r");
	if (!in) {
		fprintf(stderr, "Failed to open sequence file %s.\n", arguments.args[0]);
		if (hclose(hfp) < 0) fprintf(stderr, "Failed to close sequence file %s.\n", arguments.args[0]);
		return 1;
	}
	bam_hdr_t * hdr = sam_hdr_read(in);
	if (!hdr) {
		fprintf(stderr, "Failed to read the header from %s.\n", arguments.args[0]);
		hts_close(in);
		return 1;
	}

	uint64_t index_total = 0;
	if (arguments.progress) {
		hts_idx_t * idx = sam_index_load(in, arguments.args[0]);
		if (!idx) {
			fprintf(stderr, "Failed to read index, and --progress is set.\n");
			bam_hdr_destroy(hdr);
			hts_close(in);
			return 1;
		}
		for (int i = 0; i < hdr->n_targets; ++i) {
			uint64_t mapped = 0, unmapped = 0;
			hts_idx_get_stat(idx, i, &mapped, &unmapped);
			index_total += mapped + unmapped;
		}
		index_total += hts_idx_get_n_no_coor(idx);
		hts_idx_destroy(idx);
		if (arguments.verbose) printf("Reading %" PRIu64 " read(s).\n", index_total);
	}

	FILE * output_file = NULL;
	if (arguments.output) {
		FILE * existing = fopen(arguments.output, "r");
		if (existing) {
			fclose(existing);
			if (strcmp(arguments.output, "/dev/null") != 0) {
				fprintf(stderr, "Output file %s already exists!\n", arguments.output);
				bam_hdr_destroy(hdr);
				hts_close(in);
				return 1;
			}
		}
		output_file = fopen(arguments.output, "w");
		if (!output_file) {
			fprintf(stderr, "Failed to open output file %s for writing.\n", arguments.output);
			bam_hdr_destroy(hdr);
			hts_close(in);
			return 1;
		}
		if (fprintf(output_file, "Midpoint,Reads,Median length,Chromosome\n") < 0) {
			fprintf(stderr, "Failed to write to output file %s.\n", arguments.output);
			fclose(output_file);
			bam_hdr_destroy(hdr);
			hts_close(in);
			return 1;
		}
	} else if (!arguments.silent) {
		printf("Results:\n");
	}

	uint64_t nopos_skipped = 0, rnext_skipped = 0, mapq_skipped = 0;
	uint64_t len_skipped = 0, skipped = 0, total = 0;
	int32_t current_chromosome = -1;
	map<uint64_t, position_info> positions;
	vector<uint64_t> position_keys;
	float last_progress = 0.0;
	bool failed = false;
	bam1_t * b = bam_init1();
	if (!b) {
		fprintf(stderr, "Failed to allocate an alignment record.\n");
		failed = true;
	}

	int ret = -1;
	while (!failed && (ret = sam_read1(in, hdr, b)) >= 0) {
		const bam1_core_t * c = &b->core;
		total++;
		if (!arguments.include_all &&
			((c->flag & READ_FAILED_QUALITY_CHECKS) || (c->flag & READ_PCR_OPTICAL_DUPLICATE))) {
			skipped++;
			continue;
		}
		if (c->pos < 0 || c->tid < 0 || c->isize == 0) {
			nopos_skipped++;
			continue;
		}
		if (c->qual < arguments.mapq_min) {
			mapq_skipped++;
			continue;
		}
		if (!arguments.rnext_ineq && c->mtid != c->tid) {
			rnext_skipped++;
			continue;
		}
		// Count each template once, using the record with positive TLEN.
		if (c->isize < 0) continue;
		if ((arguments.length_min >= 0 && c->isize < arguments.length_min) ||
			(arguments.length_max >= 0 && c->isize > arguments.length_max)) {
			len_skipped++;
			continue;
		}

		if (current_chromosome != c->tid) {
			if (!arguments.outFunc(arguments, output_file, positions, position_keys, hdr, current_chromosome)) {
				fprintf(stderr, "Failed to write output.\n");
				failed = true;
				break;
			}
			positions.clear();
			position_keys.clear();
			current_chromosome = c->tid;
		}

		uint64_t total_length = static_cast<uint64_t>(c->isize);
		uint64_t midpoint = static_cast<uint64_t>(c->pos) + total_length / 2;
		uint64_t mark_pos = midpoint;
		if (arguments.bin_size > 0) {
			mark_pos = roundPosition(midpoint, arguments.bin_size, arguments.bin_size / 2);
		}
		position_info & info = positions[mark_pos];
		if (info.reads == 0) position_keys.push_back(mark_pos);
		info.reads++;
		info.lengths.push_back(total_length);

		if (arguments.progress && index_total > 0) {
			float progress = static_cast<float>(total) / index_total;
			if (static_cast<int>(last_progress * 100) != static_cast<int>(progress * 100)) {
				cout << "Progress: " << static_cast<int>(progress * 100.0) << " %\r";
				cout.flush();
				last_progress = progress;
			}
		}
	}
	if (!failed && ret < -1) {
		fprintf(stderr, "Failed while reading sequence file %s.\n", arguments.args[0]);
		failed = true;
	}
	if (!failed && !arguments.outFunc(arguments, output_file, positions, position_keys, hdr, current_chromosome)) {
		fprintf(stderr, "Failed to write output.\n");
		failed = true;
	}
	if (b) bam_destroy1(b);

	double duration = (clock() - start) / static_cast<double>(CLOCKS_PER_SEC);
	if (!failed && !arguments.silent) {
		printf("Skipped %" PRIu64 " read(s) because of vendor quality check failure.\n", skipped);
		printf("Skipped %" PRIu64 " read(s) because below quality threshold.\n", mapq_skipped);
		printf("Skipped %" PRIu64 " read(s) because outside the length threshold.\n", len_skipped);
		printf("Skipped %" PRIu64 " read(s) because of missing POS/TLEN field.\n", nopos_skipped);
		printf("Skipped %" PRIu64 " read(s) because of invalid RNEXT field.\n", rnext_skipped);
		printf("Total %" PRIu64 " read(s) (took %f seconds).\n", total, duration);
	}

	if (output_file && fclose(output_file) != 0) {
		fprintf(stderr, "Failed to close output file %s.\n", arguments.output);
		failed = true;
	}
	bam_hdr_destroy(hdr);
	if (hts_close(in) < 0) {
		fprintf(stderr, "Failed to close input file %s.\n", arguments.args[0]);
		failed = true;
	}
	if (failed && arguments.output && strcmp(arguments.output, "/dev/null") != 0) remove(arguments.output);
	if (!failed && arguments.output) printf("Output results to %s.\n", arguments.output);
	return failed ? 1 : 0;
}

int main(int argc, char ** argv) {	
	struct arguments arguments;

	arguments.include_all = false;
	arguments.bin_size = 50;
	arguments.length_min = -1;
	arguments.length_max = -1;
	arguments.reads_min = 0;
	arguments.mapq_min = 50;
	arguments.output = 0;
	arguments.verbose = false;
	arguments.fill_in = false;
	arguments.rnext_ineq = false;
	arguments.progress = false;
	arguments.silent = false;
	arguments.outFunc = &flushOut;
	
	argp_parse (&argp, argc, argv, 0, 0, &arguments);

	return program_main(arguments);
}
