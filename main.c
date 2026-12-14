#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "mgpriv.h"
#include "gfa-priv.h"
#include "sys.h"
#include "ketopt.h"

#ifdef __linux__
#include <sys/resource.h>
#include <sys/time.h>
void liftrlimit()
{
	struct rlimit r;
	getrlimit(RLIMIT_AS, &r);
	r.rlim_cur = r.rlim_max;
	setrlimit(RLIMIT_AS, &r);
}
#else
void liftrlimit() {}
#endif

static ko_longopt_t long_options[] = {
	{ "version",      ko_no_argument,       300 },
	{ "vc",           ko_no_argument,       301 },
	{ "secondary",    ko_required_argument, 302 },
	{ "ins-qovlp",    ko_required_argument, 303 },
	{ "heap-sort",    ko_required_argument, 304 },
	{ "show-unmap",   ko_required_argument, 305 },
	{ "ggen",         ko_optional_argument, 306 },
	{ "rmq",          ko_optional_argument, 307 },
	{ "gg-min-end-cnt",  ko_required_argument, 309 },
	{ "gg-min-end-frac", ko_required_argument, 310 },
	{ "no-comp-path", ko_no_argument,       312 },
	{ "gg-match-pen", ko_required_argument, 313 },
	{ "frag",         ko_no_argument,       314 },
	{ "cov",          ko_no_argument,       315 },
	{ "min-cov-blen", ko_required_argument, 316 },
	{ "min-cov-mapq", ko_required_argument, 317 },
	{ "gap-pen",      ko_required_argument, 318 },
	{ "ref-bonus",    ko_required_argument, 319 },
	{ "max-gap-pre",  ko_required_argument, 320 },
	{ "max-lc-skip",  ko_required_argument, 321 },
	{ "max-gc-skip",  ko_required_argument, 322 },
	{ "max-lc-iter",  ko_required_argument, 323 },
	{ "max-rmq-size", ko_required_argument, 324 },
	{ "inv",          ko_required_argument, 325 },
	{ "write-mz",     ko_no_argument,       326 },
	{ "call",         ko_no_argument,       327 },
	{ "cap-calloc",   ko_required_argument, 328 },
	{ "gdp-max-ed",   ko_required_argument, 329 },
	{ "q-occ-frac",   ko_required_argument, 330 },
	{ "q-anchor-max", ko_required_argument, 358 },
	{ "lc-threads",   ko_required_argument, 331 },
	{ "gdp-drop",     ko_required_argument, 332 },
	{ "par-align",    ko_no_argument,       333 },
	{ "no-par-align", ko_no_argument,       340 },
	{ "wfa-pen",      ko_required_argument, 334 },
	{ "wfa-n-run",    ko_required_argument, 359 },
	{ "gc-max-del",   ko_required_argument, 335 },
	{ "gc-del-cap",   ko_required_argument, 336 },
	{ "gc-mask",      ko_required_argument, 337 },
	{ "ggs-self-ovlp", ko_no_argument,      338 },
	{ "ggs-cnv",      ko_no_argument,       339 },
	{ "ggs-ends",     ko_no_argument,       342 },
	{ "ggs-end-dist", ko_required_argument, 343 },
	{ "ggs-end-min",  ko_required_argument, 344 },
	{ "ggs-end-max",  ko_required_argument, 345 },
	{ "ggs-end-telo", ko_required_argument, 346 },
	{ "gc-rescue",    ko_no_argument,       347 },
	{ "no-frozen-idx", ko_no_argument,      341 },
	{ "ggs-pieces",   ko_no_argument,       357 },
	{ "ggs-piece-len", ko_required_argument, 348 },
	{ "ggs-cut-win",  ko_required_argument, 349 },
	{ "ggs-cut-gap",  ko_required_argument, 350 },
	{ "ggs-cut-reach", ko_required_argument, 351 },
	{ "ggs-cut-desert", ko_required_argument, 352 },
	{ "ggs-cut-sv",   ko_required_argument, 353 },
	{ "ggs-cut-seg",  ko_required_argument, 354 },
	{ "ggs-skip",     ko_required_argument, 355 },
	{ "gdp-max-iter", ko_required_argument, 356 },
	{ "gdp-first",    ko_required_argument, 415 },
	{ "gdp-lag-first", ko_no_argument,      416 },
	{ "no-kalloc",    ko_no_argument,       401 },
	{ "dbg-qname",    ko_no_argument,       402 },
	{ "dbg-lchain",   ko_no_argument,       403 },
	{ "dbg-insert",   ko_no_argument,       404 },
	{ "dbg-shortk",   ko_no_argument,       405 },
	{ "dbg-gc1",      ko_no_argument,       406 },
	{ "dbg-lc-prof",  ko_no_argument,       407 },
	{ "dbg-mwf-long", ko_no_argument,       408 },
	{ "dbg-mwf-seq",  ko_no_argument,       409 },
	{ "dbg-gwfa-dump", ko_required_argument, 410 },
	{ "dbg-gwfa-min", ko_required_argument, 411 },
	{ 0, 0, 0 }
};

static inline int64_t mm_parse_num2(const char *str, char **q)
{
	double x;
	char *p;
	x = strtod(str, &p);
	if (*p == 'G' || *p == 'g') x *= 1e9, ++p;
	else if (*p == 'M' || *p == 'm') x *= 1e6, ++p;
	else if (*p == 'K' || *p == 'k') x *= 1e3, ++p;
	if (q) *q = p;
	return (int64_t)(x + .499);
}

static inline int64_t mm_parse_num(const char *str)
{
	return mm_parse_num2(str, 0);
}

static inline void yes_or_no(uint64_t *flag_, uint64_t f, int long_idx, const char *arg, int yes_to_set)
{
	uint64_t flag = *flag_;
	if (yes_to_set) {
		if (strcmp(arg, "yes") == 0 || strcmp(arg, "y") == 0) flag |= f;
		else if (strcmp(arg, "no") == 0 || strcmp(arg, "n") == 0) flag &= ~f;
		else fprintf(stderr, "[WARNING]\033[1;31m option '--%s' only accepts 'yes' or 'no'.\033[0m\n", long_options[long_idx].name);
	} else {
		if (strcmp(arg, "yes") == 0 || strcmp(arg, "y") == 0) flag &= ~f;
		else if (strcmp(arg, "no") == 0 || strcmp(arg, "n") == 0) flag |= f;
		else fprintf(stderr, "[WARNING]\033[1;31m option '--%s' only accepts 'yes' or 'no'.\033[0m\n", long_options[long_idx].name);
	}
	*flag_ = flag;
}

int main(int argc, char *argv[])
{
	const char *opt_str = "x:k:w:t:r:m:n:g:K:o:p:N:Pq:d:l:f:U:M:F:j:L:DSc";
	ketopt_t o = KETOPT_INIT;
	mg_mapopt_t opt;
	mg_idxopt_t ipt;
	mg_ggopt_t gpt;
	int i, c, ret, n_threads = 4;
	char *s;
	FILE *fp_help = stderr;
	gfa_t *g;

	mg_verbose = 3;
	liftrlimit();
	mg_realtime0 = realtime();
	mg_opt_set(0, &ipt, &opt, &gpt);

	while ((c = ketopt(&o, argc, argv, 1, opt_str, long_options)) >= 0) { // test command line options and apply option -x/preset first
		if (c == 'x') {
			if (mg_opt_set(o.arg, &ipt, &opt, &gpt) < 0) {
				fprintf(stderr, "[ERROR] unknown preset '%s'\n", o.arg);
				return 1;
			}
		} else if (c == 339) { // --ggs-cnv: the combination tested on the AMY1/AMY2 locus; set here, so that explicit --gc-* options override it
			opt.gc_max_del = 300000, opt.gc_del_cap = 10000.0f, opt.gc_mask_level = 0.95f;
			gpt.flag |= MG_G_SELF_OVLP;
		} else if (c == ':') {
			fprintf(stderr, "[ERROR] missing option argument\n");
			return 1;
		} else if (c == '?') {
			fprintf(stderr, "[ERROR] unknown option in \"%s\"\n", argv[o.i - 1]);
			return 1;
		}
	}
	o = KETOPT_INIT;

	while ((c = ketopt(&o, argc, argv, 1, opt_str, long_options)) >= 0) {
		if (c == 'w') ipt.w = atoi(o.arg);
		else if (c == 'k') ipt.k = atoi(o.arg);
		else if (c == 't') n_threads = atoi(o.arg);
		else if (c == 'f') opt.occ_max1_frac = atof(o.arg);
		else if (c == 'g') opt.max_gap = mm_parse_num(o.arg);
		else if (c == 'F') opt.max_frag_len = mm_parse_num(o.arg);
		else if (c == 'K') opt.mini_batch_size = mm_parse_num(o.arg);
		else if (c == 'p') opt.pri_ratio = atof(o.arg);
		else if (c == 'N') opt.best_n = mm_parse_num(o.arg);
		else if (c == 'P') opt.flag |= MG_M_ALL_CHAINS;
		else if (c == 'D') opt.flag |= MG_M_NO_DIAG;
		else if (c == 'M') opt.mask_level = atof(o.arg);
		else if (c == 'j') opt.div = atof(o.arg);
		else if (c == 'l') gpt.min_map_len = mm_parse_num(o.arg);
		else if (c == 'd') gpt.min_depth_len = mm_parse_num(o.arg);
		else if (c == 'q') gpt.min_mapq = atoi(o.arg);
		else if (c == 'L') gpt.min_var_len = atoi(o.arg);
		else if (c == 'S') opt.flag |= MG_M_WRITE_LCHAIN;
		else if (c == 'c') opt.flag |= MG_M_CIGAR;
		else if (c == 301) opt.flag |= MG_M_VERTEX_COOR;      // --vc
		else if (c == 309) gpt.ggs_min_end_cnt = atoi(o.arg);  // --gg-min-end-cnt
		else if (c == 310) gpt.ggs_min_end_frac = atof(o.arg); // --gg-min-end-frac
		else if (c == 312) opt.flag |= MG_M_NO_COMP_PATH;     // --no-comp-path
		else if (c == 313) gpt.match_pen = atoi(o.arg);       // --gg-match-pen
		else if (c == 314) opt.flag |= MG_M_FRAG_MODE | MG_M_FRAG_MERGE;       // --frag
		else if (c == 315) opt.flag |= MG_M_CAL_COV | MG_M_SKIP_GCHECK, gpt.flag |= MG_G_CAL_COV; // --cov
		else if (c == 316) opt.min_cov_blen = mm_parse_num(o.arg);             // --min-cov-blen
		else if (c == 317) opt.min_cov_mapq = atoi(o.arg);                     // --min-cov-mapq
		else if (c == 318) opt.chn_pen_gap = atof(o.arg);     // --gap-pen
		else if (c == 319) opt.ref_bonus = atoi(o.arg);       // --ref-bonus
		else if (c == 320) opt.max_gap_pre = mm_parse_num(o.arg); // --max-gap-pre
		else if (c == 321) opt.max_lc_skip = atoi(o.arg);     // --max-lc-skip
		else if (c == 322) opt.max_gc_skip = atoi(o.arg);     // --max-gc-skip
		else if (c == 323) opt.max_lc_iter = mm_parse_num(o.arg);  // --max-lc-iter
		else if (c == 324) opt.rmq_size_cap = mm_parse_num(o.arg); // --max-rmq-size
		else if (c == 326) opt.flag |= MG_M_WRITE_MZ | MG_M_WRITE_LCHAIN; // --write-mz
		else if (c == 327) gpt.flag |= MG_G_CALL, opt.flag |= MG_M_SKIP_GCHECK; // --call
		else if (c == 328) opt.cap_kalloc = mm_parse_num(o.arg); // --cap-kalloc
		else if (c == 329) opt.gdp_max_ed = mm_parse_num(o.arg); // --gdp-max-ed
		else if (c == 330) opt.q_occ_frac = atof(o.arg);      // --q-occ-frac
		else if (c == 358) opt.q_anchor_max = mm_parse_num(o.arg); // --q-anchor-max
		else if (c == 331) opt.lc_threads = atoi(o.arg);      // --lc-threads
		else if (c == 332) opt.gdp_drop = atoi(o.arg);        // --gdp-drop
		else if (c == 356) opt.gdp_max_iter = mm_parse_num(o.arg); // --gdp-max-iter
		else if (c == 415) opt.gdp_first = mm_parse_num(o.arg); // --gdp-first
		else if (c == 416) opt.flag |= MG_M_GDP_LAG_FIRST;     // --gdp-lag-first
		else if (c == 333) opt.par_align = 1;                // --par-align (the default)
		else if (c == 340) opt.par_align = 0;                 // --no-par-align
		else if (c == 334) { // --wfa-pen
			int n = sscanf(o.arg, "%d,%d,%d,%d,%d", &opt.wfa_x, &opt.wfa_o1, &opt.wfa_e1, &opt.wfa_o2, &opt.wfa_e2);
			if (n == 3) opt.wfa_o2 = opt.wfa_o1, opt.wfa_e2 = opt.wfa_e1; // a single affine gap model
			else if (n != 5) {
				fprintf(stderr, "[ERROR]\033[1;31m --wfa-pen takes X,O1,E1 or X,O1,E1,O2,E2\033[0m\n");
				return 1;
			}
		}
		else if (c == 359) { // --wfa-n-run
			int64_t x = mm_parse_num(o.arg);
			opt.wfa_n_run = x < 0 || x > INT32_MAX? -1 : x; // rejected by mg_opt_check()
		}
		else if (c == 335) { // --gc-max-del
			int64_t x = mm_parse_num(o.arg);
			opt.gc_max_del = x < 0 || x > INT32_MAX? -1 : x; // rejected by mg_opt_check()
		}
		else if (c == 336) opt.gc_del_cap = atof(o.arg);     // --gc-del-cap
		else if (c == 337) opt.gc_mask_level = atof(o.arg);  // --gc-mask
		else if (c == 338) gpt.flag |= MG_G_SELF_OVLP;       // --ggs-self-ovlp
		else if (c == 342) gpt.flag |= MG_G_ENDS;            // --ggs-ends
		else if (c == 343) gpt.ggs_tip_dist = mm_parse_num(o.arg); // --ggs-end-dist
		else if (c == 344) gpt.ggs_tip_min = mm_parse_num(o.arg); // --ggs-end-min
		else if (c == 345) gpt.ggs_tip_max = mm_parse_num(o.arg); // --ggs-end-max
		else if (c == 346) gpt.ggs_tip_telo = mm_parse_num(o.arg); // --ggs-end-telo
		else if (c == 347) opt.gc_rescue = 1;                // --gc-rescue
		else if (c == 341) gpt.flag |= MG_G_NO_FROZEN;       // --no-frozen-idx
		else if (c == 357) gpt.flag |= MG_G_PIECES;          // --ggs-pieces
		else if (c == 348) gpt.ggs_piece_len = mm_parse_num(o.arg); // --ggs-piece-len
		else if (c == 349) gpt.ggs_cut_win = mm_parse_num(o.arg); // --ggs-cut-win
		else if (c == 350) gpt.ggs_cut_gap = mm_parse_num(o.arg); // --ggs-cut-gap
		else if (c == 351) gpt.ggs_cut_reach = mm_parse_num(o.arg); // --ggs-cut-reach
		else if (c == 352) gpt.ggs_cut_desert = mm_parse_num(o.arg); // --ggs-cut-desert
		else if (c == 353) gpt.ggs_cut_sv_mult = atof(o.arg); // --ggs-cut-sv
		else if (c == 354) gpt.ggs_cut_seg = mm_parse_num(o.arg); // --ggs-cut-seg
		else if (c == 355) { // --ggs-skip
			mg_skip_destroy((mg_skip_t*)ipt.skip);
			if ((ipt.skip = mg_skip_read(o.arg)) == 0) {
				fprintf(stderr, "[ERROR] failed to read the BED file '%s'\n", o.arg);
				return 1;
			}
		}
		else if (c == 401) mg_dbg_flag |= MG_DBG_NO_KALLOC;   // --no-kalloc
		else if (c == 402) mg_dbg_flag |= MG_DBG_QNAME;       // --dbg-qname
		else if (c == 403) mg_dbg_flag |= MG_DBG_LCHAIN;      // --dbg-lchain
		else if (c == 404) mg_dbg_flag |= MG_DBG_INSERT;      // --dbg-insert
		else if (c == 405) mg_dbg_flag |= MG_DBG_SHORTK;      // --dbg-shortk
		else if (c == 406) mg_dbg_flag |= MG_DBG_GC1;         // --dbg-gc1
		else if (c == 407) mg_dbg_flag |= MG_DBG_LC_PROF;     // --dbg-lc-prof
		else if (c == 408) mg_dbg_flag |= MG_DBG_MINIWFA;     // --dbg-mwf-long
		else if (c == 409) mg_dbg_flag |= MG_DBG_MWF_SEQ;     // --dbg-mwf-seq
		else if (c == 410) mg_gwfa_dump_prefix = o.arg;       // --dbg-gwfa-dump
		else if (c == 411) mg_gwfa_dump_min = mm_parse_num(o.arg); // --dbg-gwfa-min
		else if (c == 'U') {
			opt.occ_max1 = (int)mm_parse_num2(o.arg, &s);
			if (*s == ',') opt.occ_max1_cap = (int)mm_parse_num2(s + 1, &s);
		} else if (c == 'r') {
			opt.bw = (int)mm_parse_num2(o.arg, &s);
			if (*s == ',') opt.bw_long = (int)mm_parse_num2(s + 1, &s);
		} else if (c == 'n') {
			opt.min_gc_cnt = (int)mm_parse_num2(o.arg, &s);
			if (*s == ',') opt.min_lc_cnt = (int)mm_parse_num2(s + 1, &s);
		} else if (c == 'm') {
			opt.min_gc_score = (int)mm_parse_num2(o.arg, &s);
			if (*s == ',') opt.min_lc_score = (int)mm_parse_num2(s + 1, &s);
		} else if (c == 'o') {
			if (strcmp(o.arg, "-") != 0) {
				if (freopen(o.arg, "wb", stdout) == NULL) {
					fprintf(stderr, "[ERROR]\033[1;31m failed to write the output to file '%s'\033[0m\n", o.arg);
					exit(1);
				}
			}
		} else if (c == 306) { // --ggen
			if (o.arg) {
				if (strcmp(o.arg, "none") == 0) gpt.algo = MG_G_NONE;
				else if (strcmp(o.arg, "simple") == 0) gpt.algo = MG_G_GGSIMPLE;
				else {
					fprintf(stderr, "ERROR: unknown graph generation algorithm \"%s\"\n", o.arg);
					return 1;
				}
			} else gpt.algo = MG_G_GGSIMPLE;
		} else if (c == 302) { // --secondary
			yes_or_no(&opt.flag, MG_M_PRINT_2ND, o.longidx, o.arg, 1);
		} else if (c == 303) { // --ins-qovlp
			yes_or_no(&gpt.flag, MG_G_NO_QOVLP, o.longidx, o.arg, 1);
		} else if (c == 304) { // --heap-sort
			yes_or_no(&opt.flag, MG_M_HEAP_SORT, o.longidx, o.arg, 1);
		} else if (c == 305) { // --show-unmap
			yes_or_no(&opt.flag, MG_M_SHOW_UNMAP, o.longidx, o.arg, 1);
		} else if (c == 307) { // --rmq
			yes_or_no(&opt.flag, MG_M_RMQ, o.longidx, o.arg, 1);
		} else if (c == 325) { // --inv
			yes_or_no(&gpt.flag, MG_G_NO_INV, o.longidx, o.arg, 0);
		} else if (c == 300) { // --version
			puts(MG_VERSION);
			return 0;
		}
	}
	if (mg_opt_check(&ipt, &opt, &gpt) < 0)
		return 1;
	if (gpt.algo == MG_G_GGSIMPLE && !(opt.flag&MG_M_CIGAR))
		fprintf(stderr, "[WARNING]\033[1;31m it is recommended to add -c for graph generation\033[0m\n");
	if ((gpt.flag & MG_G_PIECES) && !(opt.flag&MG_M_CIGAR))
		fprintf(stderr, "[WARNING]\033[1;31m --ggs-pieces only acts with -c\033[0m\n");
	if (ipt.skip && gpt.algo == MG_G_NONE) {
		fprintf(stderr, "[ERROR] --ggs-skip only applies to graph generation\n");
		return 1;
	}

	if (argc == o.ind || fp_help == stdout) {
		fprintf(fp_help, "Usage: minigraph [options] <target.gfa> <query.fa> [...]\n");
		fprintf(fp_help, "Options:\n");
		fprintf(fp_help, "  Indexing:\n");
		fprintf(fp_help, "    -k INT       k-mer size (no larger than 28) [%d]\n", ipt.k);
		fprintf(fp_help, "    -w INT       minizer window size [%d]\n", ipt.w);
		fprintf(fp_help, "  Mapping:\n");
		fprintf(fp_help, "    -c           perform base alignment; RECOMMENDED\n");
		fprintf(fp_help, "    -f FLOAT     ignore top FLOAT fraction of repetitive minimizers [%g]\n", opt.occ_max1_frac);
		fprintf(fp_help, "    -U INT[,INT] choose the minimizer occurrence threshold within this interval [%d,%d]\n", opt.occ_max1, opt.occ_max1_cap);
		fprintf(fp_help, "    --q-occ-frac FLOAT\n");
		fprintf(fp_help, "                 ignore a query minimizer occurring in >FLOAT of query minimizers [%g]\n", opt.q_occ_frac);
		fprintf(fp_help, "    --q-anchor-max NUM\n");
		fprintf(fp_help, "                 ignore a minimizer whose query copies times graph copies exceed NUM; 0 for no limit [%lld]\n", (long long)opt.q_anchor_max);
		fprintf(fp_help, "    --lc-threads INT\n");
		fprintf(fp_help, "                 threads for chaining, bridging and (unless --no-par-align) base-aligning one query sequence; 0 for auto [%d]\n", opt.lc_threads);
		fprintf(fp_help, "    --gdp-drop INT\n");
		fprintf(fp_help, "                 compact bridging wavefronts to those that can reach the target, every INT steps; 0 to only stop when none can [%d]\n", opt.gdp_drop);
		fprintf(fp_help, "    --gdp-max-iter NUM\n");
		fprintf(fp_help, "                 give up aligning a gap with GWFA after NUM iterations and bridge it by the shortest path; 0 for no cap [%ld]\n", (long)opt.gdp_max_iter);
		fprintf(fp_help, "    --gdp-first NUM\n");
		fprintf(fp_help, "                 search each gap without pruning first, for at most NUM iterations (the best path, or none); only\n");
		fprintf(fp_help, "                 if that hits the cap, run the pruned search; 0 for off [%ld]\n", (long)opt.gdp_first);
		fprintf(fp_help, "    --gdp-lag-first\n");
		fprintf(fp_help, "                 needs --gdp-first and --gdp-drop: make the first search the default (lag-pruned) one, without\n");
		fprintf(fp_help, "                 --gdp-drop, so that --gdp-drop's search runs only on the gaps where it hits the --gdp-first cap\n");
		fprintf(fp_help, "    --par-align align the anchor gaps of one query in parallel; same output, more CPU [%s]\n", opt.par_align? "on" : "off");
		fprintf(fp_help, "    --no-par-align\n");
		fprintf(fp_help, "                 align the anchor gaps of a query serially; same output, least CPU and memory\n");
		fprintf(fp_help, "    --wfa-pen X,O1,E1[,O2,E2]\n");
		fprintf(fp_help, "                 base-alignment penalties: mismatch, then gap open/extend of the two affine pieces (match is 0);\n");
		fprintf(fp_help, "                 alignment time grows with their size [%d,%d,%d,%d,%d]\n", opt.wfa_x, opt.wfa_o1, opt.wfa_e1, opt.wfa_o2, opt.wfa_e2);
		fprintf(fp_help, "    --wfa-n-run NUM\n");
		fprintf(fp_help, "                 don't base-align an anchor gap whose target has a run of NUM or more N: the whole gap between the\n");
		fprintf(fp_help, "                 two anchors, any sequence in it that is not N included, is left unaligned (one deletion, one\n");
		fprintf(fp_help, "                 insertion), apart from the right anchor's k-mer. In graph generation, such a gap is aligned without\n");
		fprintf(fp_help, "                 its runs of NUM N instead if what is left and the query share at least 10%% of the 13-mers of one\n");
		fprintf(fp_help, "                 of them, and left unaligned otherwise; 0 for off [%d]\n", opt.wfa_n_run);
		fprintf(fp_help, "    -j FLOAT     expected sequence divergence [%g]\n", opt.div);
		fprintf(fp_help, "    -g NUM       stop chain enlongation if there are no minimizers in INT-bp [%d]\n", opt.max_gap);
		fprintf(fp_help, "    -F NUM       max fragment length (effective with -xsr or in the fragment mode) [%d]\n", opt.max_frag_len);
		fprintf(fp_help, "    -r NUM[,NUM] bandwidth for the two rounds of chaining [%d,%d]\n", opt.bw, opt.bw_long);
		fprintf(fp_help, "    -n INT[,INT] minimal number of minimizers on a graph/linear chain [%d,%d]\n", opt.min_gc_cnt, opt.min_lc_cnt);
		fprintf(fp_help, "    -m INT[,INT] minimal graph/linear chaining score [%d,%d]\n", opt.min_gc_score, opt.min_lc_score);
		fprintf(fp_help, "    -p FLOAT     min secondary-to-primary score ratio [%g]\n", opt.pri_ratio);
		fprintf(fp_help, "    -N INT       retain at most INT secondary mappings [%d]\n", opt.best_n);
		fprintf(fp_help, "    -D           skip self diagonal matches\n");
		fprintf(fp_help, "  Graph generation:\n");
		fprintf(fp_help, "    --ggen       perform incremental graph generation\n");
		fprintf(fp_help, "    -q INT       min mapping quality [%d]\n", gpt.min_mapq);
		fprintf(fp_help, "    -l NUM       min alignment length [%d]\n", gpt.min_map_len);
		fprintf(fp_help, "    -d NUM       min alignment length for depth calculation [%d]\n", gpt.min_depth_len);
		fprintf(fp_help, "    -L INT       min variant length [%d]\n", gpt.min_var_len);
		fprintf(fp_help, "    --call       call the graph path in each bubble and output BED\n");
		fprintf(fp_help, "    --gc-max-del NUM\n");
		fprintf(fp_help, "                 graph chaining: link two chains that touch or overlap on the query (a deletion with\n");
		fprintf(fp_help, "                 breakpoint homology) when their graph and query distances differ by up to NUM bp; no\n");
		fprintf(fp_help, "                 effect up to the second -r value, which still bounds the graph search [%d]\n", opt.gc_max_del);
		fprintf(fp_help, "    --gc-del-cap FLOAT\n");
		fprintf(fp_help, "                 graph chaining: cap the linear gap cost of a link between two such chains at FLOAT;\n");
		fprintf(fp_help, "                 negative to disable [%g]\n", opt.gc_del_cap);
		fprintf(fp_help, "    --gc-mask FLOAT\n");
		fprintf(fp_help, "                 graph chaining: max overlap between two linked chains, on the query and, within one\n");
		fprintf(fp_help, "                 segment, on the graph, as a fraction of the shorter chain; negative for -M [%g]\n", opt.gc_mask_level);
		fprintf(fp_help, "    --gc-rescue  graph chaining: keep a linear chain that overlaps no primary chain on the query, where\n");
		fprintf(fp_help, "                 it is lost to a link that costs more than it scores, or with a chain that spans a\n");
		fprintf(fp_help, "                 stronger one (the flanks of a rearrangement)\n");
		fprintf(fp_help, "    --ggs-self-ovlp\n");
		fprintf(fp_help, "                 with -c, insert a variant even where its own chain passes the graph twice (a copy\n");
		fprintf(fp_help, "                 gain); the two passes may add near-identical alleles to one bubble\n");
		fprintf(fp_help, "    --ggs-cnv    --gc-max-del 300000 --gc-del-cap 10000 --gc-mask 0.95 --ggs-self-ovlp, for graph\n");
		fprintf(fp_help, "                 generation with -c, not for mapping; explicit --gc-* options override it\n");
		fprintf(fp_help, "    --ggs-ends   with -c, add a query's overhang near a chromosome end of the graph as a tip attached\n");
		fprintf(fp_help, "                 at one side (an end event); the query end must be telomeric (see --ggs-end-telo)\n");
		fprintf(fp_help, "    --ggs-end-dist NUM\n");
		fprintf(fp_help, "                 end events: max distance from the attachment to the graph's chromosome end [%d]\n", gpt.ggs_tip_dist);
		fprintf(fp_help, "    --ggs-end-min NUM\n");
		fprintf(fp_help, "                 end events: min overhang length, not counting the telomeric run at the query end [%d]\n", gpt.ggs_tip_min);
		fprintf(fp_help, "    --ggs-end-max NUM\n");
		fprintf(fp_help, "                 end events: max overhang length [%d]\n", gpt.ggs_tip_max);
		fprintf(fp_help, "    --ggs-end-telo NUM\n");
		fprintf(fp_help, "                 end events: the query's outer NUM bp must be at least half TTAGGG repeats (CCCTAA\n");
		fprintf(fp_help, "                 at its start); 0 to not check [%d]\n", gpt.ggs_tip_telo);
		fprintf(fp_help, "    --no-frozen-idx\n");
		fprintf(fp_help, "                 re-index the whole graph for every input file; by default, the connected components\n");
		fprintf(fp_help, "                 (chromosomes) no input file has changed are indexed once.  Same output either way\n");
		fprintf(fp_help, "    --ggs-pieces with -c, map each contig of at least 1.5x --ggs-piece-len as pieces, in parallel, cut\n");
		fprintf(fp_help, "                 only where the contig is colinear with the reference (see --ggs-cut-win)\n");
		fprintf(fp_help, "    --ggs-piece-len NUM\n");
		fprintf(fp_help, "                 query pieces: target piece length [%d]\n", gpt.ggs_piece_len);
		fprintf(fp_help, "    --ggs-cut-win NUM\n");
		fprintf(fp_help, "                 query pieces: every graph-unique minimizer within NUM bp of a cut is on one reference\n");
		fprintf(fp_help, "                 sequence and strand, in line with the cut to under -L bp [%d]\n", gpt.ggs_cut_win);
		fprintf(fp_help, "    --ggs-cut-gap NUM\n");
		fprintf(fp_help, "                 query pieces: and no more than NUM bp apart [%d]\n", gpt.ggs_cut_gap);
		fprintf(fp_help, "    --ggs-cut-reach NUM\n");
		fprintf(fp_help, "                 query pieces: look for SVs of the query up to NUM bp from a cut [%d]\n", gpt.ggs_cut_reach);
		fprintf(fp_help, "    --ggs-cut-sv FLOAT\n");
		fprintf(fp_help, "                 query pieces: an SV of size S (a jump of the diagonal between colinear blocks) must be\n");
		fprintf(fp_help, "                 at least FLOAT*S + --ggs-cut-win bp from a cut [%g]\n", gpt.ggs_cut_sv_mult);
		fprintf(fp_help, "    --ggs-cut-desert NUM\n");
		fprintf(fp_help, "                 query pieces: and so must a stretch of over NUM bp without colinear blocks (a\n");
		fprintf(fp_help, "                 centromere, satellite or segdup cluster), with S its length [%d]\n", gpt.ggs_cut_desert);
		fprintf(fp_help, "    --ggs-cut-seg NUM\n");
		fprintf(fp_help, "                 query pieces: a cut is at least NUM bp from the ends of its graph segment [%d]\n", gpt.ggs_cut_seg);
		fprintf(fp_help, "    --ggs-skip FILE\n");
		fprintf(fp_help, "                 leave the reference intervals in BED FILE, such as centromeric satellite arrays, out of\n");
		fprintf(fp_help, "                 mapping: queries add no events inside them, nor are chained or aligned through them [none]\n");
		fprintf(fp_help, "  Input/output:\n");
		fprintf(fp_help, "    -t INT       number of threads [%d]\n", n_threads);
		fprintf(fp_help, "    -o FILE      output mappings to FILE [stdout]\n");
		fprintf(fp_help, "    -K NUM       minibatch size for mapping [500M]\n");
		fprintf(fp_help, "    -S           output linear chains in * sName sLen nMz div sStart sEnd qStart qEnd\n");
		fprintf(fp_help, "    --vc         output in the vertex coordinate\n");
		fprintf(fp_help, "  Preset:\n");
		fprintf(fp_help, "    -x STR       preset []\n");
		fprintf(fp_help, "                 - lr: noisy long read mapping (the default)\n");
		fprintf(fp_help, "                 - asm: asm-to-ref mapping\n");
		fprintf(fp_help, "                 - sr: short reads\n");
		fprintf(fp_help, "                 - ggs: incremental graph generation\n");
		return fp_help == stdout? 0 : 1;
	}

	g = gfa_read(argv[o.ind]);
	if (g == 0) {
		fprintf(stderr, "[ERROR] failed to load the graph from file '%s'\n", argv[o.ind]);
		return 1;
	} else if (mg_verbose >= 3) {
		fprintf(stderr, "[M::%s::%.3f*%.2f] loaded the graph from \"%s\"\n", __func__, realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), argv[o.ind]);
	}

	if (gpt.algo == MG_G_NONE && !(gpt.flag & MG_G_CALL)) {
		ret = mg_map_files(g, argc - (o.ind + 1), (const char**)&argv[o.ind + 1], &ipt, &opt, n_threads);
	} else {
		if (gpt.flag & MG_G_CALL) gfa_sort_ref_arc(g);
		ret = mg_ggen(g, argc - (o.ind + 1), (const char**)&argv[o.ind + 1], &ipt, &opt, &gpt, n_threads);
	}

	if ((gpt.algo != MG_G_NONE || (opt.flag & MG_M_CAL_COV)) && !(gpt.flag & MG_G_CALL))
		gfa_print(g, stdout, 0);
	gfa_destroy(g);
	mg_skip_destroy((mg_skip_t*)ipt.skip);

	if (fflush(stdout) == EOF) {
		fprintf(stderr, "[ERROR] failed to write the results\n");
		exit(EXIT_FAILURE);
	}

	if (mg_verbose >= 3) {
		fprintf(stderr, "[M::%s] Version: %s\n", __func__, MG_VERSION);
		fprintf(stderr, "[M::%s] CMD:", __func__);
		for (i = 0; i < argc; ++i)
			fprintf(stderr, " %s", argv[i]);
		fprintf(stderr, "\n[M::%s] Real time: %.3f sec; CPU: %.3f sec; Peak RSS: %.3f GB\n", __func__, realtime() - mg_realtime0, cputime(), peakrss() / 1024.0 / 1024.0 / 1024.0);
	}
	return !!ret;
}
