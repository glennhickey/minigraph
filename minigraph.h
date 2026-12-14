#ifndef MINIGRAPH_H
#define MINIGRAPH_H

#include <stdint.h>
#include "gfa.h"

#define MG_VERSION "0.21-r606"

#define MG_M_SPLICE       0x10
#define MG_M_SR           0x20
#define MG_M_FRAG_MODE    0x40
#define MG_M_FRAG_MERGE   0x80
#define MG_M_FOR_ONLY     0x100
#define MG_M_REV_ONLY     0x200
#define MG_M_HEAP_SORT    0x400
#define MG_M_VERTEX_COOR  0x800
#define MG_M_ALL_CHAINS   0x1000
#define MG_M_PRINT_2ND    0x2000
#define MG_M_CAL_COV      0x4000
#define MG_M_RMQ          0x8000
#define MG_M_COPY_COMMENT 0x10000
#define MG_M_INDEPEND_SEG 0x20000
#define MG_M_NO_QUAL      0x40000
#define MG_M_2_IO_THREADS 0x80000
#define MG_M_SHOW_UNMAP   0x100000
#define MG_M_NO_COMP_PATH 0x200000
#define MG_M_NO_DIAG      0x400000
#define MG_M_WRITE_LCHAIN 0x800000
#define MG_M_WRITE_MZ     0x1000000
#define MG_M_SKIP_GCHECK  0x2000000
#define MG_M_CIGAR        0x4000000
#define MG_M_NO_DS        0x8000000
#define MG_M_GDP_LAG_FIRST 0x10000000 // --gdp-lag-first: the first bridging search is the lag-pruned one, without --gdp-drop
#define MG_M_GGEN         0x20000000 // set by graph generation, not an option: --wfa-n-run aligns a gap without its N runs there

#define MG_G_NONE         0
#define MG_G_GGSIMPLE     1

#define MG_G_NO_QOVLP     0x1
#define MG_G_CAL_COV      0x2
#define MG_G_NO_INV       0x4
#define MG_G_CALL         0x8
#define MG_G_SELF_OVLP    0x10
#define MG_G_ENDS         0x20 // with -c, add a query's overhang past a reference chromosome end as a one-sided tip (an end event)
#define MG_G_PIECES       0x40 // with -c, map a long contig as pieces cut at clean anchors, in parallel
#define MG_G_NO_FROZEN    0x80 // re-index the whole graph for every input file, rather than only what graph generation can change

typedef struct { uint64_t x, y; } mg128_t;
typedef struct { size_t n, m; mg128_t *a; } mg128_v;
typedef struct { int32_t n, m; uint32_t *a; } mg32_v;
typedef struct { int32_t n, m; uint64_t *a; } mg64_v;

typedef struct mg_skip_s mg_skip_t; // reference intervals graph generation leaves out of mapping (--ggs-skip)

typedef struct {
	int w, k;
	int bucket_bits;
	const mg_skip_t *skip; // if set, the index's hits in these reference intervals are not used (see mg_skip_read())
} mg_idxopt_t;

typedef struct {
	uint64_t flag;
	int64_t mini_batch_size;
	int seed;
	int max_qlen;
	int pe_ori;
	int occ_max1, occ_max1_cap;
	float occ_max1_frac;
	float q_occ_frac;
	int64_t q_anchor_max; // a minimizer with more anchors than this (query copies x graph copies) is repetitive; 0 for no limit
	int bw, bw_long;
	int rmq_size_cap;
	int rmq_rescue_size;
	float rmq_rescue_ratio;
	int max_gap_pre, max_gap, max_gap_ref, max_frag_len;
	float div;
	float chn_pen_gap, chn_pen_skip;
	int max_lc_skip, max_lc_iter, max_gc_skip;
	int min_lc_cnt, min_lc_score;
	int min_gc_cnt, min_gc_score;
	int gdp_max_ed, gdp_drop, par_align, lc_max_trim, lc_max_occ;
	int64_t gdp_max_iter; // bridging: GWFA gives up on a gap after this many iterations (then shortest-k bridges it); 0 for no cap
	int64_t gdp_first;    // bridging: if > 0, search without pruning first for at most this many iterations; the pruned search only if it hits that cap
	float mask_level;
	int gc_max_del;      // graph chaining: allow a link between chains that touch or overlap on the query up to this length difference; <= bw_long has no effect
	float gc_del_cap;    // graph chaining: cap the linear gap cost of such a link; negative to disable
	float gc_mask_level; // graph chaining: overlap allowed between linked chains; negative to use mask_level
	int gc_rescue;       // graph chaining: keep the linear chains that it loses although they overlap no primary chain on the query
	int sub_diff;
	int best_n;
	float pri_ratio;
	int ref_bonus;
	int64_t cap_kalloc;
	int min_cov_mapq, min_cov_blen;
	int lc_threads; // 0 for auto: # threads for chaining, bridging and (with par_align) base-aligning one query sequence
	int wfa_x, wfa_o1, wfa_e1, wfa_o2, wfa_e2; // base-alignment (-c) penalties: mismatch and the two affine gap pieces
	int wfa_n_run; // base alignment (-c): a gap whose target has a run of at least this many N is deleted and inserted whole in mapping, aligned without its runs of that many N in graph generation; 0 for off
} mg_mapopt_t;

typedef struct {
	uint64_t flag;
	int algo;
	int min_mapq;
	int min_map_len, min_depth_len;
	int min_var_len, match_pen;
	// parameters specific to ggsimple/ggs
	int ggs_shrink_pen;
	int ggs_min_end_cnt;
	float ggs_min_end_frac;
	int ggs_tip_dist;    // end events: the attachment must be within this many bp of the reference chromosome end
	int ggs_tip_min;     // end events: min overhang length beyond the query's telomere repeat
	int ggs_tip_max;     // end events: max overhang length
	int ggs_tip_telo;    // end events: the query end must be telomeric over this many outer bp; 0 to not check
	int ggs_piece_len;   // query pieces: target piece length; contigs under 1.5x this are not cut
	int ggs_cut_win;     // query pieces: every graph-unique anchor within this many bp of a cut is colinear with it
	int ggs_cut_gap;     // query pieces: max gap between those anchors
	int ggs_cut_reach;    // query pieces: SVs are looked for this far from a cut; each must be ggs_cut_sv_mult x its size + ggs_cut_win away
	float ggs_cut_sv_mult;
	int ggs_cut_desert;//   ... and so must a stretch of this many bp or more without colinear anchors
	int ggs_cut_seg;     // query pieces: the cut anchor is at least this many bp from the ends of its segment
	// scoring for SW check
	float ggs_max_iden, ggs_min_inv_iden;
} mg_ggopt_t;

typedef struct mg_idx_s {
	const gfa_t *g;
	gfa_edseq_t *es;
	int32_t b, w, k, flag, n_seg;
	mg64_v occ; // occ.a[c] is the number of distinct minimizers occurring c times
	struct mg_idx_bucket_s *B; // index (hidden)
	// graph generation: the segments graph generation has not touched are indexed once, in *fz (see
	// mg_frz_init()); B indexes the rest, and occ counts both together
	const struct mg_idx_s *fz;
	struct mg_skipm_s *sm; // --ggs-skip: which of the hits of this index and of *fz mapping leaves out; owned
} mg_idx_t;

typedef struct {
	int32_t off, cnt:31, inner_pre:1;
	uint32_t v;
	int32_t rs, re, qs, qe;
	int32_t score, dist_pre;
	uint32_t hash_pre;
} mg_lchain_t;

typedef struct {
	int32_t off, cnt;
	uint32_t v;
	int32_t score;
	int32_t ed;
} mg_llchain_t;

typedef struct {
	int32_t n_cigar, mlen, blen, aplen, ss, ee; // ss: start on the start vertex; ee: end on the end vertex
	uint64_t cigar[];
} mg_cigar_t;

typedef struct {
	int32_t len, n_off, *off;
	char *ds;
} mg_ds_t;

typedef struct {
	int32_t id, parent;
	int32_t off, cnt;
	int32_t n_anchor, score;
	int32_t qs, qe;
	int32_t plen, ps, pe;
	int32_t blen, mlen;
	float div;
	uint32_t hash;
	int32_t subsc, n_sub;
	uint32_t mapq:8, flt:1, dummy:23;
	mg_cigar_t *p;
	mg_ds_t ds;
} mg_gchain_t;

typedef struct {
	void *km;
	int32_t n_gc, n_lc, n_a, rep_len;
	mg_gchain_t *gc;
	mg_llchain_t *lc;
	mg128_t *a; // minimizer positions; see comments above mg_update_anchors() for details
} mg_gchains_t;

typedef struct mg_tbuf_s mg_tbuf_t;

extern int mg_verbose, mg_dbg_flag;
extern double mg_realtime0;

#ifdef __cplusplus
extern "C" {
#endif

// options
int mg_opt_set(const char *preset, mg_idxopt_t *io, mg_mapopt_t *mo, mg_ggopt_t *go);
int mg_opt_check(const mg_idxopt_t *io, const mg_mapopt_t *mo, const mg_ggopt_t *go);
void mg_opt_update(const mg_idx_t *gi, mg_mapopt_t *mo, mg_ggopt_t *go);

// index operations
mg_idx_t *mg_index(gfa_t *g, const mg_idxopt_t *io, int n_threads, mg_mapopt_t *mo); // combine mg_index_core() and mg_opt_update()
mg_skip_t *mg_skip_read(const char *fn); // a BED of reference intervals (name, start, end); 0 on error
void mg_skip_destroy(mg_skip_t *sk);
void mg_idx_destroy(mg_idx_t *gi);

// mapping
mg_tbuf_t *mg_tbuf_init(void);
void mg_tbuf_destroy(mg_tbuf_t *b);
mg_gchains_t *mg_map(const mg_idx_t *gi, int qlen, const char *seq, mg_tbuf_t *b, const mg_mapopt_t *opt, const char *qname);
void mg_map_frag(const mg_idx_t *gi, int n_segs, const int *qlens, const char **seqs, mg_gchains_t **gcs, mg_tbuf_t *b, const mg_mapopt_t *opt, const char *qname);
void mg_tbuf_set_par(mg_tbuf_t *b, int n_threads, volatile int64_t *rem_len); // enable intra-sequence parallel chaining

// high-level mapping APIs
int mg_map_files(gfa_t *g, int n_fn, const char **fn, const mg_idxopt_t *ipt, const mg_mapopt_t *opt0, int n_threads);

// graph generation
int mg_ggen(gfa_t *g, int32_t n_fn, const char **fn, const mg_idxopt_t *ipt, const mg_mapopt_t *opt0, const mg_ggopt_t *go, int n_threads);

#ifdef __cplusplus
}
#endif

#endif
