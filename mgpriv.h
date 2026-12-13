#ifndef MGPRIV_H
#define MGPRIV_H

#include <stdlib.h>
#include "minigraph.h"

#define MG_DBG_NO_KALLOC   0x1
#define MG_DBG_QNAME       0x2
#define MG_DBG_SEED        0x4
#define MG_DBG_LCHAIN      0x8
#define MG_DBG_INSERT      0x10
#define MG_DBG_SHORTK      0x20
#define MG_DBG_GC1         0x40
#define MG_DBG_LC_PROF     0x80
#define MG_DBG_MINIWFA     0x100
#define MG_DBG_MWF_SEQ     0x200

#define MG_SEED_IGNORE     (1ULL<<41)
#define MG_SEED_TANDEM     (1ULL<<42)
#define MG_SEED_FIXED      (1ULL<<43)

#define MG_MAX_SEG        255
#define MG_SEED_SEG_SHIFT  48
#define MG_SEED_SEG_MASK   (0xffULL<<(MG_SEED_SEG_SHIFT))
#define mg_seg_id(a) ((int32_t)(((a).y&MG_SEED_SEG_MASK) >> MG_SEED_SEG_SHIFT))

#define MG_SEED_OCC_SHIFT  56

#define MG_MAX_SHORT_K  15

typedef struct mg_skipm_s { // what --ggs-skip leaves out, on one version of the graph: see mg_skipm_init()
	uint8_t *mark; // per segment: 0 kept, 1 left out, 2 a reference segment that an interval cuts
	int32_t n_sseq;
	int32_t *n_iv; // per stable name: number of intervals on it
	uint64_t **iv; // per stable name: its intervals, as st<<32|en, sorted and merged
} mg_skipm_t;

static inline int32_t mg_skipm_first(const uint64_t *iv, int32_t n, int32_t pos) // the first interval ending after pos, or n
{
	int32_t l = 0, r = n;
	while (l < r) {
		int32_t m = (l + r) / 2;
		if ((int32_t)(uint32_t)iv[m] <= pos) l = m + 1;
		else r = m;
	}
	return l;
}

static inline int mg_skipm_hit(const mg_skipm_t *sm, const gfa_t *g, uint64_t r) // is index hit r (segment<<32 | pos<<1 | strand) left out?
{
	const gfa_seg_t *s;
	int32_t pos, l, n;
	if (sm->mark[r>>32] != 2) return sm->mark[r>>32];
	s = &g->seg[r>>32];
	pos = s->soff + (int32_t)((uint32_t)r>>1); // the minimizer's last base
	n = sm->n_iv[s->snid];
	l = mg_skipm_first(sm->iv[s->snid], n, pos);
	return l < n && (int32_t)(sm->iv[s->snid][l]>>32) <= pos;
}

#ifndef KSTRING_T
#define KSTRING_T kstring_t
typedef struct __kstring_t {
	unsigned l, m;
	char *s;
} kstring_t;
#endif

// shortest path
typedef struct {
	// input
	uint32_t v;
	int32_t target_dist;
	uint32_t target_hash;
	uint32_t meta:30, check_hash:1, inner:1;
	int32_t qlen;
	// output
	uint32_t n_path:31, is_0:1;
	int32_t path_end;
	int32_t dist;
	uint32_t hash;
} mg_path_dst_t;

typedef struct {
	uint32_t v, d;
	int32_t pre;
} mg_pathv_t;

typedef struct { // mg_shortest_k() takes destination vertex v out of the heap, as its pop-th vertex: see mg_shortest_k_rec()
	uint32_t v, hash;
	int32_t dist, pop, is_0;
} mg_sk_event_t;

typedef struct {
	void *km; // arena of a[]
	int32_t n, m, fail;
	mg_sk_event_t *a;
} mg_sk_rec_t;

#ifdef __cplusplus
extern "C" {
#endif

static inline float mg_log2(float x) // NB: this doesn't work when x<2
{
	union { float f; uint32_t i; } z = { x };
	float log_2 = ((z.i >> 23) & 255) - 128;
	z.i &= ~(255 << 23);
	z.i += 127 << 23;
	log_2 += (-0.34484843f * z.f + 2.02466578f) * z.f - 0.67487759f;
	return log_2;
}

extern unsigned char seq_nt4_table[256];

extern char *mg_gwfa_dump_prefix; // --dbg-gwfa-dump: see gchain1.c
extern int64_t mg_gwfa_dump_min;
extern int32_t mg_gwfa_dump_fi;
void mg_gwfa_dump_graph(const gfa_t *g);

void mg_sketch(void *km, const char *str, int len, int w, int k, uint32_t rid, mg128_v *p);
void mg_sketch_part(void *km, const char *str, int64_t len, int w, int k, uint32_t rid, int64_t st, int64_t en, mg128_v *p, mg128_v *tmp);
int mg_sketch_par(void *km, const char *str, int len, int w, int k, uint32_t rid, mg128_v *p, int n_threads); // as mg_sketch(); returns the chunks scanned twice

void *mg_idx_a2h(void *km, int32_t n_a, mg128_t *a, int suflen, uint64_t **q_, int32_t *n_);
const uint64_t *mg_idx_hget(const void *h_, const uint64_t *q, int suflen, uint64_t minier, int *n);
void mg_idx_hfree(void *h_);

// With a frozen index (gi->fz set; see mg_index_frz()), mg_idx_get() returns only gi's own hits: a
// minimizer's hits are those of mg_idx_get(gi) and mg_idx_get(gi->fz) together, which
// mg_idx_merge() puts back in one sorted list.  gi->occ already counts both.
const uint64_t *mg_idx_get(const mg_idx_t *gi, uint64_t minier, int *n);
void mg_idx_prefetch(const mg_idx_t *gi, uint64_t minier); // ahead of mg_idx_get(gi, minier), to overlap the cache misses of lookups; a hint only
void mg_idx_merge(const uint64_t *fr, int32_t n_fr, const uint64_t *r, int32_t n_r, uint64_t *out);
void mg_idx_cal_quantile(const mg_idx_t *gi, int32_t m, float f[], int32_t q[]);

// the part of the index graph generation does not rebuild for every input file
typedef struct mg_frz_s mg_frz_t;
mg_frz_t *mg_frz_init(gfa_t *g, const mg_idxopt_t *io, int n_threads);
int mg_frz_update(mg_frz_t *fz, const gfa_t *g, int n_threads);
void mg_frz_destroy(mg_frz_t *fz);
// the index of g: fz's frozen index, and fz's index of the other segments, built, or brought up to date given
// old2new, gfa_augment()'s map from the graph of the last call.  fz owns it.
mg_idx_t *mg_index_frz(gfa_t *g, const mg_idxopt_t *io, int n_threads, mg_mapopt_t *mo, mg_frz_t *fz, const int32_t *old2new);

void mg_tbuf_set_dbg_off(mg_tbuf_t *b, int32_t off); // --dbg-qname: the query is a piece of its contig, starting at off

uint64_t *mg_chain_backtrack(void *km, int64_t n, const int32_t *f, const int64_t *p, int32_t *v, int32_t *t, int32_t min_cnt, int32_t min_sc, int32_t max_drop,
							 int32_t extra_u, int32_t *n_u_, int32_t *n_v_);
mg128_t *mg_lchain_dp(int max_dist_x, int max_dist_y, int bw, int max_skip, int max_iter, int min_cnt, int min_sc, float chn_pen_gap, float chn_pen_skip,
					  int is_cdna, int n_seg, int64_t n, mg128_t *a, int *n_u_, uint64_t **_u, void *km);
typedef struct { // --dbg-qname: the last mg_lchain_rmq() on a thread
	int64_t n_grp, n_max; // runs it was cut into, anchors in the longest
	double t_fill, t_bt;  // wall time of the DP, and of the backtracking and compaction after it
} mg_lc_stat_t;
extern __thread mg_lc_stat_t mg_lc_stat;
mg128_t *mg_lchain_rmq(int max_dist, int max_dist_inner, int bw, int max_chn_skip, int cap_rmq_size, int min_cnt, int min_sc, float chn_pen_gap, float chn_pen_skip,
					   int64_t n, mg128_t *a, int *n_u_, uint64_t **_u, void *km, int n_threads);
mg_lchain_t *mg_lchain_gen(void *km, uint32_t hash, int qlen, int n_u, uint64_t *u, mg128_t *a);
void mg_update_anchors(int32_t n_a, mg128_t *a, int32_t n, const int32_t *mini_pos);

mg_pathv_t *mg_shortest_k(void *km0, const gfa_t *g, uint32_t src, int32_t n_dst, mg_path_dst_t *dst, int32_t max_dist, int32_t max_k, int32_t *n_pathv);
typedef struct { // --gc-rescue: what the selection of chains after mg_gchain1_dp() goes by
	float mask_level, pri_ratio;
	int32_t min_diff, best_n, min_gc_cnt, min_gc_score;
} mg_gc_rescue_t;
void mg_shortest_k_rec(void *km0, const gfa_t *g, uint32_t src, int32_t n_dst, mg_path_dst_t *dst, int32_t max_dist, int32_t max_k, mg_sk_rec_t *rec);
void mg_shortest_k_replay(void *km, int32_t n_dst, mg_path_dst_t *dst, int32_t max_k, int32_t n_ev, const mg_sk_event_t *ev);
typedef struct { // --dbg-qname: what the last mg_gchain1_dp() call on a thread did
	int32_t n_lc, n_ext, nt, n_serial;
	double rt;         // wall time of the DP loop, from the start
	double t_spec;     // wall time the DP waited for searches ahead of it
	double cpu_spec;   // CPU time of those searches
	double cpu_serial; // CPU time of the searches the DP made itself (n_serial of them)
	double cpu_max;    // CPU time of the longest search, ahead or by the DP
	int32_t n_src;     // vertices the searches start from
	double cpu_src;    // sum over those vertices of the CPU time of the longest search from each
	int64_t n_spec, n_miss;      // lchains searched ahead of the DP, and of those, the ones the DP searched again
	int64_t dst_spec, dst_dp;    // for the lchains searched ahead: the candidates of those searches, and of the DP's
} mg_gc1_stat_t;
extern __thread mg_gc1_stat_t mg_gc1_stat;
int32_t mg_gchain1_dp(void *km, const gfa_t *g, int32_t *n_lc_, mg_lchain_t *lc, int32_t qlen, int32_t max_dist_g, int32_t max_dist_q, int32_t bw, int32_t max_skip,
					  int32_t ref_bonus, float chn_pen_gap, float chn_pen_skip, float mask_level, int32_t max_del, float del_cap, const mg128_t *an, uint64_t **u_,
					  const mg_gc_rescue_t *rescue, int n_threads);
mg_skipm_t *mg_skipm_init(const gfa_t *g, const mg_skip_t *sk);
void mg_skipm_destroy(mg_skipm_t *sm);

mg_gchains_t *mg_gchain_gen(void *km_dst, void *km, const gfa_t *g, const gfa_edseq_t *es, int32_t n_u, const uint64_t *u,
							mg_lchain_t *lc, const mg128_t *a, uint32_t hash, int32_t min_gc_cnt, int32_t min_gc_score,
							int32_t gdp_max_ed, int32_t gdp_drop, int64_t gdp_max_iter, int64_t gdp_first, int gdp_first_lag, int32_t n_seg, const char *qseq, int n_threads);
void mg_gchain_cigar(void *km, const gfa_t *g, const gfa_edseq_t *es, const char *qseq, mg_gchains_t *gt, const char *qname, const mg_mapopt_t *mo, int n_threads);
void mg_gchain_gen_ds(void *km, const gfa_t *g, const gfa_edseq_t *es, const char *qseq, mg_gchains_t *gt);
void mg_gchain_free(mg_gchains_t *gs);

uint32_t *lv_ed_unified(void *km, int32_t tl, const char *ts, int32_t ql, const char *qs, int32_t is_ext, int32_t *score, int32_t *t_endl, int32_t *q_endl, int32_t *n_cigar);

void mg_gchain_restore_order(void *km, mg_gchains_t *gcs);
void mg_gchain_restore_offset(mg_gchains_t *gcs);
void mg_gchain_sort_by_score(void *km, mg_gchains_t *gcs);
void mg_gchain_set_parent(void *km, float mask_level, int n, mg_gchain_t *r, int sub_diff, int hard_mask_level);
int mg_gchain_flt_sub(float pri_ratio, int min_diff, int best_n, int n, mg_gchain_t *r);
void mg_gchain_drop_flt(void *km, mg_gchains_t *gcs);
void mg_gchain_set_mapq(void *km, mg_gchains_t *gcs, int qlen, int max_mini, int min_gc_score);

void mg_cov_map(const gfa_t *g, const mg_gchains_t *gt, int32_t min_mapq, int32_t min_blen, double *c_seg, double *c_link, const char *qname);
void mg_cov_asm(const gfa_t *g, int32_t n_seq, mg_gchains_t *const *gcs, int32_t min_mapq, int32_t min_blen, double *cov_seg, double *cov_link);

void mg_print_lchain(FILE *fp, const mg_idx_t *gi, int n_lc0, const mg_lchain_t *lc, const mg128_t *a, const char *qname);
void mg_write_gaf(kstring_t *s, const gfa_t *g, const mg_gchains_t *gs, int32_t n_seg, const int32_t *qlens, const char *qname, uint64_t flag, void *km);

void mg_sprintf_lite(kstring_t *s, const char *fmt, ...);
void mg_sprintf_km(void *km, kstring_t *s, const char *fmt, ...);
void mg_str_write(void *km, kstring_t *s, int32_t len, char *str);
void mg_str_reserve(void *km, kstring_t *s, int32_t len);

void radix_sort_128x(mg128_t *beg, mg128_t *end);
void radix_sort_128x_par(mg128_t *beg, mg128_t *end, int n_threads); // the same order as radix_sort_128x()
void radix_sort_gfa64(uint64_t *beg, uint64_t *end);
uint32_t ks_ksmall_uint32_t(size_t n, uint32_t arr[], size_t kk);

#ifdef __cplusplus
}
#endif

#endif
