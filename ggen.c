#include <stdlib.h>
#include <string.h>
#include <assert.h>
#include <ctype.h>
#include <pthread.h>
#if defined(__linux__) && defined(__GLIBC__)
#include <malloc.h>
#endif
#include "kthread.h"
#include "kalloc.h"
#include "sys.h"
#include "bseq.h"
#include "ggen.h"
#include "mgpriv.h"
#include "gfa-priv.h"

typedef struct {
	int n_seq;
	mg_bseq1_t *seq;
	mg_gchains_t **gcs;
} maprst_t;

typedef struct {
	const char *fn;
	maprst_t *r;
	pthread_mutex_t mtx;
	pthread_cond_t cv;
	int go;
} ggen_load_t;

static void ggen_load_init(ggen_load_t *p)
{
	memset(p, 0, sizeof(*p));
	pthread_mutex_init(&p->mtx, 0);
	pthread_cond_init(&p->cv, 0);
}

static void ggen_load_destroy(ggen_load_t *p)
{
	pthread_mutex_destroy(&p->mtx);
	pthread_cond_destroy(&p->cv);
}

static void ggen_load_wake(ggen_load_t *p)
{
	if (p == 0) return;
	pthread_mutex_lock(&p->mtx);
	p->go = 1;
	pthread_cond_signal(&p->cv);
	pthread_mutex_unlock(&p->mtx);
}

typedef struct {
	const mg_mapopt_t *opt;
	const mg_idx_t *gi;
	mg_tbuf_t **buf;
	maprst_t *r;
	uint64_t *ord; // sequence indices sorted by length in the descending order
	int32_t *off;  // --dbg-qname: where each sequence starts on its contig, if it is a piece of one
	volatile int64_t rem_len; // total length of the sequences not mapped yet; for intra-sequence parallel chaining
	int64_t preload_thresh;
	ggen_load_t *ld;
	volatile int ld_woke;
} step_t;

static void worker_for(void *_data, long i, int tid) // kt_for() callback
{
    step_t *s = (step_t*)_data;
	i = (int32_t)s->ord[i];
	if (mg_dbg_flag & MG_DBG_QNAME) {
		fprintf(stderr, "QR\t%s:%d-%d\t%d\t%d\t%.3f\n", s->r->seq[i].name, s->off[i], s->off[i] + s->r->seq[i].l_seq, tid, s->r->seq[i].l_seq,
				realtime() - mg_realtime0);
		mg_tbuf_set_dbg_off(s->buf[tid], s->off[i]);
	}
	if ((s->opt->flag & MG_M_SKIP_GCHECK) == 0 && mg_verbose >= 2) {
		if (gfa_sseq_get(s->gi->g, s->r->seq[i].name) >= 0)
			fprintf(stderr, "[W::%s] stable sequence \"%s\" already present in the graph. This will lead to inconsistent rGFA.\n",
					__func__, s->r->seq[i].name);
	}
	s->r->gcs[i] = mg_map(s->gi, s->r->seq[i].l_seq, s->r->seq[i].seq, s->buf[tid], s->opt, s->r->seq[i].name);
	if (__sync_sub_and_fetch(&s->rem_len, (int64_t)s->r->seq[i].l_seq) <= s->preload_thresh
		&& s->ld && !__atomic_load_n(&s->ld_woke, __ATOMIC_RELAXED)
		&& __sync_bool_compare_and_swap(&s->ld_woke, 0, 1))
		ggen_load_wake(s->ld);
}

static maprst_t *ggen_load(const char *fn)
{
	mg_bseq_file_t *fp;
	maprst_t *r;
	int i;

	fp = mg_bseq_open(fn);
	if (fp == 0) return 0;

	KCALLOC(0, r, 1);
	r->seq = mg_bseq_read(fp, 1ULL<<62, 0, 0, 0, &r->n_seq);
	mg_bseq_close(fp);
	if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] loaded file \"%s\"\n", __func__,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), fn);
	for (i = 0; i < r->n_seq; ++i) {
		r->seq[i].rid = i;
		mg_toupper(r->seq[i].l_seq, r->seq[i].seq);
	}
	KCALLOC(0, r->gcs, r->n_seq);
	return r;
}

static void mg_free_maprst(maprst_t *r)
{
	int i;
	if (r == 0) return;
	for (i = 0; i < r->n_seq; ++i) {
		mg_gchain_free(r->gcs[i]);
		free(r->seq[i].seq); free(r->seq[i].name);
	}
	free(r->gcs); free(r->seq);
	free(r);
}

static void *ggen_load_thread(void *data) // for reading the next file when mapping nears the end of the current one
{
	ggen_load_t *p = (ggen_load_t*)data;
	pthread_mutex_lock(&p->mtx);
	while (!p->go) pthread_cond_wait(&p->cv, &p->mtx);
	pthread_mutex_unlock(&p->mtx);
	p->r = ggen_load(p->fn);
	return 0;
}

static mg_tbuf_t **ggen_tbuf_init(int n_threads)
{
	mg_tbuf_t **buf;
	int i;
	KCALLOC(0, buf, n_threads);
	for (i = 0; i < n_threads; ++i)
		buf[i] = mg_tbuf_init();
	return buf;
}

static void ggen_tbuf_destroy(mg_tbuf_t **buf, int n_threads)
{
	int i;
	if (buf == 0) return;
	for (i = 0; i < n_threads; ++i) mg_tbuf_destroy(buf[i]);
	free(buf);
}

typedef struct { // destroys the mapping threads' buffers in a thread of its own, off the main thread's path
	mg_tbuf_t **buf;
	int n_threads, busy;
	pthread_t tid;
} ggen_freer_t;

static void *ggen_freer_thread(void *data)
{
	ggen_freer_t *f = (ggen_freer_t*)data;
	ggen_tbuf_destroy(f->buf, f->n_threads);
	f->buf = 0;
	return 0;
}

static void ggen_freer_wait(ggen_freer_t *f)
{
	if (f && f->busy) pthread_join(f->tid, 0), f->busy = 0;
}

static void ggen_freer_start(ggen_freer_t *f, mg_tbuf_t **buf, int n_threads)
{
	ggen_freer_wait(f);
	f->buf = buf, f->n_threads = n_threads;
	f->busy = (pthread_create(&f->tid, 0, ggen_freer_thread, f) == 0);
	if (!f->busy) ggen_freer_thread(f);
}

// fr, if not NULL, destroys the buffers of the mapping threads; the next call waits for it to finish
static void ggen_map(const mg_idx_t *gi, const mg_mapopt_t *opt, maprst_t *r, int n_threads, ggen_freer_t *fr, ggen_load_t *ld)
{
	step_t s;
	int i;
	double rt0 = realtime(), cpu0 = cputime();

	ggen_freer_wait(fr);

	s.gi = gi, s.opt = opt, s.r = r;
	KMALLOC(0, s.ord, r->n_seq);
	KCALLOC(0, s.off, r->n_seq);
	for (i = 1; i < r->n_seq; ++i) // the pieces of a contig (mg_qpiece_split()) share its name, and follow one another
		if (r->seq[i].name == r->seq[i-1].name)
			s.off[i] = s.off[i-1] + r->seq[i-1].l_seq;
	for (i = 0, s.rem_len = 0; i < r->n_seq; ++i) { // map long sequences first for better load balancing
		s.ord[i] = (uint64_t)(INT32_MAX - r->seq[i].l_seq) << 32 | i;
		s.rem_len += r->seq[i].l_seq;
	}
	radix_sort_gfa64(s.ord, s.ord + r->n_seq);
	int64_t *cost = 0, max_active_bp;
	s.buf = ggen_tbuf_init(n_threads);
	for (i = 0; i < n_threads; ++i)
		mg_tbuf_set_par(s.buf[i], n_threads, &s.rem_len);
	KMALLOC(0, cost, r->n_seq);
	for (i = 0; i < r->n_seq; ++i)
		cost[i] = r->seq[(int32_t)s.ord[i]].l_seq;
	max_active_bp = (int64_t)n_threads * 24000000LL;
	if (max_active_bp < 256000000LL) max_active_bp = 256000000LL;
	s.preload_thresh = (int64_t)n_threads * 36000000LL;
	if (s.preload_thresh < 768000000LL) s.preload_thresh = 768000000LL;
	s.ld = ld, s.ld_woke = 0;
	if (ld && s.rem_len <= s.preload_thresh) {
		s.ld_woke = 1;
		ggen_load_wake(ld);
	}
	kt_for_pool_lim(n_threads, worker_for, &s, r->n_seq, cost, max_active_bp); // idle threads help the sequences still being mapped
	if (ld && !s.ld_woke) {
		s.ld_woke = 1;
		ggen_load_wake(ld);
	}
	free(cost);
	free(s.ord); free(s.off);
	if (mg_dbg_flag & MG_DBG_QNAME)
		fprintf(stderr, "QW\t%d\t%.3f\t%.3f\t%d\n", r->n_seq, realtime() - rt0, cputime() - cpu0, n_threads);
	if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] mapped %d sequence(s) to the graph\n", __func__,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), r->n_seq);
	if (fr) ggen_freer_start(fr, s.buf, n_threads);
	else ggen_tbuf_destroy(s.buf, n_threads);
}

int mg_ggen_aug(gfa_t *g, int32_t n_fn, const char **fn, const mg_idxopt_t *ipt, const mg_mapopt_t *opt0, const mg_ggopt_t *go, int n_threads)
{
	int i;
	mg_mapopt_t opt = *opt0;
	ggen_load_t ld;
	pthread_t tid;
	mg_frz_t *fz = 0;
	int32_t *old2new = 0; // what the last file did to the segment ids; see gfa_augment()
	ggen_freer_t fr = {0,0,0};
	if (g == 0) return -1;
	if (n_fn <= 0) return 0;
	opt.flag |= MG_M_NO_DS | MG_M_GGEN; // the ds tag is only used for GAF output
	ggen_load_init(&ld);
	ld.fn = fn[0], ld.go = 1;
	pthread_create(&tid, 0, ggen_load_thread, &ld);
	for (i = 0; i < n_fn; ++i) {
		mg_idx_t *gi;
		maprst_t *r;
		if (!(go->flag & MG_G_NO_FROZEN)) { // index what this file cannot change only once: see mg_frz_init()
			if (fz && !mg_frz_update(fz, g, n_threads)) { // the last file split a frozen segment
				mg_frz_destroy(fz);
				fz = 0;
			}
			if (fz == 0) {
				ggen_freer_wait(&fr);
				fz = mg_frz_init2(g, ipt, n_threads, &opt);
				free(old2new), old2new = 0; // no index to update
			}
			gi = fz? mg_index_frz(g, ipt, n_threads, &opt, fz, old2new) : 0;
		} else {
			ggen_freer_wait(&fr);
			gi = mg_index(g, ipt, n_threads, &opt);
		}
		if (gi == 0) {
			ggen_load_wake(&ld);
			pthread_join(tid, 0);
			mg_free_maprst(ld.r);
			ggen_load_destroy(&ld);
			mg_frz_destroy(fz);
			free(old2new);
			ggen_freer_wait(&fr);
			return -1;
		}
		pthread_join(tid, 0);
		if ((r = ld.r) == 0) {
			ggen_load_destroy(&ld);
			ggen_freer_wait(&fr);
			mg_frz_destroy(fz);
			free(old2new);
			return -1;
		}
		int64_t r_bp = 0;
		int k;
		for (k = 0; k < r->n_seq; ++k) r_bp += r->seq[k].l_seq;
		if (i + 1 < n_fn) {
			ld.fn = fn[i+1], ld.r = 0, ld.go = (r_bp <= 512000000LL);
			pthread_create(&tid, 0, ggen_load_thread, &ld);
		}
		if (fz) KREALLOC(0, old2new, g->n_seg);
		if ((go->flag & MG_G_PIECES) && (opt0->flag & MG_M_CIGAR)) { // map long contigs as pieces; ggsimple puts them together
			maprst_t pr;
			mg_qpiece_t *pc;
			int j;
			pr.seq = mg_qpiece_split(gi, go, r->n_seq, r->seq, n_threads, &pr.n_seq, &pc); // views into r->seq[]
			KCALLOC(0, pr.gcs, pr.n_seq);
			ggen_map(gi, &opt, &pr, n_threads, &fr, (i + 1 < n_fn && r_bp > 512000000LL)? &ld : 0);
			mg_ggsimple_cigar(0, go, g, pr.n_seq, pr.seq, pr.gcs, pc, old2new);
			for (j = 0; j < pr.n_seq; ++j) mg_gchain_free(pr.gcs[j]);
			free(pr.gcs); free(pr.seq); free(pc);
		} else {
			ggen_map(gi, &opt, r, n_threads, &fr, (i + 1 < n_fn && r_bp > 512000000LL)? &ld : 0);
			if (opt0->flag & MG_M_CIGAR)
				mg_ggsimple_cigar(0, go, g, r->n_seq, r->seq, r->gcs, 0, old2new);
			else
				mg_ggsimple(0, go, g, r->n_seq, r->seq, r->gcs, old2new);
		}
		mg_free_maprst(r);
		ggen_freer_wait(&fr);
#if defined(__linux__) && defined(__GLIBC__)
		if (r_bp >= (1LL<<28)) malloc_trim(0);
#endif
		if (fz == 0) mg_idx_destroy(gi); // fz keeps its index, to update it for the next file
	}
	ggen_load_destroy(&ld);
	ggen_freer_wait(&fr);
	mg_frz_destroy(fz);
	free(old2new);
	return 0;
}

int mg_ggen_cov(gfa_t *g, int32_t n_fn, const char **fn, const mg_idxopt_t *ipt, const mg_mapopt_t *opt0, const mg_ggopt_t *go, int n_threads)
{
	int32_t i;
	mg_mapopt_t opt = *opt0;
	mg_idx_t *gi;
	double *cov_seg, *cov_link;
	int64_t j;
	if ((gi = mg_index(g, ipt, n_threads, &opt)) == 0) return -1;
	KCALLOC(0, cov_seg,  g->n_seg);
	KCALLOC(0, cov_link, g->n_arc);
	for (i = 0; i < n_fn; ++i) {
		maprst_t *r;
		if ((r = ggen_load(fn[i])) == 0) return -1;
		ggen_map(gi, &opt, r, n_threads, 0, 0);
		mg_cov_asm(g, r->n_seq, r->gcs, go->min_mapq, go->min_map_len, cov_seg, cov_link);
		mg_free_maprst(r);
	}
	mg_idx_destroy(gi);
	for (j = 0; j < g->n_seg; ++j) cov_seg[j] /= n_fn;
	for (j = 0; j < g->n_arc; ++j) cov_link[j] /= n_fn;
	gfa_aux_update_cv(g, "cf", cov_seg, cov_link);
	free(cov_seg); free(cov_link);
	return 0;
}

int mg_ggen_call(gfa_t *g, const char *fn, const mg_idxopt_t *ipt, const mg_mapopt_t *opt0, const mg_ggopt_t *go, int n_threads)
{
	mg_mapopt_t opt = *opt0;
	mg_idx_t *gi;
	maprst_t *r;
	if ((gi = mg_index(g, ipt, n_threads, &opt)) == 0) return -1;
	if ((r = ggen_load(fn)) == 0) return -1;
	ggen_map(gi, &opt, r, n_threads, 0, 0);
	mg_call_asm(g, r->n_seq, r->seq, r->gcs, go->min_mapq, go->min_map_len);
	mg_free_maprst(r);
	mg_idx_destroy(gi);
	return 0;
}

int mg_ggen(gfa_t *g, int32_t n_fn, const char **fn, const mg_idxopt_t *ipt, const mg_mapopt_t *opt, const mg_ggopt_t *go, int n_threads)
{
	if (go->flag & MG_G_CALL) return mg_ggen_call(g, fn[0], ipt, opt, go, n_threads);
	else if (go->flag & MG_G_CAL_COV) return mg_ggen_cov(g, n_fn, fn, ipt, opt, go, n_threads);
	else return mg_ggen_aug(g, n_fn, fn, ipt, opt, go, n_threads);
}

int32_t mg_path2seq(void *km, const gfa_t *g, const mg_gchains_t *gcs, int32_t ls, int32_t le, int32_t voff[2], char **seq_, int32_t *cap_) // NB: [ls,le] is a CLOSED interval
{
	extern unsigned char gfa_comp_table[256];
	int32_t i, k, l = 0, cap = *cap_;
	char *seq = *seq_;
	assert(0 <= ls && ls <= le && le < gcs->n_lc);
	for (k = ls; k <= le; ++k) {
		uint32_t v = gcs->lc[k].v, len = g->seg[v>>1].len;
		int32_t st = 0, en = len, tmp;
		if (k == ls) st = voff[0];
		if (k == le) en = voff[1];
		assert(0 <= st && st <= en && en <= len);
		if (en - st + l + 1 > cap) {
			cap = en - st + l + 1;
			kroundup32(cap);
			KREALLOC(km, seq, cap);
		}
		if (v&1) {
			uint8_t *ss = (uint8_t*)g->seg[v>>1].seq;
			tmp = st, st = len - en, en = len - tmp;
			for (i = en - 1; i >= st; --i)
				seq[l++] = gfa_comp_table[ss[i]];
		} else {
			memcpy(&seq[l], &g->seg[v>>1].seq[st], en - st);
			l += en - st;
		}
	}
	if (l == 0 && cap == 0) {
		cap = 8;
		KREALLOC(km, seq, cap);
	}
	seq[l] = 0;
	*seq_ = seq, *cap_ = cap;
	return l;
}
