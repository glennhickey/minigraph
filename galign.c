#include <assert.h>
#include <string.h>
#include "mgpriv.h"
#include "kalloc.h"
#include "kthread.h"
#include "miniwfa.h"
#include "sys.h"

/******************
 * Generate cigar *
 ******************/

static void append_cigar1(void *km, mg64_v *c, int32_t op, int32_t len)
{
	if (c->n > 0 && (c->a[c->n - 1]&0xf) == op) {
		c->a[c->n - 1] += (uint64_t)len<<4;
	} else {
		if (c->n == c->m) {
			c->m += (c->m>>1) + 16;
			KREALLOC(km, c->a, c->m);
		}
		c->a[c->n++] = (uint64_t)len<<4 | op;
	}
}

static void append_cigar(void *km, mg64_v *c, int32_t n_cigar, const uint32_t *cigar)
{
	int32_t k;
	if (n_cigar == 0) return;
	append_cigar1(km, c, cigar[0]&0xf, cigar[0]>>4);
	if (c->n + n_cigar - 1 > c->m) {
		c->m = c->n + n_cigar - 1;
		kroundup32(c->m);
		KREALLOC(km, c->a, c->m);
	}
	for (k = 0; k < n_cigar - 1; ++k)
		c->a[c->n + k] = cigar[1 + k];
	c->n += n_cigar - 1;
}

// find the llchain that contains anchor _ai_, searching from _l0_ as the serial loop does
static inline int32_t cigar_find_lc(const mg_gchains_t *gt, int32_t l_end, int32_t l0, int32_t ai)
{
	int32_t l;
	for (l = l0; l < l_end; ++l) {
		const mg_llchain_t *r = &gt->lc[l];
		if (ai >= r->off && ai < r->off + r->cnt)
			break;
	}
	assert(l < l_end);
	return l;
}

static inline void copy_vseq_slice(const gfa_t *g, const gfa_edseq_t *es, uint32_t v, int32_t st, int32_t len, char *dst)
{
	if (len <= 0) return;
	if (es) {
		memcpy(dst, &es[v].seq[st], len);
	} else if (!(v & 1)) {
		memcpy(dst, &g->seg[v>>1].seq[st], len);
	} else {
		const gfa_seg_t *s = &g->seg[v>>1];
		const uint8_t *src = (const uint8_t*)s->seq + (s->len - 1 - st);
		int32_t i;
		for (i = 0; i < len; ++i)
			dst[i] = (char)gfa_comp_table[src[-i]];
	}
}

// length of the target sequence between the anchor at qx on lc[l0] and the anchor at px on lc[l]
static inline int32_t cigar_tlen(const gfa_t *g, const gfa_edseq_t *es, const mg_gchains_t *gt, int32_t l0, int32_t l, int32_t qx, int32_t px)
{
	int32_t k, l_seq;
	if (l == l0) { // on the same vertex
		l_seq = px - qx;
	} else {
		l_seq = g->seg[gt->lc[l0].v>>1].len - qx - 1;
		for (k = l0 + 1; k < l; ++k)
			l_seq += g->seg[gt->lc[k].v>>1].len;
		l_seq += px + 1;
	}
	return l_seq;
}

// concatenate the vertex sequences between the two anchors into *seq, growing it as needed; returns the length
static int32_t cigar_tseq(void *km, const gfa_t *g, const gfa_edseq_t *es, const mg_gchains_t *gt, int32_t l0, int32_t l, int32_t qx, int32_t px, char **seq, int32_t *m_seq)
{
	int32_t k, l_seq;
	l_seq = cigar_tlen(g, es, gt, l0, l, qx, px);
	if (l_seq + 1 > *m_seq) {
		*m_seq = l_seq + 1;
		kroundup32(*m_seq);
		KREALLOC(km, *seq, *m_seq);
	}
	if (l == l0) { // on the same vertex
		copy_vseq_slice(g, es, gt->lc[l0].v, qx + 1, l_seq, *seq);
	} else {
		uint32_t v = gt->lc[l0].v;
		l_seq = g->seg[v>>1].len - qx - 1;
		copy_vseq_slice(g, es, v, qx + 1, l_seq, *seq);
		for (k = l0 + 1; k < l; ++k) {
			int32_t vl;
			v = gt->lc[k].v;
			vl = g->seg[v>>1].len;
			copy_vseq_slice(g, es, v, 0, vl, &(*seq)[l_seq]);
			l_seq += vl;
		}
		copy_vseq_slice(g, es, gt->lc[l].v, 0, px + 1, &(*seq)[l_seq]);
		l_seq += px + 1;
	}
	return l_seq;
}

// the longest run of N (either case) in seq[0..len); for --wfa-n-run
static int32_t cigar_n_run(int32_t len, const char *seq)
{
	int32_t i, r = 0, max = 0;
	for (i = 0; i < len; ++i) {
		if (seq[i] == 'N' || seq[i] == 'n') {
			if (++r > max) max = r;
		} else r = 0;
	}
	return max;
}

/*
 * --wfa-n-run: the CIGAR of a gap that is left unaligned, l_seq target and qlen query bases, into c[0..2]; returns the
 * number of ops. The gap ends with the right anchor's k-mer (span sp), whose bases match exactly and lie on one
 * segment, so the gap's last m = min(sp,qlen) bases on both sides are equal: they are kept as =, after which the chain's
 * CIGAR still ends in = as an aligned one does. The k-mer holds no N and the guard needs one in the target, so
 * l_seq > sp >= m and the deletion is never empty.
 */
static int32_t cigar_guard_ops(int32_t l_seq, int32_t qlen, int32_t sp, uint32_t *c)
{
	int32_t n = 0, m = sp < qlen? sp : qlen;
	c[n++] = (uint32_t)(l_seq - m)<<4 | 2;
	if (qlen > m) c[n++] = (uint32_t)(qlen - m)<<4 | 1;
	c[n++] = (uint32_t)m<<4 | 7;
	return n;
}

/*
 * --wfa-n-run in graph generation. A gap left unaligned gives ggsimple one event over the whole gap on the graph, the
 * sequence in it that is not N included. Where another chain of the batch maps to that sequence (such as a satellite
 * beside the reference gap), the event fails ggsimple's test that no other mapping overlaps it, and the haplotype
 * sequence that fills the reference gap is lost. So in graph generation the gap is aligned without its runs:
 * cigar_cut_runs() cuts them out of the target and cigar_put_runs() puts each back into the CIGAR as a deletion at its
 * place. The exact alignment does not align a long run of N either (two mismatches cost more than a deletion and an
 * insertion), so but for ties this is the alignment the gap gets without the guard, and the event lands on the run as
 * it does there. cigar_guard() decides which gaps are aligned so.
 *
 * cigar_cut_runs() cuts the runs of at least min_run N (either case) out of seq[0..l_seq) in place; run k was at
 * cut[2k] in what is left and is cut[2k+1] long. Returns the length of what is left.
 */
static int32_t cigar_cut_runs(int32_t l_seq, char *seq, int32_t min_run, int32_t *n_cut, int32_t *cut)
{
	int32_t i, j, l = 0, n = 0;
	for (i = 0; i < l_seq; i = j) {
		if (seq[i] != 'N' && seq[i] != 'n') {
			seq[l++] = seq[i], j = i + 1;
			continue;
		}
		for (j = i; j < l_seq && (seq[j] == 'N' || seq[j] == 'n'); ++j) {}
		if (j - i >= min_run) {
			cut[n<<1] = l, cut[n<<1|1] = j - i, ++n;
		} else {
			memmove(&seq[l], &seq[i], j - i);
			l += j - i;
		}
	}
	*n_cut = n;
	return l;
}

static inline int32_t cigar_push(uint32_t *c, int32_t n, int32_t op, int32_t len)
{
	if (n > 0 && (int32_t)(c[n-1]&0xf) == op) c[n-1] += (uint32_t)len<<4;
	else c[n++] = (uint32_t)len<<4 | op;
	return n;
}

// put the runs cut out by cigar_cut_runs() back into c[0..n), the CIGAR of what was left, as deletions at their
// places, into out[], which has room for n + 2*n_cut ops; returns the number of ops. A run between two target bases
// that the alignment leaves an insertion between goes after the insertion. The right anchor's k-mer, which holds no N,
// ends the target, so every run is followed by a target base and the CIGAR still ends as the alignment's does.
static int32_t cigar_put_runs(int32_t n, const uint32_t *c, int32_t n_cut, const int32_t *cut, uint32_t *out)
{
	int32_t i, k = 0, x = 0, m = 0;
	for (i = 0; i < n; ++i) {
		int32_t op = c[i]&0xf, len = c[i]>>4;
		if (op != 1) { // =, X or D: consumes the target
			while (k < n_cut && cut[k<<1] < x + len) {
				int32_t l = cut[k<<1] - x;
				if (l > 0) m = cigar_push(out, m, op, l), x += l, len -= l;
				m = cigar_push(out, m, 2, cut[k<<1|1]);
				++k;
			}
			x += len;
		}
		if (len > 0) m = cigar_push(out, m, op, len);
	}
	assert(k == n_cut);
	return m;
}

#define MG_N_RUN_MIN_KSIM 0.1 // --wfa-n-run in graph generation: align a gap without its runs if what is left is at least this similar to the query

/*
 * --wfa-n-run: what to do with the gap seq[0..l_seq) against qlen query bases qs, for the serial code and Phase B alike.
 * Returns 0 to align it as usual (no run of wfa_n_run N); 1 to leave it unaligned, with the ops of cigar_guard_ops(); 2,
 * in graph generation only, to align it without its runs: seq[0..*l_aln) is then what is left of it, and the runs are
 * in (*cut)[0..2*n_cut), allocated from km, for cigar_put_runs(). A gap is aligned so only if the k-mer similarity *ks
 * of what is left to the query (mwf_ksim(), with which mwf_wfa_chain() skips long gaps) is at least MG_N_RUN_MIN_KSIM.
 * What is left of a reference gap that the haplotype fills is the gap's flanks, which the query holds (0.44 to 1.0 on
 * GRCh38 chr13 and chrY), and it aligns in about a second. Where the alignment takes minutes, at the GRCh38
 * acrocentric short-arm gaps (some 75 kb that is not N against 120 kb of query), the similarity is 0.02 to 0.04, and the
 * alignment is nearly all deletion and insertion anyway, so the gap is left unaligned. *ks is -1 in mapping, where a
 * gap with a run is never aligned.
 */
static int cigar_guard(void *km, const mg_mapopt_t *mo, int32_t l_seq, char *seq, int32_t qlen, const char *qs,
					   int32_t *n_run, int32_t *l_aln, int32_t *n_cut, int32_t **cut, double *ks)
{
	mwf_opt_t opt;
	*l_aln = l_seq, *n_cut = 0, *cut = 0, *ks = -1.0;
	*n_run = mo->wfa_n_run > 0 && l_seq >= mo->wfa_n_run? cigar_n_run(l_seq, seq) : 0;
	if (mo->wfa_n_run <= 0 || *n_run < mo->wfa_n_run) return 0;
	if (!(mo->flag & MG_M_GGEN)) return 1;
	KMALLOC(km, *cut, l_seq / mo->wfa_n_run * 2);
	*l_aln = cigar_cut_runs(l_seq, seq, mo->wfa_n_run, n_cut, *cut);
	mwf_opt_init(&opt); // its k-mer size
	*ks = mwf_ksim(km, *l_aln, seq, qlen, qs, opt.kmer);
	if (*ks >= MG_N_RUN_MIN_KSIM) return 2;
	kfree(km, *cut);
	*cut = 0, *n_cut = 0;
	return 1;
}

// save the CIGAR to gc and derive its statistics, exactly as the serial code does
static void cigar_save(mg_gchains_t *gt, mg_gchain_t *gc, int32_t off_a0, const mg64_v *cigar)
{
	int32_t j, l;
	gc->p = (mg_cigar_t*)kcalloc(gt->km, 1, cigar->n * 8 + sizeof(mg_cigar_t));
	gc->p->ss = (int32_t)gt->a[off_a0].x + 1 - (int32_t)(gt->a[off_a0].y>>32&0xff);
	gc->p->ee = (int32_t)gt->a[off_a0 + gc->n_anchor - 1].x + 1;
	gc->p->n_cigar = cigar->n;
	memcpy(gc->p->cigar, cigar->a, cigar->n * 8);
	for (j = 0, l = 0; j < gc->p->n_cigar; ++j) {
		int32_t op = gc->p->cigar[j]&0xf, len = gc->p->cigar[j]>>4;
		if (op == 7) gc->p->mlen += len, gc->p->blen += len;
		else gc->p->blen += len;
		if (op != 1) gc->p->aplen += len;
		if (op != 2) l += len;
	}
	memset(&gc->ds, 0, sizeof(gc->ds));
	assert(l == gc->qe - gc->qs && gc->p->aplen == gc->pe - gc->ps);
}

/*****************************************************************************
 * Aligning the anchor gaps of one query in parallel
 *
 * mg_gchain_cigar() walks the anchors of every gchain in order and appends one
 * CIGAR piece per anchor gap. Nearly all the time is in mwf_wfa_auto(), which
 * is a pure function of the target sequence between the two anchors and the
 * query between them: it allocates only from the arena it is handed and its
 * only output is the CIGAR. Everything else - finding the containing llchain,
 * measuring the target, and the three fixed-op shortcuts - is cheap, and only
 * the appending is order-dependent.
 *
 * So split the loop in three. Phase A (serial) walks the anchors exactly as
 * the core loop does and lists only the gaps that reach the alignment branch,
 * recording the two llchains and the two lengths. Phase B aligns them with
 * kt_for(), the biggest first, each thread rebuilding its own target sequence
 * in a private buffer and aligning in a private malloc-backed arena, and keeps
 * a copy of the CIGAR. A gap that --wfa-n-run leaves unaligned (only the
 * worker has the target sequence to tell) gets the fixed ops of
 * cigar_guard_ops() instead, as in the serial code. Phase C is the original loop, except that the alignment branch
 * replays the recorded CIGAR through the same append_cigar() call instead of
 * aligning, and the target sequence is only measured, not built. The pieces
 * are appended in the same order by the same code, so the stored CIGAR is
 * byte-identical whatever the thread count. With n_threads <= 1 there is no
 * Phase A or B and the core loop is the original code.
 *
 * A single gap can be most of the work: a 100-300 kb gap across segmental
 * duplications takes minutes, while the rest of the query takes seconds. Phase
 * B therefore also lets miniwfa split the wide wavefronts of such an alignment
 * across the threads that have run out of gaps (with the same result); see
 * cigar_threads_now(). For a short gap the band never gets wide enough and no
 * extra thread starts.
 *****************************************************************************/

#define MG_CIGAR_PAR_MIN_TASK 16 // don't start threads for fewer alignments than this
#define MG_CIGAR_MAX_TEAM     8  // threads at most for the wavefronts of one alignment; more spin between steps for little gain

typedef struct { // one anchor gap gt->a[off_a0+j0] -> gt->a[off_a0+j] that reaches the alignment branch (aligned unless --wfa-n-run leaves it)
	int32_t gc_i;         // the gchain this gap belongs to; the tasks are in gchain and anchor order
	int32_t off_a0;       // gt->lc[gc->off].off
	int32_t j0, j;        // anchor indices within the gchain
	int32_t l0, l;        // the llchains containing the two anchors
	int32_t l_seq, qlen;  // target and query length of the gap
	int32_t n_cigar;      // Phase B output
	uint32_t *cigar;      // Phase B output, allocated from the worker's arena
} cigar_task_t;

typedef struct {
	void *km_out;   // holds the CIGAR copies until Phase C; lives to the end
	void *km_wfa;   // mwf_wfa_auto() scratch; recycled after a big alignment, as km2 is in the serial code
	char *seq;      // target sequence buffer, malloc-backed
	int32_t m_seq;
} cigar_worker_t;

typedef struct {
	const gfa_t *g;
	const gfa_edseq_t *es;
	const mg_gchains_t *gt;
	const mg_mapopt_t *mo;
	const char *qseq, *qname;
	cigar_task_t *task;
	const uint64_t *ord; // (l_seq+qlen)<<32 | task, in ascending order: the biggest gaps are aligned first
	int32_t n_task;
	int nt_gap;          // threads for the gaps inside one alignment (mwf_wfa_auto_par()); only under kt_for_pool()
	cigar_worker_t *w;   // one per thread
	int32_t n_threads;   // threads Phase B may use; miniwfa may split one wide alignment across the idle ones
	int32_t nt;          // kt_for() threads
	int32_t n_started, n_done; // tasks; the __atomic builtins
} cigar_par_t;

/*
 * How many threads a wide alignment may use now: its own, plus its share of the idle ones. While tasks are still
 * queued every kt_for() thread is busy or about to be; after that, the threads that have run out of tasks are idle and
 * are shared among the alignments still running. When Phase B runs on the calling thread alone, the rest are all idle.
 * Under kt_for_pool() (ggen_map()) n_threads is the whole pool, which the other sequences are mapped on too, so the
 * idle threads are those the pool has waiting for work.
 */
static int32_t cigar_threads_now(void *data)
{
	cigar_par_t *cp = (cigar_par_t*)data;
	int32_t started, running, idle, pool = kt_for_in_pool();
	if (cp->nt <= 1) return pool? 1 + kt_pool_n_idle() : cp->n_threads;
	started = __atomic_load_n(&cp->n_started, __ATOMIC_RELAXED);
	if (started < cp->n_task) return 1;
	running = started - __atomic_load_n(&cp->n_done, __ATOMIC_RELAXED);
	idle = pool? kt_pool_n_idle() : cp->n_threads - running;
	return running < 1 || idle <= 0? 1 : 1 + idle / running;
}

static void cigar_wfa_opt(const mg_mapopt_t *mo, mwf_opt_t *opt)
{
	mwf_opt_init(opt);
	opt->flag |= MWF_F_CIGAR;
	opt->x = mo->wfa_x, opt->o1 = mo->wfa_o1, opt->e1 = mo->wfa_e1, opt->o2 = mo->wfa_o2, opt->e2 = mo->wfa_e2;
}

static void cigar_worker(void *data, long k, int tid) // kt_for() callback: one alignment per call
{
	cigar_par_t *cp = (cigar_par_t*)data;
	cigar_worker_t *w = &cp->w[tid];
	cigar_task_t *t = &cp->task[(uint32_t)cp->ord[cp->n_task - 1 - k]];
	const mg128_t *q = &cp->gt->a[t->off_a0 + t->j0];
	const char *qs = &cp->qseq[(int32_t)q->y + 1];
	mwf_opt_t opt;
	mwf_rst_t rst;
	int32_t l_seq, l_aln, n_run, n_cut, *cut, guard;
	double ks;
	// NB: km_init2(0,...) is malloc-backed, so the caller's arena - which is not thread-safe - is untouched.
	// The core size is the 1MB of lchain.c rather than the 8MB default of km_init(): there are two of these
	// arenas per worker and they are re-created for every query, so the default floor would reserve
	// n_threads*16MB per query to hold a CIGAR list that is a few KB.
	if (w->km_out == 0) w->km_out = km_init2(0, 0x10000);
	if (w->km_wfa == 0) w->km_wfa = km_init2(0, 0x10000);
	l_seq = cigar_tseq(0, cp->g, cp->es, cp->gt, t->l0, t->l, (int32_t)q->x, (int32_t)cp->gt->a[t->off_a0 + t->j].x, &w->seq, &w->m_seq);
	assert(l_seq == t->l_seq);
	cigar_wfa_opt(cp->mo, &opt);
	if ((guard = cigar_guard(w->km_wfa, cp->mo, l_seq, w->seq, t->qlen, qs, &n_run, &l_aln, &n_cut, &cut, &ks)) == 1) { // --wfa-n-run: what the serial code appends
		KMALLOC(w->km_out, t->cigar, 3);
		t->n_cigar = cigar_guard_ops(l_seq, t->qlen, cp->gt->a[t->off_a0 + t->j].y>>32&0xff, t->cigar);
		__atomic_fetch_add(&cp->n_started, 1, __ATOMIC_RELAXED);
		__atomic_fetch_add(&cp->n_done, 1, __ATOMIC_RELAXED);
		if ((mg_dbg_flag&MG_DBG_MINIWFA) && ks < 0.0)
			fprintf(stderr, "WG\t%s\t%d\t%d\t%d\t%d\t%d\n", cp->qname, t->gc_i, (int32_t)q->y + 1, t->qlen, l_seq, n_run);
		else if (mg_dbg_flag&MG_DBG_MINIWFA) // in graph generation: and what is left, its similarity to the query and -1 for no alignment
			fprintf(stderr, "WG\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\t-1\n", cp->qname, t->gc_i, (int32_t)q->y + 1, t->qlen, l_seq, n_run, l_aln, ks);
		return;
	}
	opt.n_threads = cp->n_threads < MG_CIGAR_MAX_TEAM? cp->n_threads : MG_CIGAR_MAX_TEAM;
	opt.n_threads_now = cigar_threads_now, opt.n_threads_data = cp;
	double rt = (mg_dbg_flag&MG_DBG_MINIWFA)? realtime() : 0.0;
	__atomic_fetch_add(&cp->n_started, 1, __ATOMIC_RELAXED);
	mwf_wfa_auto_par(w->km_wfa, &opt, l_aln, w->seq, t->qlen, qs, &rst, cp->nt_gap);
	__atomic_fetch_add(&cp->n_done, 1, __ATOMIC_RELAXED);
	if (mg_dbg_flag&MG_DBG_MINIWFA) rt = realtime() - rt;
	if (guard == 2) { // the runs back in, as the serial code does
		KMALLOC(w->km_out, t->cigar, rst.n_cigar + 2 * n_cut);
		t->n_cigar = cigar_put_runs(rst.n_cigar, rst.cigar, n_cut, cut, t->cigar);
		kfree(w->km_wfa, cut);
		if (mg_dbg_flag&MG_DBG_MINIWFA) // and what was aligned, its similarity to the query, the score and the wall time
			fprintf(stderr, "WG\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\t%d\t%.3f\n", cp->qname, t->gc_i, (int32_t)q->y + 1, t->qlen, l_seq, n_run, l_aln, ks, rst.s, rt);
	} else if ((t->n_cigar = rst.n_cigar) > 0) { // keep the CIGAR for Phase C
		KMALLOC(w->km_out, t->cigar, rst.n_cigar);
		memcpy(t->cigar, rst.cigar, rst.n_cigar * 4);
	}
	kfree(w->km_wfa, rst.cigar);
	if (guard == 0 && (mg_dbg_flag&MG_DBG_MINIWFA) && l_seq > 5000 && t->qlen > 5000 && rst.s >= 10000)
		fprintf(stderr, "WL\t%s\t%d\t%d\t%d\t%d\t%d\t%.3f\n", cp->qname, t->gc_i, (int32_t)q->y + 1, t->qlen, l_seq, rst.s, rt); // and the wall time
	if (guard == 0 && (mg_dbg_flag&MG_DBG_MWF_SEQ) && l_seq > 5000 && t->qlen > 5000 && rst.s >= 10000) {
		char *str;
		int32_t n;
		str = Kmalloc(w->km_wfa, char, t->qlen + l_seq + strlen(cp->qname) + 100);
		n = sprintf(str, "WL\t%s\t%d\t%d\t%d\nWT\t%.*s\nWQ\t%.*s\n", cp->qname, t->gc_i, (int32_t)q->y + 1, rst.s, l_seq, w->seq, t->qlen, qs);
		fwrite(str, 1, n, stderr);
		kfree(w->km_wfa, str);
	}
	{
		km_stat_t kmst;
		km_stat(w->km_wfa, &kmst);
		if (kmst.capacity > (1U<<24) || (rst.s >= 10000 && l_aln > 5000 && t->qlen > 5000)) { // recycle oversized worker WFA arenas
			km_destroy(w->km_wfa);
			w->km_wfa = km_init2(0, 0x10000);
		}
		if (w->m_seq > (1<<20)) {
			free(w->seq);
			w->seq = 0, w->m_seq = 0;
		}
	}
}

// With n_threads > 1 the gaps that need an alignment are aligned in parallel; the CIGAR does not depend on n_threads.
void mg_gchain_cigar(void *km, const gfa_t *g, const gfa_edseq_t *es, const char *qseq, mg_gchains_t *gt, const char *qname, const mg_mapopt_t *mo, int n_threads) // qname for debugging only
{
	int32_t i, l_seq = 0, m_seq = 0;
	int32_t par, n_task = 0, m_task = 0, ti = 0, nt = 0;
	char *seq = 0;
	void *km2 = 0;
	cigar_task_t *task = 0;
	cigar_worker_t *w = 0;
	uint64_t *ord = 0;
	mg64_v cigar = {0,0,0};

	par = (n_threads > 1);
	if (par) {
		// Phase A: walk the anchors exactly as the core loop below does and list the gaps that need an alignment
		for (i = 0; i < gt->n_gc; ++i) {
			const mg_gchain_t *gc = &gt->gc[i];
			int32_t l0 = gc->off;
			int32_t off_a0 = gt->lc[l0].off;
			int32_t j, j0 = 0, l;
			for (j = 1; j < gc->n_anchor; ++j) {
				const mg128_t *q, *p = &gt->a[off_a0 + j];
				int32_t qlen;
				if ((p->y & MG_SEED_IGNORE) && j != gc->n_anchor - 1) continue;
				q = &gt->a[off_a0 + j0];
				l = cigar_find_lc(gt, gc->off + gc->cnt, l0, off_a0 + j);
				l_seq = cigar_tlen(g, es, gt, l0, l, (int32_t)q->x, (int32_t)p->x);
				qlen = (int32_t)p->y - (int32_t)q->y;
				if (l_seq > 0 && qlen > 0 && !(l_seq == qlen && qlen <= (q->y>>32&0xff))) { // the "else" branch of the core loop
					cigar_task_t *t;
					if (n_task == m_task) KEXPAND(km, task, m_task);
					t = &task[n_task++];
					t->gc_i = i, t->off_a0 = off_a0, t->j0 = j0, t->j = j, t->l0 = l0, t->l = l;
					t->l_seq = l_seq, t->qlen = qlen;
					t->n_cigar = 0, t->cigar = 0;
				}
				j0 = j, l0 = l;
			}
		}
		// Phase B: align the listed gaps, each thread in its own arena
		if (n_task > 0) {
			cigar_par_t cp;
			nt = n_task >= MG_CIGAR_PAR_MIN_TASK? n_threads : 1;
			if (nt > n_task) nt = n_task;
			KCALLOC(km, w, nt);
			memset(&cp, 0, sizeof(cp));
			cp.g = g, cp.es = es, cp.gt = gt, cp.mo = mo, cp.qseq = qseq, cp.qname = qname, cp.task = task, cp.w = w;
			KMALLOC(km, ord, n_task);
			for (i = 0; i < n_task; ++i)
				ord[i] = (uint64_t)(task[i].l_seq + task[i].qlen) << 32 | i;
			radix_sort_gfa64(ord, ord + n_task);
			cp.ord = ord, cp.n_task = n_task;
			cp.nt_gap = kt_for_in_pool()? n_threads : 1; // elsewhere, a kt_for() inside a kt_for() would start new threads
			cp.n_threads = n_threads, cp.nt = nt;
			if (nt > 1) kt_for(nt, cigar_worker, &cp, n_task);
			else for (i = 0; i < n_task; ++i) cigar_worker(&cp, i, 0);
		}
		if (mg_dbg_flag & MG_DBG_LC_PROF) fprintf(stderr, "CP\t%s\tn_aln=%d\tnt=%d\n", qname, n_task, nt);
	} else km2 = km_init2(km, 0);

	// core loop (Phase C when par: the recorded CIGARs are replayed instead of aligned here)
	for (i = 0; i < gt->n_gc; ++i) {
		mg_gchain_t *gc = &gt->gc[i];
		int32_t l0 = gc->off;
		int32_t off_a0 = gt->lc[l0].off;
		int32_t j, j0 = 0, k, l;
		cigar.n = 0;
		append_cigar1(km, &cigar, 7, gt->a[off_a0].y>>32&0xff);
		for (j = 1; j < gc->n_anchor; ++j) {
			const mg128_t *q, *p = &gt->a[off_a0 + j];
			if ((p->y & MG_SEED_IGNORE) && j != gc->n_anchor - 1) continue;
			q = &gt->a[off_a0 + j0];
			l = cigar_find_lc(gt, gc->off + gc->cnt, l0, off_a0 + j); // find the lchain that contains the anchor
			assert((int32_t)q->x < g->seg[gt->lc[l0].v>>1].len);
			// get the target sequence; under par only its length is needed, the workers build their own
			l_seq = par? cigar_tlen(g, es, gt, l0, l, (int32_t)q->x, (int32_t)p->x)
					   : cigar_tseq(km, g, es, gt, l0, l, (int32_t)q->x, (int32_t)p->x, &seq, &m_seq);
			{
				int32_t qlen = (int32_t)p->y - (int32_t)q->y, n_run, l_aln, n_cut, *cut, guard = 0;
				double ks;
				const char *qs = &qseq[(int32_t)q->y + 1];
				assert(l_seq > 0 || qlen > 0);
				if (l_seq == 0) append_cigar1(km, &cigar, 1, qlen);
				else if (qlen == 0) append_cigar1(km, &cigar, 2, l_seq);
				else if (l_seq == qlen && qlen <= (q->y>>32&0xff)) append_cigar1(km, &cigar, 7, qlen);
				else if (par) { // replay the CIGAR computed in Phase B; the tasks are in walk order
					const cigar_task_t *t = &task[ti++];
					assert(ti <= n_task && t->gc_i == i && t->j0 == j0 && t->j == j);
					append_cigar(km, &cigar, t->n_cigar, t->cigar);
				} else if ((guard = cigar_guard(km, mo, l_seq, seq, qlen, qs, &n_run, &l_aln, &n_cut, &cut, &ks)) == 1) { // --wfa-n-run: leave the gap unaligned
					uint32_t c[3];
					append_cigar(km, &cigar, cigar_guard_ops(l_seq, qlen, p->y>>32&0xff, c), c); // as Phase C replays it
					if ((mg_dbg_flag&MG_DBG_MINIWFA) && ks < 0.0)
						fprintf(stderr, "WG\t%s\t%d\t%d\t%d\t%d\t%d\n", qname, i, (int32_t)q->y + 1, qlen, l_seq, n_run);
					else if (mg_dbg_flag&MG_DBG_MINIWFA) // in graph generation: and what is left, its similarity to the query and -1 for no alignment
						fprintf(stderr, "WG\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\t-1\n", qname, i, (int32_t)q->y + 1, qlen, l_seq, n_run, l_aln, ks);
				} else {
					mwf_opt_t opt;
					mwf_rst_t rst;
					cigar_wfa_opt(mo, &opt);
					mwf_wfa_auto(km2, &opt, l_aln, seq, qlen, qs, &rst);
					if (guard == 2) { // the runs back in, as Phase C replays it
						uint32_t *c;
						int32_t n;
						KMALLOC(km, c, rst.n_cigar + 2 * n_cut);
						n = cigar_put_runs(rst.n_cigar, rst.cigar, n_cut, cut, c);
						append_cigar(km, &cigar, n, c);
						kfree(km, c);
						kfree(km, cut);
						if (mg_dbg_flag&MG_DBG_MINIWFA)
							fprintf(stderr, "WG\t%s\t%d\t%d\t%d\t%d\t%d\t%d\t%.4f\t%d\n", qname, i, (int32_t)q->y + 1, qlen, l_seq, n_run, l_aln, ks, rst.s);
					} else append_cigar(km, &cigar, rst.n_cigar, rst.cigar);
					kfree(km2, rst.cigar);
					if (guard == 0 && (mg_dbg_flag&MG_DBG_MINIWFA) && l_seq > 5000 && qlen > 5000 && rst.s >= 10000)
						fprintf(stderr, "WL\t%s\t%d\t%d\t%d\t%d\t%d\n", qname, i, (int32_t)q->y + 1, (int32_t)p->y - (int32_t)q->y, l_seq, rst.s);
					{
						km_stat_t kmst;
						km_stat(km2, &kmst);
						if (kmst.capacity > (1U<<24) || (rst.s >= 10000 && l_aln > 5000 && qlen > 5000)) {
							km_destroy(km2);
							km2 = km_init2(km, 0);
						}
					}
					if (guard == 0 && (mg_dbg_flag&MG_DBG_MWF_SEQ) && l_seq > 5000 && qlen > 5000 && rst.s >= 10000) {
						char *str;
						str = Kmalloc(km, char, qlen + l_seq + strlen(qname) + 100);
						k = sprintf(str, "WL\t%s\t%d\t%d\t%d\nWT\t%.*s\nWQ\t%.*s\n", qname, i, (int32_t)q->y + 1, rst.s, l_seq, seq, qlen, qs);
						fwrite(str, 1, k, stderr);
						kfree(km, str);
					}
				}
			}
			j0 = j, l0 = l;
		}
		cigar_save(gt, gc, off_a0, &cigar); // save the CIGAR to gt->gc[i]
	}
	assert(ti == n_task);

	if (km2) km_destroy(km2);
	for (i = 0; i < nt; ++i) { // the recorded CIGARs live in the worker arenas
		if (w[i].km_out) km_destroy(w[i].km_out);
		if (w[i].km_wfa) km_destroy(w[i].km_wfa);
		free(w[i].seq);
	}
	kfree(km, w);
	kfree(km, task);
	kfree(km, ord);
	kfree(km, seq);
	kfree(km, cigar.a);
}

/***********************
 * Generate the ds tag *
 ***********************/

#define mg_get_nucl(s, i) (seq_nt4_table[(uint8_t)(s)[(i)]]) // get the base in the "nt4" encoding

static void write_indel(void *km, kstring_t *str, int64_t len, const char *seq, int64_t ll, int64_t lr) // write an indel to ds
{
	int64_t i;
	if (ll + lr >= len) {
		mg_sprintf_km(km, str, "[");
		for (i = 0; i < len; ++i)
			mg_sprintf_km(km, str, "%c", "acgtn"[mg_get_nucl(seq, i)]);
		mg_sprintf_km(km, str, "]");
	} else {
		int64_t k = 0;
		if (ll > 0) {
			mg_sprintf_km(km, str, "[");
			for (i = 0; i < ll; ++i)
				mg_sprintf_km(km, str, "%c", "acgtn"[mg_get_nucl(seq, k+i)]);
			mg_sprintf_km(km, str, "]");
			k += ll;
		}
		for (i = 0; i < len - lr - ll; ++i)
			mg_sprintf_km(km, str, "%c", "acgtn"[mg_get_nucl(seq, k+i)]);
		k += len - lr - ll;
		if (lr > 0) {
			mg_sprintf_km(km, str, "[");
			for (i = 0; i < lr; ++i)
				mg_sprintf_km(km, str, "%c", "acgtn"[mg_get_nucl(seq, k+i)]);
			mg_sprintf_km(km, str, "]");
		}
	}
}

void mg_gchain_gen_ds(void *km, const gfa_t *g, const gfa_edseq_t *es, const char *qseq, mg_gchains_t *gt)
{
	int32_t i, m_off = 0, n_off = 0, *off = 0;
	void *km2;
	kstring_t str = {0,0,0}, seq = {0,0,0};
	km2 = km_init2(km, 0);
	for (i = 0; i < gt->n_gc; ++i) {
		mg_gchain_t *gc = &gt->gc[i];
		int32_t j;
		int64_t x, y, ds_len;
		str.l = seq.l = n_off = 0;
		if (gc->p->aplen > seq.m) {
			seq.s = Krealloc(km2, char, seq.s, gc->p->aplen);
			seq.m = gc->p->aplen;
		}
		for (j = 0, seq.l = 0; j < gc->cnt; ++j) { // extract the aligned sequence in the graph
			int32_t k = gc->off + j;
			uint32_t v = gt->lc[k].v;
			int32_t slen = g->seg[v>>1].len;
			int32_t st = j > 0? 0 : gc->p->ss;
			int32_t en = j < gc->cnt - 1? slen : gc->p->ee;
			assert(seq.l + (en - st) <= gc->p->aplen);
			copy_vseq_slice(g, es, v, st, en - st, &seq.s[seq.l]);
			seq.l += en - st;
		}
		assert(seq.l == gc->p->aplen);
		for (j = 0, x = 0, y = gc->qs, ds_len = 0, n_off = 0; j < gc->p->n_cigar; ++j) { // estimate the approximate length of ds
			int64_t op = gc->p->cigar[j]&0xf, len = gc->p->cigar[j]>>4, z;
			if (op == 0 || op == 7 || op == 8) { // alignment match
				int32_t l = 0;
				++n_off;
				for (z = 0; z < len; ++z) {
					if (mg_get_nucl(seq.s, x+z) != mg_get_nucl(qseq, y+z))
						ds_len += 3, ds_len += 6, n_off += 2, l = 0;
					else ++l;
				}
				ds_len += 6;
				x += len, y += len;
			} else if (op == 1) { // insertion
				ds_len += len + 1, ++n_off, y += len;
			} else if (op == 2) { // deletion
				ds_len += len + 1, ++n_off, x += len;
			}
		}
		if (n_off > m_off) {
			m_off = n_off + (n_off>>1) + 16;
			off = Krealloc(km2, int32_t, off, m_off);
		}
		mg_str_reserve(km2, &str, ds_len);
		for (j = 0, x = 0, y = gc->qs, n_off = 0; j < gc->p->n_cigar; ++j) { // write ds
			int64_t op = gc->p->cigar[j]&0xf, len = gc->p->cigar[j]>>4;
			assert(n_off < m_off);
			if (op == 0 || op == 7 || op == 8) { // alignment match
				int64_t z;
				int32_t l = 0;
				for (z = 0; z < len; ++z) {
					uint8_t cx = mg_get_nucl(seq.s, x+z);
					uint8_t cy = mg_get_nucl(qseq, y+z);
					if (cx != cy) {
						if (l > 0) {
							off[n_off++] = str.l;
							mg_sprintf_km(km2, &str, ":%d", l);
						}
						off[n_off++] = str.l;
						mg_sprintf_km(km2, &str, "*%c%c", "acgtn"[cx], "acgtn"[cy]);
						l = 0;
					} else ++l;
				}
				if (l > 0) {
					off[n_off++] = str.l;
					mg_sprintf_km(km2, &str, ":%d", l);
				}
				x += len, y += len;
			} else if (op == 1) { // insertion
				int64_t z, ll, lr;
				for (z = 1; z <= len; ++z)
					if (y - z < gc->qs || qseq[y + len - z] != qseq[y - z])
						break;
				lr = z - 1;
				for (z = 0; z < len; ++z)
					if (y + len + z >= gc->qe || qseq[y + len + z] != qseq[y + z])
						break;
				ll = z;
				off[n_off++] = str.l;
				mg_sprintf_km(km2, &str, "+");
				write_indel(km2, &str, len, &qseq[y], ll, lr);
				y += len;
			} else if (op == 2) { // deletion
				int64_t z, ll, lr;
				for (z = 1; z <= len; ++z)
					if (x - z < 0 || seq.s[x + len - z] != seq.s[x - z])
						break;
				lr = z - 1;
				for (z = 0; z < len; ++z)
					if (x + len + z >= gc->p->aplen || seq.s[x + z] != seq.s[x + len + z])
						break;
				ll = z;
				off[n_off++] = str.l;
				mg_sprintf_km(km2, &str, "-");
				write_indel(km2, &str, len, &seq.s[x], ll, lr);
				x += len;
			}
		}
		gc->ds.len = str.l;
		gc->ds.ds = Kcalloc(gt->km, char, str.l + 1);
		memcpy(gc->ds.ds, str.s, str.l);
		gc->ds.n_off = n_off;
		gc->ds.off = Kcalloc(gt->km, int32_t, n_off);
		memcpy(gc->ds.off, off, n_off * sizeof(int32_t));
	}
	km_destroy(km2); // this frees both str.s and seq.s
}
