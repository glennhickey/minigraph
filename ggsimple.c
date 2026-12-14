#include <assert.h>
#include <ctype.h>
#include <string.h>
#include "mgpriv.h"
#include "gfa-priv.h"
#include "kalloc.h"
#include "bseq.h"
#include "algo.h"
#include "sys.h"
#include "ggen.h"
#include "kvec-km.h"
#include "kthread.h"

int32_t mg_gc_index(void *km, int min_mapq, int min_map_len, int min_depth_len, const gfa_t *g, int32_t n_seq, mg_gchains_t *const* gcs,
					double *a_dens, int32_t **soff_, int32_t **qoff_, mg_intv_t **sintv_, mg_intv_t **qintv_)
{
	int32_t t, i, j, max_acnt, *scnt, *soff, *qcnt, *qoff;
	int64_t sum_acnt, sum_alen;
	mg_intv_t *sintv, *qintv;

	// count the number of intervals on each segment
	KCALLOC(km, scnt, g->n_seg);
	KCALLOC(km, qcnt, n_seq);
	for (t = 0, max_acnt = 0; t < n_seq; ++t) {
		const mg_gchains_t *gt = gcs[t];
		for (i = 0; i < gt->n_gc; ++i) {
			const mg_gchain_t *gc = &gt->gc[i];
			if (gc->id != gc->parent || gc->flt) continue; // flt: suppressed by an end event
			if (gc->blen < min_depth_len || gc->mapq < min_mapq) continue;
			if (gc->n_anchor > max_acnt) max_acnt = gc->n_anchor;
			++qcnt[t];
			for (j = 0; j < gc->cnt; ++j)
				++scnt[gt->lc[gc->off + j].v>>1];
		}
	}
	if (max_acnt == 0) { // no gchain
		kfree(km, scnt); kfree(km, qcnt);
		return 0;
	}

	// compute soff[] and qoff[]
	KMALLOC(km, soff, g->n_seg + 1);
	KMALLOC(km, qoff, n_seq + 1);
	for (soff[0] = 0, i = 1; i <= g->n_seg; ++i)
		soff[i] = soff[i - 1] + scnt[i - 1];
	for (qoff[0] = 0, i = 1; i <= n_seq; ++i)
		qoff[i] = qoff[i - 1] + qcnt[i - 1];

	// populate the interval list
	memset(scnt, 0, 4 * g->n_seg);
	memset(qcnt, 0, 4 * n_seq);
	KMALLOC(km, sintv, soff[g->n_seg]);
	KMALLOC(km, qintv, qoff[n_seq]);
	sum_acnt = sum_alen = 0;
	for (t = 0; t < n_seq; ++t) {
		const mg_gchains_t *gt = gcs[t];
		for (i = 0; i < gt->n_gc; ++i) {
			const mg_gchain_t *gc = &gt->gc[i];
			mg_intv_t *p;
			int32_t cid;
			if (gc->id != gc->parent || gc->flt) continue; // flt: suppressed by an end event
			if (gc->blen < min_depth_len || gc->mapq < min_mapq) continue;
			cid = qoff[t] + qcnt[t];
			p = &qintv[cid];
			++qcnt[t];
			p->st = gc->qs, p->en = gc->qe, p->rev = 0, p->far = -1, p->i = -1;
			for (j = 0; j < gc->cnt; ++j) {
				const mg_llchain_t *lc = &gt->lc[gc->off + j];
				int32_t rs, re, tmp;
				if (lc->cnt > 0) { // compute start and end on the forward strand on the segment
					const mg128_t *qs = &gt->a[lc->off];
					const mg128_t *qe = &gt->a[lc->off + lc->cnt - 1];
					int32_t rs0 = (int32_t)qs->x + 1 - (int32_t)(qs->y>>32&0xff);
					int32_t re0 = (int32_t)qe->x;
					assert(rs0 >= 0 && re0 > rs0 && re0 < g->seg[lc->v>>1].len);
					sum_alen += re0 - rs0, sum_acnt += (qe->x>>32) - (qs->x>>32) + 1;
					rs = 0, re = g->seg[lc->v>>1].len;
					if (j == 0) rs = gc->p? gc->p->ss : rs0;
					if (j == gc->cnt - 1) re = gc->p? gc->p->ee : re0;
					if (lc->v&1) // swap rs and re
						tmp = rs, rs = g->seg[lc->v>>1].len - re, re = g->seg[lc->v>>1].len - tmp;
				} else rs = 0, re = g->seg[lc->v>>1].len;
				p = &sintv[soff[lc->v>>1] + scnt[lc->v>>1]];
				++scnt[lc->v>>1];
				p->st = rs, p->en = re, p->rev = lc->v&1, p->far = -1, p->i = cid; // the chain this interval comes from
			}
		}
	}
	*a_dens = (double)sum_acnt / sum_alen;

	// sort and index intervals
	for (i = 0; i < g->n_seg; ++i) {
		assert(soff[i+1] - soff[i] == scnt[i]);
		mg_intv_index(soff[i+1] - soff[i], &sintv[soff[i]]);
	}
	kfree(km, scnt);
	for (i = 0; i < n_seq; ++i) {
		assert(qoff[i+1] - qoff[i] == qcnt[i]);
		mg_intv_index(qoff[i+1] - qoff[i], &qintv[qoff[i]]);
	}
	kfree(km, qcnt);

	*sintv_ = sintv, *qintv_ = qintv;
	*soff_ = soff, *qoff_ = qoff;
	return max_acnt;
}

/**********************
 * Graph augmentation *
 **********************/

static void gg_map_init(const gfa_t *g, int32_t *old2new) // the segment map if the graph is left unchanged
{
	int32_t j;
	if (old2new)
		for (j = 0; j < (int32_t)g->n_seg; ++j) old2new[j] = j;
}

void mg_ggsimple(void *km, const mg_ggopt_t *opt, gfa_t *g, int32_t n_seq, const mg_bseq1_t *seq, mg_gchains_t *const* gcs, int32_t *old2new)
{
	int32_t t, i, j, *soff, *qoff, max_acnt, *sc, m_ovlp = 0, *ovlp = 0, n_ins, m_ins, n_inv;
	int32_t l_pseq, m_pseq;
	uint64_t *meta;
	mg_intv_t *sintv, *qintv;
	double a_dens;
	gfa_ins_t *ins;
	char *pseq;

	gg_map_init(g, old2new);
	max_acnt = mg_gc_index(km, opt->min_mapq, opt->min_map_len, opt->min_depth_len, g, n_seq, gcs, &a_dens, &soff, &qoff, &sintv, &qintv);
	if (max_acnt == 0) return;

	// extract poorly regions
	m_pseq = l_pseq = 0, pseq = 0;
	m_ins = n_ins = 0, ins = 0;
	n_inv = 0;
	KMALLOC(km, sc, max_acnt);
	KMALLOC(km, meta, max_acnt);
	for (t = 0; t < n_seq; ++t) {
		const mg_gchains_t *gt = gcs[t];
		for (i = 0; i < gt->n_gc; ++i) {
			const mg_gchain_t *gc = &gt->gc[i];
			int32_t off_a, off_l, n_ss, far_q;
			mg_msseg_t *ss;
			if (gc->id != gc->parent) continue;
			if (gc->blen < opt->min_map_len || gc->mapq < opt->min_mapq) continue;
			assert(gc->cnt > 0);

			// fill sc[]. This part achieves a similar goal to the one in mg_gchain_extra(). It makes more assumptions, but is logically simpler.
			off_l = gc->off;
			off_a = gt->lc[off_l].off + 1;
			far_q = 0;
			for (j = 1; j < gc->n_anchor; ++j, ++off_a) {
				const mg128_t *q = &gt->a[off_a - 1], *p = &gt->a[off_a];
				const mg_llchain_t *lc = &gt->lc[off_l];
				int32_t s, ed = -1, off_l0 = off_l, pd, qd = (int32_t)p->y - (int32_t)q->y, c = (int32_t)(p->x>>32) - (int32_t)(q->x>>32) - 1;
				if ((int32_t)q->y > far_q) far_q = (int32_t)q->y; // far_q keeps the rightmost query position seen so far
				if (off_a == lc->off + lc->cnt) { // we are at the end of the current lchain
					pd = g->seg[lc->v>>1].len - (int32_t)q->x - 1;
					for (++off_l; off_l < gc->off + gc->cnt && gt->lc[off_l].cnt == 0; ++off_l)
						pd += g->seg[gt->lc[off_l].v>>1].len;
					assert(off_l < gc->off + gc->cnt);
					if (gt->lc[off_l].ed >= 0) ed = gt->lc[off_l].ed;
					pd += (int32_t)p->x + 1;
				} else pd = (int32_t)p->x - (int32_t)q->x;
				if ((opt->flag&MG_G_NO_QOVLP) && (int32_t)p->y < far_q) s = 1; // query overlap
				else if (pd == qd && c == 0) s = -opt->match_pen;
				else if (ed >= 0) {
					int32_t min_d = pd < qd? pd : qd;
					double t = 1. / (1.01 - opt->ggs_max_iden);
					if (t > 10.) t = 10.;
					s = (int32_t)(ed * t - min_d);
				} else if (pd > qd) {
					double x = qd * a_dens;
					x = x > c? x : c;
					s = (int32_t)(x + (pd - qd) * a_dens + .499);
				} else {
					s = (int32_t)(qd * a_dens + .499);
					s = s > c? s : c;
				}
				sc[j - 1] = s;
				meta[j-1] = (uint64_t)pd<<32 | off_l0;
			}

			// get regions to insert
			ss = mg_mss_all(0, gc->n_anchor - 1, sc, 10, 0, &n_ss);
			off_a = gt->lc[gc->off].off;
			for (j = 0; j < n_ss; ++j) {
				const mg128_t *p, *q;
				int32_t st, en, ls, le, span, pd, k, n_ovlp, min_len, is_inv = 0;
				gfa_ins_t I;

				// find the initial positions
				min_len = opt->ggs_min_end_cnt > 0? opt->ggs_min_end_cnt : 0;
				if (min_len < ss[j].sc * opt->ggs_min_end_frac) min_len = ss[j].sc * opt->ggs_min_end_frac;
				if (ss[j].st <= min_len || ss[j].en >= gc->n_anchor - 1 - min_len) continue; // too close to ends
				st = ss[j].st, en = ss[j].en;
				q = &gt->a[off_a + st];
				p = &gt->a[off_a + en];
				span = p->y>>32&0xff;
				I.ctg = t;
				ls = (int32_t)meta[st], le = (int32_t)meta[en]; // first and last lchain; CLOSED interval
				assert(ls <= le);
				I.v[0] = gt->lc[ls].v;
				I.v[1] = gt->lc[le].v;
				I.voff[0] = (int32_t)q->x + 1 - span;
				I.voff[1] = (int32_t)p->x + 1;
				I.coff[0] = (int32_t)q->y + 1 - span;
				I.coff[1] = (int32_t)p->y + 1;
				assert(I.voff[0] <= g->seg[I.v[0]>>1].len);
				assert(I.voff[1] <= g->seg[I.v[1]>>1].len);
				for (k = st, pd = span; k < en; ++k)
					pd += meta[k]>>32;

				if (I.coff[0] > I.coff[1]) {
					if (mg_verbose >= 2 && pd + (I.coff[0] - I.coff[1]) >= opt->min_var_len)
						fprintf(stderr, "[W::%s] query overlap on gchain %d: [%c%s:%d,%c%s:%d|%d] <=> %s:[%d,%d|%d]\n", __func__, t, "><"[I.v[0]&1], g->seg[I.v[0]>>1].name, I.voff[0], "><"[I.v[1]&1], g->seg[I.v[1]>>1].name, I.voff[1], pd, seq[t].name, I.coff[0], I.coff[1], I.coff[1] - I.coff[0]);
					continue; // such overlap can't be properly resolved
				}
				pd -= gfa_ins_adj(g, opt->ggs_shrink_pen, &I, seq[t].seq);

				min_len = pd > I.coff[1] - I.coff[0]? pd : I.coff[1] - I.coff[0];
				if (I.coff[0] <= min_len || I.coff[1] >= seq[t].l_seq - min_len) continue; // test if the event is close to ends again

				// filtering
				if (I.coff[1] - I.coff[0] < opt->min_var_len && pd < opt->min_var_len)
					continue;
				for (k = I.coff[0]; k < I.coff[1]; ++k) { // test ambiguous bases
					int c = seq[t].seq[k];
					if (c == 'n' || c == 'N') break;
				}
				if (k != I.coff[1]) continue; // no ambiguous bases on the insert
				n_ovlp = mg_intv_overlap(km, qoff[t+1] - qoff[t], &qintv[qoff[t]], I.coff[0], I.coff[1], &ovlp, &m_ovlp); // test overlapping on the query
				if (n_ovlp == 0) fprintf(stderr, "[W::%s] query interval %s:%d-%d is not covered\n", __func__, seq[t].name, I.coff[0], I.coff[1]);
				if (n_ovlp != 1) continue;
				for (k = ls; k <= le; ++k) { // find other mappings overlapping with the insert on the graph
					uint32_t v = gt->lc[k].v, len = g->seg[v>>1].len;
					int32_t s = 0, e = len, tmp;
					if (k == ls) s = (int32_t)gt->a[off_a+st].x + 1 - (int32_t)(gt->a[off_a+st].y>>32&0xff);
					if (k == le) e = (int32_t)gt->a[off_a+en].x + 1;
					if (v&1) tmp = s, s = len - e, e = len - tmp;
					n_ovlp = mg_intv_overlap(km, soff[(v>>1)+1] - soff[v>>1], &sintv[soff[v>>1]], s, e, &ovlp, &m_ovlp);
					if (n_ovlp == 0) fprintf(stderr, "[W::%s] graph interval %s:%d-%d is not covered by %s:%d-%d\n", __func__, g->seg[v>>1].name, s, e, seq[t].name, I.coff[0], I.coff[1]); // this should be an assert()
					if (n_ovlp != 1) break;
				}
				if (k <= le) continue;
				if (pd - (I.coff[1] - I.coff[0]) < opt->min_var_len && (I.coff[1] - I.coff[0]) - pd < opt->min_var_len) { // if length difference > min_var_len, just insert
					int32_t qd = I.coff[1] - I.coff[0], mlen, blen, score;
					l_pseq = mg_path2seq(km, g, gt, ls, le, I.voff, &pseq, &m_pseq);
					score = mg_wfa_cmp(km, l_pseq, pseq, qd, &seq[t].seq[I.coff[0]], 5000, &mlen, &blen);
					if (score > 0) {
						if (mlen > blen * opt->ggs_max_iden) continue; // make sure k-mer identity is small enough
						if (blen - mlen < opt->min_var_len * opt->ggs_max_iden) continue;
					} else if (!(opt->flag & MG_G_NO_INV)) {
						mg_revcomp_seq(l_pseq, pseq);
						score = mg_wfa_cmp(km, l_pseq, pseq, qd, &seq[t].seq[I.coff[0]], 5000, &mlen, &blen);
						if (score > 0 && mlen > blen * opt->ggs_min_inv_iden) is_inv = 1;
					}
				}
				if (mg_dbg_flag & MG_DBG_INSERT) {
					int32_t mlen, blen, score, qd = I.coff[1] - I.coff[0];
					l_pseq = mg_path2seq(km, g, gt, ls, le, I.voff, &pseq, &m_pseq);
					fprintf(stderr, "IN\t[%c%s:%d,%c%s:%d|%d] <=> %s:[%d,%d|%d] inv:%d\n", "><"[I.v[0]&1], g->seg[I.v[0]>>1].name, I.voff[0], "><"[I.v[1]&1], g->seg[I.v[1]>>1].name, I.voff[1], pd, seq[t].name, I.coff[0], I.coff[1], I.coff[1] - I.coff[0], is_inv);
					fprintf(stderr, "IP\t%s\nIQ\t", pseq);
					fwrite(&seq[t].seq[I.coff[0]], 1, qd, stderr);
					if (pd - qd < opt->min_var_len && qd - pd < opt->min_var_len) {
						score = mg_wfa_cmp(km, l_pseq, pseq, qd, &seq[t].seq[I.coff[0]], 5000, &mlen, &blen);
					} else score = -1, mlen = 0, blen = pd > qd? pd : qd;
					fprintf(stderr, "\nIS\t%d==%d\tnwcmp:%d\tmlen:%d\tblen:%d\n", pd, l_pseq, score, mlen, blen);
				}
				if (is_inv) { // turn one inversion to two events
					gfa_ins_t I_inv[2];
					I_inv[0].ctg = I_inv[1].ctg = I.ctg;
					// the first event
					I_inv[0].coff[0] = I_inv[0].coff[1] = I.coff[0];
					I_inv[0].v[0] = I.v[0];
					I_inv[0].voff[0] = I.voff[0];
					I_inv[0].v[1] = I.v[1]^1;
					I_inv[0].voff[1] = g->seg[I.v[1]>>1].len - I.voff[1];
					// the second event
					I_inv[1].coff[0] = I_inv[1].coff[1] = I.coff[1];
					I_inv[1].v[0] = I.v[0]^1;
					I_inv[1].voff[0] = g->seg[I.v[0]>>1].len - I.voff[0];
					I_inv[1].v[1] = I.v[1];
					I_inv[1].voff[1] = I.voff[1];
					// insert
					if (n_ins == m_ins) KEXPAND(km, ins, m_ins);
					ins[n_ins++] = I_inv[0];
					if (n_ins == m_ins) KEXPAND(km, ins, m_ins);
					ins[n_ins++] = I_inv[1];
					++n_inv;
				} else {
					if (n_ins == m_ins) KEXPAND(km, ins, m_ins);
					ins[n_ins++] = I;
				}
			}
			kfree(0, ss);
		}
	}
	kfree(km, pseq);
	kfree(km, ovlp);
	kfree(km, sc);
	kfree(km, meta);
	kfree(km, soff); kfree(km, qoff);
	kfree(km, sintv); kfree(km, qintv);

	if (n_ins > 0) {
		char **names, **seqs;
		KMALLOC(km, names, n_seq);
		KMALLOC(km, seqs, n_seq);
		for (i = 0; i < n_seq; ++i)
			names[i] = seq[i].name, seqs[i] = seq[i].seq;
		n_ins = gfa_ins_filter(g, n_ins, ins);
		gfa_augment(g, n_ins, ins, n_seq, (const char*const*)names, (const char*const*)seqs, old2new);
		kfree(km, ins);
		kfree(km, names);
		kfree(km, seqs);
	}
	if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] inserted %d events, including %d inversions\n", __func__,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), n_ins, n_inv);
}

/**********************
 * Graph augmentation *
 **********************/

typedef struct {
	int32_t lc, vo, qo, po, len, op, sc;
} ed_intv_t;

static int32_t gg_count_intv(const gfa_t *g, const mg_gchains_t *gt, int32_t i)
{
	const mg_gchain_t *gc = &gt->gc[i];
	int32_t j, l = gc->off, x = gc->ps, n = 0;
	assert(gc->p);
	for (j = 0; j < gc->p->n_cigar; ++j) {
		int32_t op = gc->p->cigar[j]&0xf, len = gc->p->cigar[j]>>4, rl = len;
		assert(op == 1 || op == 2 || op == 7 || op == 8);
		if (op == 2 || op == 7 || op == 8) {
			while (x + rl > g->seg[gt->lc[l].v>>1].len) {
				rl -= g->seg[gt->lc[l].v>>1].len - x;
				++n, ++l, x = 0;
			}
			x += rl;
		}
		++n;
	}
	return n;
}

static void gg_write_intv(const gfa_t *g, const mg_gchains_t *gt, int32_t i, ed_intv_t *intv)
{
	const mg_gchain_t *gc = &gt->gc[i];
	int32_t j, l = gc->off, pl = 0, x = gc->ps, y = gc->qs, n = 0;
	ed_intv_t *p;
	assert(gc->p);
	for (j = 0; j < gc->p->n_cigar; ++j) {
		int32_t op = gc->p->cigar[j]&0xf, len = gc->p->cigar[j]>>4, rl = len;
		if (op == 2 || op == 7 || op == 8) {
			while (x + rl > g->seg[gt->lc[l].v>>1].len) {
				p = &intv[n++];
				p->lc = l, p->vo = x, p->qo = y, p->po = pl, p->len = g->seg[gt->lc[l].v>>1].len - x, p->op = op;
				if (op == 7 || op == 8) y += p->len;
				rl -= p->len, pl += p->len, ++l, x = 0;
			}
		}
		p = &intv[n++];
		p->lc = l, p->vo = x, p->qo = y, p->po = pl, p->len = rl, p->op = op;
		if (op == 7 || op == 8) x += rl, y += rl, pl += rl;
		else if (op == 1) y += rl;
		else if (op == 2) x += rl, pl += rl;
	}
	assert(y == gc->qe && pl == gc->pe - gc->ps);
}

static void gg_score_intv(int32_t n_intv, ed_intv_t *intv)
{
	int32_t j;
	for (j = 0; j < n_intv; ++j) {
		int32_t s;
		if (intv[j].op == 7)
			s = intv[j].len >= 10? -intv[j].len : 0;
		else s = intv[j].len;
		intv[j].sc = s;
	}
}

static void gg_merge_seg(const ed_intv_t *intv, int32_t n_ss, mg_msseg_t *ss)
{
	int32_t j0, j;
	for (j0 = 0, j = 1; j < n_ss; ++j) {
		mg_msseg_t *s0 = &ss[j0], *s1 = &ss[j];
		int32_t i, mid = 0;
		for (i = s0->en + 1; i < s1->st; ++i)
			mid += intv[i].sc;
		//fprintf(stderr, "XX\t%d\t%d\t%d\t%d\t%d\t%d\n", j, s0->sc, mid, s1->sc, s0->en+1, s1->st);
		if (-mid < s0->sc * 0.2 && -mid < s1->sc * 0.2) { // FIXME: mid is sometimes 0
			s0->en = s1->en, s0->sc += s1->sc + mid;
			s1->st = s1->en, s1->sc = 0;
		} else j0 = j;
	}
}

/**************
 * End events *
 **************/

// The next vertex walking outward from v: the continuation of v's own stable sequence (the reference, or an alt such
// as an earlier end event's tip that later inserts have split) if there is one, else the only arc.  At a tip, *is_tip
// is set; (uint32_t)-1 is returned there and where the way on is ambiguous.
static uint32_t gg_tip_next(const gfa_t *g, uint32_t v, int *is_tip)
{
	uint32_t i, n = gfa_arc_n(g, v), n_live = 0, w = (uint32_t)-1, w_ref = (uint32_t)-1;
	const gfa_arc_t *a = gfa_arc_a(g, v);
	const gfa_seg_t *s = &g->seg[v>>1];
	*is_tip = 0;
	for (i = 0; i < n; ++i) {
		const gfa_seg_t *t;
		if (a[i].del) continue;
		++n_live, w = a[i].w;
		t = &g->seg[a[i].w>>1];
		if (s->rank == t->rank && s->snid == t->snid && (v&1) == (a[i].w&1)
			&& ((v&1) == 0? t->soff == s->soff + s->len : s->soff == t->soff + t->len))
			w_ref = a[i].w;
	}
	if (n_live == 0) {
		*is_tip = 1;
		return (uint32_t)-1;
	}
	if (w_ref != (uint32_t)-1) return w_ref;
	return n_live == 1? w : (uint32_t)-1;
}

typedef struct { int32_t seg, st, en; } gg_span_t; // a forward-strand interval on a segment

static inline void gg_span_push(void *km, const gfa_t *g, uint32_t w, int32_t woff, gg_span_t **a, int32_t *n, int32_t *m)
{
	int32_t len = g->seg[w>>1].len;
	if (*n == *m) KEXPAND(km, *a, *m);
	(*a)[*n].seg = w>>1;
	if ((w&1) == 0) (*a)[*n].st = woff, (*a)[*n].en = len;
	else (*a)[*n].st = 0, (*a)[*n].en = len - woff;
	++*n;
}

// distance from offset woff on vertex w to the tip reached by walking outward; -1 if it is beyond max_d or ambiguous.
// The stretch walked is put in *sp, as forward-strand intervals on segments.
static int32_t gg_dist_to_tip(void *km, const gfa_t *g, uint32_t w, int32_t woff, int32_t max_d, gg_span_t **sp, int32_t *n_sp, int32_t *m_sp)
{
	int32_t d = g->seg[w>>1].len - woff, n_step = 0;
	*n_sp = 0;
	gg_span_push(km, g, w, woff, sp, n_sp, m_sp);
	while (d <= max_d && n_step++ < 1000000) {
		int is_tip;
		uint32_t u = gg_tip_next(g, w, &is_tip);
		if (is_tip) return d;
		if (u == (uint32_t)-1) return -1;
		w = u, d += g->seg[w>>1].len;
		gg_span_push(km, g, w, 0, sp, n_sp, m_sp);
	}
	return -1;
}

// whether chain gc covers any of the spans, on the forward strand of their segments (the way mg_gc_index() places it)
static int gg_chain_on_spans(const gfa_t *g, const mg_gchains_t *gt, const mg_gchain_t *gc, const gg_span_t *sp, int32_t n_sp)
{
	int32_t j, k;
	for (j = 0; j < gc->cnt; ++j) {
		uint32_t v = gt->lc[gc->off + j].v;
		int32_t len = g->seg[v>>1].len, st = 0, en = len, tmp;
		if (gc->p && j == 0) st = gc->p->ss;
		if (gc->p && j == gc->cnt - 1) en = gc->p->ee;
		if (v&1) tmp = st, st = len - en, en = len - tmp;
		for (k = 0; k < n_sp; ++k)
			if (sp[k].seg == (int32_t)(v>>1) && st < sp[k].en && sp[k].st < en) return 1;
	}
	return 0;
}

// whether a confident primary chain of gt lies on the spans
static int gg_conf_on_spans(const mg_ggopt_t *opt, const gfa_t *g, const mg_gchains_t *gt, const gg_span_t *sp, int32_t n_sp)
{
	int32_t i;
	for (i = 0; i < gt->n_gc; ++i) {
		const mg_gchain_t *c = &gt->gc[i];
		if (c->id != c->parent || c->flt) continue;
		if (c->blen >= opt->min_depth_len && c->mapq >= opt->min_mapq && gg_chain_on_spans(g, gt, c, sp, n_sp)) return 1;
	}
	return 0;
}

// up to lp bases of the graph walking outward from offset woff on vertex w, upper-cased
static int32_t gg_tip_seq(void *km, const gfa_t *g, uint32_t w, int32_t woff, int32_t lp, char **buf, int32_t *cap)
{
	int32_t l = 0, n_step = 0;
	if (*cap < lp + 1) {
		*cap = lp + 1;
		KREALLOC(km, *buf, *cap);
	}
	while (l < lp && n_step++ < 1000000) {
		const gfa_seg_t *s = &g->seg[w>>1];
		int32_t j;
		int is_tip;
		uint32_t u;
		for (j = woff; j < s->len && l < lp; ++j)
			(*buf)[l++] = toupper((w&1) == 0? s->seq[j] : gfa_comp_table[(uint8_t)s->seq[s->len - 1 - j]]);
		u = gg_tip_next(g, w, &is_tip);
		if (is_tip || u == (uint32_t)-1) break;
		w = u, woff = 0;
	}
	(*buf)[l] = 0;
	return l;
}

// telomere repeats in s[st,en): the right end of a sequence reads TTAGGG, the left end CCCTAA
static int32_t gg_telo_cnt(const char *s, int32_t st, int32_t en, int right)
{
	const char *m = right? "TTAGGG" : "CCCTAA";
	int32_t i, n = 0;
	for (i = st; i + 6 <= en; ++i)
		if (memcmp(&s[i], m, 6) == 0) ++n, i += 5;
	return n;
}

// the length of the telomeric run at one end of s: 100bp windows, from the end inward, that are at least half repeat
static int32_t gg_telo_len(const char *s, int32_t l, int right)
{
	int32_t x;
	for (x = 0; x + 100 <= l; x += 100) {
		int32_t st = right? l - x - 100 : x;
		if (gg_telo_cnt(s, st, st + 100, right) * 6 * 2 < 100) break;
	}
	return x;
}

typedef struct {
	gfa_ins_t ins;
	gg_span_t at;           // the graph next to the attachment, inward
	uint64_t key;           // query<<32 | chain<<1 | side
	int32_t ovh, telo, d;   // the overhang, its telomeric run and the distance from the attachment to the tip
	int32_t sec_off, n_sec; // the chains of the query that the event suppresses: sec[sec_off, sec_off+n_sec)
} gg_end_t;

typedef struct { // the end events of a round, and buffers
	int32_t n_ev, m_ev, n_sec, m_sec, n_sp, m_sp, m_pseq, m_qseq;
	gg_end_t *ev;
	int32_t *sec;
	gg_span_t *sp;
	char *pseq, *qseq;
} gg_endbuf_t;

// the end events of query t, each tested against the chains of the query, but those in vk[], vetoed in an earlier round;
// the chains an event suppresses are flagged (flt) as it is found.  With query pieces (pc), a piece end that is a cut
// is not a contig end, and the other pieces of the contig count as the query on the walk to the tip
static void gg_end_query(void *km, const mg_ggopt_t *opt, const gfa_t *g, int32_t t, const mg_bseq1_t *seq1, mg_gchains_t *gt,
						 int32_t n_vk, const uint64_t *vk, int dbg, gg_endbuf_t *b, int32_t n_seq, mg_gchains_t *const* gcs, const mg_qpiece_t *pc)
{
	const char *s = seq1->seq;
	int32_t i, k, side, l_seq = seq1->l_seq, qoff = pc? pc[t].off : 0;
	for (i = 0; i < gt->n_gc; ++i) {
		mg_gchain_t *gc = &gt->gc[i];
		if (gc->id != gc->parent || gc->flt) continue;
		if (gc->p == 0 || gc->blen < opt->min_map_len || gc->mapq < opt->min_mapq) continue;
		for (side = 0; side < 2; ++side) { // 0: [qe,l_seq) past the last anchor; 1: [0,qs) before the first
			uint64_t key = (uint64_t)t<<32 | (uint64_t)i<<1 | side;
			gfa_ins_t I;
			gg_span_t at;
			gg_end_t *e;
			uint32_t w, va;
			int32_t woff, d, ovh, telo = 0, lp, l_pseq, i2, *sec1, n_sec, veto, mlen, blen, score, diff, longer;
			if (pc && pc[t].cut[side == 0? 1 : 0]) continue; // a cut, not a contig end
			for (k = 0; k < n_vk && vk[k] != key; ++k);
			if (k < n_vk) continue; // vetoed by another query's chain
			I.ctg = t;
			if (side == 0) {
				I.v[0] = gt->lc[gc->off + gc->cnt - 1].v, I.voff[0] = gc->p->ee;
				I.v[1] = GFA_INS_NONE, I.voff[1] = -1;
				I.coff[0] = gc->qe, I.coff[1] = l_seq;
			} else {
				I.v[1] = gt->lc[gc->off].v, I.voff[1] = gc->p->ss;
				I.v[0] = GFA_INS_NONE, I.voff[0] = -1;
				I.coff[0] = 0, I.coff[1] = gc->qs;
			}
#define GG_END_SKIP(why) { if (dbg) fprintf(stderr, "IX\t%s:[%d,%d) side:%d %s\n", seq1->name, qoff + I.coff[0], qoff + I.coff[1], side, (why)); continue; }
			ovh = I.coff[1] - I.coff[0];
			if (ovh < opt->min_var_len) continue;
			if (ovh < opt->ggs_tip_min || ovh > opt->ggs_tip_max) GG_END_SKIP("length");
			if (opt->ggs_tip_telo > 0) { // the query end must be a telomere
				int32_t win = opt->ggs_tip_telo < l_seq? opt->ggs_tip_telo : l_seq;
				int32_t st = side == 0? l_seq - win : 0;
				if (gg_telo_cnt(s, st, st + win, side == 0) * 6 * 2 < win) GG_END_SKIP("no-telomere");
				telo = gg_telo_len(s, l_seq, side == 0);
			}
			for (k = I.coff[0]; k < I.coff[1]; ++k) // no ambiguous bases
				if (s[k] == 'N' || s[k] == 'n') break;
			if (k != I.coff[1]) GG_END_SKIP("N");
			ovh -= gfa_ins_adj1(g, opt->ggs_shrink_pen, &I, s);
			if (ovh < opt->min_var_len) GG_END_SKIP("shrunk");
			if (ovh - telo < opt->ggs_tip_min) GG_END_SKIP("telomere-only"); // little more than a longer telomere
			if (side == 0) w = I.v[0], woff = I.voff[0];
			else w = I.v[1]^1, woff = g->seg[I.v[1]>>1].len - I.voff[1];
			d = gg_dist_to_tip(km, g, w, woff, opt->ggs_tip_dist, &b->sp, &b->n_sp, &b->m_sp);
			if (d <= 0) GG_END_SKIP(d == 0? "at-end" : "not-near-end"); // too far from an end, ambiguous, or right at the end (an extension, not a fork)
			if (b->n_sec + gt->n_gc > b->m_sec) {
				b->m_sec = b->n_sec + gt->n_gc;
				KREALLOC(km, b->sec, b->m_sec);
			}
			sec1 = &b->sec[b->n_sec]; // the chains this event would suppress
			for (i2 = 0, n_sec = 0, veto = 0; i2 < gt->n_gc; ++i2) { // the query's other chains
				mg_gchain_t *c2 = &gt->gc[i2];
				int32_t ov, conf;
				if (i2 == i || c2->id != c2->parent || c2->flt) continue;
				conf = c2->blen >= opt->min_depth_len && c2->mapq >= opt->min_mapq;
				if (conf && gg_chain_on_spans(g, gt, c2, b->sp, b->n_sp)) { // the query itself aligns to the end walked to
					veto = 2;
					break;
				}
				ov = (c2->qe < I.coff[1]? c2->qe : I.coff[1]) - (c2->qs > I.coff[0]? c2->qs : I.coff[0]);
				if (ov <= 0) continue;
				if (i2 > i && ov > 0.5 * (c2->qe - c2->qs)) sec1[n_sec++] = i2; // gc->gc[] is sorted by score
				else if (i2 < i || conf) {
					veto = 1;
					break;
				}
			}
			for (k = t - 1; pc && !veto && k >= 0 && pc[k].ctg == pc[t].ctg; --k) // the other pieces of the contig: their chains
				veto = gg_conf_on_spans(opt, g, gcs[k], b->sp, b->n_sp)? 2 : 0;     // are all off the overhang on the query
			for (k = t + 1; pc && !veto && k < n_seq && pc[k].ctg == pc[t].ctg; ++k)
				veto = gg_conf_on_spans(opt, g, gcs[k], b->sp, b->n_sp)? 2 : 0;
			if (veto) GG_END_SKIP(veto == 2? "on-walk" : "veto");
			// as for other events, no other confident chain of the batch may cover the attachment: test the 1kb inward
			// of it, as the shrink can move the attachment past the first anchor of an identical chain.  The query's
			// own chains are tested here, the other queries' ones by gg_end_events()
			va = side == 0? I.v[0] : I.v[1];
			{
				int32_t len = g->seg[va>>1].len, st, en, tmp;
				if (side == 0) st = I.voff[0] - 1000, en = I.voff[0];
				else st = I.voff[1], en = I.voff[1] + 1000;
				if (st < 0) st = 0;
				if (en > len) en = len;
				if (va&1) tmp = st, st = len - en, en = len - tmp;
				at.seg = va>>1, at.st = st, at.en = en;
			}
			for (i2 = 0; i2 < gt->n_gc; ++i2) {
				const mg_gchain_t *c3 = &gt->gc[i2];
				if (i2 == i || c3->id != c3->parent || c3->flt) continue;
				if (c3->blen < opt->min_depth_len || c3->mapq < opt->min_mapq) continue;
				for (k = 0; k < n_sec && sec1[k] != i2; ++k);
				if (k < n_sec) continue; // about to be suppressed
				if (gg_chain_on_spans(g, gt, c3, &at, 1)) break;
			}
			if (i2 < gt->n_gc) GG_END_SKIP("multi-cover");
			// where the overhang and the reference's remaining end are of similar length, they must differ
			diff = ovh > d? ovh - d : d - ovh;
			longer = ovh > d? ovh : d;
			if (diff < opt->min_var_len || diff < longer / 10) {
				lp = ovh < d? ovh : d;
				if (lp > 10000) lp = 10000;
				l_pseq = gg_tip_seq(km, g, w, woff, lp, &b->pseq, &b->m_pseq);
				if (b->m_qseq < lp + 1) {
					b->m_qseq = lp + 1;
					KREALLOC(km, b->qseq, b->m_qseq);
				}
				if (side == 0) memcpy(b->qseq, &s[I.coff[0]], lp);
				else for (k = 0; k < lp; ++k) b->qseq[k] = gfa_comp_table[(uint8_t)s[I.coff[1] - 1 - k]];
				b->qseq[lp] = 0;
				score = mg_wfa_cmp(km, l_pseq, b->pseq, lp, b->qseq, 5000, &mlen, &blen);
				if (score > 0 && mlen > blen * opt->ggs_max_iden) GG_END_SKIP("same-as-ref-end");
			}
#undef GG_END_SKIP
			for (k = 0; k < n_sec; ++k) // so that the query's later events do not see them
				gt->gc[sec1[k]].flt = 1;
			if (b->n_ev == b->m_ev) KEXPAND(km, b->ev, b->m_ev);
			e = &b->ev[b->n_ev++];
			e->ins = I, e->at = at, e->key = key, e->ovh = ovh, e->telo = telo, e->d = d;
			e->sec_off = b->n_sec, e->n_sec = n_sec;
			b->n_sec += n_sec;
		}
	}
}

// End events.  A confident primary chain's overhang past its last (or before its first) anchor that reaches a
// telomeric query end, where walking on from the attachment along the graph reaches a tip (a chromosome end) within
// ggs_tip_dist, is added as an insert attached on that side only: a new tip forking off next to the reference's own
// end, so a terminal block that differs from the reference's (often a copy of another chromosome's subtelomere) gets
// into the graph.  A lower-scoring chain mostly inside the overhang, such as the overhang aligned to another
// chromosome's end, would have been a secondary had the overhang been aligned; it is suppressed (flt).  The event is
// vetoed by a confident chain that lies on the stretch walked to the tip (the overhang is then the reference's own end,
// with something inserted inside it), by a higher-scoring or confident chain that crosses into the overhang, and by a
// second confident chain covering the attachment.  The chains of other queries are tested last, once every query's
// events have suppressed theirs; the events are then found again without those they vetoed, until none is vetoed.
// Returns the number of events added.
static int32_t gg_end_events(void *km, const mg_ggopt_t *opt, const gfa_t *g, int32_t n_seq, const mg_bseq1_t *seq,
							 mg_gchains_t *const* gcs, const mg_qpiece_t *pc, gfa_ins_t **ins, int32_t *n_ins, int32_t *m_ins, int32_t *n_sup)
{
	int32_t t, j, k, round, n_end = 0, n_vk = 0, m_vk = 0, n_vk0;
	uint64_t *vk = 0;
	uint8_t *redo;
	gg_endbuf_t b;

	memset(&b, 0, sizeof(b));
	KCALLOC(km, redo, n_seq);
	for (round = 0;; ++round) {
		b.n_ev = b.n_sec = 0;
		for (t = 0; t < n_seq; ++t) {
			gg_end_query(km, opt, g, t, &seq[t], gcs[t], n_vk, vk, (mg_dbg_flag & MG_DBG_INSERT) && (round == 0 || redo[t]), &b, n_seq, gcs, pc);
			redo[t] = 0;
		}
		// the other queries' chains that cover the attachment, tested once every query's events have suppressed theirs
		for (j = 0, n_vk0 = n_vk; j < b.n_ev; ++j) {
			const gg_end_t *e = &b.ev[j];
			int32_t t2, i2 = 0;
			for (t2 = 0; t2 < n_seq; ++t2) {
				const mg_gchains_t *gt2 = gcs[t2];
				if (t2 == e->ins.ctg) continue;
				for (i2 = 0; i2 < gt2->n_gc; ++i2) {
					const mg_gchain_t *c3 = &gt2->gc[i2];
					if (c3->id != c3->parent || c3->flt) continue;
					if (c3->blen < opt->min_depth_len || c3->mapq < opt->min_mapq) continue;
					if (gg_chain_on_spans(g, gt2, c3, &e->at, 1)) break;
				}
				if (i2 < gt2->n_gc) break;
			}
			if (t2 == n_seq) continue;
			if (mg_dbg_flag & MG_DBG_INSERT)
				fprintf(stderr, "IX\t%s:[%d,%d) side:%d %s\n", seq[e->ins.ctg].name, (pc? pc[e->ins.ctg].off : 0) + e->ins.coff[0],
						(pc? pc[e->ins.ctg].off : 0) + e->ins.coff[1], (int)(e->key&1), "multi-cover");
			if (n_vk == m_vk) KEXPAND(km, vk, m_vk);
			vk[n_vk++] = e->key;
			redo[e->ins.ctg] = 1;
		}
		if (n_vk == n_vk0) break;
		// a vetoed event gives back the chains it suppressed.  They may cover another event's attachment, change the
		// tests of the other events of their query, or have events of their own, so the round is redone without the
		// vetoed events.  A veto is never undone, so this ends, and every round depends on the vetoes before it, not
		// on the order of the queries
		for (j = 0; j < b.n_ev; ++j)
			for (k = 0; k < b.ev[j].n_sec; ++k)
				gcs[b.ev[j].ins.ctg]->gc[b.sec[b.ev[j].sec_off + k]].flt = 0;
	}
	for (j = 0; j < b.n_ev; ++j) {
		const gg_end_t *e = &b.ev[j];
		const gfa_ins_t *p = &e->ins;
		uint32_t va = p->v[0] != GFA_INS_NONE? p->v[0] : p->v[1];
		if (mg_dbg_flag & MG_DBG_INSERT)
			fprintf(stderr, "IE\t%s:[%d,%d|%d] telo:%d %c%s:%d dist_to_end:%d suppressed:%d\n", seq[p->ctg].name,
					(pc? pc[p->ctg].off : 0) + p->coff[0], (pc? pc[p->ctg].off : 0) + p->coff[1], e->ovh, e->telo,
					"><"[va&1], g->seg[va>>1].name, p->v[0] != GFA_INS_NONE? p->voff[0] : p->voff[1], e->d, e->n_sec);
		if (*n_ins == *m_ins) KEXPAND(km, *ins, *m_ins);
		(*ins)[(*n_ins)++] = *p;
		*n_sup += e->n_sec;
		++n_end;
	}
	kfree(km, redo);
	kfree(km, vk);
	kfree(km, b.ev);
	kfree(km, b.sec);
	kfree(km, b.sp);
	kfree(km, b.pseq);
	kfree(km, b.qseq);
	return n_end;
}

// With query pieces (pc non-NULL), seq[] are pieces of the file's contigs, consecutive within a contig, and gcs[] their
// chains.  Events are found on the pieces, tested for nearness to the ends of the contig rather than of the piece, and
// put back on their contig before the graph is augmented, so that the new segments are named as without pieces.
// Does an event end at a base that --ggs-skip leaves out? The base kept next to the end: before voff on v if !right, at voff if right.
static int gg_skip_end(const mg_skipm_t *sm, const gfa_t *g, uint32_t v, int32_t voff, int right)
{
	int32_t len = g->seg[v>>1].len, off = right? voff : voff - 1;
	if (off < 0) off = 0;
	if (off >= len) off = len - 1;
	if (v&1) off = len - 1 - off; // on the segment's forward strand
	return mg_skipm_hit(sm, g, (uint64_t)(v>>1)<<32 | (uint32_t)off<<1);
}

void mg_ggsimple_cigar(void *km, const mg_ggopt_t *opt, gfa_t *g, int32_t n_seq, const mg_bseq1_t *seq, mg_gchains_t *const* gcs, const mg_qpiece_t *pc, const mg_skipm_t *sm,
					   int32_t *old2new)
{
	int32_t t, i, *soff = 0, *qoff = 0, max_acnt, m_ovlp = 0, *ovlp = 0, n_ins = 0, m_ins, n_inv, n_end = 0, n_sup = 0, n_skip = 0;
	int32_t l_pseq, m_pseq;
	mg_intv_t *sintv = 0, *qintv = 0;
	double a_dens;
	gfa_ins_t *ins;
	char *pseq;

	gg_map_init(g, old2new);
	m_ins = n_ins = 0, ins = 0;
	if (opt->flag & MG_G_ENDS) // before indexing, so that the chains they suppress are left out of the index
		n_end = gg_end_events(km, opt, g, n_seq, seq, gcs, pc, &ins, &n_ins, &m_ins, &n_sup);
	max_acnt = mg_gc_index(km, opt->min_mapq, opt->min_map_len, opt->min_depth_len, g, n_seq, gcs, &a_dens, &soff, &qoff, &sintv, &qintv);
	if (max_acnt == 0 && n_ins == 0) return;

	// extract poorly regions
	m_pseq = l_pseq = 0, pseq = 0;
	n_inv = 0;
	for (t = 0; max_acnt > 0 && t < n_seq; ++t) {
		const mg_gchains_t *gt = gcs[t];
		int32_t n_idx = 0; // number of this sequence's chains in the interval index so far
		int32_t poff = pc? pc[t].off : 0, l_ctg = pc? pc[t].ctg_len : seq[t].l_seq; // the piece on its contig
		for (i = 0; i < gt->n_gc; ++i) {
			const mg_gchain_t *gc = &gt->gc[i];
			int32_t j, n_ss, n_intv, *sc, cid = -1;
			ed_intv_t *intv;
			mg_msseg_t *ss;
			if (gc->id != gc->parent || gc->flt) continue; // as mg_gc_index() skips it
			if (gc->blen >= opt->min_depth_len && gc->mapq >= opt->min_mapq) cid = qoff[t] + n_idx++; // as numbered by mg_gc_index()
			if (gc->p == 0 || gc->blen < opt->min_map_len || gc->mapq < opt->min_mapq) continue;
			assert(gc->cnt > 0);

			n_intv = gg_count_intv(g, gt, i);
			KCALLOC(km, intv, n_intv);
			gg_write_intv(g, gt, i, intv);
			gg_score_intv(n_intv, intv);
			KCALLOC(km, sc, n_intv);
			for (j = 0; j < n_intv; ++j) sc[j] = intv[j].sc;
			ss = mg_mss_all(0, n_intv, sc, opt->min_var_len, 2 * opt->min_var_len, &n_ss);
			gg_merge_seg(intv, n_ss, ss);

			// get regions to insert
			for (j = 0; j < n_ss; ++j) {
				int32_t st, en, pd, k, n_ovlp, min_len, is_inv = 0, ls, le;
				gfa_ins_t I;
				ed_intv_t *is, *ie;

				// find the initial positions
				st = ss[j].st, en = ss[j].en; // this is a CLOSED interval
				if (st == en) continue;
				is = &intv[st], ie = &intv[en - 1];
				assert(is->op != 7 && ie->op != 7);

				ls = is->lc, le = ie->lc;
				I.ctg = t;
				I.v[0] = gt->lc[ls].v;
				I.v[1] = gt->lc[le].v;
				I.voff[0] = is->vo;
				I.voff[1] = ie->vo + (ie->op != 1? ie->len : 0);
				I.coff[0] = is->qo;
				I.coff[1] = ie->qo + (ie->op != 2? ie->len : 0);
				assert(I.voff[0] <= g->seg[I.v[0]>>1].len);
				assert(I.voff[1] <= g->seg[I.v[1]>>1].len);

				if (I.voff[0] == 0) { // if an insert starts at pos 0, make it start at the end of the previous vertex in the chain
					assert(ls - 1 >= gc->off);
					I.v[0] = gt->lc[--ls].v;
					I.voff[0] = g->seg[I.v[0]>>1].len;
				}
				if (I.voff[1] == g->seg[I.v[1]>>1].len) { // if an insert ends at the end of the vertex, make it end at the beginning of the next vertex
					assert(le + 1 < gc->off + gc->cnt);
					I.v[1] = gt->lc[++le].v;
					I.voff[1] = 0;
				}

				pd = ie->po + (ie->op != 1? ie->len : 0) - is->po;
				pd -= gfa_ins_adj(g, opt->ggs_shrink_pen, &I, seq[t].seq);

				min_len = pd > I.coff[1] - I.coff[0]? pd : I.coff[1] - I.coff[0];
				if (poff + I.coff[0] <= min_len || poff + I.coff[1] >= l_ctg - min_len) continue; // test if the event is close to ends again

				// filtering
				if (I.coff[1] - I.coff[0] < opt->min_var_len && pd < opt->min_var_len)
					continue;
				if (sm && (gg_skip_end(sm, g, I.v[0], I.voff[0], 0) || gg_skip_end(sm, g, I.v[1], I.voff[1], 1))) { // an end inside --ggs-skip
					++n_skip; // a chain can bridge a skipped interval, and its base alignment then puts the event inside
					continue;
				}
				for (k = I.coff[0]; k < I.coff[1]; ++k) { // test ambiguous bases
					int c = seq[t].seq[k];
					if (c == 'n' || c == 'N') break;
				}
				if (k != I.coff[1]) continue; // no ambiguous bases on the insert
				n_ovlp = mg_intv_overlap(km, qoff[t+1] - qoff[t], &qintv[qoff[t]], I.coff[0], I.coff[1], &ovlp, &m_ovlp); // test overlapping on the query
				if (n_ovlp == 0) fprintf(stderr, "[W::%s] query interval %s:%d-%d is not covered\n", __func__, seq[t].name, I.coff[0], I.coff[1]);
				if (n_ovlp != 1) continue;
				for (k = is->lc; k <= ie->lc; ++k) { // find other mappings overlapping with the insert on the graph
					uint32_t v = gt->lc[k].v, len = g->seg[v>>1].len;
					int32_t s = 0, e = len, tmp;
					if (k == is->lc) s = is->vo;
					if (k == ie->lc) e = ie->vo + (ie->op != 1? ie->len : 0);
					if (v&1) tmp = s, s = len - e, e = len - tmp;
					if (s == e) {
						if (s == 0) ++e;
						else --s;
					}
					n_ovlp = mg_intv_overlap(km, soff[(v>>1)+1] - soff[v>>1], &sintv[soff[v>>1]], s, e, &ovlp, &m_ovlp);
					if (n_ovlp == 0) fprintf(stderr, "[W::%s] graph interval %c%s:%d-%d is not covered by %s:%d-%d\n", __func__, "><"[v&1], g->seg[v>>1].name, s, e, seq[t].name, I.coff[0], I.coff[1]); // this should be an assert()
					if (n_ovlp > 1 && (opt->flag & MG_G_SELF_OVLP) && cid >= 0) { // a chain that passes a segment twice (e.g. through inverted copies) only overlaps itself
						int32_t q;
						for (q = 0; q < n_ovlp; ++q)
							if (sintv[soff[v>>1] + ovlp[q]].i != cid) break;
						if (q == n_ovlp) n_ovlp = 1;
					}
					if (n_ovlp != 1) break;
				}
				if (k <= ie->lc) continue;
				if (pd - (I.coff[1] - I.coff[0]) < opt->min_var_len && (I.coff[1] - I.coff[0]) - pd < opt->min_var_len) { // if length difference > min_var_len, just insert
					int32_t qd = I.coff[1] - I.coff[0], mlen, blen, score = 0;
					l_pseq = mg_path2seq(km, g, gt, ls, le, I.voff, &pseq, &m_pseq);
					score = mg_wfa_cmp(km, l_pseq, pseq, qd, &seq[t].seq[I.coff[0]], 5000, &mlen, &blen);
					if (score > 0) {
						if (mlen > blen * opt->ggs_max_iden) continue; // make sure k-mer identity is small enough
						if (blen - mlen < opt->min_var_len * opt->ggs_max_iden) continue;
					} else if (!(opt->flag & MG_G_NO_INV)) {
						mg_revcomp_seq(l_pseq, pseq);
						score = mg_wfa_cmp(km, l_pseq, pseq, qd, &seq[t].seq[I.coff[0]], 5000, &mlen, &blen);
						if (score > 0 && mlen > blen * opt->ggs_min_inv_iden) is_inv = 1;
					}
				}
				if (mg_dbg_flag & MG_DBG_INSERT) {
					int32_t mlen, blen, score, qd = I.coff[1] - I.coff[0];
					l_pseq = mg_path2seq(km, g, gt, ls, le, I.voff, &pseq, &m_pseq);
					fprintf(stderr, "IN\t[%c%s:%d,%c%s:%d|%d] <=> %s:[%d,%d|%d] inv:%d\n", "><"[I.v[0]&1], g->seg[I.v[0]>>1].name, I.voff[0], "><"[I.v[1]&1], g->seg[I.v[1]>>1].name, I.voff[1], pd, seq[t].name, poff + I.coff[0], poff + I.coff[1], I.coff[1] - I.coff[0], is_inv);
					fprintf(stderr, "IP\t%s\nIQ\t", pseq);
					fwrite(&seq[t].seq[I.coff[0]], 1, qd, stderr);
					if (pd - qd < opt->min_var_len && qd - pd < opt->min_var_len) {
						score = mg_wfa_cmp(km, l_pseq, pseq, qd, &seq[t].seq[I.coff[0]], 5000, &mlen, &blen);
					} else score = -1, mlen = 0, blen = pd > qd? pd : qd;
					fprintf(stderr, "\nIS\t%d==%d\tnwcmp:%d\tmlen:%d\tblen:%d\n", pd, l_pseq, score, mlen, blen);
					//if (I.voff[0] == 2305301) { for (k = st; k < en; ++k) fprintf(stderr, "%d%c", intv[k].len, "MIDNSHP=XB"[intv[k].op]); fprintf(stderr, "\n"); }
				}
				if (is_inv) { // turn one inversion to two events
					gfa_ins_t I_inv[2];
					I_inv[0].ctg = I_inv[1].ctg = I.ctg;
					// the first event
					I_inv[0].coff[0] = I_inv[0].coff[1] = I.coff[0];
					I_inv[0].v[0] = I.v[0];
					I_inv[0].voff[0] = I.voff[0];
					I_inv[0].v[1] = I.v[1]^1;
					I_inv[0].voff[1] = g->seg[I.v[1]>>1].len - I.voff[1];
					// the second event
					I_inv[1].coff[0] = I_inv[1].coff[1] = I.coff[1];
					I_inv[1].v[0] = I.v[0]^1;
					I_inv[1].voff[0] = g->seg[I.v[0]>>1].len - I.voff[0];
					I_inv[1].v[1] = I.v[1];
					I_inv[1].voff[1] = I.voff[1];
					// insert
					if (n_ins == m_ins) KEXPAND(km, ins, m_ins);
					ins[n_ins++] = I_inv[0];
					if (n_ins == m_ins) KEXPAND(km, ins, m_ins);
					ins[n_ins++] = I_inv[1];
					++n_inv;
				} else {
					if (n_ins == m_ins) KEXPAND(km, ins, m_ins);
					ins[n_ins++] = I;
				}
			}
			kfree(0, ss); // this is allocated from malloc() inside mg_mss_all()
			kfree(km, intv);
			kfree(km, sc);
		}
	}
	kfree(km, pseq);
	kfree(km, ovlp);
	if (max_acnt > 0) { // mg_gc_index() allocates nothing when it finds no chain
		kfree(km, soff); kfree(km, qoff);
		kfree(km, sintv); kfree(km, qintv);
	}

	if (n_ins > 0) {
		char **names, **seqs;
		int32_t n_ctg = n_seq;
		KMALLOC(km, names, n_seq);
		KMALLOC(km, seqs, n_seq);
		if (pc) { // events back on their contigs; then all is as without pieces
			for (i = 0; i < n_ins; ++i) {
				gfa_ins_t *p = &ins[i];
				p->coff[0] += pc[p->ctg].off, p->coff[1] += pc[p->ctg].off;
				p->ctg = pc[p->ctg].ctg;
			}
			for (i = 0, n_ctg = 0; i < n_seq; ++i)
				if (pc[i].off == 0) { // a contig's first piece
					assert(pc[i].ctg == n_ctg);
					names[n_ctg] = seq[i].name, seqs[n_ctg++] = seq[i].seq;
				}
		} else {
			for (i = 0; i < n_seq; ++i)
				names[i] = seq[i].name, seqs[i] = seq[i].seq;
		}
		n_ins = gfa_ins_filter(g, n_ins, ins);
		gfa_augment(g, n_ins, ins, n_ctg, (const char*const*)names, (const char*const*)seqs, old2new);
		kfree(km, ins);
		kfree(km, names);
		kfree(km, seqs);
	}
	if (mg_verbose >= 3 && sm)
		fprintf(stderr, "[M::%s::%.3f*%.2f] dropped %d events with an end inside --ggs-skip\n", __func__,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), n_skip);
	if (mg_verbose >= 3 && (opt->flag & MG_G_ENDS))
		fprintf(stderr, "[M::%s::%.3f*%.2f] inserted %d events, including %d inversions and %d end events (%d chains suppressed)\n", __func__,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), n_ins, n_inv, n_end, n_sup);
	else if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] inserted %d events, including %d inversions\n", __func__,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), n_ins, n_inv);
}

/*****************************************************************
 * Query pieces (--ggs-pieces): cut long contigs at clean anchors *
 *****************************************************************/

/* Graph generation maps the contigs of an input file in parallel, one thread per contig, and a haplotype's chromosome
 * is usually one contig.  With --ggs-pieces, a contig of at least 1.5 --ggs-piece-len is cut into pieces of about that
 * length, mapped in parallel as queries of their own, and ggsimple tests and places their events on the contig.
 *
 * A cut sits on a clean anchor: a minimizer that occurs once in the graph, on a reference (rank-0) segment at least
 * ggs_cut_seg bp from the segment's ends (no branch of the graph close by), where every graph-unique minimizer within
 * ggs_cut_win bp is on the same reference sequence and strand, on its diagonal to within min_var_len - 1 bp, and no
 * more than ggs_cut_gap bp from the next.  No SV of the query, known or new, is then near the cut, and the chains of
 * the two pieces meet there on the reference.  A chain keeps an SV only if the flank before it scores more than the
 * gap costs, so an SV must also be far enough from the cut for its flank on the cut's side to pay for it: within
 * ggs_cut_reach bp, each jump of the diagonal of size s (between blocks of colinear anchors), and each stretch of more
 * than ggs_cut_desert bp without a block (a centromere, satellite or segdup cluster, of size s its length), must be
 * at least ggs_cut_sv_mult*s + ggs_cut_win bp from the cut.  A target that has no such anchor within a quarter of the piece length
 * is not cut: its pieces stay one.  The cuts depend on the contig, the graph and the options, not on the threads. */

#define QP_FOREIGN UINT32_MAX // the key of a graph-unique anchor on a non-reference (rank>0) segment

typedef struct {
	int32_t q;      // the minimizer's last base on the contig
	uint32_t key;   // snid<<1 | strand of a graph-unique anchor on a reference segment; QP_FOREIGN otherwise
	int64_t diag;   // reference position minus q, or plus q on the reverse strand: constant along a colinear run
	int32_t seg_ok; // the k-mer is at least ggs_cut_seg bp from its segment's ends
} qp_anc_t;

typedef struct {
	int32_t ctg, tgt, rad; // contig, target position, search radius
	int32_t cut, n_ok;     // the cut chosen (the start of its anchor's k-mer), or -1; the number of passing anchors
	int32_t rs, re;        // the stretch of the contig searched
	int32_t p0, n_part;    // its parts, sketched apart: qp_shared_t::pmv[p0..p0+n_part)
	mg128_v mv;            // its minimizers
	qp_anc_t *a;           // the anchor of each, if it is one (q >= 0)
} qp_task_t;

typedef struct {
	const mg_idx_t *gi;
	const mg_ggopt_t *opt;
	const mg_bseq1_t *seq;
	int32_t n_task;
	qp_task_t *task;
	uint64_t *part; // sketching tasks: task<<32 | part
	mg128_v *pmv;   // the minimizers of each part
	mg128_v *tmp;   // n_threads scratch arrays for mg_sketch_part()
	int64_t *off;   // the targets' minimizers, all together: target j's are [off[j], off[j+1])
	int32_t n_rng;  // ranges of those, for qp_count() and qp_place()
	int64_t *rpos;  // n_rng<<b: the number of minimizers of range r in bucket i, then where it puts the next in ord
	int64_t *bst;   // where the minimizers of each bucket start in ord, and the end of the last
	mg128_t *ord;   // all minimizers, by bucket: x as in mg_sketch(), y = target<<32 | index
} qp_shared_t;

#define QP_PART 0x40000 // bp per sketching task, with an odd k (see mg_sketch_part())
#define QP_GRP  16      // buckets per lookup task
#define QP_PF   16      // lookups started ahead

// For anchors a[i] with ok[i] set, clear ok[i] unless, over [a[i].q-W, a[i].q+W]: no gap between consecutive anchors,
// nor between a window end and the anchor next to it, is longer than G; and, if strict, every anchor has a[i]'s key
// and is on its diagonal to within D.  a[] is sorted by q; buf has room for 3n integers.
static void qp_win_test(int32_t n, const qp_anc_t *a, uint8_t *ok, int32_t W, int32_t G, int32_t D, int strict, int32_t *buf)
{
	int32_t i, lo = 0, hi = -1, rs = 0, re = 0;
	int32_t *dg = buf, *dx = buf + n, *dn = buf + 2 * n; // monotone deques: largest gap, largest and smallest diagonal
	int32_t hg = 0, tg = 0, hx = 0, tx = 0, hn = 0, tn = 0;
	for (i = 0; i < n; ++i) {
		int32_t ws = a[i].q - W, we = a[i].q + W;
		if (!ok[i]) continue;
		while (hi + 1 < n && a[hi + 1].q <= we) { // anchor hi+1, and the gap before it, enter the window
			++hi;
			if (hi > 0) {
				int32_t gl = a[hi].q - a[hi - 1].q;
				while (tg > hg && a[dg[tg - 1] + 1].q - a[dg[tg - 1]].q <= gl) --tg;
				dg[tg++] = hi - 1; // gap j lies between anchors j and j+1
			}
			if (strict) {
				while (tx > hx && a[dx[tx - 1]].diag <= a[hi].diag) --tx;
				dx[tx++] = hi;
				while (tn > hn && a[dn[tn - 1]].diag >= a[hi].diag) --tn;
				dn[tn++] = hi;
			}
		}
		while (a[lo].q < ws) ++lo;
		while (hg < tg && dg[hg] < lo) ++hg;
		while (hx < tx && dx[hx] < lo) ++hx;
		while (hn < tn && dn[hn] < lo) ++hn;
		if (a[lo].q - ws > G || we - a[hi].q > G || (hg < tg && a[dg[hg] + 1].q - a[dg[hg]].q > G)) {
			ok[i] = 0;
			continue;
		}
		if (strict) {
			if (rs > i || re <= i) { // the run of anchors with a[i]'s key, [rs,re)
				for (rs = i; rs > 0 && a[rs - 1].key == a[i].key; --rs);
				for (re = i + 1; re < n && a[re].key == a[i].key; ++re);
			}
			if (rs > lo || re <= hi || a[dx[hx]].diag - a[i].diag > D || a[i].diag - a[dn[hn]].diag > D)
				ok[i] = 0;
		}
	}
}

#define QP_BLOCK_MIN_CNT 10  // a block of colinear anchors counts if it has this many anchors
#define QP_BLOCK_MIN_LEN 500 // and spans this many bp

// Clear ok[i] for anchors too close to an SV or an unanchored stretch.  Blocks are runs of consecutive anchors with
// key K, each within D on the diagonal and G on the query of the one before; a block counts if it is long enough, so
// that a stray anchor does not make an SV.  Between two blocks that count, the SV has the size of the diagonal jump,
// or of the gap between them if longer than G2; a gap at either end of [rs,re) counts as well.  buf has room for n+1.
static void qp_clearance(int32_t n, const qp_anc_t *a, uint8_t *ok, uint32_t K, int32_t rs, int32_t re, int32_t W, int32_t G, int32_t D, int32_t G2, double M, int32_t *buf)
{
	int32_t i, bst = -1, ben = -1, pqe = rs, lst, len, cnt = 0, has_prev = 0;
	int64_t pdg = 0, x;
	int32_t *diff = buf; // difference array over anchor indices: how many forbidden intervals cover each
	memset(diff, 0, (n + 1) * sizeof(int32_t));
	for (i = 0; i <= n; ++i) {
		int fin = (i == n);
		if (!fin && a[i].key != K) continue;
		if (!fin && bst >= 0 && a[i].q - a[ben].q <= G && (a[i].diag > a[ben].diag? a[i].diag - a[ben].diag : a[ben].diag - a[i].diag) <= D) {
			ben = i, ++cnt; // extend the block
			continue;
		}
		if (bst >= 0 && cnt >= QP_BLOCK_MIN_CNT && a[ben].q - a[bst].q >= QP_BLOCK_MIN_LEN) { // a block ends; it counts
			int64_t sz = 0, gap = a[bst].q - pqe;
			int32_t es = pqe, ee = a[bst].q;
			if (has_prev) sz = a[bst].diag > pdg? a[bst].diag - pdg : pdg - a[bst].diag; // the SV before this block
			if (gap > G2 && gap > sz) sz = gap;
			if (sz > D) { // forbid cuts within M*sz+W of [es,ee]
				int64_t lo = es - (int64_t)(M * sz) - W, hi = ee + (int64_t)(M * sz) + W;
				int32_t l, r;
				for (l = 0, r = n; l < r;) { int32_t m = (l + r) / 2; if (a[m].q < lo) l = m + 1; else r = m; }
				lst = l;
				for (l = lst, r = n; l < r;) { int32_t m = (l + r) / 2; if (a[m].q <= hi) l = m + 1; else r = m; }
				len = l;
				if (lst < len) ++diff[lst], --diff[len];
			}
			pqe = a[ben].q, pdg = a[ben].diag, has_prev = 1;
		}
		if (fin) break;
		bst = ben = i, cnt = 1;
	}
	x = re - pqe; // the stretch after the last block that counts
	if (x > G2 || !has_prev) {
		int64_t lo = pqe - (int64_t)(M * x) - W;
		int32_t l, r;
		for (l = 0, r = n; l < r;) { int32_t m = (l + r) / 2; if (a[m].q < lo) l = m + 1; else r = m; }
		if (l < n) ++diff[l], --diff[n];
	}
	for (i = 0, cnt = 0; i < n; ++i) {
		cnt += diff[i];
		if (cnt > 0) ok[i] = 0;
	}
}

static int qp_anc_cmp(const void *a_, const void *b_)
{
	const qp_anc_t *a = (const qp_anc_t*)a_, *b = (const qp_anc_t*)b_;
	return a->q < b->q? -1 : a->q > b->q? 1 : 0;
}

// The search for cuts runs in steps, each in parallel: qp_sketch() sketches the stretch searched around each target,
// in parts of QP_PART bp that qp_join() puts together; qp_count() and qp_place() sort all minimizers by the index
// bucket they fall in, and qp_look() finds which are graph-unique anchors, a few buckets at a time: a lookup is a
// cache and TLB miss in tables of several GB, and in the order of the contig most of the time goes to page walks;
// then qp_scan() chooses each target's cut from its anchors.  The parts give the minimizers of the stretch sketched
// whole, though not always in the same order across parts; qp_scan() sorts the anchors, which are the same for the
// same position.
static void qp_sketch(void *data, long i, int tid) // kt_for() callback: one part of a target's stretch
{
	qp_shared_t *s = (qp_shared_t*)data;
	const qp_task_t *t = &s->task[s->part[i]>>32];
	const mg_bseq1_t *sq = &s->seq[t->ctg];
	int32_t c = (uint32_t)s->part[i], len = t->re - t->rs;
	int64_t st = (int64_t)c * QP_PART, en = st + QP_PART < len? st + QP_PART : len;
	mg128_v *mv = &s->pmv[t->p0 + c];
	if (s->gi->k & 1) mg_sketch_part(0, sq->seq + t->rs, len, s->gi->w, s->gi->k, 0, st, en, mv, &s->tmp[tid]);
	else mg_sketch(0, sq->seq + t->rs, len, s->gi->w, s->gi->k, 0, mv); // in one part
}

static void qp_join(void *data, long j, int tid) // kt_for() callback: one target
{
	qp_shared_t *s = (qp_shared_t*)data;
	qp_task_t *t = &s->task[j];
	int32_t c;
	size_t n = 0;
	for (c = 0; c < t->n_part; ++c) n += s->pmv[t->p0 + c].n;
	t->mv.n = t->mv.m = n;
	KMALLOC(0, t->mv.a, n);
	for (c = 0, n = 0; c < t->n_part; ++c) {
		mg128_v *mv = &s->pmv[t->p0 + c];
		if (mv->n > 0) memcpy(&t->mv.a[n], mv->a, mv->n * sizeof(mg128_t));
		n += mv->n;
		free(mv->a);
	}
	KMALLOC(0, t->a, t->mv.n);
}

static int32_t qp_range(const qp_shared_t *s, long r, int64_t *st, int64_t *en) // range r of all minimizers; returns the target of the first
{
	int64_t N = s->off[s->n_task];
	int32_t lo = 0, hi = s->n_task;
	*st = N * r / s->n_rng, *en = N * (r + 1) / s->n_rng;
	while (lo < hi) { // the first target that ends after *st
		int32_t mid = (lo + hi) / 2;
		if (s->off[mid + 1] <= *st) lo = mid + 1;
		else hi = mid;
	}
	return lo;
}

static void qp_count(void *data, long r, int tid) // kt_for() callback: one range
{
	qp_shared_t *s = (qp_shared_t*)data;
	int64_t k, st, en, *cnt = &s->rpos[(size_t)r << s->gi->b];
	uint32_t mask = (1U << s->gi->b) - 1;
	int32_t j = qp_range(s, r, &st, &en);
	for (k = st; k < en; ++k) {
		while (k >= s->off[j + 1]) ++j;
		++cnt[s->task[j].mv.a[k - s->off[j]].x>>8 & mask];
	}
}

static void qp_place(void *data, long r, int tid) // kt_for() callback: one range
{
	qp_shared_t *s = (qp_shared_t*)data;
	int64_t k, st, en, *pos = &s->rpos[(size_t)r << s->gi->b];
	uint32_t mask = (1U << s->gi->b) - 1;
	int32_t j = qp_range(s, r, &st, &en);
	for (k = st; k < en; ++k) {
		const mg128_t *m;
		mg128_t *o;
		while (k >= s->off[j + 1]) ++j;
		m = &s->task[j].mv.a[k - s->off[j]];
		o = &s->ord[pos[m->x>>8 & mask]++];
		o->x = m->x, o->y = (uint64_t)j << 32 | (k - s->off[j]);
	}
}

static void qp_look(void *data, long b, int tid) // kt_for() callback: the minimizers of QP_GRP buckets
{
	qp_shared_t *s = (qp_shared_t*)data;
	const mg_ggopt_t *opt = s->opt;
	const mg_idx_t *gi = s->gi;
	const gfa_t *g = gi->g;
	int64_t nb = 1LL << gi->b, b1 = (b + 1) * QP_GRP < nb? (b + 1) * QP_GRP : nb, st = s->bst[b * QP_GRP], en = s->bst[b1], k;
	for (k = st; k < en && k < st + QP_PF; ++k) {
		mg_idx_prefetch(gi, s->ord[k].x>>8);
		if (gi->fz) mg_idx_prefetch(gi->fz, s->ord[k].x>>8);
	}
	for (k = st; k < en; ++k) {
		qp_task_t *t = &s->task[s->ord[k].y>>32];
		int32_t i = (uint32_t)s->ord[k].y;
		const mg128_t *m = &t->mv.a[i];
		const uint64_t *cr;
		const gfa_seg_t *seg;
		qp_anc_t *p = &t->a[i];
		int32_t cnt, pos;
		uint32_t strand;
		if (k + QP_PF < en) { // the lookups are cache misses: start them ahead
			const mg128_t *o = &s->ord[k + QP_PF];
			mg_idx_prefetch(gi, o->x>>8);
			if (gi->fz) mg_idx_prefetch(gi->fz, o->x>>8);
			__builtin_prefetch(&s->task[o->y>>32].mv.a[(uint32_t)o->y]);
		}
		p->q = -1;
		cr = mg_idx_get(gi, m->x>>8, &cnt);
		if (gi->fz) { // a frozen index (see mg_index_frz()) holds the rest of the k-mer's hits
			int n_fr;
			const uint64_t *fr = mg_idx_get(gi->fz, m->x>>8, &n_fr);
			if (cnt == 0) cr = fr;
			cnt += n_fr;
		}
		if (cnt != 1 || (gi->sm && mg_skipm_hit(gi->sm, g, cr[0]))) continue; // not unique, or left out by --ggs-skip
		seg = &g->seg[cr[0]>>32];
		pos = (uint32_t)cr[0]>>1; // the k-mer's last base on the segment
		strand = (cr[0] ^ m->y) & 1;
		p->q = t->rs + (int32_t)((uint32_t)m->y>>1);
		if (seg->rank != 0 || seg->snid < 0) {
			p->key = QP_FOREIGN, p->diag = 0, p->seg_ok = 0;
		} else {
			int64_t r = (int64_t)seg->soff + pos;
			p->key = (uint32_t)seg->snid<<1 | strand;
			p->diag = strand? r + p->q : r - p->q;
			p->seg_ok = (pos + 1 - gi->k >= opt->ggs_cut_seg && seg->len - 1 - pos >= opt->ggs_cut_seg);
		}
	}
}

static void qp_scan(void *data, long j, int tid) // kt_for() callback: one target
{
	qp_shared_t *s = (qp_shared_t*)data;
	qp_task_t *t = &s->task[j];
	const mg_ggopt_t *opt = s->opt;
	const mg_idx_t *gi = s->gi;
	const mg_bseq1_t *sq = &s->seq[t->ctg];
	int32_t W = opt->ggs_cut_win, W2 = opt->ggs_cut_reach > W? opt->ggs_cut_reach : W, rs = t->rs, re = t->re, i, n, best = -1, sorted = 1;
	int32_t *buf;
	uint8_t *ok;
	qp_anc_t *a = t->a;

	for (i = n = 0; i < (int32_t)t->mv.n; ++i) { // the anchors, in the order of the minimizers
		if (a[i].q < 0) continue;
		a[n++] = a[i];
		if (n > 1 && a[n - 1].q < a[n - 2].q) sorted = 0;
	}
	if (!sorted) qsort(a, n, sizeof(qp_anc_t), qp_anc_cmp);
	KCALLOC(0, ok, n);
	KMALLOC(0, buf, 3 * n + 1);
	for (i = 0; i < n; ++i) { // candidates
		int32_t q = a[i].q;
		if (a[i].key == QP_FOREIGN || !a[i].seg_ok) continue;
		if (q < t->tgt - t->rad || q > t->tgt + t->rad) continue;
		if (q - W2 < 0 || q + W2 >= sq->l_seq) continue;
		ok[i] = 1;
	}
	qp_win_test(n, a, ok, W, opt->ggs_cut_gap, opt->min_var_len - 1, 1, buf);
	{ // the cut must be on the region's main reference sequence and strand, with a majority of its anchors
		uint32_t K = QP_FOREIGN;
		int32_t c = 0, nk = 0, nv = 0;
		for (i = 0; i < n; ++i) { // Boyer-Moore majority vote
			if (a[i].key == QP_FOREIGN) continue;
			if (c == 0) K = a[i].key, c = 1;
			else c += a[i].key == K? 1 : -1;
		}
		for (i = 0; i < n; ++i)
			if (a[i].key != QP_FOREIGN) ++nv, nk += (a[i].key == K);
		if (nk * 2 <= nv) K = QP_FOREIGN;
		for (i = 0; i < n; ++i)
			if (a[i].key != K) ok[i] = 0;
		if (K != QP_FOREIGN)
			qp_clearance(n, a, ok, K, rs, re, W, opt->ggs_cut_gap, opt->min_var_len - 1, opt->ggs_cut_desert, opt->ggs_cut_sv_mult, buf);
	}
	for (i = 0; i < n; ++i) {
		int32_t d, db;
		if (!ok[i]) continue;
		++t->n_ok;
		d = a[i].q > t->tgt? a[i].q - t->tgt : t->tgt - a[i].q;
		db = best < 0? INT32_MAX : a[best].q > t->tgt? a[best].q - t->tgt : t->tgt - a[best].q;
		if (d < db) best = i; // ties go to the smaller q, which comes first
	}
	if (best >= 0) t->cut = a[best].q + 1 - gi->k;
	free(buf); free(ok); free(a); free(t->mv.a);
	t->a = 0, t->mv.a = 0, t->mv.n = t->mv.m = 0;
}

// Cut the contigs seq[] into pieces.  Returns the pieces, as views into seq[] (name and sequence not copied), in contig
// order and along each contig, and in *pc where each lies; a contig that is not cut is one piece.
mg_bseq1_t *mg_qpiece_split(const mg_idx_t *gi, const mg_ggopt_t *opt, int32_t n_seq, const mg_bseq1_t *seq, int n_threads, int32_t *n_pc, mg_qpiece_t **pc_)
{
	int32_t i, j, k, n_task = 0, n_cut = 0, n_long = 0;
	qp_shared_t s;
	qp_task_t *task;
	mg_bseq1_t *ps;
	mg_qpiece_t *pc;
	double t0 = realtime();

	for (i = 0; i < n_seq; ++i) { // count the targets: n_piece-1 for a contig of n_piece pieces
		int64_t n_piece = ((int64_t)seq[i].l_seq + opt->ggs_piece_len / 2) / opt->ggs_piece_len;
		if (n_piece > 1) n_task += n_piece - 1, ++n_long;
	}
	KCALLOC(0, task, n_task + 1);
	for (i = 0, k = 0; i < n_seq; ++i) {
		int64_t n_piece = ((int64_t)seq[i].l_seq + opt->ggs_piece_len / 2) / opt->ggs_piece_len;
		for (j = 1; j < n_piece; ++j) {
			task[k].ctg = i;
			task[k].tgt = (int64_t)seq[i].l_seq * j / n_piece;
			task[k].rad = seq[i].l_seq / n_piece / 4;
			++k;
		}
	}
	s.gi = gi, s.opt = opt, s.seq = seq, s.task = task, s.n_task = n_task;
	if (n_task > 0) {
		int64_t n_part = 0, nb = 1LL << gi->b, b, acc, N;
		int32_t r;
		int32_t W = opt->ggs_cut_win, W2 = opt->ggs_cut_reach > W? opt->ggs_cut_reach : W;
		for (k = 0; k < n_task; ++k) { // the stretch searched around each target, and its parts
			qp_task_t *t = &task[k];
			t->cut = -1, t->n_ok = 0;
			t->rs = t->tgt - t->rad - W2 - 1, t->re = t->tgt + t->rad + W2 + 1;
			if (t->rs < 0) t->rs = 0;
			if (t->re > seq[t->ctg].l_seq) t->re = seq[t->ctg].l_seq;
			t->p0 = n_part, t->n_part = gi->k & 1? (t->re - t->rs + QP_PART - 1) / QP_PART : 1;
			n_part += t->n_part;
		}
		KMALLOC(0, s.part, n_part);
		for (k = 0, n_part = 0; k < n_task; ++k)
			for (j = 0; j < task[k].n_part; ++j)
				s.part[n_part++] = (uint64_t)k << 32 | j;
		KCALLOC(0, s.pmv, n_part);
		KCALLOC(0, s.tmp, n_threads);
		kt_for(n_threads, qp_sketch, &s, n_part);
		kt_for(n_threads, qp_join, &s, n_task);
		for (k = 0; k < n_threads; ++k) free(s.tmp[k].a);
		free(s.tmp); free(s.pmv); free(s.part);
		KMALLOC(0, s.off, n_task + 1); // sort all minimizers by bucket, in n_rng ranges of the targets' minimizers together
		for (k = 0, s.off[0] = 0; k < n_task; ++k) s.off[k + 1] = s.off[k] + task[k].mv.n;
		N = s.off[n_task];
		s.n_rng = n_threads;
		KCALLOC(0, s.rpos, (size_t)s.n_rng << gi->b);
		KMALLOC(0, s.bst, nb + 1);
		KMALLOC(0, s.ord, N + 1);
		kt_for(n_threads, qp_count, &s, s.n_rng);
		for (b = 0, acc = 0; b < nb; ++b) {
			s.bst[b] = acc;
			for (r = 0; r < s.n_rng; ++r) {
				int64_t c = s.rpos[(size_t)r << gi->b | b];
				s.rpos[(size_t)r << gi->b | b] = acc, acc += c;
			}
		}
		s.bst[nb] = acc;
		assert(acc == N);
		kt_for(n_threads, qp_place, &s, s.n_rng);
		kt_for(n_threads, qp_look, &s, (nb + QP_GRP - 1) / QP_GRP);
		free(s.off); free(s.rpos); free(s.bst); free(s.ord);
		kt_for(n_threads, qp_scan, &s, n_task);
	}
	for (k = 0; k < n_task; ++k) n_cut += (task[k].cut >= 0);

	*n_pc = n_seq + n_cut;
	KCALLOC(0, ps, *n_pc);
	KCALLOC(0, pc, *n_pc);
	for (i = 0, j = 0, k = 0; i < n_seq; ++i) {
		int32_t st = 0;
		for (; k < n_task && task[k].ctg == i; ++k) {
			if (task[k].cut < 0) continue;
			assert(task[k].cut > st);
			ps[j] = seq[i], ps[j].seq = seq[i].seq + st, ps[j].l_seq = task[k].cut - st;
			pc[j].ctg = i, pc[j].off = st, pc[j].ctg_len = seq[i].l_seq, pc[j].cut[0] = (st > 0), pc[j].cut[1] = 1;
			++j, st = task[k].cut;
			if (mg_dbg_flag & MG_DBG_QNAME)
				fprintf(stderr, "QC\t%s\t%d\t%d\t%d\n", seq[i].name, task[k].tgt, task[k].cut, task[k].n_ok);
		}
		ps[j] = seq[i], ps[j].seq = seq[i].seq + st, ps[j].l_seq = seq[i].l_seq - st;
		pc[j].ctg = i, pc[j].off = st, pc[j].ctg_len = seq[i].l_seq, pc[j].cut[0] = (st > 0), pc[j].cut[1] = 0;
		++j;
	}
	assert(j == *n_pc);
	if ((mg_dbg_flag & MG_DBG_QNAME))
		for (k = 0; k < n_task; ++k)
			if (task[k].cut < 0)
				fprintf(stderr, "QC\t%s\t%d\t-1\t0\n", seq[task[k].ctg].name, task[k].tgt);
	if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] cut %d of %d contigs into %d pieces: %d cuts made, %d refused (no clean anchor near the target), in %.3f s\n",
				__func__, realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), n_long, n_seq, *n_pc, n_cut, n_task - n_cut, realtime() - t0);
	kfree(0, task);
	*pc_ = pc;
	return ps;
}
