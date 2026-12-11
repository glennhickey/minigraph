#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>
#define __STDC_LIMIT_MACROS
#include "kvec-km.h"
#include "mgpriv.h"
#include "kthread.h"

unsigned char seq_nt4_table[256] = {
	0, 1, 2, 3,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 0, 4, 1,  4, 4, 4, 2,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  3, 3, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,
	4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4,  4, 4, 4, 4
};

static inline uint64_t hash64(uint64_t key, uint64_t mask)
{
	key = (~key + (key << 21)) & mask; // key = (key << 21) - key - 1;
	key = key ^ key >> 24;
	key = ((key + (key << 3)) + (key << 8)) & mask; // key * 265
	key = key ^ key >> 14;
	key = ((key + (key << 2)) + (key << 4)) & mask; // key * 21
	key = key ^ key >> 28;
	key = (key + (key << 31)) & mask;
	return key;
}

/**
 * Find symmetric (w,k)-minimizers on a DNA sequence
 *
 * @param km     thread-local memory pool; using NULL falls back to malloc()
 * @param str    DNA sequence
 * @param len    length of $str
 * @param w      find a minimizer for every $w consecutive k-mers
 * @param k      k-mer size
 * @param rid    reference ID; will be copied to the output $p array
 * @param p      minimizers
 *               p->a[i].x = kMer<<8 | kmerSpan
 *               p->a[i].y = rid<<32 | lastPos<<1 | strand
 *               where lastPos is the position of the last base of the i-th minimizer,
 *               and strand indicates whether the minimizer comes from the top or the bottom strand.
 *               Callers may want to set "p->n = 0"; otherwise results are appended to p
 */
typedef struct { // the state of the scan of mg_sketch() between two bases
	uint64_t kmer[2];
	int l, buf_pos, min_pos, kmer_span;
	mg128_t min, buf[256];
} sketch_st_t;

static void sketch_init(sketch_st_t *s, int w)
{
	s->kmer[0] = s->kmer[1] = 0;
	s->l = s->buf_pos = s->min_pos = s->kmer_span = 0;
	s->min.x = s->min.y = UINT64_MAX;
	memset(s->buf, 0xff, w * 16);
}

// the scan of mg_sketch() over str[st..en), from state *s, which it updates
static void sketch_run(void *km, sketch_st_t *s, const char *str, int st, int en, int w, int k, uint32_t rid, mg128_v *p)
{
	uint64_t shift1 = 2 * (k - 1), mask = (1ULL<<2*k) - 1, kmer[2];
	int i, j, l = s->l, buf_pos = s->buf_pos, min_pos = s->min_pos, kmer_span = s->kmer_span;
	mg128_t *buf = s->buf, min = s->min;
	kmer[0] = s->kmer[0], kmer[1] = s->kmer[1];
	for (i = st; i < en; ++i) {
		int c = seq_nt4_table[(uint8_t)str[i]];
		mg128_t info = { UINT64_MAX, UINT64_MAX };
		if (c < 4) { // not an ambiguous base
			int z;
			kmer_span = l + 1 < k? l + 1 : k;
			kmer[0] = (kmer[0] << 2 | c) & mask;           // forward k-mer
			kmer[1] = (kmer[1] >> 2) | (3ULL^c) << shift1; // reverse k-mer
			if (kmer[0] == kmer[1]) continue; // skip "symmetric k-mers" as we don't know it strand
			z = kmer[0] < kmer[1]? 0 : 1; // strand
			++l;
			if (l >= k && kmer_span < 256) {
				info.x = hash64(kmer[z], mask) << 8 | kmer_span;
				info.y = (uint64_t)rid<<32 | (uint32_t)i<<1 | z;
			}
		} else l = 0, kmer_span = 0;
		buf[buf_pos] = info; // need to do this here as appropriate buf_pos and buf[buf_pos] are needed below
		if (l == w + k - 1 && min.x != UINT64_MAX) { // special case for the first window - because identical k-mers are not stored yet
			for (j = buf_pos + 1; j < w; ++j)
				if (min.x == buf[j].x && buf[j].y != min.y) kv_push(mg128_t, km, *p, buf[j]);
			for (j = 0; j < buf_pos; ++j)
				if (min.x == buf[j].x && buf[j].y != min.y) kv_push(mg128_t, km, *p, buf[j]);
		}
		if (info.x <= min.x) { // a new minimum; then write the old min
			if (l >= w + k && min.x != UINT64_MAX) kv_push(mg128_t, km, *p, min);
			min = info, min_pos = buf_pos;
		} else if (buf_pos == min_pos) { // old min has moved outside the window
			if (l >= w + k - 1 && min.x != UINT64_MAX) kv_push(mg128_t, km, *p, min);
			for (j = buf_pos + 1, min.x = UINT64_MAX; j < w; ++j) // the two loops are necessary when there are identical k-mers
				if (min.x >= buf[j].x) min = buf[j], min_pos = j; // >= is important s.t. min is always the closest k-mer
			for (j = 0; j <= buf_pos; ++j)
				if (min.x >= buf[j].x) min = buf[j], min_pos = j;
			if (l >= w + k - 1 && min.x != UINT64_MAX) { // write identical k-mers
				for (j = buf_pos + 1; j < w; ++j) // these two loops make sure the output is sorted
					if (min.x == buf[j].x && min.y != buf[j].y) kv_push(mg128_t, km, *p, buf[j]);
				for (j = 0; j <= buf_pos; ++j)
					if (min.x == buf[j].x && min.y != buf[j].y) kv_push(mg128_t, km, *p, buf[j]);
			}
		}
		if (++buf_pos == w) buf_pos = 0;
	}
	s->kmer[0] = kmer[0], s->kmer[1] = kmer[1];
	s->l = l, s->buf_pos = buf_pos, s->min_pos = min_pos, s->kmer_span = kmer_span, s->min = min;
}

void mg_sketch(void *km, const char *str, int len, int w, int k, uint32_t rid, mg128_v *p)
{
	sketch_st_t s;
	assert(len > 0 && (w > 0 && w < 256) && (k > 0 && k <= 28)); // 56 bits for k-mer; could use long k-mers, but 28 enough in practice
	sketch_init(&s, w);
	kv_resize(mg128_t, km, *p, p->n + len/w);
	sketch_run(km, &s, str, 0, len, w, k, rid, p);
	if (s.min.x != UINT64_MAX)
		kv_push(mg128_t, km, *p, s.min);
}

/*
 * mg_sketch() with threads, giving the same minimizers. The sequence is cut into chunks, and a task scans its chunk
 * from a fresh state after scanning SK_WARM bases before it, which leaves it, nearly always, in the state the scan
 * of the whole sequence has there: the state is the last k bases, the last w k-mers, which of them is the minimum,
 * and the count of k-mers since the last ambiguous base, which matters only up to w+k. The state the task for the
 * chunk before ends in is the one of the whole scan (by induction from the first chunk, which starts from the
 * fresh state as mg_sketch() does), so a chunk whose task started from that state found the same minimizers as
 * the whole scan does; a chunk whose task did not is scanned again from that state.
 */
#ifndef SK_PAR_MIN
#define SK_PAR_MIN   0x100000 // sketch a shorter sequence with one thread
#endif
#ifndef SK_PAR_CHUNK
#define SK_PAR_CHUNK 0x40000  // the fewest bases in a chunk
#endif
#ifndef SK_WARM
#define SK_WARM      1024     // the bases a task scans before its chunk
#endif

static int sketch_same(const sketch_st_t *a, const sketch_st_t *b, int w, int k) // whether the scan goes on the same from a and from b
{
	int j;
	if (a->l != b->l && (a->l < w + k || b->l < w + k)) return 0;
	if (a->kmer[0] != b->kmer[0] || a->kmer[1] != b->kmer[1] || a->kmer_span != b->kmer_span) return 0;
	if (a->min.x != b->min.x || a->min.y != b->min.y) return 0;
	if ((a->min_pos - a->buf_pos + w) % w != (b->min_pos - b->buf_pos + w) % w) return 0;
	for (j = 0; j < w; ++j) {
		const mg128_t *x = &a->buf[(a->buf_pos + j) % w], *y = &b->buf[(b->buf_pos + j) % w];
		if (x->x != y->x || x->y != y->y) return 0;
	}
	return 1;
}

typedef struct {
	const char *str;
	int len, w, k, chunk;
	uint32_t rid;
	sketch_st_t *warm, *fin; // the state of a task at the start of its chunk, and at its end
	mg128_v *out;            // the minimizers a task found in its chunk
} sketch_par_t;

static void sketch_worker(void *data, long c, int tid) // kt_for() callback: chunk c
{
	sketch_par_t *sp = (sketch_par_t*)data;
	int st = c * sp->chunk, en = st + sp->chunk < sp->len? st + sp->chunk : sp->len;
	sketch_st_t *s = &sp->fin[c];
	sketch_init(s, sp->w);
	if (c > 0) {
		mg128_v tmp = {0,0,0}; // the minimizers before st are not this task's
		sketch_run(0, s, sp->str, st - SK_WARM > 0? st - SK_WARM : 0, st, sp->w, sp->k, sp->rid, &tmp);
		free(tmp.a);
	}
	sp->warm[c] = *s;
	sketch_run(0, s, sp->str, st, en, sp->w, sp->k, sp->rid, &sp->out[c]);
}

int mg_sketch_par(void *km, const char *str, int len, int w, int k, uint32_t rid, mg128_v *p, int n_threads)
{
	sketch_par_t sp;
	int c, n_chunk, n_redo = 0;
	size_t n;
	if (n_threads <= 1 || len < SK_PAR_MIN) {
		mg_sketch(km, str, len, w, k, rid, p);
		return 0;
	}
	assert(len > 0 && (w > 0 && w < 256) && (k > 0 && k <= 28));
	sp.chunk = (len + n_threads * 4 - 1) / (n_threads * 4);
	if (sp.chunk < SK_PAR_CHUNK) sp.chunk = SK_PAR_CHUNK;
	n_chunk = (len + sp.chunk - 1) / sp.chunk;
	sp.str = str, sp.len = len, sp.w = w, sp.k = k, sp.rid = rid;
	sp.warm = (sketch_st_t*)malloc(n_chunk * sizeof(sketch_st_t));
	sp.fin = (sketch_st_t*)malloc(n_chunk * sizeof(sketch_st_t));
	sp.out = (mg128_v*)calloc(n_chunk, sizeof(mg128_v));
	kt_for(n_threads < n_chunk? n_threads : n_chunk, sketch_worker, &sp, n_chunk);
	for (c = 1; c < n_chunk; ++c) {
		if (!sketch_same(&sp.fin[c-1], &sp.warm[c], w, k)) { // scan the chunk again from where the scan of the one before ended
			int st = c * sp.chunk, en = st + sp.chunk < len? st + sp.chunk : len;
			sp.fin[c] = sp.fin[c-1];
			sp.out[c].n = 0;
			sketch_run(0, &sp.fin[c], str, st, en, w, k, rid, &sp.out[c]);
			++n_redo;
		}
	}
	for (c = 0, n = 0; c < n_chunk; ++c) n += sp.out[c].n;
	kv_resize(mg128_t, km, *p, p->n + n + 1);
	for (c = 0; c < n_chunk; ++c) {
		memcpy(&p->a[p->n], sp.out[c].a, sp.out[c].n * sizeof(mg128_t));
		p->n += sp.out[c].n;
		free(sp.out[c].a);
	}
	if (sp.fin[n_chunk-1].min.x != UINT64_MAX)
		kv_push(mg128_t, km, *p, sp.fin[n_chunk-1].min);
	free(sp.warm); free(sp.fin); free(sp.out);
	return n_redo;
}
