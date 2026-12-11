#ifndef MG_GGEN_H
#define MG_GGEN_H

#include "minigraph.h"
#include "bseq.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct { // a piece of a query contig (--ggs-pieces)
	int32_t ctg;     // the contig's index in its input file
	int32_t off;     // the piece's start on the contig
	int32_t ctg_len; // the contig's length
	uint8_t cut[2];  // cut[0]: the piece starts at a cut, not at the contig's start; cut[1]: it ends at a cut
} mg_qpiece_t;

int32_t mg_path2seq(void *km, const gfa_t *g, const mg_gchains_t *gcs, int32_t ls, int32_t le, int32_t voff[2], char **seq_, int32_t *cap_);
// old2new, if not NULL, has room for g->n_seg; it gets the new id of each segment, or -1 if split (see gfa_augment())
void mg_ggsimple(void *km, const mg_ggopt_t *opt, gfa_t *g, int32_t n_seq, const mg_bseq1_t *seq, mg_gchains_t *const* gcs, int32_t *old2new);
struct mg_skipm_s;
void mg_ggsimple_cigar(void *km, const mg_ggopt_t *opt, gfa_t *g, int32_t n_seq, const mg_bseq1_t *seq, mg_gchains_t *const* gcs, const mg_qpiece_t *pc, const struct mg_skipm_s *sm,
					   int32_t *old2new);
mg_bseq1_t *mg_qpiece_split(const mg_idx_t *gi, const mg_ggopt_t *opt, int32_t n_seq, const mg_bseq1_t *seq, int n_threads, int32_t *n_pc, mg_qpiece_t **pc);

void mg_call_asm(const gfa_t *g, int32_t n_seq, const mg_bseq1_t *seq, mg_gchains_t *const *gcs, int32_t min_mapq, int32_t min_blen);

#ifdef __cplusplus
}
#endif

#endif
