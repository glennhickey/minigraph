#include <string.h>
#include "mgpriv.h"
#include "sys.h"
#include "miniwfa.h"

void mg_idxopt_init(mg_idxopt_t *io)
{
	memset(io, 0, sizeof(mg_idxopt_t));
	io->k = 17;
	io->w = 11;
	io->bucket_bits = 14;
}

void mg_mapopt_init(mg_mapopt_t *mo)
{
	mwf_opt_t wo;
	memset(mo, 0, sizeof(mg_mapopt_t));
	mo->seed = 11;
	mo->occ_max1 = 50, mo->occ_max1_cap = 250;
	mo->occ_max1_frac = 2e-4f;
	mo->q_occ_frac = 0.0f;
	mo->q_anchor_max = 0;
	mo->lc_threads = 0;
	mo->max_gap = 5000;
	mo->max_gap_ref = -1;
	mo->max_gap_pre = 1000;
	mo->max_lc_skip = 25, mo->max_gc_skip = 25;
	mo->max_lc_iter = 5000;
	mo->bw = 500, mo->bw_long = 20000;
	mo->rmq_size_cap = 100000;
	mo->rmq_rescue_size = 1000;
	mo->rmq_rescue_ratio = 0.1f;
	mo->mini_batch_size = 500000000;
	mo->div = 0.1f;
	mo->chn_pen_gap = 1.0f, mo->chn_pen_skip = 0.05f;
	mo->min_lc_cnt = 5, mo->min_lc_score = 40;
	mo->min_gc_cnt = 5, mo->min_gc_score = 50;
	mo->gdp_max_ed = 10000;
	mo->gdp_drop = 0;
	mo->gdp_max_iter = 500000000LL;
	mo->par_align = 1;
	mo->lc_max_trim = 50;
	mo->lc_max_occ = 2;
	mo->mask_level = 0.5f;
	mo->gc_max_del = 0, mo->gc_del_cap = -1.0f, mo->gc_mask_level = -1.0f;
	mo->gc_rescue = 0;
	mo->sub_diff = 6;
	mo->best_n = 5;
	mo->pri_ratio = 0.8f;
	mo->ref_bonus = 0;
	mo->pe_ori = 0; // FF
	mo->min_cov_mapq = 20;
	mo->min_cov_blen = 1000;
	mo->cap_kalloc = 1000000000;
	mwf_opt_init(&wo); // miniwfa's defaults, so that the output is unchanged unless --wfa-pen is given
	mo->wfa_x = wo.x, mo->wfa_o1 = wo.o1, mo->wfa_e1 = wo.e1, mo->wfa_o2 = wo.o2, mo->wfa_e2 = wo.e2;
	mo->wfa_n_run = 0;
}

void mg_ggopt_init(mg_ggopt_t *go)
{
	memset(go, 0, sizeof(mg_ggopt_t));
	go->algo = MG_G_NONE;
	go->flag |= MG_G_NO_QOVLP;
	go->min_map_len = 100000;
	go->min_depth_len = 20000;
	go->min_mapq = 5;
	go->min_var_len = 50;
	go->match_pen = 10;
	// for ggs
	go->ggs_shrink_pen = 9;
	go->ggs_min_end_cnt = 10;
	go->ggs_min_end_frac = 0.1f;
	go->ggs_tip_dist = 1000000;
	go->ggs_tip_min = 10000;
	go->ggs_tip_max = 1000000;
	go->ggs_tip_telo = 1000;
	go->ggs_piece_len = 4000000;
	go->ggs_cut_win = 20000;
	go->ggs_cut_gap = 5000;
	go->ggs_cut_reach = 500000;
	go->ggs_cut_sv_mult = 2.0f;
	go->ggs_cut_desert = 20000;
	go->ggs_cut_seg = 1000;
	go->ggs_max_iden = 0.80f;
	go->ggs_min_inv_iden = 0.95f;
}

int mg_opt_set(const char *preset, mg_idxopt_t *io, mg_mapopt_t *mo, mg_ggopt_t *go)
{
	if (preset == 0) {
		mg_idxopt_init(io);
		mg_mapopt_init(mo);
		mg_ggopt_init(go);
	} else if (strcmp(preset, "lr") == 0) { // this is the default
	} else if (strcmp(preset, "asm") == 0 || strcmp(preset, "ggs") == 0) {
		io->k = 19, io->w = 10;
		mo->flag |= MG_M_RMQ;
		mo->occ_max1 = 10, mo->occ_max1_cap = 100;
		mo->bw = 1000, mo->bw_long = 150000;
		mo->max_gap = 10000, mo->max_gap_pre = 1000;
		mo->min_lc_cnt = 5, mo->min_lc_score = 40;
		mo->min_gc_cnt = 5, mo->min_gc_score = 1000;
		mo->min_cov_mapq = 5;
		mo->min_cov_blen = 100000;
		mo->max_lc_skip = mo->max_gc_skip = 50;
		mo->div = 0.01f;
		mo->mini_batch_size = 4000000000LL;
		if (strcmp(preset, "ggs") == 0)
			go->algo = MG_G_GGSIMPLE, mo->best_n = 0;
	} else if (strcmp(preset, "se") == 0 || strcmp(preset, "sr") == 0) {
		io->k = 21, io->w = 10;
		mo->flag |= MG_M_SR | MG_M_HEAP_SORT | MG_M_2_IO_THREADS;
		mo->occ_max1 = 1000;
		mo->occ_max1_cap = 2500;
		mo->max_gap = 100;
		mo->bw = mo->bw_long = 100;
		mo->max_frag_len = 800;
		mo->pri_ratio = 0.5f;
		mo->min_lc_cnt = 2, mo->min_lc_score = 25;
		mo->min_gc_cnt = 3, mo->min_gc_score = 40;
		mo->mini_batch_size = 50000000;
		mo->min_cov_blen = 50;
		mo->chn_pen_gap = 0.2f;
		mo->ref_bonus = 1;
		if (strcmp(preset, "sr") == 0) {
			mo->flag |= MG_M_FRAG_MODE | MG_M_FRAG_MERGE;
			mo->pe_ori = 0<<1|1; // FR
		}
	} else return -1;
	return 0;
}

int mg_opt_check(const mg_idxopt_t *io, const mg_mapopt_t *mo, const mg_ggopt_t *go)
{
	if ((mo->flag & MG_M_FRAG_MODE) && !(mo->flag & MG_M_FRAG_MERGE)) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m the fragment-without-merge mode is not implemented\033[0m\n");
		return -1;
	}
	if (mo->wfa_x <= 0 || mo->wfa_o1 < 0 || mo->wfa_e1 <= 0 || mo->wfa_o2 < 0 || mo->wfa_e2 <= 0) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m --wfa-pen needs a positive mismatch and gap extensions, and non-negative gap opens\033[0m\n");
		return -1;
	}
	if (mo->wfa_n_run < 0) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m --wfa-n-run must be non-negative and below 2G\033[0m\n");
		return -1;
	}
	if (mo->gc_max_del < 0 || mo->gc_mask_level > 1.0f) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m --gc-max-del must be non-negative and below 2G, and --gc-mask at most 1\033[0m\n");
		return -1;
	}
	if (mo->gdp_max_iter < 0 || mo->gdp_first < 0) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m --gdp-max-iter and --gdp-first must be non-negative\033[0m\n");
		return -1;
	}
	if ((mo->flag & MG_M_GDP_LAG_FIRST) && mo->gdp_first <= 0) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m --gdp-lag-first needs --gdp-first\033[0m\n");
		return -1;
	}
	if ((mo->flag & MG_M_GDP_LAG_FIRST) && mo->gdp_drop <= 0) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m --gdp-lag-first needs a positive --gdp-drop\033[0m\n");
		return -1;
	}
	if (go->ggs_cut_win <= 0 || go->ggs_cut_gap <= 0 || go->ggs_cut_desert <= 0 || go->ggs_cut_seg < 0 || go->ggs_cut_reach < 0
		|| go->ggs_cut_sv_mult < 0.0f || go->ggs_cut_win > 10000000 || go->ggs_piece_len / 4 < go->ggs_cut_win) {
		if (mg_verbose >= 1)
			fprintf(stderr, "[ERROR]\033[1;31m --ggs-cut-win, --ggs-cut-gap and --ggs-cut-desert must be positive, --ggs-cut-reach, --ggs-cut-sv\033[0m\n"
					"\033[1;31m and --ggs-cut-seg non-negative, and --ggs-piece-len at least 4x --ggs-cut-win\033[0m\n");
		return -1;
	}
	return 0;
}

void mg_opt_update(const mg_idx_t *gi, mg_mapopt_t *mo, mg_ggopt_t *go)
{
	float f[2];
	int32_t q[2];
	f[0] = 0.1f, f[1] = mo->occ_max1_frac;
	mg_idx_cal_quantile(gi, 2, f, q);
	if (q[0] > mo->lc_max_occ) mo->lc_max_occ = q[0];
	if (mo->lc_max_occ > mo->occ_max1_cap) mo->lc_max_occ = mo->occ_max1_cap;
	if (q[1] > mo->occ_max1) mo->occ_max1 = q[1];
	if (mo->occ_max1 > mo->occ_max1_cap) mo->occ_max1 = mo->occ_max1_cap;
	if (mo->bw_long < mo->bw) mo->bw_long = mo->bw;
	if (mg_verbose >= 3)
		fprintf(stderr, "[M::%s::%.3f*%.2f] occ_max1=%d; lc_max_occ=%d\n", __func__,
				realtime() - mg_realtime0, cputime() / (realtime() - mg_realtime0), mo->occ_max1, mo->lc_max_occ);
}
