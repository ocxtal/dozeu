/* dz_cmp_max that takes the last one among ties */
#define dz_cmp_max(x, y)		( (x) >= (y) )
#include "dozeu.h"

/* after dozeu.h, to enable only the assert() in tests regardless of the build flags */
#undef NDEBUG
#include <assert.h>

int main(void)
{
	int8_t score_matrix[16];
	for(size_t i = 0; i < 16; i++) { score_matrix[i] = i % 5 == 0 ? 2 : -2; }

	struct dz_s *dz = dz_init(score_matrix, 5, 1);
	struct dz_alignment_init_s init = dz_align_init(dz, 20);
	struct dz_query_s const *q = dz_pack_query(dz, "ACTT", 4);

	/* the second and the fourth columns tie at 4 */
	struct dz_forefront_s const *ff = dz_extend(dz, q, &init.root, 1, "ACGT", 4, 0, init.xt);
	assert(dz_gt(ff) && dz_geq(ff) && ff->max == 4 && dz_calc_max_rpos(ff) == 0 && dz_calc_max_qpos(ff) == 4);
	struct dz_alignment_s const *aln = dz_trace(dz, ff);
	assert(aln != NULL && aln->score == 4 && strcmp((char const *)aln->path, "\x02\x02\x01\x02") == 0);

	/* the path ends in the second node, which ties with the first one */
	ff = dz_extend(dz, q, &init.root, 1, "AC", 2, 0, init.xt);
	ff = dz_extend(dz, q, &ff, 1, "GT", 2, 1, init.xt);
	assert(!dz_gt(ff) && dz_geq(ff) && ff->max == 4);
	aln = dz_trace(dz, ff);
	assert(aln != NULL && aln->score == 4 && strcmp((char const *)aln->path, "\x02\x02\x01\x02") == 0);
	assert(aln->span_length == 2 && aln->span[1].id == 1 && aln->span[1].offset == 2);

	dz_destroy(dz);
	return(0);
}
