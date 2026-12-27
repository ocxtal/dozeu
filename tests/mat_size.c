/* DZ_MAT_SIZE less than 32, and not a multiple of four so that the matrix is not a multiple of 16 bytes */
#define DZ_PROTEIN
#define DZ_MAT_SIZE 21
#include "dozeu.h"

/* after dozeu.h, to enable only the assert() in tests regardless of the build flags */
#undef NDEBUG
#include <assert.h>

int main(void)
{
	static char const query[20] = { 17, 3, 19, 5, 12, 18, 0, 16, 9, 20, 1, 14, 7, 11, 2, 15, 6, 10, 4, 13 };
	static char const ref[20] = { 17, 3, 4, 5, 12, 18, 0, 16, 9, 20, 1, 14, 7, 11, 2, 15, 6, 10, 4, 13 };
	int8_t score_matrix[DZ_MAT_SIZE * DZ_MAT_SIZE];
	for(size_t i = 0; i < DZ_MAT_SIZE * DZ_MAT_SIZE; i++) { score_matrix[i] = i % (DZ_MAT_SIZE + 1) == 0 ? 5 : -4; }
	score_matrix[19 * DZ_MAT_SIZE + 4] = 3;		/* [query * DZ_MAT_SIZE + ref] */

	struct dz_s *dz = dz_init(score_matrix, 5, 1);
	struct dz_alignment_init_s init = dz_align_init(dz, 20);
	struct dz_query_s const *q = dz_pack_query(dz, query, 20);
	struct dz_forefront_s const *ff = dz_extend(dz, q, &init.root, 1, ref, 20, 0, init.xt);
	struct dz_alignment_s const *aln = dz_trace(dz, ff);
	assert(aln != NULL && aln->score == 19 * 5 + 3);
	assert(aln->match_count == 19 && aln->mismatch_count == 1);

	dz_destroy(dz);
	return(0);
}
