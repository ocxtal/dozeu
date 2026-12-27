/* DZ_QUAL_ADJ without the plain API, and the path characters by DZ_CIGAR_OP */
#define DZ_QUAL_ADJ
#define DZ_CIGAR_OP 0x44493d58
#include "dozeu.h"

/* after dozeu.h, to enable only the assert() in tests regardless of the build flags */
#undef NDEBUG
#include <assert.h>

int main(void)
{
	static int8_t const score_matrix[16] = { 0 };		/* used only by the plain API */
	int8_t qual_matrix[DZ_QUAL_MATRIX_SIZE] = { 0 };
	for(size_t i = 0; i < 16; i++) { qual_matrix[40 * 16 + i] = i % 5 == 0 ? 4 : -2; }
	uint8_t qual[20];
	memset(qual, 40, sizeof(qual));

	struct dz_s *dz = dz_qual_adj_init(score_matrix, qual_matrix, 3, 1);
	struct dz_alignment_init_s init = dz_align_init(dz, 20);
	struct dz_query_s const *q = dz_qual_adj_pack_query(dz, "ACGTCCGTAGTCAGTTGCAA", qual, 20);
	struct dz_forefront_s const *ff = dz_qual_adj_extend(dz, q, &init.root, 1, "ACGTACGTGTCAGCTTGCAA", 20, 0, init.xt);
	struct dz_alignment_s const *aln = dz_qual_adj_trace(dz, ff);
	assert(aln != NULL && aln->score == 18 * 4 - 2 - 4 - 4);
	assert(strcmp((char const *)aln->path, "====X===I=====D======") == 0);

	dz_destroy(dz);
	return(0);
}
