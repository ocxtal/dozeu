#include "dozeu.h"
#ifdef DZ_NUCL_ASCII
#  define DZ_QUAL_ADJ
#  include "dozeu.h"
#endif

/* after dozeu.h, to enable only the assert() in tests regardless of the build flags */
#undef NDEBUG
#include <assert.h>

int main()
{
#ifdef DZ_NUCL_2BIT
	char const *seq = "\x0\x1\x2\x3\x0\x1\x2\x3";
#else
	char const *seq = "ACGTACGT";
#endif
#ifdef DZ_PROTEIN
	size_t const n = DZ_MAT_SIZE;
#else
	size_t const n = 4;
#endif
	int8_t mat[DZ_QUAL_MATRIX_SIZE] = {};
	for(size_t i = 0; i < n * n; i++) { mat[i] = i % (n + 1) == 0 ? 2 : -3; }

	dz_s *dz = dz_init(mat, 5, 1);
	dz_alignment_init_s init = dz_align_init(dz, 20);
	dz_query_s const *q = dz_pack_query_forward(dz, seq, 8);
	dz_forefront_s const *ff = dz_extend(dz, q, &init.root, 1, seq, 8, 0, init.xt);
	dz_alignment_s const *aln = dz_trace(dz, ff);
	assert(aln != nullptr && aln->score == 16 && aln->match_count == 8);
	dz_destroy(dz);

#ifdef DZ_QUAL_ADJ
	uint8_t const qual[8] = {};
	dz = dz_qual_adj_init(mat, mat, 5, 1);
	init = dz_align_init(dz, 20);
	q = dz_qual_adj_pack_query_forward(dz, seq, qual, 8);
	ff = dz_qual_adj_extend(dz, q, &init.root, 1, seq, 8, 0, init.xt);
	aln = dz_qual_adj_trace(dz, ff);
	assert(aln != nullptr && aln->score == 16 && aln->match_count == 8);
	dz_destroy(dz);
#endif
}
