#include <stdint.h>
#include <stdlib.h>
#include <string.h>

#include "dozeu.h"
#ifdef DZ_NUCL_ASCII
#  define DZ_QUAL_ADJ
#  include "dozeu.h"
#endif
#include "dozeu.h"		/* no effect */

/* after dozeu.h, to enable only the assert() in tests regardless of the build flags */
#undef NDEBUG
#include <assert.h>

#if defined(DZ_NUCL_ASCII)
#  define DZ_UNITTEST_INDEX 0
#elif defined(DZ_NUCL_2BIT)
#  define DZ_UNITTEST_INDEX 1
#elif defined(DZ_PROTEIN)
#  define DZ_UNITTEST_INDEX 2
#endif
#define dz_ut_sel(a, b, c) ((DZ_UNITTEST_INDEX == 0) ? (a) : ((DZ_UNITTEST_INDEX == 1) ? (b) : (c)))

static void test_malloc(void) {
	size_t size[] = { 10, 100, 1000, 10000, 100000, 1000000, 10000000 };
	for(size_t i = 0; i < sizeof(size) / sizeof(size_t); i++) {
		uint8_t *p = (uint8_t *)dz_malloc(size[i]);
		assert(p != NULL);
		volatile uint8_t a = p[-32], b = p[0], c = p[size[i]], d = p[size[i] + 32];
		dz_unused(a); dz_unused(b); dz_unused(c); dz_unused(d);
		memset(p, 0, size[i]);
		dz_free(p);
	}
}


static void test_mem(void) {
	size_t size[] = { 10, 100, 1000, 10000, 100000, 1000000, 10000000 };
	for(size_t i = 0; i < sizeof(size) / sizeof(size_t); i++) {
		struct dz_mem_s *mem = dz_mem_init(size[i]);
		uint8_t *p = (uint8_t *)dz_mem_malloc(mem, size[i]);
		assert(p != NULL);
		memset(p, 0, size[i]);
		dz_mem_destroy(mem);
	}
}


#if defined(DZ_NUCL_ASCII)
static size_t const dz_unittest_query_length = 560;
static char const *dz_unittest_query =
	"AGCTTTTCATTCTGACTGCAACGGGCAATATGTCTCTGTGTGGATTAAAAAAAGAGTGTCTGATAGCAGC"
	"TTCTGAACTGGTTACCTGCCGTGAGTAAATTAAAATTTTATTGACTTAGGTCACTAAATACTTTAACCAA"
	"TATAGGCATAGCGCACAGACAGATAAAAATTACAGAGTACACAACATCCATGAAACGCATTAGCACCACC"
	"ATTACCACCACCATCACCATTACCACAGGTAACGGTGCGGGCTGACGCGTACAGGAAACACAGAAAAAAG"
	"CCCGCACCTGACAGTGCGGGCTTTTTTTTTCGACCAAAGGTAACGAGGTAACAACCATGCGAGTGTTGAA"
	"GTTCGGCGGTACATCAGTGGCAAATGCAGAACGTTTTCTGCGTGTTGCCGATATTCTGGAAAGCAATGCC"
	"AGGCAGGGGCAGGTGGCCACCGTCCTCTCTGCCCCCGCCAAAATCACCAACCACCTGGTGGCGATGATTG"
	"AAAAAACCATTAGCGGCCAGGATGCTTTACCCAATATCAGCGATGCCGAACGTATTTTTGCCGAACTTTT";

static int8_t const dz_unittest_score_matrix[16] = {
	2, -3, -3, -3, -3, 2, -3, -3, -3, -3, 2, -3, -3, -3, -3, 2
};

#elif defined(DZ_NUCL_2BIT)
static size_t const dz_unittest_query_length = 560;
static char const *dz_unittest_query =
	"\x0\x2\x1\x3\x3\x3\x3\x1\x0\x3\x3\x1\x3\x2\x0\x1\x3\x2\x1\x0\x0\x1\x2\x2\x2\x1\x0\x0\x3\x0\x3\x2\x3\x1\x3"
	"\x1\x3\x2\x3\x2\x3\x2\x2\x0\x3\x3\x0\x0\x0\x0\x0\x0\x0\x2\x0\x2\x3\x2\x3\x1\x3\x2\x0\x3\x0\x2\x1\x0\x2\x1"
	"\x3\x3\x1\x3\x2\x0\x0\x1\x3\x2\x2\x3\x3\x0\x1\x1\x3\x2\x1\x1\x2\x3\x2\x0\x2\x3\x0\x0\x0\x3\x3\x0\x0\x0\x0"
	"\x3\x3\x3\x3\x0\x3\x3\x2\x0\x1\x3\x3\x0\x2\x2\x3\x1\x0\x1\x3\x0\x0\x0\x3\x0\x1\x3\x3\x3\x0\x0\x1\x1\x0\x0"
	"\x3\x0\x3\x0\x2\x2\x1\x0\x3\x0\x2\x1\x2\x1\x0\x1\x0\x2\x0\x1\x0\x2\x0\x3\x0\x0\x0\x0\x0\x3\x3\x0\x1\x0\x2"
	"\x0\x2\x3\x0\x1\x0\x1\x0\x0\x1\x0\x3\x1\x1\x0\x3\x2\x0\x0\x0\x1\x2\x1\x0\x3\x3\x0\x2\x1\x0\x1\x1\x0\x1\x1"
	"\x0\x3\x3\x0\x1\x1\x0\x1\x1\x0\x1\x1\x0\x3\x1\x0\x1\x1\x0\x3\x3\x0\x1\x1\x0\x1\x0\x2\x2\x3\x0\x0\x1\x2\x2"
	"\x3\x2\x1\x2\x2\x2\x1\x3\x2\x0\x1\x2\x1\x2\x3\x0\x1\x0\x2\x2\x0\x0\x0\x1\x0\x1\x0\x2\x0\x0\x0\x0\x0\x0\x2"
	"\x1\x1\x1\x2\x1\x0\x1\x1\x3\x2\x0\x1\x0\x2\x3\x2\x1\x2\x2\x2\x1\x3\x3\x3\x3\x3\x3\x3\x3\x3\x1\x2\x0\x1\x1"
	"\x0\x0\x0\x2\x2\x3\x0\x0\x1\x2\x0\x2\x2\x3\x0\x0\x1\x0\x0\x1\x1\x0\x3\x2\x1\x2\x0\x2\x3\x2\x3\x3\x2\x0\x0"
	"\x2\x3\x3\x1\x2\x2\x1\x2\x2\x3\x0\x1\x0\x3\x1\x0\x2\x3\x2\x2\x1\x0\x0\x0\x3\x2\x1\x0\x2\x0\x0\x1\x2\x3\x3"
	"\x3\x3\x1\x3\x2\x1\x2\x3\x2\x3\x3\x2\x1\x1\x2\x0\x3\x0\x3\x3\x1\x3\x2\x2\x0\x0\x0\x2\x1\x0\x0\x3\x2\x1\x1"
	"\x0\x2\x2\x1\x0\x2\x2\x2\x2\x1\x0\x2\x2\x3\x2\x2\x1\x1\x0\x1\x1\x2\x3\x1\x1\x3\x1\x3\x1\x3\x2\x1\x1\x1\x1"
	"\x1\x2\x1\x1\x0\x0\x0\x0\x3\x1\x0\x1\x1\x0\x0\x1\x1\x0\x1\x1\x3\x2\x2\x3\x2\x2\x1\x2\x0\x3\x2\x0\x3\x3\x2"
	"\x0\x0\x0\x0\x0\x0\x1\x1\x0\x3\x3\x0\x2\x1\x2\x2\x1\x1\x0\x2\x2\x0\x3\x2\x1\x3\x3\x3\x0\x1\x1\x1\x0\x0\x3"
	"\x0\x3\x1\x0\x2\x1\x2\x0\x3\x2\x1\x1\x2\x0\x0\x1\x2\x3\x0\x3\x3\x3\x3\x3\x2\x1\x1\x2\x0\x0\x1\x3\x3\x3\x3";

static int8_t const dz_unittest_score_matrix[16] = {
	2, -3, -3, -3, -3, 2, -3, -3, -3, -3, 2, -3, -3, -3, -3, 2
};

#elif defined(DZ_PROTEIN)
static size_t const dz_unittest_query_length = 511;
static char const *dz_unittest_query =
	"MATLVQTGKAKQLTLLGFFAITASMVMAVYEYPTFATSGFSLVFFLLLGGILWFIPVGLC"
	"AAEMATVDGWEEGGVFAWVSNTLGPRWGFAAISFGYLQIAIGFIPMLYFVLGALSYILKW"
	"PALNEDPITKTIAALIILWALALTQFGGTKYTARIAKVGFFAGILLPAFILIALAAIYLH"
	"SGAPVAIEMDSKTFFPDFSKVGTLVVFVAFILSYMGVEASATHVNEMSNPGRDYPLAMLL"
	"LMVAAICLSSVGGLSIAMVIPGNEINLSAGVMQTFTVLMSHVAPEIEWTVRVISALLLLG"
	"VLAEIASWIVGPSRGMYVTAQKNLLPAAFAKMNKNGVPVTLVISQLVITSIALIILTNTG"
	"GGNNMSFLIALALTVVIYLCAYFMLFIGYIVLVLKHPDLKRTFNIPGGKGVKLVVAIVGL"
	"LTSIMAFIVSFLPPDNIQGDSTDMYVELLVVSFLVVLALPFILYAVHDRKGKANTGVTLE"
	"PINSQNAPKGHFFLHPRARSPHYIVMNDKKH";

/* BLOSUM62 */
dz_static_assert(DZ_MAT_SIZE == 32);
static int8_t const dz_unittest_score_matrix[DZ_MAT_SIZE * DZ_MAT_SIZE] = {
	 1, -4, -4, -4, -4, -4, -4, -4, -4, -4,  0, -4, -4, -4, -4,  0, -4, -4, -4, -4, -4,  0, -4, -4, -4, -4, -4,  0,  0,  0,  0,  0,
	-4,  4, -2,  0, -2, -1, -2,  0, -2, -1,  0, -1, -1, -1, -2,  0, -1, -1, -1,  1,  0,  0,  0, -3,  0, -2, -1,  0,  0,  0,  0,  0,
	-4, -2,  4, -3,  4,  1, -3, -1,  0, -3,  0,  0, -4, -3,  3,  0, -2,  0, -1,  0, -1,  0, -3, -4, -1, -3,  1,  0,  0,  0,  0,  0,
	-4,  0, -3,  9, -3, -4, -2, -3, -3, -1,  0, -3, -1, -1, -3,  0, -3, -3, -3, -1, -1,  0, -1, -2, -2, -2, -3,  0,  0,  0,  0,  0,
	-4, -2,  4, -3,  6,  2, -3, -1, -1, -3,  0, -1, -4, -3,  1,  0, -1,  0, -2,  0, -1,  0, -3, -4, -1, -3,  1,  0,  0,  0,  0,  0,
	-4, -1,  1, -4,  2,  5, -3, -2,  0, -3,  0,  1, -3, -2,  0,  0, -1,  2,  0,  0, -1,  0, -2, -3, -1, -2,  4,  0,  0,  0,  0,  0,
	-4, -2, -3, -2, -3, -3,  6, -3, -1,  0,  0, -3,  0,  0, -3,  0, -4, -3, -3, -2, -2,  0, -1,  1, -1,  3, -3,  0,  0,  0,  0,  0,
	-4,  0, -1, -3, -1, -2, -3,  6, -2, -4,  0, -2, -4, -3,  0,  0, -2, -2, -2,  0, -2,  0, -3, -2, -1, -3, -2,  0,  0,  0,  0,  0,
	-4, -2,  0, -3, -1,  0, -1, -2,  8, -3,  0, -1, -3, -2,  1,  0, -2,  0,  0, -1, -2,  0, -3, -2, -1,  2,  0,  0,  0,  0,  0,  0,
	-4, -1, -3, -1, -3, -3,  0, -4, -3,  4,  0, -3,  2,  1, -3,  0, -3, -3, -3, -2, -1,  0,  3, -3, -1, -1, -3,  0,  0,  0,  0,  0,
	 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
	-4, -1,  0, -3, -1,  1, -3, -2, -1, -3,  0,  5, -2, -1,  0,  0, -1,  1,  2,  0, -1,  0, -2, -3, -1, -2,  1,  0,  0,  0,  0,  0,
	-4, -1, -4, -1, -4, -3,  0, -4, -3,  2,  0, -2,  4,  2, -3,  0, -3, -2, -2, -2, -1,  0,  1, -2, -1, -1, -3,  0,  0,  0,  0,  0,
	-4, -1, -3, -1, -3, -2,  0, -3, -2,  1,  0, -1,  2,  5, -2,  0, -2,  0, -1, -1, -1,  0,  1, -1, -1, -1, -1,  0,  0,  0,  0,  0,
	-4, -2,  3, -3,  1,  0, -3,  0,  1, -3,  0,  0, -3, -2,  6,  0, -2,  0,  0,  1,  0,  0, -3, -4, -1, -2,  0,  0,  0,  0,  0,  0,
	 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
	-4, -1, -2, -3, -1, -1, -4, -2, -2, -3,  0, -1, -3, -2, -2,  0,  7, -1, -2, -1, -1,  0, -2, -4, -2, -3, -1,  0,  0,  0,  0,  0,
	-4, -1,  0, -3,  0,  2, -3, -2,  0, -3,  0,  1, -2,  0,  0,  0, -1,  5,  1,  0, -1,  0, -2, -2, -1, -1,  3,  0,  0,  0,  0,  0,
	-4, -1, -1, -3, -2,  0, -3, -2,  0, -3,  0,  2, -2, -1,  0,  0, -2,  1,  5, -1, -1,  0, -3, -3, -1, -2,  0,  0,  0,  0,  0,  0,
	-4,  1,  0, -1,  0,  0, -2,  0, -1, -2,  0,  0, -2, -1,  1,  0, -1,  0, -1,  4,  1,  0, -2, -3,  0, -2,  0,  0,  0,  0,  0,  0,
	-4,  0, -1, -1, -1, -1, -2, -2, -2, -1,  0, -1, -1, -1,  0,  0, -1, -1, -1,  1,  5,  0,  0, -2,  0, -2, -1,  0,  0,  0,  0,  0,
	 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
	-4,  0, -3, -1, -3, -2, -1, -3, -3,  3,  0, -2,  1,  1, -3,  0, -2, -2, -3, -2,  0,  0,  4, -3, -1, -1, -2,  0,  0,  0,  0,  0,
	-4, -3, -4, -2, -4, -3,  1, -2, -2, -3,  0, -3, -2, -1, -4,  0, -4, -2, -3, -3, -2,  0, -3, 11, -2,  2, -3,  0,  0,  0,  0,  0,
	-4,  0, -1, -2, -1, -1, -1, -1, -1, -1,  0, -1, -1, -1, -1,  0, -2, -1, -1,  0,  0,  0, -1, -2, -1, -1, -1,  0,  0,  0,  0,  0,
	-4, -2, -3, -2, -3, -2,  3, -3,  2, -1,  0, -2, -1, -1, -2,  0, -3, -1, -2, -2, -2,  0, -1,  2, -1,  7, -2,  0,  0,  0,  0,  0,
	-4, -1,  1, -3,  1,  4, -3, -2,  0, -3,  0,  1, -3, -1,  0,  0, -1,  3,  0,  0, -1,  0, -2, -3, -1, -2,  4,  0,  0,  0,  0,  0,
	 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
	 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
	 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
	 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,
	 0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0,  0
};

#endif // DZ_PROTEIN

#define DZ_UNITTEST_SCORE_PARAMS	dz_unittest_score_matrix, 5, 1
#define DZ_UNITTEST_MAX_GAP_LEN 20

/* the bonus argument of the query packers */
#ifdef DZ_FULL_LENGTH_BONUS
#define dz_ut_bonus_arg(...)	__VA_ARGS__,
#else
#define dz_ut_bonus_arg(...)
#endif

#ifdef DZ_N_AS_UNMATCHING_BASE
#define DZ_UNITTEST_N_SCORE	(-3)
#else
#define DZ_UNITTEST_N_SCORE	0
#endif

#ifndef DZ_PROTEIN
/* the sum of the scores along the path from the heads of query and ref; assumes uniform match and mismatch scores */
static int32_t dz_ut_path_score(
	uint8_t const *path, char const *query, uint8_t const *qual, char const *ref, int8_t const *score_matrix,
	int32_t ins_open, int32_t ins_extend, int32_t del_open, int32_t del_extend)
{
	int32_t score = 0;
	size_t q = 0, r = 0;
	for(uint8_t prev = 0; *path != '\0'; prev = *path++) {
		if(*path == 3) {
			score -= (prev == 3 ? 0 : ins_open) + ins_extend; q++;
		} else if(*path == 4) {
			score -= (prev == 4 ? 0 : del_open) + del_extend; r++;
		} else {
			int8_t const *matrix = &score_matrix[qual == NULL ? 0 : qual[q] * 16];
			score += query[q++] == ref[r++] ? matrix[0] : matrix[1];
		}
	}
	return(score);
}
#endif

static void test_init(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);
	//assert(dz->root != NULL);
	dz_destroy(dz);
}

static void test_clone(void) {
	assert(dz_clone(NULL) == NULL);
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_s *src = dz;
	int32_t max = 0;
	for(size_t i = 0; i < 4; i++) {
		struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) (int64_t)dz_unittest_query_length);
		struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
		struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1,
			dz_unittest_query, (int32_t)dz_unittest_query_length, 1, aln_init.xt);
		if(i == 0) { max = forefront->max; }
		assert(max > 0 && forefront->max == max);
		struct dz_alignment_s const *aln = dz_trace(dz, forefront);
		assert(aln != NULL && aln->match_count == dz_unittest_query_length);

		if(i == 0) {
			dz = dz_clone(src);
			assert(dz != NULL && dz != src);
			dz_destroy(src);
		} else {
			dz_flush(dz);
		}
	}
	dz_destroy(dz);
}

static void test_pack_query(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_query_s *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) dz_unittest_query_length);
	dz_unused(q);
	dz_destroy(dz);
}

/* a lazy query gives the same alignments as an ordinary one, without filling the entire profile in advance */
static void test_pack_query_lazy(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	size_t const len = dz_unittest_query_length;
	struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) (int64_t)len);
	struct dz_query_s const *l = dz_pack_query_lazy(dz, dz_unittest_query, dz_ut_bonus_arg(0) (int64_t)len);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);

	struct dz_forefront_s const *f = aln_init.root, *g = aln_init.root;
	for(size_t i = 0; i < len; i += 8) {
		int32_t const rlen = (int32_t)dz_min2(len - i, 8);
		f = dz_extend(dz, q, &f, 1, &dz_unittest_query[i], rlen, (uint32_t)i, aln_init.xt);
		g = dz_extend(dz, l, &g, 1, &dz_unittest_query[i], rlen, (uint32_t)i, aln_init.xt);
		assert(g->max == f->max);

		struct dz_alignment_s const *a = dz_trace(dz, f), *b = dz_trace(dz, g);
		assert(a != NULL && b != NULL && strcmp((char const *)a->path, (char const *)b->path) == 0);
		if(i == 0) { assert(l->prof_end < l->arr_end); }
	}
	assert(g->mcap != NULL && dz_calc_max_qpos(g) == len);
	dz_destroy(dz);
}

/* short, exact matching sequences */
static void test_extend_base(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	for(size_t trial = 0; trial < 3; trial++) {
		struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0)
			  trial == 0 ? dz_unittest_query_length
			: trial == 1 ? 3
			:              10
		);
		struct dz_forefront_s const *forefront = NULL;

		/* nothing occurs */
		forefront = dz_extend(dz, q, NULL, 0, NULL, 0, 1, 0);
		assert(forefront == NULL);
		forefront = dz_extend(dz, q, NULL, 0, "", 0, 2, 0);
		assert(forefront == NULL);
        struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
		forefront = dz_extend(dz, q, &aln_init.root, 1, "", 0, 3, aln_init.xt);
		assert(forefront == aln_init.root);

		/* extend */
		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("A", "\x0", "M"), 1, 4, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(2, 2, 5));

		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AG", "\x0\x2", "MA"), 2, 5, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(4, 4, 9));
		if(trial == 1) { continue; }

		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AGATTTT", "\x0\x2\x0\x3\x3\x3\x3", "MASLVQT"), 7, 6, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(9, 9, 28));
		if(trial == 2) { continue; }

		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AGATTTTC", "\x0\x2\x0\x3\x3\x3\x3\x1", "MASLVQTG"), 8, 7, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(11, 11, 34));

		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AGATTTTCA", "\x0\x2\x0\x3\x3\x3\x3\x1\x0", "MASLVQTGK"), 9, 8, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(13, 13, 39));

		(void)forefront;
	}
	dz_destroy(dz);
}

/* a small graph */
static void test_extend_small(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	for(size_t trial = 0; trial < 4; trial++) {
		struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0)
			  trial == 0 ? dz_unittest_query_length
			: trial == 1 ? 3
			: trial == 2 ? 4
			:              7
		);
		struct dz_forefront_s const *forefronts[5] = { NULL };

		/*
		 * AG---TTTT------CTGA
		 *   \ /    \    /
		 *    C      CATT
		 */
        struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
		forefronts[0] = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AG", "\x0\x2", "MA"), 2, 1, aln_init.xt);
		assert(forefronts[0] != NULL && forefronts[0]->max == dz_ut_sel(4, 4, 9));

		forefronts[1] = dz_extend(dz, q, &forefronts[0], 1, dz_ut_sel("C", "\x1", "T"), 1, 2, aln_init.xt);
		assert(forefronts[1] != NULL && forefronts[1]->max == dz_ut_sel(6, 6, 14));
		if(trial == 1) { continue; }

		forefronts[2] = dz_extend(dz, q, &forefronts[0], 2, dz_ut_sel("TTTT", "\x3\x3\x3\x3", "LVQT"), 4, 3, aln_init.xt);
		if(trial == 2) {
			assert(forefronts[2] != NULL && forefronts[2]->max == dz_ut_sel(8, 8, 18));
			continue;
		}
		assert(forefronts[2] != NULL && forefronts[2]->max == dz_ut_sel(14, 14, 32));
		if(trial == 3) { continue; }

		forefronts[3] = dz_extend(dz, q, &forefronts[2], 1, dz_ut_sel("CATT", "\x1\x0\x3\x3", "CKAK"), 4, 4, aln_init.xt);
		assert(forefronts[3] != NULL && forefronts[3]->max == dz_ut_sel(22, 22, 43));

		forefronts[4] = dz_extend(dz, q, &forefronts[2], 2, dz_ut_sel("CTGA", "\x1\x3\x2\x0", "QLTL"), 4, 5, aln_init.xt);
		assert(forefronts[4] != NULL && forefronts[4]->max == dz_ut_sel(30, 30, 61));
	}
	dz_destroy(dz);
}

/* short, exact matching sequences */
static void test_trace(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_query_s *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) dz_unittest_query_length);
	assert(q != NULL);
	struct dz_forefront_s const *forefront = NULL;
	struct dz_alignment_s *aln = NULL;

	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("A", "\x0", "M"), 1, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(2, 2, 5));
	aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == dz_ut_sel(2, 2, 5));
	assert(aln->ref_length == 1 && aln->query_length == 1 && aln->path_length == 1);
	assert(strcmp((char const *)aln->path, "\x02") == 0);	/* '=' with the default DZ_CIGAR_OP */
	assert(aln->match_count == 1 && aln->mismatch_count == 0 && aln->ins_count == 0 && aln->del_count == 0);
	assert(aln->span_length == 1);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0 && aln->span[1].offset == 1);

	forefront = dz_extend(dz, q, &forefront, 1, dz_ut_sel("GC", "\x2\x1", "AT"), 2, 2, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(6, 6, 14));
	aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == dz_ut_sel(6, 6, 14));
	assert(aln->ref_length == 3 && aln->query_length == 3 && aln->path_length == 3);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02") == 0);
	assert(aln->match_count == 3 && aln->mismatch_count == 0 && aln->ins_count == 0 && aln->del_count == 0);
	assert(aln->span_length == 2);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0);
	assert(aln->span[1].id == 2 && aln->span[1].offset == 1 && aln->span[2].offset == 3);

	forefront = dz_extend(dz, q, &forefront, 1, dz_ut_sel("TTTT", "\x3\x3\x3\x3", "LVQT"), 4, 3, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(14, 14, 32));
	aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == dz_ut_sel(14, 14, 32));
	assert(aln->ref_length == 7 && aln->query_length == 7 && aln->path_length == 7);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02") == 0);
	assert(aln->match_count == 7 && aln->mismatch_count == 0 && aln->ins_count == 0 && aln->del_count == 0);
	assert(aln->span_length == 3);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0);
	assert(aln->span[1].id == 2 && aln->span[1].offset == 1);
	assert(aln->span[2].id == 3 && aln->span[2].offset == 3 && aln->span[3].offset == 7);

	dz_destroy(dz);
}

/* forefronts without the end of a path */
static void test_trace_no_path(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) dz_unittest_query_length);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);

	/* no positive score */
	struct dz_forefront_s const *zero = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("C", "\x1", "W"), 1, 1, aln_init.xt);
	assert(zero->max == 0);
	assert(dz_trace(dz, zero) == NULL);

	/* the max is in the previous node */
	struct dz_forefront_s const *prev = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AG", "\x0\x2", "MA"), 2, 2, aln_init.xt);
	struct dz_forefront_s const *next = dz_extend(dz, q, &prev, 1, dz_ut_sel("G", "\x2", "W"), 1, 3, aln_init.xt);
	assert(next->max == dz_ut_sel(4, 4, 9));
	assert(dz_trace(dz, next) == NULL);

	dz_destroy(dz);
}

static void test_calc_max_pos(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) dz_unittest_query_length);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);

	/* the max is at the second of the three columns */
	struct dz_forefront_s const *prev = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AGG", "\x0\x2\x2", "MAW"), 3, 1, aln_init.xt);
	assert(dz_calc_max_rpos(prev) == 1);
	assert(dz_calc_max_qpos(prev) == 2);
	assert(dz_calc_max_pos(prev) == (((uint64_t)1<<32) | 2));

	/* the max is in the previous node */
	struct dz_forefront_s const *next = dz_extend(dz, q, &prev, 1, dz_ut_sel("GG", "\x2\x2", "WW"), 2, 2, aln_init.xt);
	assert(dz_calc_max_rpos(next) == 2);
	assert(dz_calc_max_qpos(next) == 0);
	assert(dz_calc_max_pos(next) == (uint64_t)2<<32);

	assert(dz_calc_max_rpos(NULL) == 0);
	assert(dz_calc_max_qpos(NULL) == 0);
	assert(dz_calc_max_pos(NULL) == 0);

	dz_destroy(dz);
}

static void test_is_terminated(void) {
	char query[40], ref[40];
	memset(query, dz_ut_sel('A', 0, 'A'), sizeof(query));
	memset(ref, dz_ut_sel('C', 1, 'W'), sizeof(ref));

	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_query_s const *q = dz_pack_query(dz, query, dz_ut_bonus_arg(0) sizeof(query));
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	assert(!dz_is_terminated(aln_init.root));
	assert(!dz_is_terminated(dz_extend(dz, q, &aln_init.root, 1, query, sizeof(query), 1, aln_init.xt)));
	assert(dz_is_terminated(dz_extend(dz, q, &aln_init.root, 1, ref, sizeof(ref), 2, aln_init.xt)));

	dz_destroy(dz);
}

/* the last match rebases the scores */
static void test_gt_rebase(void) {
	int32_t const match = dz_ut_sel(2, 2, 4), gap_extend = 1;
	size_t const len = (DZ_CELL_REBASE_MAX - 8 * gap_extend) / match + 1;
	char *query = (char *)malloc(len + 3), *ref = (char *)malloc(len + 3);
	memset(query, dz_ut_sel('A', 0, 'A'), len + 3);
	memset(ref, dz_ut_sel('A', 0, 'A'), len);
	memset(&ref[len], dz_ut_sel('C', 1, 'W'), 3);

	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_query_s const *q = dz_pack_query(dz, query, dz_ut_bonus_arg(0) len + 3);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, ref, len + 3, 1, aln_init.xt);
	assert(dz_gt(forefront));

	dz_destroy(dz);
	free(query);
	free(ref);
}

static void test_flush_trim(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_mem_block_s const *blk = &dz_mem(dz)->blk;
	dz_mem_malloc(dz_mem(dz), 2 * DZ_MEM_INIT_SIZE);

	dz_flush(dz);
	assert(blk->next != NULL);
	dz_trim(dz, blk->size);
	assert(blk->next == NULL);

	struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) 2);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, dz_unittest_query, 2, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(4, 4, 9));

	dz_destroy(dz);
}

static void test_null_input(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) dz_unittest_query_length);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	char const *ref = dz_ut_sel("A", "\x0", "M");
	struct dz_forefront_s const *ff[2] = { aln_init.root, NULL };

	assert(dz_pack_query_forward(dz, NULL, dz_ut_bonus_arg(0) 3) == NULL);
	assert(dz_pack_query_reverse(dz, NULL, dz_ut_bonus_arg(0) 3) == NULL);
	assert(dz_pack_query(dz, NULL, dz_ut_bonus_arg(0) -3) == NULL);
	assert(dz_pack_query_lazy(dz, NULL, dz_ut_bonus_arg(0) 3) == NULL);

	assert(dz_extend(dz, NULL, ff, 1, ref, 1, 1, aln_init.xt) == NULL);
	assert(dz_extend(dz, q, NULL, 1, ref, 1, 1, aln_init.xt) == NULL);
	assert(dz_extend(dz, q, ff, 2, ref, 1, 1, aln_init.xt) == NULL);
	assert(dz_extend(dz, q, ff, 1, NULL, 1, 1, aln_init.xt) == NULL);

	/* the reference can be NULL if rlen is zero */
	ff[1] = aln_init.root;
	assert(dz_extend(dz, q, ff, 1, NULL, 0, 1, aln_init.xt) != NULL);
	assert(dz_extend(dz, q, ff, 2, NULL, 0, 1, aln_init.xt) != NULL);

	assert(dz_trace(dz, NULL) == NULL);

	dz_destroy(dz);
}

/* the query has an extra base at the head; the insertion lives in the root column */
static void test_trace_head_ins(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("TACGTACGTAC", "\x3\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", "WMATLVQTGKA"), dz_ut_bonus_arg(0) 11);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", "MATLVQTGKA"), 10, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(14, 14, 41));

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == dz_ut_sel(14, 14, 41));
	assert(aln->ref_length == 10 && aln->query_length == 11 && aln->path_length == 11);
	assert(strcmp((char const *)aln->path, "\x03\x02\x02\x02\x02\x02\x02\x02\x02\x02\x02") == 0);
	assert(aln->match_count == 10 && aln->mismatch_count == 0 && aln->ins_count == 1 && aln->del_count == 0);
	assert(aln->span_length == 1);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0 && aln->span[1].offset == 11);

	dz_destroy(dz);
}

/* the deletion starts in a node and ends in the next one, where two nodes are merged */
static void test_trace_del_merge(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", "MATLVQTGKA"), dz_ut_bonus_arg(0) 10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefronts[4] = { NULL };

	/*
	 * ACGTA---G---GCGTAC
	 *      \     /
	 *       -GG-
	 */
	forefronts[0] = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("ACGTA", "\x0\x1\x2\x3\x0", "MATLV"), 5, 1, aln_init.xt);
	forefronts[1] = dz_extend(dz, q, &forefronts[0], 1, dz_ut_sel("G", "\x2", "W"), 1, 2, aln_init.xt);
	forefronts[2] = dz_extend(dz, q, &forefronts[0], 1, dz_ut_sel("GG", "\x2\x2", "WW"), 2, 3, aln_init.xt);
	forefronts[3] = dz_extend(dz, q, &forefronts[1], 2, dz_ut_sel("GCGTAC", "\x2\x1\x2\x3\x0\x1", "WQTGKA"), 6, 4, aln_init.xt);
	assert(forefronts[3] != NULL && forefronts[3]->max == dz_ut_sel(13, 13, 40));

	struct dz_alignment_s const *aln = dz_trace(dz, forefronts[3]);
	assert(aln != NULL && aln->score == dz_ut_sel(13, 13, 40));
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x04\x04\x02\x02\x02\x02\x02") == 0);
	assert(aln->span_length == 3);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0);
	assert(aln->span[1].id == 2 && aln->span[1].offset == 5);
	assert(aln->span[2].id == 4 && aln->span[2].offset == 6 && aln->span[3].offset == 12);

	dz_destroy(dz);
}

/* the query and the reference are read backwards with the negative lengths, beyond the first vector */
static void test_extend_reverse_long(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	int32_t const len = 40;
	char const *seq = dz_unittest_query;
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_query_s const *fw = dz_pack_query(dz, seq, dz_ut_bonus_arg(0) len);
	struct dz_query_s const *rv = dz_pack_query(dz, &seq[len], dz_ut_bonus_arg(0) -len);
	struct dz_forefront_s const *forward = dz_extend(dz, fw, &aln_init.root, 1, seq, len, 1, aln_init.xt);
	struct dz_forefront_s const *reverse = dz_extend(dz, rv, &aln_init.root, 1, &seq[len], -len, 2, aln_init.xt);
	assert(forward != NULL && reverse != NULL && reverse->max == forward->max);

	struct dz_alignment_s const *aln = dz_trace(dz, reverse);
	assert(aln != NULL && aln->score == forward->max);
	assert(aln->ref_length == 40 && aln->query_length == 40 && aln->path_length == 40);
	assert(aln->match_count == 40);

	dz_destroy(dz);
}

/* the insertion and the deletion have their own open and extension penalties */
static void test_extend_asym_gap(void) {
	struct dz_s *dz = dz_asym_init(dz_unittest_score_matrix, 4, 1, 3, 2);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("ACGTAC" "TT" "GGATCA" "CTTAGC",
			"\x0\x1\x2\x3\x0\x1" "\x3\x3" "\x2\x2\x0\x3\x1\x0" "\x1\x3\x3\x0\x2\x1",
			"MATLVQ" "WW" "TGKAKQ" "LTLLGF"), dz_ut_bonus_arg(0) 20);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTAC" "GGATCA" "GGG" "CTTAGC",
			"\x0\x1\x2\x3\x0\x1" "\x2\x2\x0\x3\x1\x0" "\x2\x2\x2" "\x1\x3\x3\x0\x2\x1",
			"MATLVQ" "TGKAKQ" "WWW" "LTLLGF"), 21, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(21, 21, 71));

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == dz_ut_sel(21, 21, 71));
	assert(strcmp((char const *)aln->path,
		"\x02\x02\x02\x02\x02\x02\x03\x03\x02\x02\x02\x02\x02\x02\x04\x04\x04\x02\x02\x02\x02\x02\x02") == 0);

	dz_destroy(dz);
}

/* the scores exceed the 16-bit cell range within a node */
static void test_extend_long(void) {
	size_t const len = 20000;
	char *seq = (char *)malloc(len);
	int32_t expected = 0;
	uint32_t x = 1;
	for(size_t i = 0; i < len; i++) {
		x = x * 1103515245 + 12345;
		uint32_t const c = (x >> 16) % dz_ut_sel(4, 4, 20);
		seq[i] = dz_ut_sel("ACGT"[c], (char)c, "ACDEFGHIKLMNPQRSTVWY"[c]);
#ifdef DZ_PROTEIN
		expected += dz_unittest_score_matrix[(seq[i] & 0x1f) * DZ_MAT_SIZE + (seq[i] & 0x1f)];
#else
		expected += 2;
#endif
	}

	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);
	struct dz_query_s const *q = dz_pack_query(dz, seq, dz_ut_bonus_arg(0) len);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, seq, len, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == expected);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == expected);
	assert(aln->ref_length == len && aln->query_length == len && aln->path_length == len);
	assert(aln->match_count == len && aln->mismatch_count == 0 && aln->ins_count == 0 && aln->del_count == 0);
	assert(aln->span_length == 1);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0 && aln->span[1].offset == len);

	dz_destroy(dz);
	free(seq);
}

/* a merged node takes the better of the branches, however far apart their scores are */
static void test_extend_merge_long(void) {
	static char seq[32770];
	memset(seq, dz_ut_sel('A', 0, 'A'), sizeof(seq));

	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_query_s const *q = dz_pack_query(dz, seq, dz_ut_bonus_arg(0) sizeof(seq));
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefronts[3] = { NULL };
	forefronts[0] = dz_extend(dz, q, &aln_init.root, 1, seq, sizeof(seq), 1, aln_init.xt);
	forefronts[1] = dz_extend(dz, q, &aln_init.root, 1, seq, 1, 2, aln_init.xt);
	forefronts[2] = dz_extend(dz, q, forefronts, 2, seq, 100, 3, aln_init.xt);
	assert(forefronts[0]->max == dz_ut_sel(65540, 65540, 131080));
	assert(forefronts[2]->max == dz_ut_sel(65540, 65540, 131080));

	dz_destroy(dz);
}

/* the root is longer than the query; merging it must not write past the column at the end of the arena block */
static void test_extend_short_query(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	char const *seq = dz_ut_sel("ACGT", "\x0\x1\x2\x3", "MKVL");
	int32_t expected = 0;
	for(size_t i = 0; i < 4; i++) {
#ifdef DZ_PROTEIN
		expected += dz_unittest_score_matrix[(seq[i] & 0x1f) * DZ_MAT_SIZE + (seq[i] & 0x1f)];
#else
		expected += 2;
#endif
	}
	struct dz_query_s const *q = dz_pack_query(dz, seq, dz_ut_bonus_arg(0) 4);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 800);

	/* leave room only for the merged column of the query */
	struct dz_mem_s *mem = dz_mem(dz);
	assert(dz_mem_malloc(mem, dz_mem_stack_rem(mem) - 512) != NULL);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, seq, 4, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == expected);

	dz_destroy(dz);
}

static void test_extend_empty_query(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_query_s const *q = dz_pack_query(dz, "", dz_ut_bonus_arg(10) 0);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, dz_unittest_query, 10, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 0);
	assert(dz_is_terminated(forefront));
	assert(dz_trace(dz, forefront) == NULL);

	dz_destroy(dz);
}

/* a node without bases merges the incoming ones */
static void test_extend_empty_node(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) dz_unittest_query_length);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefronts[5] = { NULL };

	/*
	 * AG---G---()---TTTT
	 *   \     /
	 *    --C--
	 */
	forefronts[0] = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AG", "\x0\x2", "MA"), 2, 1, aln_init.xt);
	forefronts[1] = dz_extend(dz, q, &forefronts[0], 1, dz_ut_sel("G", "\x2", "W"), 1, 2, aln_init.xt);
	forefronts[2] = dz_extend(dz, q, &forefronts[0], 1, dz_ut_sel("C", "\x1", "T"), 1, 3, aln_init.xt);
	forefronts[3] = dz_extend(dz, q, &forefronts[1], 2, "", 0, 4, aln_init.xt);
	assert(forefronts[3] != NULL && forefronts[3]->max == dz_ut_sel(6, 6, 14));
	assert(dz_trace(dz, forefronts[3]) == NULL);		/* the max is in the previous node */

	forefronts[4] = dz_extend(dz, q, &forefronts[3], 1, dz_ut_sel("TTTT", "\x3\x3\x3\x3", "LVQT"), 4, 5, aln_init.xt);
	assert(forefronts[4] != NULL && forefronts[4]->max == dz_ut_sel(14, 14, 32));

	struct dz_alignment_s const *aln = dz_trace(dz, forefronts[4]);
	assert(aln != NULL && aln->score == dz_ut_sel(14, 14, 32));
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02") == 0);
	assert(aln->span_length == 4);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0);
	assert(aln->span[1].id == 3 && aln->span[1].offset == 2);
	assert(aln->span[2].id == 4 && aln->span[2].offset == 3);
	assert(aln->span[3].id == 5 && aln->span[3].offset == 3 && aln->span[4].offset == 7);

	dz_destroy(dz);
}

/* the deletion extends over two memory blocks */
static void test_trace_del_split(void) {
	char ref[56];
	memcpy(ref, dz_unittest_query, 12);
	memset(&ref[12], dz_ut_sel('C', 1, 'W'), 16);
	memcpy(&ref[28], &dz_unittest_query[12], 28);

	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_query_s const *q = dz_pack_query(dz, dz_unittest_query, dz_ut_bonus_arg(0) 40);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);

	/* leave room for the columns up to the middle of the deletion */
	struct dz_mem_s *mem = dz_mem(dz);
	assert(dz_mem_malloc(mem, dz_mem_stack_rem(mem) - 5120) != NULL);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, ref, sizeof(ref), 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(59, 59, 176));

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == dz_ut_sel(59, 59, 176));
	assert(aln->path_length == 56 && aln->match_count == 40 && aln->del_count == 16);

	dz_destroy(dz);
}

/* a long query, millions of bases or over a million residues, is packed and aligned */
static void test_extend_long_query(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	char const *unit = dz_ut_sel("ACGT", "\x0\x1\x2\x3", "MKVL");
	size_t const qlen = dz_ut_sel(7000000, 7000000, 1200000);
	char *query = (char *)malloc(qlen);
	assert(query != NULL);
	for(size_t i = 0; i < qlen; i++) { query[i] = unit[i & 3]; }

	struct dz_query_s const *q = dz_pack_query(dz, query, dz_ut_bonus_arg(0) qlen);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, query, 8, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(16, 16, 36));

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == dz_ut_sel(16, 16, 36));
	assert(aln->ref_length == 8 && aln->query_length == 8 && aln->path_length == 8);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02\x02") == 0);

	dz_destroy(dz);
	free(query);
}

#ifndef DZ_N_AS_UNMATCHING_BASE
/* dz_scan skips the head of the reference */
static void test_scan(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("ACGTACGT", "\x0\x1\x2\x3\x0\x1\x2\x3", "MATLVQTG"), dz_ut_bonus_arg(0) 8);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefronts[2] = { NULL };
	struct dz_alignment_s const *aln = NULL;

	forefronts[0] = dz_scan(dz, q, &aln_init.root, 1,
		dz_ut_sel("TTTTTACGTACGT", "\x3\x3\x3\x3\x3\x0\x1\x2\x3\x0\x1\x2\x3", "WWWWWMATLVQTG"), 13, 1, aln_init.xt);
	assert(forefronts[0] != NULL && forefronts[0]->max == dz_ut_sel(16, 16, 38));

	aln = dz_trace(dz, forefronts[0]);
	assert(aln != NULL && aln->score == dz_ut_sel(16, 16, 38));
	assert(aln->ref_length == 8 && aln->query_length == 8 && aln->path_length == 8);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02\x02") == 0);
	assert(aln->span_length == 1);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0 && aln->span[1].offset == 8);

	/* the alignment starts at the last base of the first node */
	forefronts[0] = dz_scan(dz, q, &aln_init.root, 1,
		dz_ut_sel("TTTTTA", "\x3\x3\x3\x3\x3\x0", "WWWWWM"), 6, 1, aln_init.xt);
	forefronts[1] = dz_scan(dz, q, &forefronts[0], 1,
		dz_ut_sel("CGTACGT", "\x1\x2\x3\x0\x1\x2\x3", "ATLVQTG"), 7, 2, aln_init.xt);
	assert(forefronts[1] != NULL && forefronts[1]->max == dz_ut_sel(16, 16, 38));

	aln = dz_trace(dz, forefronts[1]);
	assert(aln != NULL && aln->score == dz_ut_sel(16, 16, 38));
	assert(aln->ref_length == 8 && aln->query_length == 8 && aln->path_length == 8);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02\x02") == 0);
	assert(aln->span_length == 2);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0);
	assert(aln->span[1].id == 2 && aln->span[1].offset == 1 && aln->span[2].offset == 8);

	dz_destroy(dz);
}
#endif /* !DZ_N_AS_UNMATCHING_BASE */

#ifdef DZ_FULL_LENGTH_BONUS
static void test_extend_bonus(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", "MATLVQTGKA"), 10, 10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTACGTAG", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x2", "MATLVQTGKW"), 10, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(25, 25, 50));

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == dz_ut_sel(25, 25, 50));
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02\x02\x02\x01") == 0);

	q = dz_pack_query(dz, dz_ut_sel("ACGTACGT", "\x0\x1\x2\x3\x0\x1\x2\x3", "MATLVQTG"), 10, 8);
	forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTACGT", "\x0\x1\x2\x3\x0\x1\x2\x3", "MATLVQTG"), 8, 2, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(26, 26, 48));

	/* the query end reached by an insertion */
	q = dz_pack_query(dz, dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", "MATLVQTGKA"), 10, 10);
	forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTACGT", "\x0\x1\x2\x3\x0\x1\x2\x3", "MATLVQTG"), 8, 3, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(19, 19, 41));

	aln = dz_trace(dz, forefront);
	assert(aln != NULL && strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02\x02\x03\x03") == 0);

	/* the X-drop does not count the bonus */
	q = dz_pack_query(dz, dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", "MATLVQTGKA"), 100, 10);
	forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", "MATLVQTGKA"), 10, 4, aln_init.xt);
	assert(forefront != NULL && forefront->max == dz_ut_sel(120, 120, 147));

	dz_destroy(dz);
}
#endif /* DZ_FULL_LENGTH_BONUS */

#ifndef DZ_PROTEIN
static void test_extend_base_revcomp(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	char *revcomp = (char *)malloc(dz_unittest_query_length);
	for(size_t i = 0; i < dz_unittest_query_length; i++) {
		switch(dz_unittest_query[dz_unittest_query_length - i - 1]) {
			case 'A': revcomp[i] = 'T'; break;
			case 'C': revcomp[i] = 'G'; break;
			case 'G': revcomp[i] = 'C'; break;
			case 'T': revcomp[i] = 'A'; break;
			case 0: revcomp[i] = 3; break;
			case 1: revcomp[i] = 2; break;
			case 2: revcomp[i] = 1; break;
			case 3: revcomp[i] = 0; break;
		}
	}
	for(size_t trial = 0; trial < 3; trial++) {
		size_t length = trial == 0 ? dz_unittest_query_length
					  : trial == 1 ? 3
					  :              10;
		struct dz_query_s const *q = dz_pack_query_reverse(dz, &revcomp[dz_unittest_query_length - length], dz_ut_bonus_arg(0) length);
		struct dz_forefront_s const *forefront = NULL;

		/* nothing occurs */
		forefront = dz_extend(dz, q, NULL, 0, NULL, 0, 1, 0);
		assert(forefront == NULL);
		forefront = dz_extend(dz, q, NULL, 0, "", 0, 2, 0);
		assert(forefront == NULL);
        struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
		forefront = dz_extend(dz, q, &aln_init.root, 1, "", 0, 3, aln_init.xt);
		assert(forefront == aln_init.root);

		/* extend */
		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("A", "\x0", "M"), 1, 4, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(2, 2, 5));

		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AG", "\x0\x2", "MA"), 2, 5, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(4, 4, 9));
		if(trial == 1) { continue; }

		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AGATTTT", "\x0\x2\x0\x3\x3\x3\x3", "MASLVQT"), 7, 6, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(9, 9, 28));
		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel(&"AAAATCT"[7], &"\x0\x0\x0\x0\x3\x1\x3"[7], "MASLVQT"), -7, 6, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(9, 9, 28));
		if(trial == 2) { continue; }

		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AGATTTTC", "\x0\x2\x0\x3\x3\x3\x3\x1", "MASLVQTG"), 8, 7, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(11, 11, 34));
		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel(&"GAAAATCT"[8], &"\x2\x0\x0\x0\x0\x3\x1\x3"[8], "MASLVQTG"), -8, 7, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(11, 11, 28));

		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("AGATTTTCA", "\x0\x2\x0\x3\x3\x3\x3\x1\x0", "MASLVQTGK"), 9, 8, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(13, 13, 39));
		forefront = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel(&"TGAAAATCT"[9], &"\x3\x2\x0\x0\x0\x0\x3\x1\x3"[9], "MASLVQTGK"), -9, 8, aln_init.xt);
		assert(forefront != NULL && forefront->max == dz_ut_sel(13, 13, 28));

		(void)forefront;
	}
	free(revcomp);
	dz_destroy(dz);
}

/* the optimal path crosses the vector boundary (row 15 -> 16) where the trailing vector is X-dropped */
static void test_extend_xdrop_boundary(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("ACGTTGCAAGCTTACCCATGGTCA", "\x0\x1\x2\x3\x3\x2\x1\x0\x0\x2\x1\x3\x3\x0\x1\x1\x1\x0\x3\x2\x2\x3\x1\x0", ""), dz_ut_bonus_arg(0) 24);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefronts[3] = { NULL };
	uint16_t const xt = 4;		/* small enough to drop vector 2 at the tail of A */

	/*
	 * A: query[0, 15) with 3 mismatches, ends at the last cell of vector 1
	 * B: query[0, 6), keeps vector 0 alive in C
	 * C: query[15, 24); vector 1 is dropped at its first column, the path goes into vector 2
	 */
	forefronts[0] = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("ACGATGCACGCTAAC", "\x0\x1\x2\x0\x3\x2\x1\x0\x1\x2\x1\x3\x0\x0\x1", ""), 15, 1, xt);
	assert(forefronts[0] != NULL && forefronts[0]->max == 15);
	forefronts[1] = dz_extend(dz, q, &aln_init.root, 1, dz_ut_sel("ACGTTG", "\x0\x1\x2\x3\x3\x2", ""), 6, 2, xt);
	assert(forefronts[1] != NULL && forefronts[1]->max == 12);
	forefronts[2] = dz_extend(dz, q, forefronts, 2, dz_ut_sel("CCATGGTCA", "\x1\x1\x0\x3\x2\x2\x3\x1\x0", ""), 9, 3, xt);
	assert(forefronts[2] != NULL && forefronts[2]->max == 33);

	struct dz_alignment_s const *aln = dz_trace(dz, forefronts[2]);
	assert(aln != NULL && aln->score == 33);
	assert(aln->ref_length == 24 && aln->query_length == 24 && aln->path_length == 24);
	assert(strcmp((char const *)aln->path,
		"\x02\x02\x02\x01\x02\x02\x02\x02\x01\x02\x02\x02\x01\x02\x02\x02\x02\x02\x02\x02\x02\x02\x02\x02") == 0);
	assert(aln->match_count == 21 && aln->mismatch_count == 3 && aln->ins_count == 0 && aln->del_count == 0);
	assert(aln->span_length == 2);
	assert(aln->span[0].id == 1 && aln->span[0].offset == 0);
	assert(aln->span[1].id == 3 && aln->span[1].offset == 15 && aln->span[2].offset == 24);

	dz_destroy(dz);
}

static void test_extend_n(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("ACGTNCGTAC", "\x0\x1\x2\x3\x4\x1\x2\x3\x0\x1", ""), dz_ut_bonus_arg(0) 10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", ""), 10, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 18 + DZ_UNITTEST_N_SCORE);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 18 + DZ_UNITTEST_N_SCORE);
	assert(aln->ref_length == 10 && aln->query_length == 10 && aln->path_length == 10);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x01\x02\x02\x02\x02\x02") == 0);
	assert(aln->match_count == 9 && aln->mismatch_count == 1 && aln->ins_count == 0 && aln->del_count == 0);

	/* N on the reference side */
	q = dz_pack_query(dz, dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", ""), dz_ut_bonus_arg(0) 10);
	forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTNCGTAC", "\x0\x1\x2\x3\x4\x1\x2\x3\x0\x1", ""), 10, 2, aln_init.xt);
	assert(forefront != NULL && forefront->max == 18 + DZ_UNITTEST_N_SCORE);

	aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 18 + DZ_UNITTEST_N_SCORE);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x01\x02\x02\x02\x02\x02") == 0);

	dz_destroy(dz);
}

/* the cells past the query end are never a part of the alignment, even with positive scores at matrix[2] and matrix[3] */
static void test_extend_query_tail(void) {
	static int8_t const score_matrix[16] = {
		2, -3, 1, 1, -3, 2, -3, -3, -3, -3, 2, -3, -3, -3, -3, 2
	};
	struct dz_s *dz = dz_init(score_matrix, 5, 1);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("ACGT", "\x0\x1\x2\x3", ""), dz_ut_bonus_arg(0) 4);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTGG", "\x0\x1\x2\x3\x2\x2", ""), 6, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 8);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 8);
	assert(aln->ref_length == 4 && aln->query_length == 4 && aln->path_length == 4);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02") == 0);

	dz_destroy(dz);
}

static void test_extend_max_gap_len(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 8);
	char const *seq = dz_ut_sel("TTTTTTTTACGACGGACCAGCAAC",
		"\x3\x3\x3\x3\x3\x3\x3\x3\x0\x1\x2\x0\x1\x2\x2\x0\x1\x1\x0\x2\x1\x0\x0\x1", "");

	struct dz_query_s const *q = dz_pack_query(dz, &seq[8], dz_ut_bonus_arg(0) 16);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, seq, 24, 1, aln_init.xt);
	assert(forefront->max == 32 - (5 + 8));

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 32 - (5 + 8));
	assert(aln->score == dz_ut_path_score(aln->path, &seq[8], NULL, seq, dz_unittest_score_matrix, 5, 1, 5, 1));

#ifndef DZ_EXACT_BLAST		/* BLAST does not open an alignment with the longest insertion */
	q = dz_pack_query(dz, seq, dz_ut_bonus_arg(0) 24);
	forefront = dz_extend(dz, q, &aln_init.root, 1, &seq[8], 16, 1, aln_init.xt);
	assert(forefront->max == 32 - (5 + 8));

	aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 32 - (5 + 8));
	assert(aln->score == dz_ut_path_score(aln->path, seq, NULL, &seq[8], dz_unittest_score_matrix, 5, 1, 5, 1));
#endif

	dz_destroy(dz);
}

/* the extension below a narrow band outgrows the band */
static void test_extend_long_ins(void) {
	static int8_t const score_matrix[16] = {
		1, -1, -1, -1, -1, 1, -1, -1, -1, -1, 1, -1, -1, -1, -1, 1
	};
	struct dz_s *dz = dz_asym_init(score_matrix, 8, 1, 6, 2);
	assert(dz != NULL);

	char const *query = dz_ut_sel("GCGATCCAGAGTCAGTAGAGCCGCGTGAAGCGTTTATCT",
		"\x2\x1\x2\x0\x3\x1\x1\x0\x2\x0\x2\x3\x1\x0\x2\x3\x0\x2\x0\x2\x1\x1\x2\x1\x2\x3\x2\x0\x0\x2\x1\x2\x3\x3\x3\x0\x3\x1\x3", "");
	char const *ref = dz_ut_sel("GCGATCCGACAGTCAGAGAGCCGCGTGAAGCGTTTATCT",
		"\x2\x1\x2\x0\x3\x1\x1\x2\x0\x1\x0\x2\x3\x1\x0\x2\x0\x2\x0\x2\x1\x1\x2\x1\x2\x3\x2\x0\x0\x2\x1\x2\x3\x3\x3\x0\x3\x1\x3", "");
	struct dz_query_s const *q = dz_pack_query(dz, query, dz_ut_bonus_arg(0) 39);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 4);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, ref, 39, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 21);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 21);
	assert(aln->ref_length == 39 && aln->query_length == 39);
	assert(aln->score == dz_ut_path_score(aln->path, query, NULL, ref, score_matrix, 8, 1, 6, 2));

	dz_destroy(dz);
}

/* gap opens of zero make the penalties linear; each gap base costs only the extension */
static void test_extend_linear_gap(void) {
	struct dz_s *dz = dz_init(dz_unittest_score_matrix, 0, 1);
	assert(dz != NULL);

	char const *query = dz_ut_sel("ACGTTGACCAAGCTTAC", "\x0\x1\x2\x3\x3\x2\x0\x1\x1\x0\x0\x2\x1\x3\x3\x0\x1", "");
	char const *ref = dz_ut_sel("ACGTTGCAAGGCTTAC", "\x0\x1\x2\x3\x3\x2\x1\x0\x0\x2\x2\x1\x3\x3\x0\x1", "");
	struct dz_query_s const *q = dz_pack_query(dz, query, dz_ut_bonus_arg(0) 17);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, ref, 16, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 27);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 27);
	assert(aln->match_count == 15 && aln->mismatch_count == 0 && aln->ins_count == 2 && aln->del_count == 1);
	assert(aln->score == dz_ut_path_score(aln->path, query, NULL, ref, dz_unittest_score_matrix, 0, 1, 0, 1));

	dz_destroy(dz);
}

/* 21 with the X-drop on each cell, 24 on each vector */
static void test_extend_xdrop_cell(void) {
	static int8_t const score_matrix[16] = {
		4, -1, -1, -1, -1, 4, -1, -1, -1, -1, 4, -1, -1, -1, -1, 4
	};
#if defined(DZ_EXACT_BLAST) || defined(DZ_SYMMETRIC_XDROP)
	int32_t const score = 21, ref_length = 11, query_length = 10;
#else
	int32_t const score = 24, ref_length = 13, query_length = 10;
#endif
	struct dz_s *dz = dz_init(score_matrix, 8, 1);
	assert(dz != NULL);

	char const *query = dz_ut_sel("CTGATAAGAG", "\x1\x3\x2\x0\x3\x0\x0\x2\x0\x2", "");
	char const *ref = dz_ut_sel("CTGTTCATGAGAG", "\x1\x3\x2\x3\x3\x1\x0\x3\x2\x0\x2\x0\x2", "");
	struct dz_query_s const *q = dz_pack_query(dz, query, dz_ut_bonus_arg(0) 10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 2);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, ref, 13, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == score);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == score);
	assert(aln->ref_length == ref_length && aln->query_length == query_length);
	assert(aln->score == dz_ut_path_score(aln->path, query, NULL, ref, score_matrix, 8, 1, 8, 1));

	dz_destroy(dz);
}

/* the vertical gap below the band pays the gap open; 10 without it, over the optimum 8 */
static void test_extend_xdrop_ext_gap_open(void) {
	static int8_t const score_matrix[16] = {
		2, -2, -2, -2, -2, 2, -2, -2, -2, -2, 2, -2, -2, -2, -2, 2
	};
	struct dz_s *dz = dz_init(score_matrix, 8, 1);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("AAGGTTGTAAGTCGTTGGTAA", "\x0\x0\x2\x2\x3\x3\x2\x3\x0\x0\x2\x3\x1\x2\x3\x3\x2\x2\x3\x0\x0", ""), dz_ut_bonus_arg(0) 21);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 2);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("AGGGTTCTGGTAA", "\x0\x2\x2\x2\x3\x3\x1\x3\x2\x2\x3\x0\x0", ""), 13, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 8);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 8);
	assert(aln->ref_length == 6 && aln->query_length == 6 && aln->path_length == 6);
	assert(strcmp((char const *)aln->path, "\x02\x01\x02\x02\x02\x02") == 0);

	dz_destroy(dz);
}

/* no vertical gap enters the band from the X-dropped leading vector, where the traceback cannot follow; 12 with it */
static void test_extend_xdrop_leading_drop(void) {
	static int8_t const score_matrix[16] = {
		5, -6, -6, -6, -6, 5, -6, -6, -6, -6, 5, -6, -6, -6, -6, 5
	};
	struct dz_s *dz = dz_init(score_matrix, 4, 1);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("TGGGGCGGAAC", "\x3\x2\x2\x2\x2\x1\x2\x2\x0\x0\x1", ""), dz_ut_bonus_arg(0) 11);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 1);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("TGACAAC", "\x3\x2\x0\x1\x0\x0\x1", ""), 7, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 10);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 10);
	assert(aln->ref_length == 2 && aln->query_length == 2 && aln->path_length == 2);
	assert(strcmp((char const *)aln->path, "\x02\x02") == 0);

	dz_destroy(dz);
}

/* the extension terminates when all the cells within the query are X-dropped */
static void test_extend_xdrop_query_end(void) {
	static int8_t const score_matrix[16] = {
		50, -64, -64, -64, -64, 50, -64, -64, -64, -64, 50, -64, -64, -64, -64, 50
	};
	struct dz_s *dz = dz_init(score_matrix, 0, 100);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz, dz_ut_sel("AAAA", "\x0\x0\x0\x0", ""), dz_ut_bonus_arg(0) 4);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 2);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1,
		dz_ut_sel("AAAACCC", "\x0\x0\x0\x0\x1\x1\x1", ""), 7, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 200);
	assert(dz_is_terminated(forefront));

	dz_destroy(dz);
}

#ifndef DZ_N_AS_UNMATCHING_BASE
/* the head gap of the query is penalized even after the head is X-dropped */
static void test_scan_leading_drop(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	char const *query = dz_ut_sel("GAGACCCCAAGGTTACGGCCATA", "\x2\x0\x2\x0\x1\x1\x1\x1\x0\x0\x2\x2\x3\x3\x0\x1\x2\x2\x1\x1\x0\x3\x0", "");
	char const *ref = dz_ut_sel("GAGACCCCAAGGTTACG" "CAAGGTTACGGCCATA",
		"\x2\x0\x2\x0\x1\x1\x1\x1\x0\x0\x2\x2\x3\x3\x0\x1\x2" "\x1\x0\x0\x2\x2\x3\x3\x0\x1\x2\x2\x1\x1\x0\x3\x0", "");
	struct dz_query_s const *q = dz_pack_query(dz, query, dz_ut_bonus_arg(0) 23);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_scan(dz, q, &aln_init.root, 1, ref, 17, 1, aln_init.xt);
	forefront = dz_scan(dz, q, &forefront, 1, &ref[17], 16, 2, aln_init.xt);
	assert(forefront != NULL && forefront->max == 31);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 31);
	assert(aln->ref_length == 18 && aln->query_length == 18);
	assert(aln->match_count == 17 && aln->mismatch_count == 1);
	assert(aln->score == dz_ut_path_score(
		aln->path, query, NULL, &ref[33 - aln->rrem - 18], dz_unittest_score_matrix, 5, 1, 5, 1));

	dz_destroy(dz);
}

/* the path ends within the query even if the entire query is consumed in the previous node */
static void test_scan_query_end(void) {
	static int8_t const score_matrix[16] = {
		20, -40, -40, -40, -40, 20, -40, -40, -40, -40, 20, -40, -40, -40, -40, 20
	};
	struct dz_s *dz = dz_init(score_matrix, 70, 5);
	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", ""), dz_ut_bonus_arg(0) 10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_scan(dz, q, &aln_init.root, 1,
		dz_ut_sel("ACGTACGTAC", "\x0\x1\x2\x3\x0\x1\x2\x3\x0\x1", ""), 10, 1, aln_init.xt);
	forefront = dz_scan(dz, q, &forefront, 1, dz_ut_sel("T", "\x3", ""), 1, 2, aln_init.xt);
	assert(forefront->max == 125);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 125 && aln->query_length == 10);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02\x02\x02\x02\x04") == 0);

	dz_destroy(dz);
}
#endif /* !DZ_N_AS_UNMATCHING_BASE */

#ifdef DZ_SYMMETRIC_XDROP
/* the score does not change when the query and the reference are swapped */
static void test_extend_xdrop_symmetric(void) {
	char const *a = dz_ut_sel("CGCGCGTATTTAAGTATCCTATTTGA", "\x1\x2\x1\x2\x1\x2\x3\x0\x3\x3\x3\x0\x0\x2\x3\x0\x3\x1\x1\x3\x0\x3\x3\x3\x2\x0", "");
	char const *b = dz_ut_sel("CGCGCTTAAGTATTTGAGCACTATTTGA", "\x1\x2\x1\x2\x1\x3\x3\x0\x0\x2\x3\x0\x3\x3\x3\x2\x0\x2\x1\x0\x1\x3\x0\x3\x3\x3\x2\x0", "");
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_alignment_init_s aln_init = dz_align_init(dz, 4);
	struct dz_query_s const *q = dz_pack_query(dz, a, dz_ut_bonus_arg(0) 26);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, b, 28, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 17);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 17);
	assert(aln->score == dz_ut_path_score(aln->path, a, NULL, b, dz_unittest_score_matrix, 5, 1, 5, 1));

	q = dz_pack_query(dz, b, dz_ut_bonus_arg(0) 28);
	forefront = dz_extend(dz, q, &aln_init.root, 1, a, 26, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 17);

	aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 17);
	assert(aln->score == dz_ut_path_score(aln->path, b, NULL, a, dz_unittest_score_matrix, 5, 1, 5, 1));

	dz_destroy(dz);
}

#ifndef DZ_N_AS_UNMATCHING_BASE
/* the max is that of the cells left by the X-drop, even if a dropped one is higher within the node */
static void test_scan_xdrop_symmetric(void) {
	static int8_t const score_matrix[16] = {
		4, -4, -4, -4, -4, 4, -4, -4, -4, -4, 4, -4, -4, -4, -4, 4
	};
	struct dz_s *dz = dz_init(score_matrix, 0, 1);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz,
		dz_ut_sel("TAAGAGACTG", "\x3\x0\x0\x2\x0\x2\x0\x1\x3\x2", ""), dz_ut_bonus_arg(0) 10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 1);
	struct dz_forefront_s const *forefront = dz_scan(dz, q, &aln_init.root, 1,
		dz_ut_sel("GAGAC", "\x2\x0\x2\x0\x1", ""), 5, 1, aln_init.xt);
	forefront = dz_scan(dz, q, &forefront, 1, dz_ut_sel("T", "\x3", ""), 1, 2, aln_init.xt);
	assert(forefront != NULL && forefront->max == 4);
	assert(dz_calc_max_qpos(forefront) == 1);

	dz_destroy(dz);
}
#endif /* !DZ_N_AS_UNMATCHING_BASE */
#endif /* DZ_SYMMETRIC_XDROP */
#endif /* !DZ_PROTEIN */

#ifdef DZ_PROTEIN
/* the reverse-packed query (negative length) aligns as the forward one */
static void test_extend_reverse_query(void) {
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	char const *query = "AKGTQVLTAM";		/* reverse of MATLVQTGKA */
	struct dz_query_s const *q = dz_pack_query(dz, &query[10], dz_ut_bonus_arg(0) -10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, "MATLVQTGKA", 10, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 47);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == 47);
	assert(aln->ref_length == 10 && aln->query_length == 10 && aln->path_length == 10);
	assert(aln->match_count == 10 && aln->mismatch_count == 0);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02\x02\x02\x02") == 0);

	dz_destroy(dz);
}

/* the three X-drop modes give different alignments */
static void test_extend_xdrop_cell_protein(void) {
#if defined(DZ_EXACT_BLAST)
	int32_t const score = 9;
	char const *path = "\x04\x04\x02\x02\x02";
#elif defined(DZ_SYMMETRIC_XDROP)
	int32_t const score = 11;
	char const *path = "\x03\x03\x02\x01\x02\x01\x01\x02";
#else
	int32_t const score = 20;
	char const *path = "\x04\x04\x02\x02\x02\x04\x04\x01\x02\x02\x02\x02";
#endif
	struct dz_s *dz = dz_init(DZ_UNITTEST_SCORE_PARAMS);
	assert(dz != NULL);

	struct dz_query_s const *q = dz_pack_query(dz, "QNMLQDIR", dz_ut_bonus_arg(0) 8);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 2);
	struct dz_forefront_s const *forefront = dz_extend(dz, q, &aln_init.root, 1, "MVQNMRFRQDIR", 12, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == score);

	struct dz_alignment_s const *aln = dz_trace(dz, forefront);
	assert(aln != NULL && aln->score == score);
	assert(strcmp((char const *)aln->path, path) == 0);

	dz_destroy(dz);
}
#endif /* DZ_PROTEIN */

#ifdef DZ_QUAL_ADJ
static int8_t const dz_unittest_qual_matrix[DZ_QUAL_MATRIX_SIZE] = {
	[10 * 16] = 1, -1, -1, -1, -1, 1, -1, -1, -1, -1, 1, -1, -1, -1, -1, 1,
	[40 * 16] = 2, -3, -3, -3, -3, 2, -3, -3, -3, -3, 2, -3, -3, -3, -3, 2
};

static void test_qual_adj_pack_query_lazy(void) {
	static int8_t qual_matrix[DZ_QUAL_MATRIX_SIZE];
	for(int32_t i = 0; i < DZ_QUAL_MATRIX_SIZE; i++) {
		qual_matrix[i] = (int8_t)(i % 16 % 5 == 0 ? 1 + i / 256 : -1 - i / 256);
	}
	uint8_t *qual = (uint8_t *)malloc(dz_unittest_query_length);
	for(size_t i = 0; i < dz_unittest_query_length; i++) { qual[i] = (uint8_t)(i * 7 % 64); }
	struct dz_s *dz = dz_qual_adj_init(dz_unittest_score_matrix, qual_matrix, 5, 1);
	assert(dz != NULL);

	size_t const len = dz_unittest_query_length;
	struct dz_query_s const *q = dz_qual_adj_pack_query(dz, dz_unittest_query, qual, dz_ut_bonus_arg(0) (int64_t)len);
	struct dz_query_s const *l = dz_qual_adj_pack_query_lazy(dz, dz_unittest_query, qual, dz_ut_bonus_arg(0) (int64_t)len);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);

	struct dz_forefront_s const *f = aln_init.root, *g = aln_init.root;
	for(size_t i = 0; i < len; i += 8) {
		int32_t const rlen = (int32_t)dz_min2(len - i, 8);
		f = dz_qual_adj_extend(dz, q, &f, 1, &dz_unittest_query[i], rlen, (uint32_t)i, aln_init.xt);
		g = dz_qual_adj_extend(dz, l, &g, 1, &dz_unittest_query[i], rlen, (uint32_t)i, aln_init.xt);
		assert(g->max == f->max);

		struct dz_alignment_s const *a = dz_qual_adj_trace(dz, f), *b = dz_qual_adj_trace(dz, g);
		assert(a != NULL && b != NULL && strcmp((char const *)a->path, (char const *)b->path) == 0);
		if(i == 0) { assert(l->prof_end < l->arr_end); }
	}
	assert(g->mcap != NULL && dz_calc_max_qpos(g) == len);
	dz_destroy(dz);
	free(qual);
}

static void test_qual_adj_null_input(void) {
	struct dz_s *dz = dz_qual_adj_init(dz_unittest_score_matrix, dz_unittest_qual_matrix, 5, 1);

	assert(dz_qual_adj_pack_query_forward(dz, "ACG", NULL, dz_ut_bonus_arg(0) 3) == NULL);
	assert(dz_qual_adj_pack_query_reverse(dz, "ACG", NULL, dz_ut_bonus_arg(0) 3) == NULL);
	assert(dz_qual_adj_pack_query(dz, &"ACG"[3], NULL, dz_ut_bonus_arg(0) -3) == NULL);

	dz_destroy(dz);
}

/* each base is scored with the matrix of its quality */
static void test_qual_adj_extend(void) {
	struct dz_s *dz = dz_qual_adj_init(dz_unittest_score_matrix, dz_unittest_qual_matrix, 5, 1);
	assert(dz != NULL);

	/* [2] matches and [4] mismatches in quality 10 */
	uint8_t const qual[10] = { 40, 40, 10, 40, 10, 40, 40, 40, 40, 40 };
	struct dz_query_s const *q = dz_qual_adj_pack_query(dz, "ACGTACGTAC", qual, dz_ut_bonus_arg(0) 10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_qual_adj_extend(dz, q, &aln_init.root, 1, "ACGTTCGTAC", 10, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 16);

	struct dz_alignment_s const *aln = dz_qual_adj_trace(dz, forefront);
	assert(aln != NULL && aln->score == 16);
	assert(aln->ref_length == 10 && aln->query_length == 10);
	assert(aln->match_count == 9 && aln->mismatch_count == 1 && aln->ins_count == 0 && aln->del_count == 0);

	/* the reverse complement packed in the reverse direction, with the qualities reversed */
	uint8_t const qual_rev[10] = { 40, 40, 40, 40, 40, 10, 40, 10, 40, 40 };
	q = dz_qual_adj_pack_query(dz, &"GTACGTACGT"[10], &qual_rev[10], dz_ut_bonus_arg(0) -10);
	forefront = dz_qual_adj_extend(dz, q, &aln_init.root, 1, "ACGTTCGTAC", 10, 2, aln_init.xt);
	assert(forefront != NULL && forefront->max == 16);

	/* the context is reused after the flush */
	dz_qual_adj_flush(dz);
	q = dz_qual_adj_pack_query(dz, "ACGTACGTAC", qual, dz_ut_bonus_arg(0) 10);
	aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	forefront = dz_qual_adj_extend(dz, q, &aln_init.root, 1, "ACGTTCGTAC", 10, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 16);

	dz_destroy(dz);
}

/* the same as the plain API when all the matrices are the same; the scores depend on the X-drop mode */
static void test_qual_adj_uniform_matrix(void) {
	static int8_t const score_matrix[16] = {
		4, -1, -1, -1, -1, 4, -1, -1, -1, -1, 4, -1, -1, -1, -1, 4
	};
	int8_t qual_matrix[DZ_QUAL_MATRIX_SIZE];
	for(size_t i = 0; i < DZ_QUAL_MATRIX_SIZE; i++) { qual_matrix[i] = score_matrix[i % 16]; }

	struct dz_s *dz = dz_init(score_matrix, 8, 1);
	struct dz_s *qdz = dz_qual_adj_init(score_matrix, qual_matrix, 8, 1);

	char const *query = "CGCGCCGTCCG";
	uint8_t const qual[11] = { 0, 40, 10, 63, 20, 30, 2, 40, 40, 50, 1 };
	struct dz_query_s const *q = dz_pack_query(dz, query, dz_ut_bonus_arg(0) 11);
	struct dz_query_s const *qq = dz_qual_adj_pack_query(qdz, query, qual, dz_ut_bonus_arg(0) 11);

	/*
	 * GCGT---GGA---CCCGTCCG
	 *     \       /
	 *      ---T---
	 */
	char const *ref[4] = { "GCGT", "GGA", "T", "CCCGTCCG" };
	size_t const prev[4] = { 0, 1, 1, 2 }, n_prev[4] = { 1, 1, 1, 2 };		/* in ff, which has the root at the head */
	struct dz_alignment_init_s aln_init = dz_align_init(dz, 2), qaln_init = dz_align_init(qdz, 2);
	struct dz_forefront_s const *ff[5] = { aln_init.root }, *qff[5] = { qaln_init.root };
	for(size_t i = 0; i < 4; i++) {
		int32_t const rlen = (int32_t)strlen(ref[i]);
		ff[i + 1] = dz_extend(dz, q, &ff[prev[i]], n_prev[i], ref[i], rlen, (uint32_t)i, aln_init.xt);
		qff[i + 1] = dz_qual_adj_extend(qdz, qq, &qff[prev[i]], n_prev[i], ref[i], rlen, (uint32_t)i, qaln_init.xt);
		assert(ff[i + 1]->max == qff[i + 1]->max);
	}

	struct dz_alignment_s const *aln = dz_trace(dz, ff[4]), *qaln = dz_qual_adj_trace(qdz, qff[4]);
	assert(aln != NULL && qaln != NULL && aln->score == qaln->score);
	assert(strcmp((char const *)aln->path, (char const *)qaln->path) == 0);
	assert(aln->span_length == 3 && qaln->span_length == 3);
	for(size_t i = 0; i < 3; i++) {
		assert(aln->span[i].id == qaln->span[i].id && aln->span[i].offset == qaln->span[i].offset);
	}

	dz_destroy(dz);
	dz_destroy(qdz);
}

/* N is scored in the same way as without the qualities */
static void test_qual_adj_n(void) {
	struct dz_s *dz = dz_qual_adj_init(dz_unittest_score_matrix, dz_unittest_qual_matrix, 5, 1);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	uint8_t const qual[10] = { 40, 40, 10, 40, 40, 40, 40, 40, 40, 40 };
	char const *seq[2] = { "ACGTACGTAC", "ACGTNCGTAC" };

	for(size_t i = 0; i < 2; i++) {
		struct dz_query_s const *q = dz_qual_adj_pack_query(dz, seq[i], qual, dz_ut_bonus_arg(0) 10);
		struct dz_forefront_s const *forefront = dz_qual_adj_extend(dz, q, &aln_init.root, 1, seq[1 - i], 10, 1, aln_init.xt);
		assert(forefront != NULL && forefront->max == 17 + DZ_UNITTEST_N_SCORE);

		struct dz_alignment_s const *aln = dz_qual_adj_trace(dz, forefront);
		assert(aln != NULL && strcmp((char const *)aln->path, "\x02\x02\x02\x02\x01\x02\x02\x02\x02\x02") == 0);
	}
	dz_destroy(dz);
}

/* the insertion and the deletion are penalized separately */
static void test_qual_adj_asym(void) {
	struct dz_s *dz = dz_qual_adj_asym_init(dz_unittest_score_matrix, dz_unittest_qual_matrix, 5, 1, 3, 1);
	assert(dz != NULL);

	uint8_t const qual[13] = { 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40, 40 };
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	char const *ref = "ACGTTGCAAGGC", *query = "ACGTTGTCAAGGC";
	struct dz_query_s const *q = dz_qual_adj_pack_query(dz, query, qual, dz_ut_bonus_arg(0) 13);
	struct dz_forefront_s const *forefront = dz_qual_adj_extend(dz, q, &aln_init.root, 1, ref, 12, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 18);
	struct dz_alignment_s const *aln = dz_qual_adj_trace(dz, forefront);
	assert(aln != NULL && aln->ins_count == 1 && aln->del_count == 0);
	assert(aln->score == dz_ut_path_score(aln->path, query, qual, ref, dz_unittest_qual_matrix, 5, 1, 3, 1));

	query = "ACGTTCAAGGC";
	q = dz_qual_adj_pack_query(dz, query, qual, dz_ut_bonus_arg(0) 11);
	forefront = dz_qual_adj_extend(dz, q, &aln_init.root, 1, ref, 12, 2, aln_init.xt);
	assert(forefront != NULL && forefront->max == 18);
	aln = dz_qual_adj_trace(dz, forefront);
	assert(aln != NULL && aln->ins_count == 0 && aln->del_count == 1);
	assert(aln->score == dz_ut_path_score(aln->path, query, qual, ref, dz_unittest_qual_matrix, 5, 1, 3, 1));

	dz_destroy(dz);
}

static void test_qual_adj_clone(void) {
	static int8_t qual_matrix[DZ_QUAL_MATRIX_SIZE];
	for(int32_t i = 0; i < DZ_QUAL_MATRIX_SIZE; i++) {
		qual_matrix[i] = (int8_t)(i % 16 % 5 == 0 ? 1 + i / 256 : -1 - i / 256);
	}
	uint8_t *qual = (uint8_t *)malloc(dz_unittest_query_length);
	for(size_t i = 0; i < dz_unittest_query_length; i++) { qual[i] = (uint8_t)(i * 7 % 64); }
	struct dz_s *dz = dz_qual_adj_init(dz_unittest_score_matrix, qual_matrix, 5, 1);
	assert(dz != NULL);

	struct dz_s *src = dz;
	int32_t max = 0;
	for(size_t i = 0; i < 4; i++) {
		struct dz_query_s const *q = dz_qual_adj_pack_query(dz, dz_unittest_query, qual, dz_ut_bonus_arg(0) (int64_t)dz_unittest_query_length);
		struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
		struct dz_forefront_s const *forefront = dz_qual_adj_extend(dz, q, &aln_init.root, 1,
			dz_unittest_query, (int32_t)dz_unittest_query_length, 1, aln_init.xt);
		if(i == 0) { max = forefront->max; }
		assert(max > 0 && forefront->max == max);
		struct dz_alignment_s const *aln = dz_qual_adj_trace(dz, forefront);
		assert(aln != NULL && aln->match_count == dz_unittest_query_length);

		if(i == 0) {
			dz = dz_clone(src);
			assert(dz != NULL && dz != src);
			dz_destroy(src);
		} else {
			dz_flush(dz);
		}
	}
	dz_destroy(dz);
	free(qual);
}

#ifndef DZ_N_AS_UNMATCHING_BASE
/* dz_qual_adj_scan skips the head of the reference */
static void test_qual_adj_scan(void) {
	struct dz_s *dz = dz_qual_adj_init(dz_unittest_score_matrix, dz_unittest_qual_matrix, 5, 1);
	assert(dz != NULL);

	uint8_t const qual[10] = { 40, 40, 10, 40, 10, 40, 40, 40, 40, 40 };
	char const *query = "ACGTACGTAC", *ref = "TTTTTACGTTCGTAC";
	struct dz_query_s const *q = dz_qual_adj_pack_query(dz, query, qual, dz_ut_bonus_arg(0) 10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_qual_adj_scan(dz, q, &aln_init.root, 1, ref, 15, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 16);

	struct dz_alignment_s const *aln = dz_qual_adj_trace(dz, forefront);
	assert(aln != NULL && aln->score == 16);
	assert(aln->ref_length == 10 && aln->query_length == 10);
	assert(aln->score == dz_ut_path_score(aln->path, query, qual, &ref[5], dz_unittest_qual_matrix, 5, 1, 5, 1));

	dz_destroy(dz);
}
#endif /* !DZ_N_AS_UNMATCHING_BASE */

#ifdef DZ_FULL_LENGTH_BONUS
static void test_qual_adj_bonus(void) {
	struct dz_s *dz = dz_qual_adj_init(dz_unittest_score_matrix, dz_unittest_qual_matrix, 5, 1);
	assert(dz != NULL);

	uint8_t const qual[10] = { 40, 40, 40, 40, 40, 40, 40, 40, 40, 40 };
	struct dz_query_s const *q = dz_qual_adj_pack_query(dz, "ACGTACGTAC", qual, 10, 10);
	struct dz_alignment_init_s aln_init = dz_align_init(dz, DZ_UNITTEST_MAX_GAP_LEN);
	struct dz_forefront_s const *forefront = dz_qual_adj_extend(dz, q, &aln_init.root, 1, "ACGTACGTAG", 10, 1, aln_init.xt);
	assert(forefront != NULL && forefront->max == 25);

	struct dz_alignment_s const *aln = dz_qual_adj_trace(dz, forefront);
	assert(aln != NULL && aln->score == 25);
	assert(strcmp((char const *)aln->path, "\x02\x02\x02\x02\x02\x02\x02\x02\x02\x01") == 0);

	dz_destroy(dz);
}
#endif /* DZ_FULL_LENGTH_BONUS */
#endif /* DZ_QUAL_ADJ */

int main(void)
{
	test_malloc();
	test_mem();
	test_init();
	test_clone();
	test_pack_query();
	test_pack_query_lazy();
	test_extend_base();
	test_extend_small();
	test_trace();
	test_trace_no_path();
	test_calc_max_pos();
	test_is_terminated();
	test_gt_rebase();
	test_flush_trim();
	test_null_input();
	test_trace_head_ins();
	test_trace_del_merge();
	test_extend_reverse_long();
	test_extend_asym_gap();
	test_extend_long();
	test_extend_merge_long();
	test_extend_short_query();
	test_extend_empty_query();
	test_extend_empty_node();
	test_trace_del_split();
	test_extend_long_query();
#ifndef DZ_N_AS_UNMATCHING_BASE		/* not recommended with dz_scan */
	test_scan();
#endif

#ifdef DZ_FULL_LENGTH_BONUS
	test_extend_bonus();
#endif

#ifndef DZ_PROTEIN
	test_extend_base_revcomp();
	test_extend_xdrop_boundary();
	test_extend_n();
	test_extend_query_tail();
	test_extend_max_gap_len();
	test_extend_long_ins();
	test_extend_linear_gap();
	test_extend_xdrop_cell();
	test_extend_xdrop_ext_gap_open();
	test_extend_xdrop_leading_drop();
	test_extend_xdrop_query_end();
#ifdef DZ_SYMMETRIC_XDROP
	test_extend_xdrop_symmetric();
#endif
#ifndef DZ_N_AS_UNMATCHING_BASE
	test_scan_leading_drop();
	test_scan_query_end();
#ifdef DZ_SYMMETRIC_XDROP
	test_scan_xdrop_symmetric();
#endif
#endif
#endif /* !DZ_PROTEIN */

#ifdef DZ_PROTEIN
	test_extend_reverse_query();
	test_extend_xdrop_cell_protein();
#endif

#ifdef DZ_QUAL_ADJ
	test_qual_adj_null_input();
	test_qual_adj_pack_query_lazy();
	test_qual_adj_extend();
	test_qual_adj_uniform_matrix();
	test_qual_adj_n();
	test_qual_adj_asym();
	test_qual_adj_clone();
#ifndef DZ_N_AS_UNMATCHING_BASE
	test_qual_adj_scan();
#endif
#ifdef DZ_FULL_LENGTH_BONUS
	test_qual_adj_bonus();
#endif
#endif /* DZ_QUAL_ADJ */

	return(0);
}
