# dozeu.h

SIMD-parallel BLAST X-drop alignment for sequence graphs.

A header-only C library that extends a query read over a target graph with affine-gap X-drop DP. It was originally developed for [vg](https://github.com/vgteam/vg).

## Updates

### 2026/12

Two experimental X-drop modes were added.

* `DZ_EXACT_BLAST` tests the X-drop on each cell as BLAST's `Blast_SemiGappedAlign` does.
* `DZ_SYMMETRIC_XDROP` tests the X-drop on each cell, symmetrically between the query and the target.

### 2026/9

The changes developed while embedding dozeu in [vg](https://github.com/vgteam/vg) have been merged back into this repository. They refresh the public API and include the fixes used by current vg.

The main changes are:

* X-drop parameters are selected for each alignment with `dz_align_init` and passed to `dz_extend` or `dz_scan`.
* Full-length bonus is selected when packing each query instead of when creating the context.
* Quality-adjusted scoring is available through the `dz_qual_adj_*` API.
* The DP and traceback fixes from vg are included, notably fixes for merged graph paths, X-dropped ranges, full-length bonus, and forward/reverse symmetry.
* The allocator now reserves each variable-sized DP record before writing it. `dz_flush` reuses an arena for another alignment and `dz_trim` releases retained blocks above a requested limit.
* SSE4.1 operations are provided through [SIMDe](https://github.com/simd-everywhere/simde), removing the explicit x86-64 requirement.

## Build

```
git clone --recursive https://github.com/ocxtal/dozeu
make test
```

`dozeu.h` includes [SIMDe](https://github.com/simd-everywhere/simde) as `simde/x86/sse4.1.h`, so keep the `simde` directory next to it. It builds with gcc or clang, on x86-64 and on other architectures through SIMDe.

## Use

```c
#define DZ_FULL_LENGTH_BONUS            /* adds the bonus argument to dz_pack_query* */
#define DZ_CIGAR_OP 0x44493d58          /* path as 'D', 'I', '=', 'X' */
#include "dozeu.h"

int8_t const score_matrix[16] = {       /* [query * 4 + target], in A, C, G, T order */
     2, -3, -3, -3,
    -3,  2, -3, -3,
    -3, -3,  2, -3,
    -3, -3, -3,  2
};
struct dz_s *dz = dz_init(score_matrix, 5, 1);              /* gap open, gap extend */
struct dz_alignment_init_s init = dz_align_init(dz, 65);    /* max gap length */
struct dz_query_s const *q = dz_pack_query_forward(dz, "ACACTTCTAGACTTTACCACTA", 10, 22);

/* ACAC -> { TTGT, ATCC } -> AGAC */
struct dz_forefront_s const *ff[4];
ff[0] = dz_extend(dz, q, &init.root, 1, "ACAC", 4, 0, init.xt);
ff[1] = dz_extend(dz, q, &ff[0], 1, "TTGT", 4, 1, init.xt);
ff[2] = dz_extend(dz, q, &ff[0], 1, "ATCC", 4, 2, init.xt);
ff[3] = dz_extend(dz, q, &ff[1], 2, "AGAC", 4, 3, init.xt);    /* ff[1] and ff[2] are the predecessors */

struct dz_forefront_s const *max = ff[0];
for(size_t i = 1; i < 4; i++) { if(ff[i]->max > max->max) { max = ff[i]; } }

struct dz_alignment_s const *aln = dz_trace(dz, max);
if(aln != NULL) { printf("score(%d), path(%s)\n", aln->score, aln->path); }

dz_flush(dz);       /* frees everything above and readies dz for the next alignment */
dz_destroy(dz);
```

* The caller visits the nodes of the target graph in topological order and chooses the forefront to trace from.
* Forefronts terminated by the X-drop (`dz_is_terminated`) cannot be passed to `dz_extend` or `dz_scan`.
* `dz_gt(ff)` tells whether the node updated the max, and `dz_geq(ff)` whether a path to trace ends in the node.
* `dz_calc_max_rpos` and `dz_calc_max_qpos` return the end position of the path without the traceback, as the remaining length of the target and the position in the query. `dz_calc_max_pos` returns them in the upper and the lower 32 bits.
* `dz_trace` returns NULL if there is no positive-scoring path. Functions that return a pointer also return NULL on invalid input.
* `dz_align_init` takes the longest gap to allow. The X-drop threshold `xt` is `gap_open + gap_extend * max_gap_len`.
* The input arrays must stay valid until `dz_trace` returns.
* Queries, forefronts, and alignments live in the context and are invalidated by `dz_flush`. `dz_trim` releases the memory retained after a flush.
* `dz_pack_query_lazy*` build the query profile on demand. Use them for long queries whose extension may stop early. Unlike the query from `dz_pack_query*`, the query is not thread-safe.
* `dz_scan` is `dz_extend` without the head gap penalty on the target side. Use it when the start position is unknown. Its forefronts cannot be passed to `dz_extend`. `DZ_N_AS_UNMATCHING_BASE` is not recommended with it.
* A negative length makes `dz_pack_query` and `dz_extend` read the query or the target sequence backwards from the given end pointer, complemented for nucleotides.
* `dz_asym_init` takes separate insertion and deletion penalties.
* `dz_clone` creates an empty context with the same scoring parameters, also from the one created with `dz_qual_adj_init`.

See `examples/ascii.c`, `examples/2bit.c`, and `examples/protein.c` for complete programs.

## Options

Define these before including `dozeu.h`.

| Macro | Effect |
| --- | --- |
| `DZ_NUCL_ASCII` (default) | `ACGTUN` input in either case. A pair with N scores zero. |
| `DZ_NUCL_2BIT` | Input encoded as 0 to 3. 4 or more is N. |
| `DZ_PROTEIN` | Residues index a 32 x 32 matrix by their lower 5 bits, so ASCII letters work as they are. |
| `DZ_FULL_LENGTH_BONUS` | Adds a bonus argument to the query packers, awarded when the query end is reached. |
| `DZ_QUAL_ADJ` | Renames the API to `dz_qual_adj_*`, which takes 64 additional score matrices, one for each base quality, and the qualities of the query. ASCII only. |
| `DZ_N_AS_UNMATCHING_BASE` | Scores N as a mismatch. Assumes a uniform mismatch score. |
| `DZ_EXACT_BLAST` | Tests the X-drop on each cell as BLAST's `Blast_SemiGappedAlign` does. By default it is tested on each vector of eight cells. |
| `DZ_SYMMETRIC_XDROP` | Tests the X-drop on each cell, symmetrically between the query and the target. Cannot be combined with `DZ_EXACT_BLAST`. |
| `DZ_CIGAR_OP` | Path characters for mismatch, match, insertion, and deletion, from the lowest byte. The default is `0x04030201`. |
| `dz_cmp_max(x, y)` | Comparison that updates the max. The default is `(x) > (y)`, which takes the first one among ties. |
| `dz_assert(expr)` | Checks preconditions. The default is the standard `assert`, so compile release builds with `-DNDEBUG` to remove the checks. |
| `dz_die(...)` | Called with a printf-style message when memory allocation fails. Must not return. The default prints it and exits. |

## Limitations

* Scores in the matrix must be in [-64, 63], and the full-length bonus must not be negative.
* `gap_extend` must be at most 4087, `gap_open + 7 * gap_extend` at most 32767, and the X-drop threshold at most 32577.
* `dz_scan` cannot handle long queries. The query length times the match score must stay below about 32000. `dz_extend` has no such limit.
* Vectors are 128 bits wide. Wider SIMD is not used.

## Algorithm

X-drop DP as in BLAST [1], with the DP columns of the predecessors merged at each node of the target graph as in POA [2].

![An illustration of SIMD-parallel X-drop alignment to a target graph](https://raw.githubusercontent.com/ocxtal/dozeu/master/fig/xdrop.png)

1. S. F. Altschul et al., Gapped BLAST and PSI-BLAST: a new generation of protein database search programs, Nucleic Acids Res. 25(17), 3389-3402 (1997)
2. C. Lee, C. Grasso and M. F. Sharlow, Multiple sequence alignment using partial order graphs, Bioinformatics 18(3), 452-464 (2002)

## Acknowledgements

The current API, allocator, quality-adjusted scoring, SIMDe support, and many correctness fixes were contributed through vgteam's use and maintenance of dozeu. Contributors to these changes include Adam M. Novak, Jordan M. Eizenga, Evan Nemerson, Michael R. Crusoe, and Muaaz Gul Awan.

Erik Garrison described the internals of vg and provided insightful comments about alignment algorithms. He also did much of the first integration of dozeu into vg. Toshiaki Katayama and the DBCLS staff organized the third RDF Summit in Kyoto, where work on dozeu began.

## License

See [LICENSE](LICENSE).
