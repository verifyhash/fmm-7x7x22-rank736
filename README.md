# Matrix multiplication scheme for 7x7x22 with 736 multiplications

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25150515.svg)](https://doi.org/10.5281/zenodo.25150515)

One explicit bilinear (non-commutative) scheme, valid over any field of characteristic zero:

| format `<n,m,p>` | multiplications here | best listed value found | difference |
|---|---|---|---|
| `<7,7,22>` | **736** | 738 | -2 |

`<n,m,p>` denotes the product of an n x m matrix by an m x p matrix. By the usual symmetries the same
count holds for every permutation of the three dimensions.

## Prior art compared against

All three sources were retrieved on 2026-12-13 at 09:41:53Z (within the same minute).

* Catalogue of fast matrix multiplication algorithms, https://fmm.univ-lille.fr, retrieved
  2026-12-13T09:41:53Z: `<7,7,22>` listed with 738 multiplications (given there as
  `<3,3,11:76>` + 2 x `<4,4,11:129>` + 4 x `<3,4,11:101>`). This is the best listed value found.
* https://github.com/solven-eu/matmulcatalog, file `docs/catalog.json`: `<7,7,22>` listed with
  738 (file `derived/section22/7x7x22-r738-derived-257e896.json`; its recorded external best is
  also 738); file `docs/cited-bounds.json`: one entry for this format, 682, for a commutative-only
  algorithm from a 2009 thesis. Commutative algorithms are not bilinear schemes (they only work
  when the entries commute and do not give a tensor decomposition), so that value is not
  comparable with the one here; the file lists no non-commutative value for this format.
* https://github.com/avivorly/matmul-explicit-schemes, file `matmulcatalog-index.json`: no entry
  for this format in any ordering.

In addition, the best value obtainable for `<7,7,22>` from the union of these three tables by
splitting one dimension in two (sum of two listed values) or by a product of two listed formats
is still 738.

Limits of this comparison: only the sources above were consulted. A lower value published elsewhere
would supersede the comparison; the scheme itself and its check would remain valid.

## What the scheme is

The classical 7-product scheme for `<2,2,2>` applied to block matrices whose blocks do *not* all
have the same size: 7 = 4+3, 7 = 4+3, 22 = 12+10 (the listed 738 uses 22 = 11+11). A block product
only needs the size of the blocks that actually occur in its two factors and in the outputs it
contributes to, so the 7 block products have 7 different sizes:

    <4,4,12:141> + <4,4,10:115> + 2 x <3,4,12:108> + 2 x <3,4,10:92> + <3,3,12:80>
      = 141 + 115 + 216 + 184 + 80 = 736.

The inner schemes are the ones published in the first source above (https://fmm.univ-lille.fr,
formats 3x3x12, 3x4x10, 3x4x12, 4x4x10, 4x4x12); they are not new and all credit for them belongs
to their authors as listed there. The contribution here is only the combination, expanded into a
fully explicit scheme, and its exact check. The improvement is small (2 multiplications out of
738). The value is an upper bound on the tensor rank; nothing is claimed about optimality.

## Data

`tensors/mm_7x7x22_rank736.txt`. First line: `n m p r`. Then r lines `U | V | W`, each part a list
of `row,col,coefficient` (0-based indices, exact rationals). For A (n x m), B (m x p) and
C = A.B (n x p):

    M_t = (sum_ij U_t[i][j] A[i][j]) * (sum_jk V_t[j][k] B[j][k]),     C[i][k] = sum_t W_t[i][k] M_t.

## Verification

    python3 verify_fmm_7x7x22.py

Zero dependencies (Python 3 standard library). It expands sum_t U_t (x) V_t (x) W_t exactly and
compares all (n m)(m p)(n p) = 1,162,084 coefficients with the matrix multiplication tensor, then
runs a fail-closed mutation test (a changed coefficient, a removed coefficient or a removed product
must be rejected), and prints `[VERIFY PASS]`.

## License

MIT, see `LICENSE`.

<!-- VERIFYHASH_PRIOR_ART_START -->
## Live Prior-Art Verification

- **Verified (UTC):** `2026-12-13T10:02:29Z`
- **Strongest Prior Published Record Checked:** fmm.univ-lille.fr catalogue (Sedoglavic et al.), ⟨7×7×22:738⟩ = 3×3×11:76 + 2×4×4×11:129 + 4×3×4×11:101 (https://fmm.univ-lille.fr/7x7x22.html). No 7x22x7 or 22x7x7 entries exist (404), and 2×⟨7×7×11:376⟩ = 752. Searches turned up no published non-commutative scheme for ⟨7,7,22⟩ with rank ≤ 736.
- **Live External Sources Checked:**
  - https://fmm.univ-lille.fr/7x7x22.html (⟨7×7×22:738⟩)
  - https://fmm.univ-lille.fr/7x7x11.html (⟨7×7×11:376⟩, so 2×376=752)
  - https://fmm.univ-lille.fr/4x4x12.html (141), https://fmm.univ-lille.fr/3x3x12.html (80), https://fmm.univ-lille.fr/3x4x10.html (92), https://fmm.univ-lille.fr/3x4x12.html (108), https://fmm.univ-lille.fr/4x4x10.html (115, Perminov 2026)
  - https://arxiv.org/abs/2603.02398 (Perminov, open flip-graph framework, 2026)
  - https://arxiv.org/abs/2510.19787 (Kauers & Wood, meta flip graph)
  - https://arxiv.org/abs/2505.05896 (Consequences of the Moosbauer-Poole algorithms)
  - https://arxiv.org/abs/2212.01175 (Kauers & Moosbauer, flip graphs)
  - https://www.alphaxiv.org/abs/2606.13408 (Solven machine-checkable FMM catalogue)
<!-- VERIFYHASH_PRIOR_ART_END -->
