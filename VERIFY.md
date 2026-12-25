# How to check the twelve examples

[Paper](paper.pdf) · [Verifier](check.py) · [Generator](build_data.py) · [Expected output](expected_output.txt)

Use Python 3.11 or 3.12 from the extracted directory. All verification commands use only the standard library and run offline. Replace `python` with `python3` if needed.

| Command | Expected result |
| --- | --- |
| `python -I -B check.py` | Exit 0 and the lines in [expected_output.txt](expected_output.txt) |
| `python -I -B build_data.py --check` | Exact data match for all 12 lattices in data.json |
| `python -I -B integrity.py` | Verified 15 listed files |

The first command recomputes the mathematical checks below. The second regenerates [data.json](data.json) in memory and compares every byte, including descriptive fields and line endings. The third compares the release files against [SHA256SUMS](SHA256SUMS). The checksum list excludes itself and ignores extra local files. It detects accidental changes to the listed files. For authentication compare the archive hash with an independently obtained copy of the release information.

## A failure you can reproduce

Run this from a writable copy of the extracted directory. It creates a new file named `bad.json` and refuses to overwrite an existing one.

```sh
python -I -B -c "import json, pathlib; d=json.loads(pathlib.Path('data.json').read_bytes()); d['rank6']['models']['xyx']['gram'][0][1]=2; open('bad.json','x',encoding='utf8').write(json.dumps(d))"
python -I -B check.py --data bad.json
```

This changes the first off-diagonal entry of the doubled Gram matrix from −2 to 2. The check exits with status 1 and ends with

```text
AssertionError: rank6.xyx: Gram mismatch
```

To create a fresh data file use `python -I -B build_data.py rebuilt.json`, then `python -I -B check.py --data rebuilt.json`. The generator writes to the supplied path, replacing any existing file there. Without a path or `--check` it replaces `data.json`.

## Coordinates and checks

The schema is `isospectral-flat-tori-5-6-v1`. Rows of `basis` form the frequency basis R. Its Gram matrix is R M Rᵀ for the indicated ambient matrix M, using the stored scale. The row Hermite normal form is `basis_hnf`. Left multiplication by `hnf_to_basis` takes it to R, and `basis_to_hnf` reverses the operation.

| Quantity | Dimension five | Dimension six |
| --- | --- | --- |
| Models | L2, L3, L4, F | xyx, xyy, zyx, zyy, xzx, xzz, yzx, yzz |
| Coordinate order | (x, y, r, s, z) | (s₁, t₁, s₂, t₂, s₃, t₃) from three columns |
| Stored ambient matrix M | diag(7, 21, 3, 13, 84) | B ⊗ (2H) from §5.1 |
| Index in the integer coordinate lattice | 512 | 8 |
| Determinant of stored Gram matrix | 126241210368 | 92207808 |
| Determinant of undoubled Gram matrix | 126241210368 | 1440747 |
| First two nonzero squared lengths | 128, 160 | 11, 12 |
| Strict threshold for the connected basis | 288 | 23 |

### What the short program verifies

1. **Lattices and bases.** It constructs each row Hermite basis from the congruences or binary generators. The representatives in its fundamental box contain only the zero vector satisfying the lattice definition. It checks the listed bases, signed determinants, both changes of basis, Gram entries, scales, content, positive leading principal minors, determinants and the graph of nonzero products.
2. **Bijections.** The three rows of the period table in §6 give 3,072, 512 and 512 admissible inputs in dimension five. The check tests membership, sign choices, both compositions and preservation of the two energies. In dimension six it matches all seven nonzero words for every ordered pair of labels. Each of the 448 matches has exactly one of the six integral lifts used in §5.2.
3. **Short vectors.** It enumerates the nonzero shells through 304 in dimension five and 22 in dimension six, using the bounds on page 10. It confirms the unique lines, the absolute products in §§4.4 and 5.3 and the connected bases below the strict thresholds. Shell counts include both signs. The rank-six triples use twice the inner products.
4. **Scope.** The program checks the numerical inputs to the proofs. It does not parse the manuscript. A reader can compare the recorded bases with Tables 1 and 3 and the coset permutations with Table 2.

### What to read in the proof

* Page 2 explains duality and the factor 4π². Page 3 proves the strict threshold in the short-basis lemma.
* Page 4 gives the two branches of the dimension-five maps and their inverses. Page 7 explains why the dimension-six lift works on every vector of a coset.
* Pages 5 and 8 prove uniqueness of the lines without relying on the program. Pages 6 and 9 rule out orthogonal products. The example at parameter 13 on page 6 shows why separation needs its metric specified.

### Building the paper

[paper.tex](paper.tex) is self-contained. This edition was built with Tectonic using cached TeX packages. In a separate directory containing a copy of the TeX file run `tectonic paper.tex`. An initial build may fetch TeX packages. For the offline build we used `tectonic --only-cached paper.tex` with `SOURCE_DATE_EPOCH=1798160400`. Other fonts or tool versions can change the PDF bytes. The Python verification needs no TeX installation.
