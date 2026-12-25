# Four isospectral flat tori in dimension five and eight in dimension six

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25618717.svg)](https://doi.org/10.5281/zenodo.25618717)

**bigjokker · Research preprint · Version 1.0.0 · 25 December 2026**

[Read the paper](paper.pdf) · [TeX source](paper.tex) · [Verification guide](VERIFY.md) · [Data](data.json) · [Citation](CITATION.cff) · [Licenses](LICENSE.md)

How many different flat tori can sound alike? In dimension five we give four examples with the same Laplace spectrum on functions. In dimension six a second construction gives eight. Within each group no two tori are isometric. None of the twelve splits as a Riemannian product of two positive-dimensional flat tori.

The spectrum counts frequency vectors of each squared length. To distinguish the shapes, we also look at the angles between those vectors. If a length occurs only on one antipodal pair, an isometry must carry it to the corresponding pair. The absolute inner products of a few such vectors distinguish the examples.

| Dimension | Why every eigenvalue matches | What separates the tori | Paper |
| --- | --- | --- | --- |
| 5 | Changes of coordinates chosen by congruences preserve two quadratic forms | At squared lengths 176 and 304 the absolute inner products are 104, 80, 136 and 8 | §4, pp. 3–6 |
| 6 | A permutation of three directions matches lifts of binary matrices with the same kernel | The three pairs of shortest lines give eight distinct triples of absolute doubled inner products | §5, pp. 7–9 |

These constructions give lower bounds of **4** and **8** for the respective choir numbers. They rule out the proposed values 2 and 3 in the [2024 preprint by Mårdby, Rowlett and Rydell, pp. 7–8](https://arxiv.org/pdf/2412.16709v1#page=7). We leave the maxima and the full sizes of the two isospectral classes open. We make no claim of priority.

## Read or reproduce

The proof in [paper.pdf](paper.pdf) can be checked by hand. For a quick example, take the two vectors on the first row of the separation table on page 5. Their inner product is 7·2 + 21·2 − 3·10 + 13·6 = 104. The other three lattices give different absolute values.

To check all twelve examples, extract the archive and open a terminal in the folder containing `check.py`. With Python 3.11 or 3.12, run

```sh
python -I -B check.py
```

Use `python3` if needed. No downloads or third-party packages are required. The first line should be **Flat tori check: PASS**. Compare the rest with [expected_output.txt](expected_output.txt). For optional checks of the distributed files and a separate reconstruction of the data, run

```sh
python -I -B integrity.py
python -I -B build_data.py --check
```

These three commands leave the files unchanged. [VERIFY.md](VERIFY.md) explains the checks and gives a failure example. The arguments for equality at every eigenvalue are the bijections in the paper.

## Use the data

Each entry in [data.json](data.json) describes a **frequency** lattice Λ. The torus is ℝⁿ / Λ* with the same underlying inner product. The eigenvalues on functions are 4π² times the squared lengths of vectors in Λ, counted with multiplicity.

* In dimension five, `gram` is the Gram matrix of the listed frequency basis. Invert it for the dual period basis.
* In dimension six, `gram` is **twice** that Gram matrix. The period basis has Gram matrix **2 × inverse(gram)**. The shell labels use the undoubled squared lengths throughout.

## Citation and review

Please cite bigjokker, *Four isospectral flat tori in dimension five and eight in dimension six*, version 1.0.0 (2026). [CITATION.cff](CITATION.cff) provides machine-readable metadata.

The author used OpenAI Codex, Claude and AI assistants named Opus, L-Fable, Neon and Fable522 for research, proofs, code, testing, writing and internal review. Separate implementations checked the finite data. This preprint has no independent human referee report. A useful correction report identifies the page or command, the smallest example that shows the issue, the actual output and the Python version if relevant.

The Python programs use the MIT License. The paper, documentation and data use CC BY 4.0. See [LICENSE.md](LICENSE.md).
