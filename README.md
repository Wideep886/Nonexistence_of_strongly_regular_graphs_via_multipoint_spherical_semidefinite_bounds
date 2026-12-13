# Nonexistence of strongly regular graphs via multipoint spherical semidefinite bounds

Zhen-Qi Liao and Wei-Hsuan Yu · [繁體中文](README_zh-TW.md)

Theorem 1 rules out four parameter sets for strongly regular graphs by bounding the size of their spherical embeddings. The current paper, its verification guide, and the complete parameter tables are available here.

| Material | Files |
| --- | --- |
| Revised paper | [PDF](paper/Nonexistence_of_strongly_regular_graphs_via_multipoint_spherical_semidefinite_bounds_v2.pdf) · [LaTeX](paper/Nonexistence_of_strongly_regular_graphs_via_multipoint_spherical_semidefinite_bounds_v2.tex) |
| The four exclusions and the worked five-point example | [Certificate guide (PDF)](certificates/certificate_guide.pdf) · [LaTeX](certificates/certificate_guide.tex) · [exact verifier](certificates/verify.py) · [rational witnesses](certificates/data/) |
| Four six-point certificates for Theorem 1 | [Complete matrices and slacks (PDF, 214 pages)](certificates/Four_six_point_certificates_v2.pdf) · [independent verifier](certificates/verify_independent.py) |
| The twelve Koolen–Gebremichel candidates in Table 1 | [Table (CSV)](reproduction/table1.csv) · [inputs and bounds (JSON)](certificates/table1.json) |
| Full Brouwer table used in Appendix B, through 1,300 vertices | [Table (PDF)](reproduction/brouwer_h2_h6.pdf) · [table (CSV)](reproduction/brouwer_h2_h6.csv) · [scope and column definitions](reproduction/README.md) · [exact witnesses and verification](reproduction/brouwer_witnesses/) |
| First arXiv version, 29 September 2026 | [Original paper](arxiv_v1/paper/2609.37901v1.pdf) · [original code and verification instructions](arxiv_v1/README.md) · [archive provenance](arxiv_v1/ARCHIVE.md) |

## What changed between the two versions?

In the first arXiv version, we built the multipoint semidefinite programs using inner-product labels in the framework of de Laat and coauthors. In the revision we write the constraints directly in the counts of finite configurations. If $N_P$ is the number of labelled copies of configuration $P$ in a spherical set $X$, then the normalized variable is $y_P=N_P/|X|$. After fixing a reference configuration $H$ and a Gegenbauer degree $k$, its matrix inequality takes the form

$$
\sum_P y_P C_{H,k}(P)\succeq 0.
$$

Counting embeddings of the reference inside each configuration gives the coefficient matrices directly. This makes the derivation of the dual and the subsequent analytic three-point bounds shorter. For the four parameter sets below, both implementations certify the same six-point integer upper bounds using only the embedding dimension and its two inner products. Since the spherical embedding has one point per vertex, each strict inequality excludes the graph.

| SRG parameters $(v,\kappa,\lambda,\mu)$ | Embedding $(n,a,b)$ | Six-point upper bound in both versions | Five-point exclusion in this revision |
| --- | --- | ---: | ---: |
| (351, 140, 73, 44) | (26, −11/70, 8/35) | 348 < 351 | |
| (550, 162, 75, 36) | (33, −1/9, 7/27) | 506 < 550 | 546 < 550 |
| (703, 182, 81, 35) | (37, −5/52, 7/26) | 592 < 703 | 662 < 703 |
| (1344, 221, 88, 26) | (56, −1/17, 5/17) | 1307 < 1344 | |

## Verify the certificates

For each six-point certificate, the tables list all 114 dual matrices and the exact slacks of all 208 coefficient inequalities. Page 1 gives the page ranges for each case. Page 2 explains the indices and works through one inequality.

Run these commands from the repository root with Python 3.9 or later. Verification of the saved witnesses uses only the standard library.

```sh
python3 certificates/verify.py --all
python3 certificates/verify.py --order 550
python3 certificates/verify.py --order 550 --level 5 --rows --report 550_h5_report.json
```

The first command checks all four six-point witnesses and both five-point exclusions. The second checks one six-point witness. The third verifies Appendix A.1's witness with objective $54699/100$ and writes all block ranks and coefficient slacks as exact values. The verifier derives $(n,a,b)$ from the graph parameters, checks each positive semidefinite block, and tests the inequality for every admissible configuration through the chosen point level. A failed check exits with a nonzero status.

For an independent check of the four six-point certificates, run `python3 certificates/verify_independent.py`. This standard-library program builds its own coefficients from the explicit Gegenbauer polynomial and tests positive definiteness via leading principal minors. All four supplied six-point witnesses have positive definite blocks. The main verifier also handles the singular blocks in the worked five-point example.

To verify every cell in Table 1, including the eight candidates for which none of the displayed bounds excludes the graph, run

```sh
python3 certificates/ly_nf.py --table certificates/table1.json --directory certificates/data
```

Each of the 60 compressed files corresponds to one of twelve parameter sets and one point level from two to six. The additional plain JSON file for the 550-vertex five-point case is the compact witness printed in the guide. The full Brouwer table covers all 3,265 parameter rows in the open and nonexistence classes of the snapshot used in Appendix B. Its 63-page PDF and searchable CSV give all five point levels. Appendix B prints the 292 rows whose six-point bound is below the graph order. The 1,344-vertex case appears in Table 1, outside its cutoff.

## Reproduce a numerical search

The distributed search uses NumPy, SciPy and the Clarabel Python interface. It fixes a target based on the published integer bound, searches for dual matrices, rounds them to rational values, and passes them to the exact verifier. The following example searches for a six-point witness for the 550-vertex case.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r certificates/requirements-search.txt
.venv/bin/python certificates/search_direct.py certificates/table1.json new_search --v 550 --levels 6
python3 certificates/ly_nf.py new_search/550_h6.json.gz --target 506
```

## Licenses

The project code is distributed under the [MIT License](LICENSE). The first arXiv manuscript carries its [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/). The archived solver sources retain their [component licenses and notices](arxiv_v1/extras/third_party/README.md).
