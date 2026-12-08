# Bound tables

## The twelve parameter sets in Table 1

[table1.csv](table1.csv) gives the five integer upper bounds at point levels 2 through 6 for each of the twelve parameter sets of Koolen and Gebremichel. Each row specifies the dimension and the two inner products of the chosen spherical embedding. Every column uses Gegenbauer degrees 0 through 5.

The sixty [rational dual certificates](../certificates/data/) were computed directly in the configuration-count formulation. For a displayed integer bound $j$, each of these witnesses has objective $j+1-2^{-20}$. Dual feasibility gives the bound $j$ because the cardinality is an integer. The separate [worked witness](../certificates/data/550_h5.json) has objective $54699/100$ and gives the same five-point bound of 546.

To check every entry using the Python standard library, run the following command at the top of the repository.

```sh
python3 certificates/ly_nf.py --table certificates/table1.json --directory certificates/data
```

To search again for the two certificates of orders 5 and 6 for the 550-vertex case, install the packages in [requirements-search.txt](../certificates/requirements-search.txt) in your Python environment and run the following command. The last argument before the options is the output directory.

```sh
python3 certificates/search_direct.py certificates/table1.json new_search --v 550 --levels 5 6
```

## Brouwer's tables through 1,300 vertices

The [printable table](brouwer_h2_h6.pdf) and the [complete CSV](brouwer_h2_h6.csv) cover the 28 November 2026 snapshot used in Appendix B. The snapshot includes the 2,615 rows marked open (including their complements) and 650 rows marked nonexistent (including their complements) in the 26 numerical tables through 1,300 vertices. This gives 3,265 distinct parameter rows in 1,730 complement classes. The 1,344-vertex case is in Table 1.

The CSV records one fixed embedding per row. For each point level, it gives the integer bound, the exact dual objective and the status of the snapshot verification. All five levels have a certified bound on every row. The numbers of rows whose bound is below their vertex count are as follows.

| Point level | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Excluded parameter rows | 272 | 274 | 282 | 290 | 292 |

Appendix B of the article prints the 292 rows excluded at level 6. They represent 146 complement classes. For both members of a class, the grid records the parameters of the displayed row and its selected eigenspace.

The CSV uses the following conventions.

- `v,k,lambda,mu` are the graph parameters. The valency `k` is denoted by $\kappa$ in the manuscript.
- `n,a,b,eigenspace,eigenvalue,eigenvalue_multiplicity` specify the embedding. The eigenvalue labels `r` and `s` refer to the larger and smaller nonprincipal eigenvalues of the displayed graph.
- `degree` gives the Gegenbauer cutoff. At point level $h$, `h*_alpha` records the exact objective, `h*_bound` its integer floor, and `h*_status` the recorded verification status. Fractions and entries containing `sqrt` are exact.
- `class_id` identifies a representative of the complement class. `catalog_status` records the historical status of the class, either `?` (open) or `-` (known nonexistent). The flag `is_complement` identifies a displayed row obtained by taking the complement of its recorded representative. `source_page` and `source_row` identify the corresponding historical Brouwer entry.

The PDF reproduces the authors' November 2026 supplement. Its first page summarizes the results and pages 2–63 display all 3,265 parameter rows. The CSV preserves the embedding, objectives, integer bounds and solver-verification status from the saved computation. The [Brouwer witness archive](brouwer_witnesses/) contains five witnesses per complement class and the frozen source catalog. From the repository root, run `python3 certificates/verify_brouwer.py --case 351 140 73 44 --level 6` for a single table entry, or `python3 certificates/verify_brouwer.py --index` to check all file and row associations.

Brouwer's parameter tables are available at [the parameter-table index](https://aeb.win.tue.nl/graphs/srg/srgtab.html).

## Prescribed three-point counts in Section 4.3

The [exploratory scan](three_point_scan/srg_3point.py) tests the pair and triangle counts prescribed by a set of SRG parameters in each nonprincipal embedding. It reports feasibility of these prescribed counts, which is a different question from optimizing over all spherical counts in Table 1. The three completed runs give the following records.

| Vertex range | Run summary | Recorded violations |
| --- | --- | --- |
| 10,001–100,000 | [Summary](three_point_scan/srg_10001_100000/summary.json) | [One row](three_point_scan/srg_10001_100000/findings.csv) |
| 100,001–500,000 | [Summary](three_point_scan/srg_100001_500000/summary.json) | [No rows](three_point_scan/srg_100001_500000/findings.csv) |
| 500,001–1,000,000 | [Summary](three_point_scan/srg_500001_1000000/summary.json) | [One row](three_point_scan/srg_500001_1000000/findings.csv) |

The two violations occur in embedding dimensions 224 and 1,088. In both embeddings $a+b>0$, and the bounds $25{,}200<25{,}281$ and $592{,}416<592{,}900$ follow from Musin's binomial bound. To repeat a scan on macOS or Linux, run e.g. `python3 reproduction/three_point_scan/srg_3point.py --lo 10001 --hi 100000 --out three_point_run` from the repository root. Results and a resumable SQLite checkpoint are written in the specified output directory.
