# Exact witnesses for the Brouwer table

Each of the 1,730 complement classes has one witness at each point level from two through six. These 8,650 witnesses cover all 3,265 rows of the [full table](../brouwer_h2_h6.csv), including the 292 rows printed in Appendix B. The matrices and objectives are the original saved witnesses from the authors' 28 November 2026 calculation.

The [frozen catalog](catalog.json.gz) records the row provenance, the status at the snapshot date and the individual webpage SHA-256 digests.

The ZIP filename gives the vertex interval. Inside it, the CSV column `class_id` names the directory, and `h2.json.gz` through `h6.json.gz` contain the witnesses for that class. For example, the six-point witness for $(351,140,73,44)$ is `v351_k140_l73_m44/h6.json.gz` in [v0301_0400.zip](v0301_0400.zip). Its complementary row uses the same witness since both rows give the same ordered inner products and dimension. The ZIP files retain the original compressed JSON bytes. [Archive SHA-256 digests](SHA256SUMS)

From the repository root, use Python 3.9 or later and its standard library.

```sh
python3 certificates/verify_brouwer.py --case 351 140 73 44 --level 6
python3 certificates/verify_brouwer.py --case 351 210 113 144 --level 6
python3 certificates/verify_brouwer.py --case 21 10 4 5
python3 certificates/verify_brouwer.py --summary
python3 certificates/verify_brouwer.py --index
python3 certificates/verify_brouwer.py --all --workers 4
```

The first two commands verify the 351-vertex example and its complement. The third checks all five levels for a quadratic-irrational embedding. The summary prints Appendix B’s row and complement-class counts, evaluates both Krein inequalities and both absolute bounds from the two eigenspaces, and lists the surviving four excluded classes. The index check matches the CSV against the frozen catalog, derives the eigenspace data of every displayed row from the SRG parameters, matches complementary rows, and compares each CSV objective and its floor with the corresponding archived witness. Full replay additionally reconstructs every coefficient inequality and checks each dual matrix by exact symmetric elimination. Arithmetic uses fractions and, where required, an exact real quadratic extension. Use `--all --level 5` to restrict full replay to one point level.
