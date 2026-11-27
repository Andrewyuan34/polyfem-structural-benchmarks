# Thesis Data Tables

Full-precision numerical tables and plotting datasets for *Verification of PolyFEM-Based Structural Analysis on Published Benchmark Problems* (MSc thesis, Department of Computer Science, University of Victoria, 2026). All files are UTF-8 CSV with LF line endings and one header row. Empty cells indicate inapplicable or unprinted fields.

## `observations.csv`

One row per observation (110 rows across 30 problems), corresponding to Appendix B of the thesis at full computed precision (the thesis prints up to six significant digits).

- `problem`: benchmark name used in the thesis.
- `observation`: observation identifier (`O01`, `O02`, ...).
- `quantity`: physical quantity (with LaTeX symbols).
- `unit`: measurement unit; empty when the source uses consistent unnamed units; `1` for dimensionless quantities.
- `reference_kind`: `A` analytical value; `T` published benchmark target; `G` value read from a published graph; `P` value published for another program; `S` separate numerical solution of the same equations; `L` prescribed load; `B` nominal beam-theory value of a different quantity.
- `reference`: reference value.
- `reference_lower`, `reference_upper`: reading interval for graph-read values (`G`).
- `polyfem`: computed value.
- `relative_difference`: `|polyfem - reference| / |reference|` as a fraction.
- `nominal_difference_percent`: signed percentage difference relative to a kind `B` reference.
- `class`: comparability class (`D` directly comparable; `Q` qualified comparison; `N` not directly comparable; `M` no reference value).
- `primary`: `yes` for the primary observation of each problem (30 rows).
- `source_id`: public document identifier matching `sources.csv`.

## `published_values.csv`

310 rows of published values for other finite-element programs quoted from the benchmark sources (Appendix C and the CAEFEM chart tables of the thesis). Entries linked to two observations appear twice.

- `kind`: `value` (printed number), `chart label` (printed unsigned error percentage on a chart), `chart bar` (digitized bar reading with `reading_lower_percent` and `reading_upper_percent`), `not reported`, or `no value`.

## `sources.csv`

53 public benchmark documents cited for reference values and quoted program results:

- `source_id`: identifier referenced by `observations.csv` and `published_values.csv`.
- `title`, `url`: document title and public URL.
- `problems`: associated benchmark problems.
- `sha256`: SHA-256 checksum of the consulted copy, where recorded.

## `figures/`

Ten CSV files plotted by the thesis figures:

- `primary-differences.csv` (Chapter 9 dot plot)
- `ch5-large-beam.csv` (COMSOL large-deformation beam load-displacement paths)
- `caefem-1-3-refinement.csv` (CAEFEM-1 to CAEFEM-3 tip displacement under refinement)
- `caefem-5-6-stress.csv` (CAEFEM-5 and CAEFEM-6 clamped-edge stress extrema)
- `le1-refinement.csv`, `vm38-radial-stress.csv`, `vm191-refinement.csv` (Chapter 7 plots)
- `roof-refinement.csv`, `hemisphere-refinement.csv`, `le8-stress.csv` (Chapter 8 plots)
