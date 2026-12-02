# File formats

What ViaComplex reads and writes. The [tutorial](tutorial.md) shows these files in use.

## Inputs

Fields are separated by blanks, tabs or commas. The first line is a header. CRLF line endings are accepted. Unlike v1.0, a `/` is an ordinary character and IDs are never cut to 40 characters.

### Expression file (`stat`, `land`)

```
ID          Gene   MCF7_High  MCF7_Control
1007_s_at   DDR1   721.961    506.543
```

- Column 1 is the probe ID and column 2 the gene ID. It is matched exactly (case-sensitive, full length) against the gene-set or network IDs.
- Column 3 is the experiment signal. Column 4 is the control signal: `stat` and `land --samp 2` need it, and `land --samp 1` ignores it (control fixed at 1).
- Header fields 3 and 4 become the array labels in `stat.csv`.
- A gene with several probes takes the mean of its probes.
- Signals must be finite, non-negative numbers: amounts such as intensities or normalised counts, not log values (zeros are fine). Fortran `1.5D2` notation is accepted.
- If the header has more than four columns, the extra ones are ignored with a warning: a gene × samples matrix needs the named columns below.

#### Named columns (new in v2): gene × samples matrices and replicates

```
gene_id  ctrl_1  ctrl_2  trt_1  trt_2
TP53     120     130     300    310
BRCA1    50      54      20     22
```

`--exp trt_1,trt_2 --ctr ctrl_1,ctrl_2` reads the columns with those header names instead of the
fixed layout (`land --samp 1` takes `--exp` only).

- Several columns per condition are replicates: each row's signal is their mean.
- The gene ID is the first column, or the one named by `--gene-col`. There is no probe column; a gene on several rows still takes their mean.
- Every row must have as many fields as the header (empty values are not allowed). Text in double quotes is unquoted.
- Exports from R and pandas are read as they are: `write.csv` (quoted, empty name above the row names), and `write.table` / `to_csv`, whose header has no name above the row names.
- `stat.csv` labels the arrays with the column names joined by `+` (`trt_1+trt_2`).

#### Preparing the signals (new in v2)

Applied in this order, all off by default:

1. `--log2`: the values are log2 levels and are converted to amounts (2^x) before replicates are averaged. Negative log values are fine; a value above 64 is an error. For `log2(x + 1)` data, 2^x is x + 1, the same as `--pseudocount 1` on the original values.
2. `--min-signal S`: a row whose signals (after averaging) are all below S is left out, as if it was not measured: `stat` lists its genes as not found, and `land` leaves its node out.
3. `--pseudocount C`: C is added to every signal. This calms the z = a/(a + b) of low counts (1 vs 0 is z = 1; with C = 1 it is 2 vs 1, z = 0.67) and barely moves high ones.

Whatever was used is recorded on a `Signals:` line in `stat.csv` and in the `land` caption. Without
`--log2`, genome-scale data whose signals are all below 32 and not whole numbers get a warning that
they look log-scaled.

### Gene-set list (`stat`, optional second argument)

```
GFAGs       Gene_Symbol
Apoptosis   AIFM1
```

- Each row is a group name and a gene ID.
- Group names are case-insensitive. The first spelling is shown, and groups appear in order of first appearance.
- A repeated (group, gene) row counts once, and a warning lists it (v1.0 counted it twice).
- Blank lines are skipped.
- Without a list, the bundled list for `--idmode` is used (seven namespaces).

### Networks (`land <expr> <network>`, `landtop <network>`)

A network is a set of links between genes plus a position (x, y) for every gene. ViaComplex does not
compute positions: lay the network out in the tool you prefer (Cytoscape, Gephi, igraph, networkx…)
and give ViaComplex the result in one of three formats. The format is detected from the file.

**Edge table** (the simplest): one row per link, with both genes' coordinates.

```
gene_a  gene_b  gene_a_x  gene_a_y  gene_b_x  gene_b_y
XPC     CCNH    0.512     0.304     0.498     0.281
XPC     ERCC3   0.512     0.304     0.530     0.262
```

- **Columns:** `gene_a`, `gene_b` (the two genes of the link), `gene_a_x`, `gene_a_y` (where
  `gene_a` sits) and `gene_b_x`, `gene_b_y` (where `gene_b` sits).
- **Header:** optional. With a header row, the columns are found by these names (any case, any
  order) and other columns, such as an interaction score, are ignored. Without one, the first six
  columns are read in the order above and any further columns are ignored. A first row whose
  coordinate fields are not numbers is taken as a header, and it must name all six columns.
- **Comments:** lines starting with `#` are skipped.
- **One position per gene:** a gene appearing on several rows must have the same coordinates on all
  of them; otherwise the error gives both lines.
- **Separators:** tabs, blanks or commas (CSV works); names with blanks go in double quotes.
- Only genes that take part in at least one link appear in an edge table. A gene with a position but
  no links needs a Medusa or Pajek file.

**Medusa:**

```
*edges
XPC   CCNH
...
*nodes
XPC   0.512  0.304
```

**Pajek:**

```
*Vertices 180
1 "CAST" 166.68 95.94
...
*Edges
1 2
```

- **Tags** (Medusa, Pajek): case-insensitive. Pajek's `*Arcs` is read as undirected edges, and edge weights are ignored.
- **Pajek vertices:** identified by their declared index, which must be 1..N exactly once. Quoted names are trimmed.
- **Edges:** undirected. A repeated edge is kept once, and self-loops are dropped.
- **Validation:** every edge endpoint must be a declared node, a node name may not be declared twice, and errors give the file line.
- **User networks:** node names are matched directly against the expression gene IDs.

### Built-in model

`netmod.ini` holds the 180-node genome-maintenance network. `codes.ini` maps each node, by its `ORD_NETWORK` label, to gene IDs in seven namespaces (symbol, Entrez, RefSeq, UniProt, Ensembl gene/peptide, UniGene). Both files ship with the package.

## Outputs

- **`stat.csv`** (ISO-8859-1, `;`-separated):
  - v1.0's layout: title, array labels, one row per GFAG with GENES, M_Alpha, N/H activity and diversity, p-values, FDR thresholds, ORD and SIG, then counts, a glossary, and genes not found;
  - undefined values print `NA`;
  - the title names v2 (`ViaComplex V.2.0: …`); `--compat-v1` keeps v1.0's title;
  - one extra line, `Bootstrap seed:;N`.
- **The figure** (`--landfile`): an A4 page with the landscape and v1.0's caption. By default, two-sample maps use v1.0's 20-band blue-to-red palette and the other maps DISLIN's RAIN table; `--palette` picks any matplotlib colormap instead (the caption then names it).
- **`file_rec.log`** (land): the nodes with no data. It is written only when there are some. After a clean run, a record log left by an earlier ViaComplex run is removed (with a note); any other file at that path is left alone.
- **`--points` CSV** (land: `x,y,exp,ctr,kind`; landtop: `x,y,to,i,j`, where i and j are 0-based node indices).
