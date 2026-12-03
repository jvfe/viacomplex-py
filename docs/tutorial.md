# Quick start: a full analysis

This tutorial takes one gene-expression experiment through a complete ViaComplex analysis:

1. [Get the example data](#1-get-the-example-data), and [what changes for RNA-seq](#your-own-data-rna-seq-and-other-gene--sample-tables)
2. [Test gene sets for changes in activity and diversity](#2-gene-set-statistics-stat) (`stat`)
3. [Map the expression onto the built-in gene network](#3-expression-landscape-of-the-built-in-network-land) (`land`)
4. [Use your own network](#4-use-your-own-network): from an interaction list and a layout to an edge table
5. [Find tightly knit regions of the network](#5-topological-overlap-landtop) (`landtop`)
6. [Tune the landscape and reuse its points](#6-tune-the-figure-and-reuse-the-points)
7. [A real example: neuroexclusivity in the neurotransmission network](#7-a-real-example-a-published-figure)

It takes about five minutes. Every command below was run as shown, and the outputs are the real ones.

## 0. Install

ViaComplex needs Python 3.11 or newer. Install it from [PyPI](https://pypi.org/project/viacomplex/),
preferably in a virtual environment:

```bash
pip install viacomplex          # or: uv pip install viacomplex
viacomplex --help
```

This installs the `viacomplex` command. (Step 1 copies the example files with `python`, so install
ViaComplex into the Python you run; with `uv tool install` or `pipx`, use that tool's Python.) Step 4 also uses [networkx](https://networkx.org) to lay out a
network (any layout tool works); it is not a ViaComplex dependency, so install it if you want to
follow that step: `pip install networkx`.

## 1. Get the example data

The package ships the example files of ViaComplex V1.0. Copy them into an empty working folder:

```bash
mkdir viacomplex-tutorial && cd viacomplex-tutorial
python -c "import shutil, pathlib, viacomplex; src = pathlib.Path(viacomplex.__file__).parent / 'examples'; [shutil.copy(f, '.') for f in [*src.glob('*.dat'), *src.glob('*.net')]]"
```

| File | What it is |
|---|---|
| `expression_a_b.dat` | A microarray experiment: 54,613 probes, MCF7 cells under a treatment (`MCF7_High`) and a control (`MCF7_Control`) |
| `expression_a.dat` | The control column alone, for one-sample maps |
| `gfags.dat` | Ten gene sets ("GFAGs": apoptosis, DNA repair pathways…), 394 genes |
| `stab_network.dat` | The built-in genome-maintenance network (180 genes) as a Medusa file |
| `stab_network.net` | The same network as a Pajek file |

The expression file is a table with a header: probe ID, gene ID, experiment signal, control signal.
Signals are intensities (not log ratios). A gene with several probes takes their mean.

```
ID          GeneSymbol  MCF7_High  MCF7_Control
1007_s_at   DDR1        721.961    506.543
1053_at     RFC2        50.2213    130.412
117_at      HSPA6       11.877     3.8121
```

The gene-set list has two columns, a set name and a gene ID:

```
GFAGs       Gene_Symbol
Apoptosis   AIFM1
Apoptosis   AKT1
```

Gene IDs are matched exactly (case-sensitive) between files. All formats are described in
[File formats](file-formats.md).

### Your own data: RNA-seq and other gene × sample tables

ViaComplex was written for microarrays, but what it compares is amounts, so RNA-seq works once the
values are on a linear scale and comparable between samples. A typical count matrix has one row
per gene and one column per sample:

```
gene_id  ctrl_1  ctrl_2  ctrl_3  trt_1  trt_2  trt_3
TP53     118     131     125     301    288    310
```

Name the columns of each condition; replicates are averaged:

```bash
viacomplex stat counts.tsv gfags.dat --exp trt_1,trt_2,trt_3 --ctr ctrl_1,ctrl_2,ctrl_3 --seed 1
viacomplex land counts.tsv --samp 2 --exp trt_1,trt_2,trt_3 --ctr ctrl_1,ctrl_2,ctrl_3
```

The gene ID is the first column unless you name another with `--gene-col`. Tables written by R
(`write.csv`, `write.table`) or pandas can be used as they are.

- **Use normalised amounts:** TPM, CPM, or DESeq2's normalised counts (`counts(dds, normalized = TRUE)`). Raw counts mix expression with sequencing depth.
- **Not log values:** log-CPM, VST or rlog values shrink every ratio, so the maps fade towards "no change". If log2 values are all you have, add `--log2` (for `log2(x + 1)` values that is the same as a pseudocount of 1). ViaComplex warns when the data look log-scaled.
- **Low counts are noisy:** 1 read against 0 is z = a/(a + b) = 1, the strongest possible increase. Two optional remedies, both off by default:
  - `--pseudocount 1` adds 1 to every signal: 1 vs 0 becomes 2 vs 1 (z = 0.67), while 1000 vs 500 hardly moves.
  - `--min-signal S` leaves out genes whose signals are all below S, on the scale of your data. They no longer count in their gene sets or appear on the network: on 20,000 simulated genes, `--min-signal 10` dropped 121 of the 394 genes in `gfags.dat`.

  Either one is recorded in `stat.csv` and in the figure caption.
- **Gene IDs** must match the gene-set list or network. Ensembl version suffixes are ignored when
  matching (`ENSG00000141510.17` matches `ENSG00000141510`); other IDs must match exactly.
- **Gene sets:** the bundled sets and network are v1.0's, from 2009. For current gene sets, give
  `stat` a GMT file, e.g. an MSigDB collection: `viacomplex stat counts.tsv hallmark.gmt --exp ... --ctr ...`.
- **Compressed files** are fine: `counts.tsv.gz` is read directly.

If you forget to name the columns, the file is read in v1.0's layout and ViaComplex warns that the
extra columns were ignored.

## 2. Gene-set statistics (`stat`)

Which gene sets change between the two conditions? `stat` measures, for each set, its **activity**
(total signal, N_alpha) and its **diversity** (how evenly the signal is spread over its genes,
H_alpha) in each condition, and tests the change against random gene sets of the same size
(bootstrap) with false-discovery-rate control.

```console
$ viacomplex stat expression_a_b.dat gfags.dat --nboot 5000 --seed 1
10 GFAGs analysed; 394 of 394 list rows matched. Results written to stat.csv (bootstrap seed 1).
```

`--seed` makes the bootstrap reproducible (the seed is written into the report). Without a gene-set
list, `stat` uses the bundled one for the ID type given by `--idmode` (default: gene symbols).

`stat.csv` is a `;`-separated report that opens in any spreadsheet. The activity part, shortened:

| GFAG | GENES | N_Alpha1 | N_Alpha2 | N_Alpha | P-Value | SIG |
|---|---:|---:|---:|---:|---:|:---:|
| Apoptosis | 86 | 10522.45 | 8417.54 | 0.5556 | 0.0260 | NS |
| Base_excision_repair | 15 | 2689.03 | 3767.74 | 0.4165 | 0.9798 | # |
| Mismatch_repair | 24 | 4554.47 | 7403.04 | 0.3809 | 0.9984 | # |
| Genetic_plasticity | 31 | 4105.58 | 2858.38 | 0.5895 | 0.0260 | NS |
| Transcriptional_activity | 80 | 13240.71 | 17937.53 | 0.4247 | 0.9998 | # |

How to read it:

- **N_Alpha** = N_Alpha1 / (N_Alpha1 + N_Alpha2) is the relative activity: above 0.5 the set is more
  active in the experiment, below 0.5 in the control. **H_Alpha** is the same for diversity.
- **P-Value** is the bootstrap probability of a relative activity at least this high by chance.
- **SIG** is the call at the FDR cut-off (`--fdrcut`, default 0.05): `*` significant increase,
  `#` significant decrease, `NS` not significant.

Here most DNA-repair and transcription sets are significantly *less* active under treatment (`#`).
Apoptosis and genetic plasticity lean towards more activity (p = 0.026) but do not pass the FDR.
No set changes its diversity significantly. More bootstrap draws (`--nboot`, up to 100,000) give
finer p-values.

## 3. Expression landscape of the built-in network (`land`)

Gene sets ignore how genes interact. A **landscape** puts the expression on a network instead: each
gene sits at its position in the network layout, each interaction adds a point between its two
genes, and the values are smoothed into a map. Regions where whole neighbourhoods of the network
change together stand out as hot or cold areas.

Without a network file, `land` uses the built-in 180-gene genome-maintenance network:

```console
$ viacomplex land expression_a_b.dat --samp 2 --landfile builtin_two_sample.pdf
Landscape of 1355 points (180 nodes, 1175 links; two-sample) drawn to builtin_two_sample.pdf.
```

`--samp 2` compares the two signal columns. Each point's value is exp / (exp + ctr): above 0.5
(warm) means higher in the experiment, below 0.5 (cool) higher in the control.

![Two-sample landscape of the built-in network](images/builtin_two_sample.png)

The upper-left part of the network is up under treatment (warm), and most of the right-hand side is down (cool).

With one signal column (`--samp 1`, the default), the map shows the expression level itself,
scaled to its maximum:

```console
$ viacomplex land expression_a.dat --samp 1 --landfile builtin_one_sample.pdf
Landscape of 1355 points (180 nodes, 1175 links; one-sample (control fixed at 1)) drawn to builtin_one_sample.pdf.
```

![One-sample landscape of the built-in network](images/builtin_one_sample.png)

The built-in network uses gene symbols. If your expression file uses other IDs, say which with
`--idmode` (`entrez`, `refseq`, `uniprot`, `emblgene`, `emblpeptide`, `unigene`).

Add `--plot-type 3d_surface` for a 3D relief instead of a flat map.

## 4. Use your own network

Usually you will want a network of the genes *you* study. ViaComplex needs the links between genes
and a position for each gene. It does not compute positions; you lay the network out in the tool
you prefer and give ViaComplex the result.

The simplest format is an **edge table**: one row per link, with both genes' coordinates.

```
gene_a  gene_b  gene_a_x  gene_a_y  gene_b_x  gene_b_y
XPC     CCNH    -0.3840   0.2484    -0.2561   0.1807
XPC     ERCC3   -0.3840   0.2484    -0.2437   0.2015
```

The header is optional (without it, the columns are read in this order), extra columns such as an
interaction score are ignored, and lines starting with `#` are comments. Medusa and Pajek files work
too; see [File formats](file-formats.md#networks-land-expr-network-landtop-network).

### From an interaction list to an edge table

Say you have an interaction list, for example a download from [STRING](https://string-db.org) or
BioGRID filtered by confidence, with one pair of genes per line:

```
gene_a  gene_b
XPC     CCNH
PARP1   NFKB1
```

(The edges of `stab_network.dat` are such a list. In practice it comes from your interaction
database.) Lay it out in Cytoscape, Gephi or igraph and export the positions, or use a few lines of
Python with [networkx](https://networkx.org) (`pip install networkx`). `make_network.py`:

```python
"""Lay out an interaction list with networkx and write it as a ViaComplex edge table."""
import csv
import networkx as nx

g = nx.Graph()
with open("interactions.tsv") as f:
    for row in csv.DictReader(f, delimiter="\t"):
        g.add_edge(row["gene_a"], row["gene_b"])

g = g.subgraph(max(nx.connected_components(g), key=len)).copy()   # keep the largest component
pos = nx.spring_layout(g, seed=1)                                 # force-directed layout

with open("my_network.tsv", "w") as f:
    f.write("gene_a\tgene_b\tgene_a_x\tgene_a_y\tgene_b_x\tgene_b_y\n")
    for a, b in g.edges():
        f.write(f"{a}\t{b}\t{pos[a][0]:.4f}\t{pos[a][1]:.4f}\t{pos[b][0]:.4f}\t{pos[b][1]:.4f}\n")
print(f"{g.number_of_nodes()} nodes, {g.number_of_edges()} links written to my_network.tsv")
```

```console
$ python make_network.py
180 nodes, 1175 links written to my_network.tsv
$ viacomplex land expression_a_b.dat my_network.tsv --samp 2 --landfile my_network_landscape.pdf
Landscape of 1355 points (180 nodes, 1175 links; two-sample) drawn to my_network_landscape.pdf.
```

![Two-sample landscape of a network laid out with networkx](images/my_network_landscape.png)

It is the same expression on the same interactions, but with a different layout, so the regions
sit elsewhere: the layout decides where genes are, and the interactions decide which genes are
smoothed together. The seed makes the layout, and so the figure, reproducible.

Things to know about your own networks:

- **Node names are matched directly** against the gene column of the expression file
  (`--idmode` applies only to the built-in network), so use the same ID type in both.
- **Genes with no expression data** are left out, together with their links, and listed in
  `file_rec.log`. Check it: many missing genes usually means mismatched IDs.
- **Coordinates** can be in any unit and any range; the network is scaled to fit the plot.
- **One position per gene:** in an edge table, a gene must have the same coordinates on every row
  it appears in; ViaComplex stops with both line numbers if not.

## 5. Topological overlap (`landtop`)

`landtop` needs no expression data. It maps the **topological overlap** of the network: for each
pair of genes, how much their neighbourhoods coincide. Hot regions are groups of genes that
interact with the same partners, which are candidates for functional modules.

```console
$ viacomplex landtop stab_network.dat --landfile mynet_overlap.pdf
180 nodes, 1175 links: computing topological overlap...
Topological overlap landscape of 4575 points drawn to mynet_overlap.pdf.
```

![Topological-overlap landscape](images/mynet_overlap.png)

`viacomplex landtop` with no file (or `landtop gmmodel`) maps the built-in network.

## 6. Tune the figure and reuse the points

`land` and `landtop` take four settings, each from 0 to 100:

| Option | Default | Effect |
|---|---:|---|
| `--resolution` | 25 | grid size, from 30 to 240 cells per side |
| `--smoothness` | 50 | how many nearby points each cell averages (1 to 18) |
| `--contrast` | 50 | how tightly the map hugs the network: higher values fade to the background closer to it |
| `--zoom` | 50 | framing: 0 leaves a wide margin around the network, 100 fills the plot |

For example, a finer, tighter map:

```bash
viacomplex land expression_a_b.dat --samp 2 --resolution 75 --contrast 30 --zoom 100 --landfile fine.pdf
```

Other figure options: `--clockw 90|180|270` rotates the map, `--xname/--yname/--zname` set the axis
titles, and the file type follows the name (`.pdf`, `.eps`, `.ps`, `.svg`, `.png`, `.tif`). The
settings used are written into the figure's caption, so a figure always records how it was made.

Coordinates are scaled so that every network fills the frame. To keep a network's size relative
to the origin of its layout, as v1.0 did, add `--scale v1`.

### Colours

By default the maps use ViaComplex V1.0's palettes (`--palette v1`): a rainbow for one-sample and
topological-overlap maps, and 20 blue-to-red bands for two-sample maps. Rainbows are not
colour-blind safe and suggest boundaries where the data change smoothly, so `--palette` takes any
[matplotlib colormap](https://matplotlib.org/stable/users/explain/colors/colormaps.html) name
instead:

```bash
viacomplex land expression_a_b.dat --samp 2 --palette RdBu_r --landfile two_sample_rdbu.pdf
viacomplex land expression_a.dat --palette viridis --landfile one_sample_viridis.pdf
viacomplex landtop stab_network.dat --palette cividis --landfile overlap_cividis.pdf
```

![The same maps with RdBu_r, viridis and cividis](images/palettes.png)

- **Two-sample maps** are centred on 0.5 (no change), so a diverging palette such as `RdBu_r` or
  `coolwarm` shows increases and decreases symmetrically.
- **One-sample and overlap maps** go from low to high: `viridis`, `cividis` and `magma` are
  perceptually uniform and colour-blind safe.
- With a palette other than `v1`, cells with no data at all are drawn in light grey, so the
  background is not read as a value, and the caption names the palette. The map still fades towards
  0 at the network's edge (how sharply is set by `--contrast`), which a diverging palette shows as a
  thin rim of its low colour.
- Add `_r` to any name to reverse it (`viridis_r`).

### Figures for publication

The default page reproduces v1.0's output: an A4 sheet with the caption under the map. For a paper,
`--layout figure` draws only the map and its colour bar, at a journal column width:

```bash
viacomplex land expression_a_b.dat --samp 2 --layout figure --landfile fig_two_sample.pdf
viacomplex land expression_a.dat --layout figure --palette viridis --zname "Expression" --landfile fig_one_sample.svg
viacomplex land expression_a_b.dat --samp 2 --layout figure --width 183 --plot-type 3d_surface --dpi 600 --landfile fig_surface.tiff
```

![Two figures in the figure layout: a two-sample map and a one-sample map with viridis](images/figure_layout.png)

- **Size:** `--width` in mm (default 89, one column; about 183 for two columns); the height is 0.8 times the width. Text is set at `--font-size` points (default 8), so it keeps that size when the figure is placed at 100%.
- **Format:** vector PDF or SVG is the best choice for most journals: fonts are embedded as TrueType, and SVG text stays editable in Illustrator or Inkscape. For raster files, PNG and TIFF (LZW-compressed) are written at `--dpi`, 300 by default.
- **Labels:** the map has no x/y ticks, since network coordinates are a layout, not a measurement. The colour bar is titled with what is mapped; `--zname` replaces the title.
- **Caption:** not drawn, but stored in the file's metadata (with the settings), so the figure still records how it was made. Write your own legend in the paper.

To make your own plots, `--points` also writes the landscape points as CSV (`x,y,exp,ctr,kind`, where
`kind` is `node` or `link`):

```console
$ viacomplex land expression_a_b.dat stab_network.dat --samp 2 --points mynet_points.csv --landfile mynet.pdf
$ head -3 mynet_points.csv
x,y,exp,ctr,kind
0.397,0.389,604.962,517.206,node
0.43,0.384,35.141217166666664,42.6391275,node
```

For example, to colour each gene by its change with matplotlib:

```python
import csv
import matplotlib.pyplot as plt

rows = list(csv.DictReader(open("mynet_points.csv")))
nodes = [r for r in rows if r["kind"] == "node"]
x = [float(r["x"]) for r in nodes]
y = [float(r["y"]) for r in nodes]
z = [float(r["exp"]) / (float(r["exp"]) + float(r["ctr"])) for r in nodes]   # > 0.5: higher in Exp.

fig, ax = plt.subplots(figsize=(5, 5))
sc = ax.scatter(x, y, c=z, cmap="coolwarm", vmin=0, vmax=1, s=25, edgecolor="k", linewidth=0.3)
fig.colorbar(sc, label="exp / (exp + ctr)")
ax.set_aspect("equal")
fig.savefig("my_nodes.png", dpi=150)
```

## 7. A real example: a published figure

Viscardi et al. (2021, *Mol. Biol. Evol.* 38:735, doi:10.1093/molbev/msaa252) used ViaComplex V1.0
to show which parts of the human neurotransmission network are specific to the nervous system
(their Fig. 2). Each gene's value is its **neuroexclusivity**, the share of its pathways that are
neural (A) or the share of its expression found in nervous tissues (B). They are one-sample maps on
a STRING network with a force-directed layout. The authors published the exact input files in
[github.com/dalmolingroup/neurotransmissionevolution](https://github.com/dalmolingroup/neurotransmissionevolution)
(`analysis/network_viacomplex.net`, `analysis/network_viacomplex_pathway.dat`,
`analysis/network_viacomplex_expression.dat`), and the settings are recorded in the caption of their
raw figure. With ViaComplex 2:

```bash
git clone --depth 1 https://github.com/dalmolingroup/neurotransmissionevolution
cd neurotransmissionevolution/analysis
for k in pathway expression; do
  viacomplex land network_viacomplex_$k.dat network_viacomplex.net --samp 1 \
    --build edgenode --resolution 75 --contrast 30 --smoothness 50 --zoom 0 \
    --landfile fig2_$k.pdf
done
```

![Neuroexclusivity landscapes of the neurotransmission network](images/fig2_neurotransmission.png)

The two panels are drawn side by side here. The hot periphery (ionotropic receptors, excitability,
vesicle genes) and the cold core (G proteins and downstream signalling) match the published
figure. The `.dat` files are a ready-made template for one-sample maps of any per-gene score in
0–1, not just expression.

## Where next

- `viacomplex help <command>` and `viacomplex <command> --help` list every option.
- [File formats](file-formats.md): every input and output in detail.
- [Differences from ViaComplex V1.0](differences-from-v1.md): for v1.0 users.
- `viacomplex citations`: the papers to cite.
