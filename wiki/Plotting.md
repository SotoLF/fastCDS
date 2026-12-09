# Plotting (`fastCDS plot`)

`fastCDS plot` turns `isoform_structure.tsv` (produced by `--output isoform` or the default `--output all`) into publication figures or interactive HTML viewers.

The file extension of `--out` picks the format:
- `.pdf`, `.png`, `.svg` — static figure (matplotlib)
- `.html` — interactive viewer (`js` by default, or `plotly` with `--engine plotly`)

---

## Choose a format

| Goal | CLI | Python |
|---|---|---|
| Static PDF / PNG / SVG | `--out fig.pdf` | `fc.plot(result, input_id="ID", out="fig.pdf")` |
| Interactive HTML (offline, default) | `--out fig.html` | `fc.plot(result, input_id="ID", out="fig.html")` |
| Interactive HTML (Plotly) | `--out fig.html --engine plotly` | `fc.plot(result, input_id="ID", out="fig.html", engine="plotly")` |
| All queries at once | `--all --out figs.pdf` | `fc.plot_all(result, out="figs.pdf")` |
| Return matplotlib `Figure` | — | `fig = fc.plot(result, input_id="ID")` |
| Inline in Jupyter | — | `fc.render_interactive_jupyter(result, input_id="ID")` |

With `--all`, a `.pdf` target creates one multipage PDF; any other extension writes one file per query (`base.<input_id>.ext`).

---

## Visual examples

### Single isoform (TP53 DNA-binding domain)

| Renderer | Command | Best for |
|---|---|---|
| Static (matplotlib) | `--out tp53.pdf` | Papers and slides (vector PDF/SVG or PNG) |
| Interactive JS (default) | `--out tp53.html` | Sharing and zooming offline (~40 KB, no external dependencies) |
| Interactive Plotly | `--out tp53.html --engine plotly` | Hover tooltips and range slider (loads Plotly.js via CDN) |

**Static (matplotlib)**

![matplotlib static figure](images/plot_matplotlib.png)

**Interactive (vanilla JS)**

![vanilla-JS interactive viewer](images/plot_js.gif)

**Interactive (Plotly)**

![plotly interactive viewer](images/plot_plotly.gif)

### Multiple isoforms on one axis

Compare every isoform of a gene on a shared genomic axis using the stack viewer (`fc.render_interactive_html_stack` / `fc.render_interactive_jupyter_stack`).

**Static**

![static isoform stack](images/plot_isoform_stack_static.png)

**Interactive**

![interactive isoform stack viewer](images/plot_isoform_stack.gif)

---

## Static figures

### CLI

```bash
# Single query
fastCDS plot \
    --isoform results/isoform_structure.tsv \
    --input-id TP53_DBD \
    --out tp53.pdf

# All queries in one multipage PDF
fastCDS plot --isoform results/isoform_structure.tsv --all --out queries.pdf

# Compact introns for long genes
fastCDS plot \
    --isoform results/isoform_structure.tsv \
    --input-id TP53_DBD \
    --compact-genomic \
    --out tp53_compact.pdf
```

### Python

```python
import fastCDS as fc

result = fc.map_query("ENSP00000269305", aa_start=102, aa_end=292,
                      domain_id="TP53_DBD", index="human.idx")
fc.plot(result, input_id="TP53_DBD", out="tp53.pdf")
```

### Options

| Flag | Default | Effect |
|---|---|---|
| `--isoform FILE` | required | Path to `isoform_structure.tsv` |
| `--input-id ID` | — | Query label to draw (mutually exclusive with `--all`) |
| `--all` | off | Draw every query in the table |
| `--out FILE` | required | Output path (`.pdf`, `.png`, `.svg`, or `.html`) |
| `--title TEXT` | auto | Custom plot title |
| `--width`, `--height` | `12`, `2.6` | Static figure dimensions in inches |
| `--compact-genomic` | off | Keep genomic order while shortening long introns to a fixed display width |
| `--spliced` | off | Hide introns and join exons end to end (mutually exclusive with `--compact-genomic`) |
| `--no-highlight` | off | Do not color domain CDS segments red |
| `--no-introns` | off | Hide intron lines |
| `--no-utr` | off | Hide UTR boxes |

---

## Interactive viewers

### CLI

```bash
# Offline vanilla-JS viewer (default)
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53.html

# Plotly viewer
fastCDS plot --isoform results/isoform_structure.tsv --input-id TP53_DBD --out tp53.html --engine plotly
```

The default `js` viewer supports drag to box-zoom, Shift+drag to pan, mouse-wheel zoom, double-click to reset, a draggable minimap, and a Compact / True-genomic toggle.

A clickable link next to the title is added automatically from the ID (Ensembl, NCBI RefSeq, or UniProt). Pass `--link-template` to override it using `{protein_id}`, `{gene_name}`, `{transcript_id}`, `{chrom}`, `{start}`, and `{end}`.

### Python and Jupyter

```python
import fastCDS as fc

# Embed inline in a notebook
fc.render_interactive_jupyter(result, input_id="TP53_DBD", plot_height=160)

# Stack multiple isoforms inline
fc.render_interactive_jupyter_stack(result, plot_height=40)

# Write standalone HTML files
fc.render_interactive_html(result, "tp53.html", input_id="TP53_DBD")
fc.render_interactive_html_stack(result, "stack.html")
```

### Interactive options

| Flag / kwarg | Default | Effect |
|---|---|---|
| `--engine {js,plotly}` / `engine=` | `js` | HTML renderer (`js` = offline single file; `plotly` = CDN-backed) |
| `--link-template URL` / `link_template=` | auto | Override the automatic external link next to the title |
| `plot_height=` (Python) | `140` single / `40` stack | Track height in pixels |
| `height=` (Python) | auto | Fixed iframe height in pixels for static notebook exports |

---

## Shared `input_id` labels

If multiple queries share the same `input_id` (for example, a repeated domain on one protein or the same domain name across isoforms), `fastCDS plot` keeps each query separate rather than mixing them. Running `--all` writes one page or file per query, and passing the shared label to `--input-id` lists the individual query keys (`<input_id>__<protein>_<start>-<end>`) to choose from.

---

Next step: [Python API](Python-API).
