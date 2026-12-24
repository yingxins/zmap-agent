# ZMAP Agent

A local, bilingual (English / Chinese) chat interface for zebrafish single-cell data. Ask questions in plain
language about the [ZMAP](https://zmap.pages.dev/) reference atlas, Zebrahub (P32), analysis workflows on an
HPC cluster, and your own uploaded single-cell files (`.h5ad`).

Numbers are computed by code, not by a language model. A small local model (Qwen3-4B through llama.cpp) is the
dispatcher: commands, answers to the agent's own questions and exact data queries take a fast rule-based lane; every
other question goes to the model, which either hands it to a tool (the rule-based routes) or answers in its own
words — explanations, method comparisons, advice — grounded in the app's own notes, the selected file's outline and
the last result. A line of a free answer that quotes a number not found in that context is dropped. Computed answers
start with a "Reading: …" line that says what was computed and how.

What it can do with an uploaded `.h5ad`:

- **Look things up**: columns, labels, genes, counts, summaries, cross-tabulations, "is there a UMAP / doublet
  score / raw counts in this file?"
- **Plot**: distributions with a draggable threshold (save a filtered copy), UMAP / PCA from `obsm`, gene panels
  side by side with the ZMAP website's UMAP.
- **Compute locally**: differential expression (Wilcoxon + BH), marker genes, comparison with ZMAP by cell type,
  PCA permutation tests, differential abundance of cell types (propeller), pathway enrichment (KEGG, GO, Reactome;
  ORA and preranked GSEA).
- **Run jobs on the cluster** (each job shows a plan and waits for confirmation before anything is sent):
  ZMAP cell-type / tissue / stage annotation and projection onto the ZMAP UMAP (zmap-tools), doublet detection
  (Scrublet, scDblFinder), recomputing PCA / UMAP (scanpy, parameter grids side by side), batch-effect removal with
  Harmony, Scanorama or scVI, batch-effect evaluation with scIB metrics (scib-metrics), pseudobulk differential
  expression (PyDESeq2, edgeR) and differential abundance (Milo, scCODA).
- **Read the literature**: "what do papers say about cdx4 in the tailbud?" searches Europe PMC (PubMed as the
  fallback) — free, no API key — after you confirm the query, then shows the abstracts' own sentences, a short
  summary by the local model in which every line cites the sentences it uses, and ZMAP's expression next to the
  cell types the papers name. Only the search terms leave the computer.
- **Explain and follow up**: "what does this metric mean?", "did the batch correction work?", "what should I do
  next?" are answered from the computed evidence; the local model's judgement must only quote numbers that appear
  in that evidence.

Computed results wait for your answer: "save" keeps them as a new file, "save into the original" writes them into
the file you started from (its previous version is kept in `uploads/.replaced/` for a week), "don't save" drops
them. Nothing is written into an uploaded file unless you say so. Uploaded files can be deleted from the list with ×.

## Requirements

- macOS or Linux with Python 3.10+ and `numpy`, `h5py`, `scipy` (anndata is not needed locally).
- Optional, for questions the rules cannot answer: [llama.cpp](https://github.com/ggml-org/llama.cpp)'s
  `llama-server` and two GGUF models in `.react_runtime/`:
  `.react_runtime/bin/llama-server`, `Qwen3-4B-Q4_K_M.gguf`, `Qwen3-Embedding-0.6B-Q8_0.gguf`.
  Without them the agent still answers everything the rules and the query layer cover.
- Optional, for cluster jobs: an SSH host alias for the cluster in `~/.ssh/config`, SLURM, and on the cluster the
  ZMAP registry plus Python environments with scanpy / zmap-tools / harmonypy, scanorama / scvi-tools, scib-metrics
  and an R with scDblFinder. When an environment is missing, the agent prints the one command that creates it. The cluster side (`zmap_annotate_c4.py`, `query_zmap_atlas.py`) is sent over SSH for each job; nothing
  is deployed in advance.
- The ZMAP reference tables (`registry/`) and the zmap-tools package are not part of this repository.

## Start

```bash
cp config.example.json config.json      # then set the cluster host and paths
python3 zmap_dialog.py                  # opens http://127.0.0.1:51601/
```

On macOS you can double-click `启动 ZMAP 对话.command` ("start ZMAP dialog"). The page talks only to
`127.0.0.1`; every request carries a per-run session key.

## How a question is answered

Fast lane (no model): answers to an open question (a confirmation, a menu choice, "save"), commands ("remove the
batch effect", "plot the UMAP"), exact data queries, and follow-ups on the last result. Everything else goes to the
dispatcher (`zmap_agent.py`): the model routes it to a tool or answers it. Without the model (`agent_engine: off`,
or not installed) the rules below answer everything.

```
question ─▶ 1. structured query layer (uploaded file)      zmap_lexicon.py, zmap_query.py
               recognises the parts of the question from the file's own column names, labels and genes,
               builds a query (table, operation, filters, grouping) and computes it exactly.
               Incomplete or ambiguous → no guess, next layer.
         ─▶ 2. data source                                zmap_router.decide_source
               the uploaded file or ZMAP, decided from evidence (real column names / labels in the file,
               "this file", "ZMAP" / "zebrahub"); asks once when it cannot tell.
         ─▶ 3. rules and decision table                   zmap_metadata.py, zmap_router.py, zmap_dialog.py
               fixed question forms for uploads; ZMAP website / P32 / cluster jobs via cue words and a
               (source, task) → workflow table; conflicting cues lead to a question, not a guess.
         ─▶ 4. vector matching over tool cards → 5. constrained parsing by the local model
                                                          zmap_intents.py, zmap_cards.py, zmap_parser.py
```

All decisions are based on recognised cues (file columns and labels, concept words, counts / lists / statistics,
tasks and sources, stages and cell types), and the cue vocabularies are bilingual. Unrecognised words do not take
part; if nothing but a gene is recognised, the agent asks what you want.

Each step of a conversation is one entry in `zmap_dialog.ASK_STEPS`. Follow-up questions are recognised by
`zmap_segment.py` (answer to the open question / follow-up / new question), open questions by
`zmap_questions.py`, and the context of the last result by `zmap_topics.py`.

The model's prompt keeps the last 3 turns and the last result. What lies further back is kept by
`zmap_ledger.py` without a model (so nothing is made up): the files used, each result with its settings, and the
older questions, capped at a few hundred tokens and placed after the file description. "what do you remember"
shows it, "forget everything" clears it; it lasts for the conversation and is not written to any file.

## Features in more detail

### Distributions and threshold filtering

"distribution of total_counts", "boxplot of n_genes by condition", "n_genes in the RA group". The red line is a
draggable threshold; the page shows how many cells are kept. "Save with this threshold" recomputes on the server and
writes a new file (e.g. `…__n_genes_ge_800.h5ad`) with X, layers, obs, var, obsm, varm, obsp, varp and raw sliced the
same way anndata would (checked against anndata in `tests/test_zmap_filter.py`); each filter is appended to
`uns['zmap_filter_history']`.

### UMAP / PCA

"plot X_umap", "plot the PCA coloured by condition", "PC3 vs PC4", "draw cdx4 on the UMAP". Colours: a named obs
column or gene (log1p), otherwise the file's cell-type / cluster column; up to 8 colourings can be switched above the
plot. More than 150,000 cells are subsampled.

"recompute the PCA and UMAP" asks for the parameters first (knn, n_pcs, min_dist, n_top_genes, n_comps); several
values run every combination (up to 9) and are shown side by side. Keys carry the parameters that differ
(`X_umap_nn10_md0p1`); existing keys are kept (`X_pca_new`).

### Batch effects

- **Evaluate**: "evaluate the batch effect" offers scIB metrics (iLISI, kBET, PCR, graph connectivity, bio
  conservation, …). Only the embeddings already in the file are scored; the file's uncorrected `X_pca` is the
  reference for PCR comparison.
- **Remove**: "remove the batch effect" (or "… with scVI" / "… with Scanorama") shows the method's parameters and
  runs after you confirm:
  - **Harmony** (harmonypy) and **Scanorama** (`scanpy.external.pp.scanorama_integrate`, exact neighbours so the
    result does not depend on cell order) correct the file's existing `X_pca`;
  - **scVI** (scvi-tools) trains on the raw counts of the highly variable genes on the cluster's CPUs.

  Results are saved under names that carry the parameters (`X_pca_harmony_theta2_lambda1`,
  `X_scanorama_knn20_sigma15_alpha0p1`, `X_scVI_latent30_layers2`, each with its UMAP), so several rounds and
  methods sit side by side in one file and can be evaluated together. The reply shows the UMAP before and after, a quick kNN batch-mixing / cell-type-purity check,
  and warnings when the batch column coincides with a platform or a biological condition.
- **All three**: "try all three methods" runs Harmony, then Scanorama, then scVI, each on the previous result file
  after you confirm its settings, so the three corrections end up in one file for a joint evaluation.
- **Next steps**: after an evaluation, "what should I do next?" says which parameter of the method to change for the
  next round, or which other method to compare (or that it is over-corrected, or done).

### Low-quality cells and genes

"remove low-quality cells and genes", "去掉低质量的细胞和基因", "min_genes 500 min_cells 5". The four scanpy QC
metrics are computed on this computer from the raw-count matrix: genes detected and total counts per cell
(`filter_cells(min_genes / min_counts)`), and cells detected and total counts per gene (`filter_genes(min_cells /
min_counts)`). Each is drawn as a histogram on a log axis with a draggable red line for its minimum (starting at
the scanpy tutorial's min_genes=200 and min_cells=3, or the values in the message); the counts of what would go
update as you drag, and the UMAP shows the removed cells in grey. "Save" writes a filtered copy as a new upload —
the original is never changed — recounting the gene metrics on the kept cells, as when filter_cells runs before
filter_genes.

### Preprocessing

"preprocess my data" (「预处理」) follows zmap-tools' `preprocess_adata_query` and asks first:

1. **raw counts** – every matrix in the file is checked (integers? negative values? library sizes) and the one with
   raw counts is proposed ("counts in layers/raw" to choose another);
2. **normalize** – each cell scaled to `target_sum` (1e6 as ZMAP; "target_sum 1e4" for scanpy's usual value);
3. **log1p** – natural log ("no log1p" to skip);
4. **highly variable genes** – the file's own `var.highly_variable` if it has them, otherwise selected with scanpy
   ("n_top_genes 3000", "flavor seurat_v3", "HVG by sample", "recompute HVG");
5. **scale** – the highly variable genes only, centred, divided by their sd and clipped at ±10, skipped when the file
   already has them ("no scaling", "max_value 5").

The statistics (cell totals, the HVG table, each HVG's mean and sd) are computed on C4 with scanpy; the new file is
written locally from them, so the full matrix does not travel back: `X` = log-normalised CSR, the counts stay in their
layer (moved to `layers/counts` when they were `X`, the old `X` kept as `layers/X_before_preprocessing`),
`var.highly_variable` and HVG statistics, `obsm['X_scaled_hvg']`, and the settings in
`uns['ZMAP_preprocessing']['query']` with zmap-tools' keys. Checked against scanpy: X, the HVG set and the scaled
values agree. "is the data normalized?" answers from the file without computing.

### Differential expression and abundance

Every comparison is shown as a plan first: the groups, the method, its parameters and the plots, each changeable
by reply ("use Wilcoxon", "FDR 0.1", "log2FC 1", "top 30", "add a heatmap", "only volcano and MA plot").
Expression comparisons default to pseudobulk PyDESeq2 when the compared groups have biological replicates, and to
the local Wilcoxon test otherwise (cell types, clusters, one group against the rest). Plots: volcano, MA, heatmap of
the top genes (cells for Wilcoxon, samples for pseudobulk), dot plot and violins (Wilcoxon). Marker genes per group
("markers for each cluster") run directly without a plan.

Abundance and pseudobulk compare two conditions with biological replicates. The plan names the condition column and the two groups
(the first named is tested against the second; a control-like label such as WT is the reference), the replicate
column (a column nested in the condition with at least 2 samples per group) and the cell-type column; reply to
change any of them ("reference RA", "sample column fish_id", "use edgeR", "min_cells 20") and "confirm" to run.

- **Pseudobulk DE** ("pseudobulk DE of RA vs WT", "用 DESeq2 做 RA 和 WT 的差异表达"): raw counts are summed per
  sample × cell type (samples with fewer than `min_cells` cells are left out, a cell type is tested when both groups
  keep 2+ samples), then **PyDESeq2** (Wald test) or **edgeR** (filterByExpr, TMM, quasi-likelihood F-test) on the
  cluster. The reply lists DE genes per cell type, a volcano plot per cell type, and the full table under `exports/`.
  The cell-level Wilcoxon test ("RA vs WT differential expression") stays available locally, and says when the file
  has replicates that pseudobulk should use.
- **Differential abundance** ("do cell-type proportions change between RA and WT"):
  - **propeller** (local): per-sample proportions, arcsine square root, limma-style empirical-Bayes t-test, BH
    (p-values match R limma `eBayes`);
  - **Milo** (pertpy, cluster): neighbourhoods on the kNN graph of the corrected embedding when there is one,
    negative-binomial test per neighbourhood, spatial FDR;
  - **scCODA** (pertpy, cluster): Bayesian compositional model with an automatically chosen reference cell type.

The cluster side needs `pydeseq2`, `pertpy[jax]` and `mudata` in the `integrate_python` environment (or
`diff_python`), and Bioconductor `edgeR` in the R of `doublet_rscript` (or `edger_rscript`); when one is missing the
reply gives the one-line install command.

### Pathway enrichment (local)

"Run KEGG and GO enrichment" after a differential expression, "GO enrichment of her1 her7 dlc tbx16 msgn1", or
"which pathways are the notochord markers enriched in" first show a plan — input, background, databases, methods,
thresholds — that can be edited ("only KEGG", "remove GO CC", "only GSEA", "2000 permutations", "min size 10",
"up only", "all cell types") and runs on "confirm":

- **Gene sets** for zebrafish: KEGG pathways (`dre`, KEGG REST), GO biological process / molecular function /
  cellular component (ZFIN's annotations, propagated up `is_a` and `part_of`; `NOT` annotations left out) and
  Reactome (the Danio rerio rows of `NCBI2Reactome_All_Levels.txt`). They are downloaded on first use into
  `cache/genesets/` and refreshed after 90 days; genes are matched by symbol. KEGG's data are free for academic use
  but not for redistribution, so they stay in the local cache and are never part of this repository.
- **ORA**: one-sided hypergeometric test with BH correction, against the genes the DE tested (or, for a pasted list,
  all annotated genes; for ZMAP markers, the genes of the ZMAP reference), up- and down-regulated genes separately.
- **GSEA**: preranked (sign(log2FC) · −log10 p, or log2FC), weight 1, gene-set permutations, NES and FDR as in
  Subramanian et al. 2005; gene sets of 15–500 genes by default.
- Both are written in numpy (gseapy needs scipy, which does not load on every machine); on test data the
  enrichment scores equal gseapy's and NES agree within permutation noise. A dot plot per database and method;
  clicking a pathway shows its genes coloured by the DE's direction, the GSEA running score, and links to KEGG
  (with the genes marked on the pathway map), Reactome or AmiGO. The full table goes to `exports/`.

### Pitfall warnings

Plans and results carry a "⚠️ Possible pitfalls" section when the data show a common trap, with what was seen, why
it matters, what to do, and the source (`zmap_pitfalls.py`). Nothing is blocked; the user decides.

- **Differential expression**: Wilcoxon on cells when the file has biological replicates (pseudoreplication; Squair
  et al. 2021), no replicates at all, few samples per group for pseudobulk (< 3), few cells per group (< 30), two
  conditions compared across all cell types at once, a batch column that coincides with the compared groups; in
  the result, a lopsided volcano (≥ 4 × more genes on one side; composition bias, OSCA), a very high share of DE
  genes, p-values below 1e-50 from a per-cell test, no DE genes with few samples.
- **Marker genes** of a clustering column (leiden, louvain, …): double dipping (ClusterDE; Seurat's warning).
- **Differential abundance**: fewer than 3 samples per group; proportions sum to 1 (propeller, scCODA).
- **Pathway enrichment**: a pasted list without an experimental background, enrichment of a per-cell Wilcoxon,
  ORA lists under 10 genes or empty (Wijesooriya et al. 2022; Timmons et al. 2015).
- **QC**: one fixed threshold over several samples (per-sample MAD, OSCA); after saving, a cell type that lost
  more than half of its cells, or more than 40 % of all cells removed.
- **Doublets**: no sample column to score per sample.

### ZMAP annotation and projection (cluster, zmap-tools)

"annotate my data with ZMAP": the file's sha256 names the job, so the same file is never computed twice. After you
confirm, the file is uploaded only if the cluster does not have it yet, and a SLURM job runs zmap-tools'
`predict_baseline2` for cell type and tissue (plus developmental time and stage). Predictions go into a new
`…__ZMAP_annotated.h5ad` (`ZMAP_CellType_predicted`, `…_prob`, `ZMAP_Tissue_predicted`, `ZMAP_stage_predicted`, …).
"project my data onto ZMAP" also computes coordinates on the ZMAP UMAP (`obsm['X_umap_zmap']`) and overlays them
on reference cells. The prediction-probability threshold can be dragged and the cells below it greyed out.

### Doublets (cluster)

"calculate the doublet score": Scrublet, scDblFinder or both, per sample, on raw counts. Results in a new
`…__doublets.h5ad`, with distributions, a two-method comparison (2×2 table, Spearman) and per-sample rates.

### Differential expression and comparison with ZMAP (local)

"differential expression of RA vs WT", "marker genes for each cluster", "compare cdx4 between my data and ZMAP".
Two-sided Wilcoxon rank-sum with tie correction and Benjamini–Hochberg FDR (checked against
`scipy.stats.mannwhitneyu`); log2FC as in scanpy; full tables saved as CSV in `exports/`.

### Literature (Europe PMC / PubMed)

"cdx4 在尾芽里的表达，文献怎么说", "what do papers say about tbxta in the notochord since 2015", "has her1 expression in
somites been reported". The request is read without a model: genes from the ZMAP gene list, ZMAP cell types and
tissues (Chinese names too) mapped to the words papers use (`tailbud` → `"tail bud" OR tailbud`), conditions
(RA, mutant, morpholino, CRISPR, regeneration, Wnt/Fgf/Bmp/Notch/Hedgehog, single-cell, in situ), years and
preprints. The query is shown first and can be changed ("add RA", "only since 2015", "remove tailbud",
"no preprints", "50 papers"); nothing is sent before "confirm". The 100 most relevant papers are read and
listed by default (the page shows the first 20; ask for up to 500).

Europe PMC (abstracts of PubMed, PMC and preprints such as bioRxiv) is searched first, PubMed E-utilities if it does
not answer; answers are cached in `cache/literature/` for 30 days. Abstract sentences that name the gene (and the
tissue or condition) are ranked by rule, at most two per paper, and shown unchanged with their PMID. The local model
then writes up to five lines from those sentences only; a line must cite the sentence numbers it relies on, and a
line with a number or a gene those sentences do not have is dropped; each line links the papers it relies on. For a
single gene, a chart sets ZMAP against the literature per cell type: the share of ZMAP cells expressing the gene, as
a line from all other cells (grey) to this cell type (as in the markers view; 30% counts as expressed); the papers
that name the place with the gene — filled when a sentence says it is expressed there (the expression word next
to the gene: "cdx4 is expressed in", "transcripts are restricted to"), a diamond when they study its role there
("Cdx4 regulates neural crest specification"), open when they say it is not ("not detected in the notochord");
gene lists, "but not Cdx4", stage names ("6-somite stage") and papers on other species are left out — and ZFIN's
source papers. Colours group the cell types as agree / expressed in ZMAP but not found in the references / found in
the references but not expressed in ZMAP; clicking a dot lists the papers and their sentences, ZFIN's annotations,
or the ZMAP studies in which the gene is a marker. "which paper says cdx4 is expressed in X" reads the papers the
same way, and adds ZFIN's annotations of X. This is word matching on abstracts, not a judgement of the papers.

For the 8 most relevant open-access papers (`literature_fulltext` in `config.json`; 0 turns it off) the full text
is read from Europe PMC (free JATS XML): sentences from the Results and the figure legends join the abstract
sentences, each tagged with where it comes from ("Results", "Fig. 3"). "show the figures" / "cdx4 在尾芽的图" shows
the figures whose legends name the gene (and tissue), "figures of paper 3" all figures of one paper: the image,
its label and legend, the paper with its link, and its licence. This computer fetches each image (Europe PMC,
else NCBI PMC) and caches it in `cache/literature/figures/`; papers that are not open access only get a link.

ZFIN's curated wild-type expression annotations (gene, anatomy, stage, assay, publication — mostly in situ
hybridisation) are downloaded once from ZFIN's free download files into `cache/zfin/` and refreshed after 90 days.
A literature search for one gene adds a ZFIN line (how many annotations and papers, the most frequent places, a
link to the gene's ZFIN expression page), and the annotations within ZMAP's 3–120 hpf count in the comparison:
the chart gets a fourth lollipop, the number of papers ZFIN annotates for each cell type. "where is cdx4
expressed according to ZFIN" / "ZFIN 里 cdx4 在哪里表达" lists the annotations by anatomy with their stages. "what does paper 3 say" shows that abstract; "only since
2015" right after a search starts a changed search. `literature: off` in `config.json` turns it off.

## Languages

Answers follow the language of the question. Reply templates are written as `T("共 {0} 个{1}", n, unit)` with the
Chinese text as the key and the English in `i18n/en.json`; `python3 i18n/extract.py` lists untranslated texts and
`tests/test_zmap_i18n.py` fails on missing translations, mismatched placeholders or Chinese left in English. Page
texts are in `ui_i18n.js`. (Code comments and some docstrings are in Chinese.)

## Settings

`config.json` (copy from `config.example.json`); environment variables `ZMAP_<KEY>` override it:

| key | meaning |
|---|---|
| `port` | local port (51601) |
| `registry_dir` | ZMAP gene and cell-type tables (`registry/derived/…`) |
| `c4_host`, `c4_dir`, `remote_python` | cluster SSH alias, job folder, Python on the cluster |
| `zmap_tools_python`, `doublet_rscript`, `scib_python`, `integrate_python` | cluster environments for zmap-tools / scanpy / harmonypy, scDblFinder, scib-metrics, Scanorama / scVI |
| `diff_python`, `edger_rscript` | optional: other environments for PyDESeq2 / pertpy and for edgeR (default: `integrate_python`, `doublet_rscript`) |
| `annotate_partition` | SLURM partition ("" = default) |
| `query_engine`, `router_engine`, `intent_engine` | `first` (default) or `off` for layers 1, 2–3 and 4 |
| `agent_engine` | `first` (default): the local model dispatches questions and answers freely; `off`: rules only |
| `literature` | `on` (default): literature search in Europe PMC / PubMed (free, no key; only search terms are sent); `off` |
| `log` | write questions to `logs/dialog_log.jsonl` (local only) |
| `model_idle_seconds` | stop the local model after this many idle seconds |

## Tests and evaluation

```bash
python3 -m unittest discover -s tests -t .     # unit tests
python3 eval/run_eval.py                       # routing / answer evaluation, offline, seconds
python3 eval/run_eval.py --live                # with the local model
python3 eval/run_eval.py --lang en             # English answers must contain no Chinese
python3 eval/run_eval.py --baseline eval/results/baseline-offline.jsonl   # what got better or worse
```

The unit tests run without any data (tests that need the uploaded datasets are skipped). Most evaluation cases need
the ZMAP registry tables and uploaded datasets that are not in this repository, so the evaluation is mainly a
development tool for a setup that has them. See `eval/README.md`.

## Layout

| path | contents |
|---|---|
| `zmap_dialog.py` | local web server and conversation steps |
| `index.html`, `visualizations.js`, `visualizations.css`, `ui_i18n.js` | the page |
| `zmap_query.py`, `zmap_lexicon.py` | structured query layer |
| `zmap_router.py` | ZMAP / cluster cues and decision table, data-source choice |
| `zmap_segment.py`, `zmap_questions.py`, `zmap_topics.py`, `zmap_memory.py` | follow-ups, open questions, result context |
| `zmap_agent.py` | the local model as dispatcher: tool or free answer, with the app's notes as reference |
| `zmap_cards.py`, `zmap_intents.py`, `zmap_vector.py`, `zmap_parser.py`, `zmap_react_model.py`, `zmap_judge.py` | tool cards, vector matching, local model (llama-server), constrained parsing, grounded judgement |
| `zmap_metadata.py`, `zmap_h5ad.py`, `zmap_availability.py`, `zmap_crosstab.py` | reading `.h5ad` files |
| `zmap_embedding.py`, `zmap_harmony.py`, `zmap_assess.py`, `zmap_batch.py` | UMAP / PCA, batch correction (Harmony, Scanorama, scVI), batch assessment, scIB |
| `zmap_annotate.py`, `zmap_annotate_c4.py`, `zmap_doublets.py`, `zmap_threshold.py` | cluster jobs (local side and cluster side) |
| `zmap_ledger.py` | the conversation's long-term memory: files, results and their settings, older questions |
| `zmap_de.py`, `zmap_differential.py` | differential expression (plan, methods, plots) and abundance (propeller, Milo, scCODA) |
| `zmap_preprocess.py` | preprocessing: raw-count detection, normalize / log1p / HVG / scale, writing the new file |
| `zmap_analysis.py`, `zmap_markers.py`, `zmap_pca_test.py`, `zmap_filter.py`, `zmap_gene_panels.py` | local analyses |
| `zmap_zfin.py` | ZFIN's curated expression annotations: download, index, mapping to ZMAP cell types |
| `zmap_qc.py` | low-quality cells and genes: scanpy QC metrics, thresholds, the filtered copy |
| `zmap_literature.py` | literature search: query, Europe PMC / PubMed, evidence sentences, cited summary, comparison with ZMAP |
| `zmap_portal.py`, `query_*.py` | ZMAP website, cluster and P32 queries |
| `zmap_i18n.py`, `i18n/` | translations |
| `tests/`, `eval/` | unit tests, evaluation sets |

## License

MIT — see `LICENSE`.
