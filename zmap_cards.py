"""Tool cards: one place that describes each thing the agent can do.

A card holds what a person needs to know (title, one-line description, an example to say), what the agent needs
to know (does it act on the selected upload, does it start a C4 job that needs confirmation), and example phrasings
in Chinese and English. The examples feed the vector intent matcher (zmap_intents); the titles and examples feed
the help reply; eval/intents.jsonl holds *other* phrasings to test against, so the matcher is never scored on its
own examples.

Cards whose `action` is None are decoys: things the rules already answer well (a gene's expression in ZMAP,
counting cells). They are here so that such questions land on them rather than on the nearest real action — a
decoy match always hands the question back to the rules.
"""

from dataclasses import dataclass, field, replace


@dataclass(frozen=True)
class Card:
    key: str
    title: str                 # Chinese; translated through T() where shown
    summary: str               # one line, Chinese
    say: str                   # an example to say, Chinese
    say_en: str
    title_en: str = ""
    summary_en: str = ""
    cue: str = ""              # a parameter-free phrase the rules recognise, prepended to the user's words
    cue_en: str = ""
    action: str = None         # how zmap_dialog carries it out; None = a decoy, the rules answer it
    upload: bool = True        # needs a selected upload
    c4: bool = False           # starts a job on C4 (always behind a plan the user confirms)
    examples: tuple = field(default_factory=tuple)
    step: str = ""             # the zmap_dialog.ASK_STEPS step (or "router") that answers it; checked by
                               # `eval/run_eval.py --cases cards` against the card's own example sentences
    fixture: str = "haley"     # the eval upload its example sentences are tried on
    words: str = ""            # topic words that put a question in scope (zmap_scope), beyond the shared ones


CARDS = (
    Card("map_zmap", "映射到 ZMAP", "把上传数据投影到 ZMAP 的 UMAP 上，并预测细胞类型和发育时间。",
         "把当前数据映射到 ZMAP", "project my data into ZMAP", title_en='Map to ZMAP', summary_en='Project the upload onto the ZMAP UMAP and predict cell types and developmental time.', action="map", c4=True, examples=(
             "把当前数据映射到 ZMAP", "把我的数据投影到 ZMAP 参考上", "和 ZMAP 对齐一下", "把这份数据放到 ZMAP 的 UMAP 上",
             "整合到 ZMAP 参考图谱", "跟参考图谱的数据整合在一起", "用 ZMAP 做参考映射", "我想看我的细胞落在 ZMAP 的哪里", "把这些细胞投到参考图谱里",
             "project my data into ZMAP", "map this dataset onto the ZMAP reference", "align current data to the ZMAP",
             "integrate my cells with the ZMAP atlas", "overlay my cells on the ZMAP umap",
             "where do my cells fall in the reference", "reference mapping against ZMAP", "embed my data in the atlas space")),
    Card("annotate_zmap", "用 ZMAP 注释", "用 ZMAP 的模型预测每个细胞的细胞类型、组织和发育时间，另存为新文件。",
         "用 ZMAP 注释这份数据", "annotate my data with ZMAP", title_en='Annotate with ZMAP', summary_en="Predict each cell's cell type, tissue and developmental time with the ZMAP models; saved as a new file.", action="annotate", c4=True, examples=(
             "用 ZMAP 注释这份数据", "给我的细胞预测细胞类型", "帮我做细胞类型注释", "用参考图谱给细胞打标签",
             "预测一下每个细胞是什么类型", "这些细胞分别是什么细胞类型，用 ZMAP 判断", "自动注释细胞", "推断细胞的发育时间",
             "annotate my data with ZMAP", "predict cell types for my cells", "label my cells using the reference",
             "run cell type annotation", "transfer ZMAP labels to my dataset", "what cell type is each cell, according to ZMAP",
             "predict the developmental stage of each cell", "auto-annotate this dataset")),
    Card("doublets", "双细胞分数", "在 C4 上用 Scrublet 和/或 scDblFinder 计算双细胞分数，另存为新文件。",
         "算一下双细胞分数", "calculate doublet scores", title_en='Doublet scores', summary_en='Compute doublet scores on C4 with Scrublet and/or scDblFinder; saved as a new file.', cue='算一下双细胞分数', cue_en='calculate doublet scores', action="doublets", c4=True, examples=(
             "算一下双细胞分数", "帮我找出双细胞", "检测 doublet", "跑一下 scrublet", "用 scDblFinder 算一下",
             "哪些细胞可能是两个细胞粘在一起", "去除双细胞之前先打分", "计算 doublet score",
             "calculate doublet scores", "detect doublets in this dataset", "run scrublet", "find multiplets",
             "score each cell for being a doublet", "run scDblFinder on my data", "identify droplets with two cells",
             "doublet detection please", "帮我算一下哪些是双细胞", "compute the doublet scores for me")),
    Card("compute_embedding", "重新计算 PCA/UMAP", "在 C4 上用 scanpy 重新计算 PCA 和 UMAP（参数先确认），结果另存为新的键。",
         "重新算一下 UMAP", "recompute the umap", title_en='Recompute PCA/UMAP', summary_en='Recompute PCA and UMAP on C4 with scanpy (parameters confirmed first); saved under new keys.', cue='重新计算 UMAP', cue_en='recompute the umap', action="compute_embedding", c4=True, examples=(
             "重新算一下 UMAP", "重新跑 PCA", "用不同的 knn 再算一次 umap", "重新降维", "计算 UMAP",
             "换个 min_dist 重新生成 umap", "从头做一次 PCA 和 UMAP", "生成新的嵌入",
             "recompute the umap", "rerun PCA", "compute a umap with different neighbors", "redo the dimensionality reduction",
             "generate a new embedding", "run umap again with min_dist 0.1", "calculate PCA and UMAP from scratch",
             "make a fresh umap", "计算一下主成分", "做一个新的 PCA", "calculate a umap", "build a new pca")),
    Card("plot_embedding", "画 UMAP / PCA", "画文件里已有的 UMAP 或 PCA，可以按列或基因着色。",
         "画 X_umap，按 condition 着色", "plot the umap colored by condition", title_en='Plot UMAP / PCA', summary_en='Plot the UMAP or PCA stored in the file, coloured by a column or a gene.', cue='画嵌入图', cue_en='plot the embedding', action="plot_embedding", examples=(
             "画 UMAP", "给我看看 umap", "画一下 PCA 图", "按细胞类型给 umap 上色", "用 condition 着色画 umap",
             "看看前两个主成分", "把 X_umap 画出来", "展示降维结果",
             "plot the umap", "show me the umap", "draw the pca", "color the umap by cell type", "show PC1 vs PC2",
             "visualize the embedding", "umap plot colored by sample", "let me see the 2D embedding")),
    Card("differential_expression", "差异表达", "在本机用 Wilcoxon 检验比较两组细胞，或找每组的 marker 基因。",
         "RA 和 WT 的差异表达基因", "differential expression of RA vs WT", title_en='Differential expression', summary_en='Compare two groups of cells with a Wilcoxon test, or find marker genes per group, locally.', cue='差异表达', cue_en='differential expression', action="differential_expression", examples=(
             "RA 和 WT 的差异表达基因", "两组之间哪些基因不一样", "找每个 cluster 的 marker 基因", "处理组上调了哪些基因",
             "比较两组细胞的表达差异", "哪些基因在 RA 里更高", "做一下差异分析", "每种细胞类型的标志基因",
             "differential expression of RA vs WT", "which genes differ between the two groups", "find marker genes per cluster",
             "what is upregulated in the treated cells", "run a DE test", "compare gene expression between conditions",
             "markers for each cell type", "genes enriched in one group versus the other")),
    Card("preprocess", "预处理（normalize / log1p / 高变基因 / scale）", "按 ZMAP（zmap-tools）的做法预处理：先确认原始计数在哪一层，再确认 normalize、log1p、高变基因和 scale 的参数，在 C4 上算，结果另存为新文件。",
         "预处理一下这个数据", "preprocess my data", title_en="Preprocessing (normalize / log1p / HVG / scale)",
         summary_en="Preprocess the ZMAP (zmap-tools) way: confirm which layer holds the raw counts, then the normalize, log1p, HVG and scale settings; computed on C4 and saved as a new file.",
         cue="预处理", cue_en="preprocess", action="preprocess", upload=True, c4=True, examples=(
             "预处理一下这个数据", "帮我 normalize 和 log1p", "标准化一下计数", "做一下归一化和 scale", "选一下高变基因",
             "按 ZMAP 的方式预处理", "数据有没有标准化过",
             "preprocess my data", "normalize and log-transform the counts", "log-normalize the data",
             "select highly variable genes", "is the data already normalized")),
    Card("qc_filter", "去掉低质量的细胞和基因", "按 scanpy 的 filter_cells / filter_genes 去掉低质量细胞和基因：先看每个细胞的基因数和 counts、每个基因在多少细胞里检出的分布，拖动阈值看会去掉多少，再另存为新文件。",
         "去掉低质量的细胞和基因", "remove low-quality cells and genes", title_en="Remove low-quality cells and genes",
         summary_en="Remove low-quality cells and genes the scanpy way (filter_cells / filter_genes): look at the distributions of genes and counts per cell and cells per gene, drag the thresholds to see what would go, then save a new file.",
         cue="去掉低质量的细胞和基因", cue_en="remove low-quality cells and genes", action="qc", upload=True, examples=(
             "去掉低质量的细胞和基因", "过滤掉基因数太少的细胞", "去掉只在很少细胞里表达的基因", "做一下质控过滤", "min_genes 200 min_cells 3",
             "remove low-quality cells and genes", "filter cells with few genes", "filter genes expressed in few cells",
             "run QC filtering", "sc.pp.filter_cells and filter_genes")),
    Card("pathway_enrichment", "通路富集（KEGG / GO / Reactome）", "对差异表达的结果、一串基因或 ZMAP 细胞类型的 marker 做通路富集：KEGG、GO（BP / MF / CC）、Reactome，方法有 ORA（超几何检验）和预排序 GSEA。先确认输入、数据库、方法和参数，再在本机计算；点图里的通路看它的基因、GSEA 曲线和数据库页面。",
         "做 KEGG 和 GO 富集", "run KEGG and GO enrichment", title_en="Pathway enrichment (KEGG / GO / Reactome)",
         summary_en="Pathway enrichment of a differential expression result, a list of genes or a ZMAP cell type's markers: KEGG, GO (BP / MF / CC) and Reactome, by ORA (hypergeometric test) and preranked GSEA. Confirm the input, databases, methods and parameters first; it then runs here. Click a pathway to see its genes, the GSEA curve and the database page.",
         cue="做通路富集", cue_en="run pathway enrichment", action="enrichment", upload=False, examples=(
             "做 KEGG 和 GO 富集", "差异基因富集在哪些通路", "跑一下 GSEA", "对 her1 her7 dlc tbx16 msgn1 做 GO 富集",
             "notochord 的 marker 富集在哪些通路", "Reactome 通路分析",
             "run KEGG and GO enrichment", "which pathways are the DE genes enriched in", "run GSEA on the DE results",
             "GO enrichment of her1 her7 dlc tbx16 msgn1", "pathway analysis of the notochord markers")),
    Card("literature", "文献检索（Europe PMC / PubMed）", "在免费文献库里搜一个基因、细胞类型或条件的论文：先确认检索词，再列出摘要里的原句、本机模型带出处的概括，并和 ZMAP 的表达对照。只发送检索词，不发送数据。",
         "cdx4 在尾芽的表达，文献怎么说", "what do papers say about cdx4 in the tailbud", title_en="Literature search (Europe PMC / PubMed)",
         summary_en="Search free literature databases for a gene, cell type or condition: confirm the query, then see the abstracts' own sentences, a cited summary by the local model, and a comparison with ZMAP expression. Only the search terms are sent, never data.",
         cue="文献怎么说", cue_en="what do papers say", action="literature", upload=False, examples=(
             "cdx4 在尾芽的表达，文献怎么说", "之前的研究怎么说 tbxta 在脊索的表达", "有没有论文报道过 her1 在体节的表达",
             "tbx16 突变体的文献", "搜一下 myod1 的论文", "已发表的研究里 sox32 在哪里表达",
             "what do papers say about cdx4 in the tailbud", "find literature on tbxta in the notochord",
             "has her1 expression in somites been reported", "search pubmed for myod1 papers",
             "previous studies on sox32 expression")),
    Card("pseudobulk_de", "pseudobulk 差异表达（PyDESeq2 / edgeR）", "有生物学重复时，按样本×细胞类型把计数加起来，在 C4 上用 PyDESeq2 或 edgeR 比较两组条件；先确认条件、样本和细胞类型列。",
         "用 DESeq2 做 RA 和 WT 的差异表达", "pseudobulk DE of RA vs WT with edgeR", title_en="Pseudobulk differential expression (PyDESeq2 / edgeR)",
         summary_en="With biological replicates, sum counts per sample and cell type and compare two conditions on C4 with PyDESeq2 or edgeR, after confirming the condition, sample and cell-type columns.",
         cue="pseudobulk 差异表达", cue_en="pseudobulk differential expression", action="differential", upload=True, c4=True, examples=(
             "用 DESeq2 做 RA 和 WT 的差异表达", "pseudobulk 差异表达", "用 edgeR 比较两个条件", "按样本做 pseudobulk 比较 RA 和 WT",
             "每种细胞类型分别做 DESeq2", "用 pydeseq2 找差异基因",
             "pseudobulk DE of RA vs WT with edgeR", "run deseq2 between conditions", "pseudobulk differential expression per cell type",
             "use edgeR for the condition comparison")),
    Card("differential_abundance", "差异丰度（propeller / Milo / scCODA）", "比较两组条件里各细胞类型的比例变化：propeller 在本机算，Milo 和 scCODA 在 C4 上算；先确认条件、样本和细胞类型列。",
         "RA 和 WT 的细胞比例有没有变化", "differential abundance between RA and WT", title_en="Differential abundance (propeller / Milo / scCODA)",
         summary_en="Compare cell-type proportions between two conditions: propeller runs locally, Milo and scCODA on C4, after confirming the condition, sample and cell-type columns.",
         cue="差异丰度", cue_en="differential abundance", action="differential", upload=True, examples=(
             "RA 和 WT 的细胞比例有没有变化", "做一下差异丰度分析", "哪些细胞类型变多了", "用 milo 做差异丰度", "用 scCODA 看组成变化",
             "细胞组成有没有变化", "用 propeller 比较细胞比例",
             "differential abundance between RA and WT", "how do cell type proportions change", "run milo",
             "compositional analysis with sccoda", "which cell types change in abundance")),
    Card("compare_reference", "和 ZMAP 对比", "把某个基因在上传数据和 ZMAP 里按细胞类型的表达并排比较。",
         "把我的数据和 ZMAP 里 cdx4 的分布对比一下", "compare cdx4 between my data and ZMAP", title_en='Compare with ZMAP', summary_en="Show a gene's expression by cell type in your data and in ZMAP side by side.", cue='和 ZMAP 对比', cue_en='compare with ZMAP', action="compare_reference", examples=(
             "把我的数据和 ZMAP 里 cdx4 的分布对比一下", "我的数据和参考图谱里这个基因的表达一致吗", "和 ZMAP 对比一下表达",
             "上传数据和 ZMAP 并排看 tbx6", "这个基因在两边的细胞类型分布像不像",
             "compare cdx4 between my data and ZMAP", "does this gene look the same in my data and the atlas",
             "side by side with the reference for this gene", "how does my expression pattern match ZMAP",
             "compare my dataset with the reference for tbx6", "我的数据 vs ZMAP 的 cdx4", "my data versus the atlas for sox10")),
    Card("distribution", "分布图和阈值过滤", "画某个数值列的小提琴图或箱线图，可以拖动阈值线并按阈值另存过滤后的文件。",
         "画 n_genes 的分布", "distribution of total_counts", title_en='Distributions and threshold filtering', summary_en='Violin or box plot of a numeric column, with a draggable threshold that can save a filtered copy.', cue='的分布', cue_en='distribution of', action="distribution", examples=(
             "画 n_genes 的分布", "看一下线粒体比例的分布", "pct_counts_mt 的小提琴图", "按 sample 画 total_counts 的箱线图",
             "我想按阈值过滤掉一些细胞", "质控指标的分布", "把低质量细胞去掉",
             "distribution of total_counts", "violin plot of n_genes by sample", "boxplot of mitochondrial percentage",
             "I want to filter cells by a threshold", "show the QC metric distributions", "remove low quality cells")),
    Card("pca_permutation", "PCA 置换检验", "把每个基因在细胞间打乱后重算 PCA，看有多少个 PC 解释的方差高于随机水平。",
         "做一下 PCA 置换检验", "run a PCA permutation test", title_en="PCA permutation test",
         summary_en="Shuffle each gene across cells, redo PCA, and count how many PCs explain more variance than chance.",
         cue="PCA 置换检验", cue_en="PCA permutation test", action="pca_permutation", examples=(
             "做一下 PCA 置换检验", "多少个主成分是显著的", "用随机置换看看该用几个 PC", "PCA 的 parallel analysis",
             "哪些 PC 比随机的方差大", "我该保留多少个主成分", "打乱基因后再算 PCA 对比一下",
             "run a PCA permutation test", "how many PCs are significant", "parallel analysis for PCA",
             "which principal components beat random", "how many PCs should I keep", "shuffle genes and compare PCA variance")),
    Card("annotation_threshold", "ZMAP 预测阈值", "看 ZMAP 细胞类型预测的概率分布，拖动阈值时 UMAP 同步变化，可以只保留达到阈值的细胞另存。",
         "看一下 ZMAP 预测的阈值", "show the ZMAP prediction threshold", title_en="ZMAP prediction threshold",
         summary_en="See the ZMAP cell-type probabilities with a draggable threshold that updates the UMAP; keep the passing cells as a new file.",
         cue="ZMAP 预测阈值", cue_en="ZMAP prediction threshold", action="annotation_threshold", examples=(
             "看一下 ZMAP 预测的阈值", "预测概率的分布", "置信度低的细胞有多少", "调一下注释的阈值", "只保留预测可信的细胞",
             "ZMAP 注释的置信度", "把概率低于 0.9 的细胞去掉",
             "show the ZMAP prediction threshold", "prediction confidence distribution", "change the annotation threshold",
             "keep only confidently annotated cells", "how many cells are unassigned", "cell type probability cutoff")),
    Card("gene_panels", "基因表达面板", "列出这份文件画过的所有基因表达图，可以删掉，或逐个和 ZMAP 对比。",
         "看看之前画过的基因", "show my saved gene panels", title_en="Gene expression panels",
         summary_en="All genes drawn on this file's UMAP, side by side; delete any, or compare one with ZMAP.",
         cue="已画过的基因面板", cue_en="saved gene panels", action="gene_panels", examples=(
             "看看之前画过的基因", "把画过的表达图都列出来", "基因面板", "之前保存的表达图", "所有画过的基因放一起看",
             "删掉一个基因面板", "我画过哪些基因",
             "show my saved gene panels", "all the genes I plotted", "previous expression plots", "gene panels",
             "which genes have I drawn", "remove a gene panel")),
    Card("celltype_crosstab", "ZMAP 细胞类型对照", "把文件原有的细胞类型和 ZMAP 预测的细胞类型交叉对比，给出表格、热图和一致性（ARI、NMI）。",
         "对比 ZMAP 的细胞类型和原有的 celltype", "compare my cell types with the ZMAP predictions",
         title_en="Cell types vs ZMAP", summary_en="Cross-tabulate the file's own cell types against the ZMAP-predicted ones: a table, a heatmap and agreement scores (ARI, NMI).",
         cue="对比 ZMAP 预测的细胞类型和原有的 celltype", cue_en="compare my existing cell types with the ZMAP predicted cell types",
         action="celltype_crosstab", examples=(
             "对比 ZMAP 的细胞类型和原有的 celltype", "原来的注释和 ZMAP 预测的一致吗", "画一个细胞类型的交叉表",
             "ZMAP 预测和我的 cluster 的对应关系", "细胞类型对照热图", "我的 celltype 分别被 ZMAP 叫成什么",
             "两套注释的混淆矩阵",
             "compare my cell types with the ZMAP predictions", "crosstab of my annotation vs ZMAP", "confusion matrix of cell types",
             "how do my clusters map to ZMAP cell types", "heatmap of existing labels against predicted labels",
             "agreement between my annotation and ZMAP")),
    Card("batch_effect", "批次效应评估（scIB）", "在 C4 上用 scib-metrics 评估批次效应：iLISI、kBET、graph connectivity、PCR 等批次指标，cLISI、NMI/ARI 等生物信号保留指标，以及批次标签解释的方差。",
         "评估一下这份数据的批次效应", "evaluate the batch effect with scIB", title_en="Batch-effect evaluation (scIB)",
         summary_en="Evaluate the batch effect on C4 with scib-metrics: iLISI, kBET, graph connectivity, PCR and other batch metrics, cLISI, NMI/ARI and other bio-conservation metrics, and the variance explained by batch.",
         cue="批次效应", cue_en="batch effect", action="batch_effect", upload=True, c4=True, examples=(
             "评估一下这份数据的批次效应", "批次效应严重吗", "用 scib 算 iLISI 和 kBET", "harmony 去批次的效果怎么样",
             "样本之间有没有批次效应", "去批次的效果好不好", "不同批次混得均匀吗", "批次解释了多少方差",
             "evaluate the batch effect with scIB", "how strong is the batch effect", "compute iLISI and kBET",
             "did harmony remove the batch effect", "are the samples well mixed", "benchmark batch correction",
             "how much variance does batch explain")),
    Card("batch_correction", "去除批次效应（Harmony / Scanorama / scVI）", "在 C4 上用 Harmony、Scanorama 或 scVI 去除批次效应，先和你确认方法、批次列和参数，校正后的嵌入和由它画的 UMAP 另存为新文件。",
         "帮我去除批次效应", "remove the batch effect with harmony", title_en="Batch-effect removal (Harmony / Scanorama / scVI)",
         summary_en="Remove the batch effect on C4 with Harmony, Scanorama or scVI, after confirming the method, batch column and parameters; the corrected embedding and a UMAP from it are saved as a new file.",
         cue="去除批次效应", cue_en="remove the batch effect", action="batch_correction", upload=True, c4=True, examples=(
             "帮我去除批次效应", "用 harmony 去批次", "校正一下样本之间的批次", "把批次效应去掉", "把样本间的批次差异去掉",
             "做一下批次校正", "消除批次影响", "用 harmony 校正 sample 之间的差异", "用 scVI 去除批次效应", "用 scanorama 整合样本",
             "remove the batch effect with harmony", "correct for batch", "run harmony on my data", "integrate the samples",
             "batch correction please", "get rid of the sample effect", "regress out the batch", "run scvi to remove the batch effect",
             "correct the batches with scanorama")),
    Card("zmap_markers", "ZMAP marker 基因", "从 ZMAP 跨研究共识 marker 表查某个细胞类型或组织的 marker，推荐优先研究的基因，并给出和相近类型区分的基因。",
         "PSM 有哪些 marker", "what are the markers of the notochord", title_en="ZMAP marker genes",
         summary_en="Look up a cell type's or tissue's markers in the ZMAP cross-study consensus table, with the genes to study first and genes that tell it apart from similar types.",
         cue="marker", cue_en="marker", action="zmap_markers", upload=False, examples=(
             "PSM 有哪些 marker", "研究神经嵴应该关注哪些基因", "我想研究脊索，该专注于哪个基因", "尾芽的标记基因",
             "哪些基因最能代表近轴中胚层", "体节和 PSM 怎么区分", "tbx6 是哪个细胞类型的 marker", "ZMAP 里每个细胞类型的 marker",
             "心肌的特异性基因", "研究红细胞该看哪些基因", "肝细胞的标志基因", "列出晶状体的特征基因", "神经元有哪些标记物",
             "what are the markers of the notochord", "which genes should I study for neural crest", "marker genes of tailbud",
             "key genes for presomitic mesoderm", "which cell type is myod1 a marker of", "how do I tell slow muscle from fast muscle",
             "signature genes of the hatching gland", "what should I focus on to study adaxial cells")),
    Card("help", "使用说明", "介绍这里能做什么，以及每件事可以怎么说。", "你能做什么", "what can you do",
         action="help", title_en='Help', summary_en='What this tool can do and how to ask for it.', upload=False, examples=(
             "你好", "您好", "哈喽", "你能做什么", "怎么用", "有哪些功能", "帮助", "使用指南", "嗨", "这个工具能干嘛",
             "hello", "hi", "what can you do", "how do I use this", "help", "what are your features", "hey there")),
    # Decoys: the rules answer these; a match only says "not one of the actions".
    Card("zmap_expression", "ZMAP 里的基因表达", "查一个基因在 ZMAP 参考图谱里的表达和细胞类型分布。",
         "cdx4 在 ZMAP 里哪里表达", "where is cdx4 expressed in ZMAP", title_en='Gene expression in ZMAP', summary_en="Look up a gene's expression and cell-type distribution in the ZMAP reference atlas.", upload=False, examples=(
             "cdx4 在 ZMAP 里哪里表达", "tbx6 在哪些细胞类型里高表达", "看一下 elavl3 在 14 hpf 的表达", "画 cdx4 的 ZMAP UMAP",
             "where is cdx4 expressed in ZMAP", "which cell types express tbx6", "expression of sox10 in the atlas",
             "show the ZMAP umap for myod1")),
    Card("chitchat", "闲聊", "和分析无关的话。", "谢谢", "thanks", title_en='Small talk', summary_en='Things unrelated to the analysis.', action="chitchat", upload=False, examples=(
             "谢谢", "好的", "不客气", "今天天气不错", "讲个笑话", "再见", "明白了", "辛苦了",
             "thanks", "ok", "thank you", "bye", "tell me a joke", "nice", "got it", "cool")),
    Card("metadata", "统计和查询", "统计细胞、基因、分组，列出列和取值，查某列有没有。",
         "每个样本有多少细胞", "how many cells per sample", title_en='Counts and lookups', summary_en='Count cells, genes and groups, list columns and values, check whether something is in the file.', examples=(
             "这个文件有多少细胞", "每个样本有多少细胞", "有哪些列", "condition 有哪些取值", "有没有双细胞分数",
             "RA 组有多少个双细胞", "n_genes 的中位数是多少", "高变基因有多少个",
             "how many cells are there", "how many cells per sample", "list the columns", "what values does condition have",
             "is there a doublet score", "median n_genes per sample", "这是什么物种", "which species is this dataset",
             "这个文件是哪个发育阶段的")),
)

# How each card is carried out: the zmap_dialog.ASK_STEPS step that answers its example sentences ("a|b" when
# either may, "router" for the ZMAP / C4 router after the steps), and the eval upload those sentences are tried on.
# `eval/run_eval.py --cases cards` checks every card against this, so a card and its code cannot drift apart.
STEPS = {
    "map_zmap": "mapping", "annotate_zmap": "annotate", "doublets": "doublets", "compute_embedding": "embedding",
    "plot_embedding": "embedding|upload_analysis", "differential_expression": "differential|upload_analysis",
    "compare_reference": "upload_analysis", "distribution": "router", "pca_permutation": "upload_analysis",
    "annotation_threshold": "upload_analysis", "gene_panels": "upload_analysis", "celltype_crosstab": "upload_analysis",
    "batch_effect": "batch", "batch_correction": "harmony", "pseudobulk_de": "differential", "preprocess": "preprocess", "literature": "literature", "qc_filter": "qc",
    "pathway_enrichment": "enrichment",
    "differential_abundance": "differential", "zmap_markers": "markers", "help": "help", "zmap_expression": "router",
    "chitchat": "thanks", "metadata": "router|file_lookup",
}
FIXTURES = {"annotation_threshold": "annotated", "celltype_crosstab": "annotated", "gene_panels": "annotated"}
CARDS = tuple(replace(card, step=STEPS.get(card.key, ""), fixture=FIXTURES.get(card.key, card.fixture)) for card in CARDS)
BY_KEY = {card.key: card for card in CARDS}
ACTIONS = tuple(card for card in CARDS if card.action)


def title(card):
    from zmap_i18n import current

    return card.title_en if current() == "en" else card.title


def summary(card):
    from zmap_i18n import current

    return card.summary_en if current() == "en" else card.summary


def say(card):
    from zmap_i18n import current

    return card.say_en if current() == "en" else card.say


def cue(card):
    from zmap_i18n import current

    return (card.cue_en if current() == "en" else card.cue) or say(card)


HELP_GROUPS = (   # (section, [(subgroup or None, [card keys])]) — the menu that 「hello」「你能做什么」 shows
    ("Data Processing", [
        ("质控与预处理", ["metadata", "distribution", "qc_filter", "doublets", "preprocess"]),
        ("降维与批次", ["plot_embedding", "compute_embedding", "pca_permutation", "batch_effect", "batch_correction"]),
        ("差异分析", ["differential_expression", "pseudobulk_de", "differential_abundance", "pathway_enrichment"]),
    ]),
    ("ZMAP search", [
        ("查 ZMAP 参考图谱", ["zmap_expression", "zmap_markers"]),
        ("用 ZMAP 注释你上传的数据", ["map_zmap", "annotate_zmap", "annotation_threshold", "celltype_crosstab",
                                     "compare_reference", "gene_panels"]),
    ]),
    ("Literature search", [(None, ["literature"])]),
)
SHORT = {    # one line per entry in the menu (the cards' own summaries are longer: they also feed the matcher)
    "metadata": "数细胞、基因和各组的数量，列出列名和取值",
    "distribution": "数值列的分布图，拖动阈值可以另存过滤后的文件",
    "qc_filter": "看基因数和 counts 的分布，拖动阈值去掉低质量的细胞和基因",
    "doublets": "用 Scrublet / scDblFinder 算双细胞分数",
    "preprocess": "确认原始 counts 所在的层，再做 normalize、log1p、HVG 和 scale",
    "plot_embedding": "画文件里已有的 UMAP 或 PCA，按列或基因着色",
    "compute_embedding": "重新计算 PCA 和 UMAP，先确认参数",
    "pca_permutation": "打乱基因后重做 PCA，看有几个主成分高于随机",
    "batch_effect": "用 scIB 指标评估批次效应",
    "batch_correction": "先确认方法、批次列和参数，再去除批次效应",
    "differential_expression": "两组细胞的 Wilcoxon 检验，或每组的 marker 基因",
    "pseudobulk_de": "有生物学重复时，按样本加总后比较两个条件",
    "differential_abundance": "比较两个条件之间细胞类型的比例",
    "pathway_enrichment": "KEGG、GO、Reactome 的 ORA 和 GSEA，可以用差异表达结果、一串基因或 ZMAP 的 marker",
    "zmap_expression": "一个基因在 ZMAP 哪些细胞类型里表达",
    "zmap_markers": "一个细胞类型或组织的跨研究共识 marker 基因",
    "map_zmap": "把你的数据投影到 ZMAP 的 UMAP 上",
    "annotate_zmap": "预测每个细胞的细胞类型、组织和发育时间",
    "annotation_threshold": "按预测概率拖动阈值，保留通过的细胞",
    "celltype_crosstab": "你自己的注释和 ZMAP 预测的交叉表、热图和一致性",
    "compare_reference": "同一个基因在你的数据和 ZMAP 里并排对比",
    "gene_panels": "在这份文件的 UMAP 上并排看基因",
    "literature": "搜论文，给出摘要原句、带出处的概括，和 ZMAP 对照，还能画研究之间的引用关系图",
}


def help_text():
    """The menu: three highlighted sections (## …), bold subgroups (### …), one bold title per entry, a short line,
    and the example in a lighter style ([[…]], drawn by index.html)."""
    from zmap_i18n import T

    by_key = {card.key: card for card in CARDS}
    lines = [T("这里可以做这些事：")]
    for section, groups in HELP_GROUPS:
        lines.append(f"## {section}")
        if section == "Data Processing":
            lines.append(T("先在「已上传的数据」里选中一份 h5ad 文件。"))
        for subgroup, keys in groups:
            if subgroup:
                lines.append(f"### {T(subgroup)}")
            for key in keys:
                card = by_key.get(key)
                if card is None:
                    continue
                lines.append(f"· **{title(card)}** — {T(SHORT[key])} [[{T('例如「{0}」', say(card))}]]")
    return "\n".join(lines)
