/* Page language for the local dialogue: Chinese text is the key, English is looked up here.
   Server replies pick their own language from the question; this file only covers the page itself. */
const ZmapLang = (() => {
  const EN = {
    // Page
    "ZMAP 对话": "ZMAP Dialogue",
    "打开 ZMAP 对话": "Open ZMAP Dialogue",
    "对话由本机 ZMAP 服务提供。": "The dialogue is served by the ZMAP service on this computer.",
    "打开本机对话": "Open the local dialogue",
    "如果本机服务还未启动，请在 Finder 里双击「启动 ZMAP 对话.command」。启动窗口会自动打开对话。":
      "If the local service isn't running yet, double-click \"启动 ZMAP 对话.command\" in Finder. The dialogue opens automatically.",
    "查 ZMAP 基因表达、看 UMAP，或发起 RNA–ATAC 分析。":
      "Look up ZMAP gene expression, view UMAPs, or start an RNA–ATAC analysis.",
    "对话": "Conversation",
    "你想做什么分析？": "What would you like to analyse?",
    "cdx4 在 ZMAP 参考图谱中哪里表达？": "Where is cdx4 expressed in the ZMAP reference atlas?",
    "画 cdx4 的 ZMAP UMAP": "Plot the ZMAP UMAP of cdx4",
    "看 elavl3 在神经嵴的轨迹": "Show the trajectory of elavl3 in neural crest",
    "做 sox19a 在神经嵴的基因报告": "Make a gene report for sox19a in neural crest",
    "ZMAP 表达分布": "ZMAP expression",
    "elavl3 轨迹": "elavl3 trajectory",
    "sox19a 报告": "sox19a report",
    "可以在输入框里按 Mac 的麦克风键或": "You can press the Mac microphone key or the ",
    "听写快捷键": "dictation shortcut",
    "，用说的输入需求。": " in the box to speak your request.",
    "发送": "Send",
    "上传数据": "Upload data",
    "支持 .h5ad、.rds 和 .rds.gz": "Accepts .h5ad, .rds and .rds.gz",
    "选择数据文件": "Choose a data file",
    "运行此计划": "Run this plan",
    "查状态": "Check status",
    "取结果": "Get result",
    "已上传的数据": "Uploaded data",
    "关闭": "Close",
    "上一页": "Previous page",
    "下一页": "Next page",
    "上一组列": "Previous columns",
    "下一组列": "Next columns",
    // Dynamic page text
    "已选上传文件 {0}": "Selected upload {0}",
    "删除 {0}": "Delete {0}",
    "删除 {0}？删除后不能恢复。": "Delete {0}? This cannot be undone.",
    "没能删除 {0}，请再试一次。": "Could not delete {0}; please try again.",
    "例如，obs 有哪些物种？cdx4 在 ZMAP 参考图谱中哪里表达？":
      "For example: which species are in obs? Where is cdx4 expressed in the ZMAP reference atlas?",
    "数据表格": "Data table",
    "查看表格（{0} 行）": "View table ({0} rows)",
    "按这一列排序": "Sort by this column",
    "{0} 以外的细胞：{1} 表达，平均 {2}": "Cells other than {0}: {1} express it, mean {2}",
    "{0}：{1} 的细胞表达（其他细胞 {2}），平均 {3}": "{0}: {1} of cells express it (other cells {2}), mean {3}",
    "{0}：{1} 篇提到这里（{2} 篇说有表达，{3} 篇研究了它在这里的作用，{4} 篇说没有表达）": "{0}: {1} papers name it ({2} say expressed, {3} study its role here, {4} say not expressed)",
    "文献": "Literature",
    "{0}：文献里提到这里的论文（{1} 篇说有表达，{2} 篇研究了它在这里的作用，{3} 篇说没有表达）": "{0}: papers naming it ({1} say expressed, {2} study its role here, {3} say not expressed)",
    "研究了作用": "studies its role",
    "其他所有细胞里 {0}% 表达，平均 {1}": "{0}% of all other cells express it, mean {1}",
    "其他细胞": "Other cells",
    "在 {0} / {1} 项 ZMAP 研究里被选为 marker{2}": "A marker in {0} / {1} ZMAP studies{2}",
    "，unique marker：只在这一类里是 marker": "; unique marker: a marker of this type only",
    "，common marker：在其他细胞类型里也是 marker": "; common marker: also a marker of other cell types",
    "按这些阈值另存为新的 h5ad（原文件不变）": "Save as a new h5ad with these thresholds (the original is unchanged)",
    "去掉（{0}）": "Removed ({0})",
    "保留（{0}）": "Kept ({0})",
    "保留 {0} / {1} 个细胞，约 {2} / {3} 个基因（基因按全部细胞计；保存时在保留的细胞上重新算）。": "Keeps {0} / {1} cells and about {2} / {3} genes (genes counted on all cells; recounted on the kept cells when saving).",
    "下限": "Minimum",
    "这张图没能取到，打开原文看图": "This figure could not be loaded; open the paper to see it",
    "图": "Figure",
    "展开图注": "Show the full legend",
    "收起图注": "Shorter legend",
    "许可：{0}": "Licence: {0}",
    "{0}–{1}：{2} 个{3}": "{0}–{1}: {2} {3}",
    "基因数": "Genes",
    "低于 {0}：{1} 个{2}（{3}%），中位数 {4}": "Below {0}: {1} {2} ({3}%); median {4}",
    "{0}：{1}% 的细胞表达，平均 {2}": "{0}: {1}% of cells express it, mean {2}",
    "点击看详情": "click for details",
    "点击看是哪几篇": "click to see which papers",
    "点击看注释": "click to see the annotations",
    "{0}：ZFIN 的注释来自 {1} 篇论文": "{0}: ZFIN annotations from {1} papers",
    "打开原图": "Open the original figure",
    "重叠 {0} · ": "overlap {0} · ",
    "{0} 个基因": "{0} genes",
    "点击看基因和链接": "click for the genes and links",
    "NES（正 = 在上调一侧富集）": "NES (positive = enriched among the up-regulated genes)",
    "KEGG 通路图（标出这些基因）": "KEGG map (these genes marked)",
    "重叠 {0} · gene ratio {1} · ": "overlap {0} · gene ratio {1} · ",
    "基因集 {0} 个基因": "gene set of {0} genes",
    "leading edge 基因（{0} 个）：": "Leading-edge genes ({0}):",
    "重叠的基因（{0} 个）：": "Overlapping genes ({0}):",
    "基因集里的基因": "genes of the set",
    "排序位置（左 = 上调）": "rank (left = up-regulated)",
    "相同的发现": "the same finding",
    "递进：在前一篇发现表达的地方研究作用": "follow-up: its role studied where the earlier paper found it expressed",
    "说法相反": "opposite findings",
    "只是引用": "citation only",
    "#{1} 引用了 #{0}": "#{1} cites #{0}",
    "#{0} 和 #{1}（没有互相引用）": "#{0} and #{1} (no citation between them)",
    "：{0}": ": {0}",
    "点击看原句和图": "click for the sentences and figures",
    "发表年份": "Year published",
    "和 #{0} 没有互相引用：{1}": "No citation with #{0}: {1}",
    "引用了 #{0}：{1}": "Cites #{0}: {1}",
    "被 #{0} 引用：{1}": "Cited by #{0}: {1}",
    "查不到这篇的参考文献，它引用了谁不知道。": "This paper's references could not be found, so what it cites is unknown.",
    "有表达": "expressed",
    "没有表达": "not expressed",
    "这次检索的论文里没有说到这里的句子。": "No sentence in this search's papers is about this place.",
    "{0}：ZFIN 的注释（来自 {1} 篇论文）": "{0}: ZFIN annotations (from {1} papers)",
    "ZFIN 在 ZMAP 的时间范围内没有这里的注释。": "ZFIN has no annotation of this place within ZMAP's time span.",
    "{0}：ZMAP 里 {1}% 的细胞表达，平均 {2}": "{0}: {1}% of ZMAP cells express it, mean {2}",
    "ZMAP：表达的细胞比例（%）": "ZMAP: cells expressing (%)",
    "显示全部 {0} 篇": "Show all {0} papers",
    "只显示前 {0} 篇": "Show only the first {0}",
    "按「{0}」排序": "Sort by {0}",
    "{0}–{1}，共 {2} 个时间点": "{0}–{1}, {2} time points",
    "时间点 {0}": "Time points {0}",
    "、": ", ",
    "产物 {0}": "Outputs {0}",
    "查看数据和来源": "View data and sources",
    "无法重新连接本地入口": "Could not reconnect to the local service",
    "正在上传…": "Uploading…",
    "上传未完成，请重试。": "The upload did not finish. Please try again.",
    "保存过滤后的文件时本机服务没有响应。": "The local service did not respond while saving the filtered file.",
    "正在读取…": "Loading…",
    "暂时无法打开这份数据的摘要。": "Could not open this dataset's summary right now.",
    "还没有上传的数据。": "No uploaded data yet.",
    "暂时无法读取已上传的数据。": "Could not read the uploaded data right now.",
    "obs · 细胞注释": "obs · cell annotations",
    "var · 特征注释": "var · feature annotations",
    "X · 主矩阵": "X · main matrix",
    "{0} · 唯一值": "{0} · unique values",
    "{0} · 匹配名单": "{0} · matching rows",
    "正在读取数据…": "Loading data…",
    "行 {0} / {1}　列 {2} / {3}": "Rows {0} / {1}   Columns {2} / {3}",
    "暂时无法预览这张表。": "Could not preview this table right now.",
    "无法读取 UMAP。请重试。": "Could not load the UMAP. Please try again.",
    "已重新连接。上一次的运行预览已过期，请重新预览后运行。":
      "Reconnected. The previous run preview has expired; please preview again before running.",
    "本机 ZMAP 服务未响应。可双击「启动 ZMAP 对话.command」重新打开对话。":
      "The local ZMAP service is not responding. Double-click \"启动 ZMAP 对话.command\" to reopen the dialogue.",
    "正在取 ZMAP 结果…": "Fetching the ZMAP result…",
    "正在查提交进度…": "Checking the submission…",
    "正在处理…": "Working…",
    "正在运行…": "Running…",
    "正在查状态…": "Checking status…",
    "正在取结果…": "Fetching result…",
    // Charts (visualizations.js)
    "图形": "Chart",
    "小提琴图": "Violin",
    "箱线图": "Box",
    "保留": "Keep",
    "≥ 阈值": "≥ threshold",
    "> 阈值": "> threshold",
    "≤ 阈值": "≤ threshold",
    "< 阈值": "< threshold",
    "阈值": "Threshold",
    "按阈值另存为新的 h5ad（原文件不变）": "Save as a new h5ad with this threshold (original unchanged)",
    "为保证流畅，图中画的是抽样后的数值；计数和保存使用全部数据。":
      "For smooth dragging the plot shows a sample of the values; counts and saving use all of the data.",
    "保留 {0} {1} {2}：保留 {3} 个{4}，去掉 {5} 个（{6}%）":
      "Keep {0} {1} {2}: keeps {3} {4}, removes {5} ({6}%)",
    "，其中 {0} 个缺失值也会去掉": ", including {0} missing values",
    "。计数针对整份文件的 {0} 个{1}": ". Counts are for all {0} {1} in the file",
    "。": ".",
    "会去掉全部数据": "Would remove everything",
    "不会去掉任何数据": "Would remove nothing",
    "正在保存…": "Saving…",
    "阈值 {0}": "Threshold {0}",
    "细胞": "cells",
    "基因": "genes",
    "基因特征": "gene features",
    "发育时间": "Stage",
    "全部时间点": "All time points",
    "细胞类型": "Cell type",
    "全部细胞类型": "All cell types",
    "组织（Tissue）": "Tissue",
    "细胞类型（Cell Type）": "Cell type",
    "隐藏标注": "Hide labels",
    "图上标注": "Labels",
    "RNA 表达量<br>log(TPM)": "RNA expression<br>log(TPM)",
    " 已标注 {0} 个类别。放大可查看局部的更多标注。": " {0} categories labelled. Zoom in to see more labels.",
    "显示 {0} 个细胞 · 官网原配色。": "Showing {0} cells · original website colours.",
    " 当前浏览器抽样显示所选 {0} 个细胞。": " This browser shows a sample of the {0} selected cells.",
    "所选时间和细胞类型没有交集。": "No cells match the selected stage and cell type.",
    "组织 {0} · ": "Tissue {0} · ",
    "细胞类型 {0} · {1} hpf · RNA 表达量（官网显示值）{2}": "Cell type {0} · {1} hpf · RNA expression (website display value) {2}",
    "打开官网原图": "Open the original website figure",
    "{0} 的 ZMAP 官网气泡图": "ZMAP website dot plot of {0}",
    "官网原图暂未加载。": "The website figure has not loaded yet.",
    "发育时间（hpf）": "Stage (hpf)",
    "图中显示汇总排名靠前的 {0} 个细胞类型。": "Showing the top {0} cell types.",
    " 个细胞": " cells",
    "想用哪种图查看？": "Which chart would you like?",
    "正在加载图表…": "Loading chart…",
    "请重新选择图表。": "Please choose the chart again.",
    "图表加载失败，可以重试。": "The chart failed to load. You can try again.",
    "log2 倍数变化（{0} / {1}）": "log2 fold change ({0} / {1})",
    "不显著": "Not significant",
    "{0} 中较低（{1}）": "Lower in {0} ({1})",
    "{0} 中较高（{1}）": "Higher in {0} ({1})",
    "纳入概率 {0}": "inclusion probability {0}",
    "低于阈值（{0}）": "Below the threshold ({0})",
    "虚线为 |log2FC| {0}；彩色点为 FDR < {1} 的基因，标出变化最大的几个。":
      "Dotted lines mark |log2FC| {0}; coloured points are genes at FDR < {1}, the largest changes labelled.",
    "{0} · {1}<br>表达比例 {2}<br>平均 {3}": "{0} · {1}<br>expressing {2}<br>mean {3}",
    "平均": "Mean",
    "点的大小是表达该基因的细胞比例，颜色是平均表达（{0}）。": "Dot size is the share of cells expressing the gene; colour is the mean expression ({0}).",
    "纵轴是表达值（{0}）；{1}。": "The y axis is the expression ({0}); {1}.",
    "标出离散度最高的几个高变基因。": "The most dispersed highly variable genes are labelled.",
    "其他基因（{0}）": "Other genes ({0})",
    "高变基因（{0}）": "Highly variable genes ({0})",
    "空间 FDR {0}": "spatial FDR {0}",
    "每个点是一个邻域；深色为空间 FDR < 0.1（橙色变多，蓝色变少）。":
      "Each point is a neighbourhood; dark = spatial FDR < 0.1 (orange up, blue down).",
    "倍数变化": "fold change",
    "虚线为 FDR {0} 和 |log2FC| {1}；标出两侧最显著的各 8 个基因。":
      "Dotted lines mark FDR {0} and |log2FC| {1}; the 8 most significant genes on each side are labelled. ",
    "y 轴超过 {0} 的点画在顶部。": "Points above {0} on the y axis are drawn at the top.",
    "左：上传数据各细胞类型的平均表达（悬停可看检出比例和细胞数）；右：ZMAP 参考图谱。两边单位不同，按相对高低比较。":
      "Left: mean expression per cell type in your upload (hover for detection rate and cell count); right: the ZMAP reference atlas. The units differ, so compare relative levels.",
    "检出": "Detected",
    "颜色": "Colour",
    "无": "None",
    "低于阈值": "Below threshold",
    "选中一份上传数据，或直接提问。": "Select an uploaded file, or just ask.",
    "按行比例（原有类型里的占比）": "Row share (within your cell type)",
    "按列比例（ZMAP 类型里的占比）": "Column share (within the ZMAP type)",
    "细胞数": "Cells",
    "显示 unassigned": "Show unassigned",
    "悬停可看细胞数和比例；颜色深表示这一行（或列）的细胞大多落在这里。": "Hover for counts and shares; a dark cell means most of that row (or column) falls there.",
    "{0} → {1}<br>{2} 个细胞 · 行内 {3}% · 列内 {4}%": "{0} → {1}<br>{2} cells · {3}% of row · {4}% of column",
    "方差比例": "Share of variance",
    "累计": "Cumulative",
    "前 %{x} 个累计 %{y:.1%}": "First %{x}: %{y:.1%} cumulative",
    "解释的方差比例": "Share of variance explained",
    "前 {0} 个 PC 高于置换平均": "First {0} PCs above the permutation mean",
    "灰色带是置换的平均值到 95% 分位数；蓝点高于平均值的 PC 计入。置换 {0} 次。": "Grey band: permutation mean to 95th percentile; blue points are PCs above the mean. {0} permutations.",
    "置换平均（灰带到 95% 分位）": "Permutation mean (band to 95th percentile)",
    "观测": "Observed",
    "{0} 个基因面板，存在本机（不改动 h5ad）。": "{0} gene panels, kept on this computer (the h5ad is not changed).",
    "{0}/{1} 检出": "{0}/{1} detected",
    "和 ZMAP 对比": "Compare with ZMAP",
    "删掉这个面板": "Delete this panel",
    "把我的数据和 ZMAP 里 {0} 的表达对比一下": "compare {0} between my data and ZMAP",
    "这里无法加载 ZMAP UMAP。": "The ZMAP UMAP cannot be loaded here.",
    "正在加载 ZMAP UMAP…": "Loading the ZMAP UMAP…",
    "ZMAP UMAP 加载失败。": "The ZMAP UMAP failed to load.",
    "本机服务没有完成这个操作。": "The local service did not complete this.",
    "答得不对": "Wrong answer",
    "接着：": "Following up: ",
    "这是新问题": "This is a new question",
    "按新问题重新回答…": "Answering again as a new question…",
    "哪里不对？应该怎么答？（可不填）": "What was wrong? What should it say? (optional)",
    "记下": "Save",
    "已记下，谢谢。之后会用来改进。": "Saved, thanks. It will be used to improve the answers.",
    "没有记下，请再试一次。": "Not saved; please try again.",
    "本机服务没有响应。": "The local service did not respond.",
    "达到阈值的细胞分属 {0} 个细胞类型；最多的是 {1}。": "Cells passing the threshold span {0} cell types; the largest are {1}.",
    "每格是一组参数算出的 UMAP；颜色在上方统一切换。": "Each panel is the UMAP of one parameter set; the colouring above applies to all.",
    "点击图例可以隐藏或单独显示某一类；可以在上方换颜色。": "Click a legend entry to hide it (double-click to show only it); change the colouring above.",
    "Spearman 相关 {0}。": "Spearman correlation {0}. ",
    "预测细胞类型": "Predicted cell type",
    "预测置信度": "Prediction confidence",
    "ZMAP 参考": "ZMAP reference",
    "你的数据": "Your data",
    "批次校正": "Batch correction",
    "生物信号保留": "Bio conservation",
    "汇总": "Aggregate",
    "总分": "Total",
    "批次": "Batch",
    "生物": "Bio",
    "得分": "score",
    "批次解释方差": "Batch variance",
    "分数": "Score",
    "批次标签解释了 {0} 的方差": "batch labels explain {0} of the variance",
    "分数 0–1，越高越好（点越大越深）。最右一列是批次标签在这个嵌入里解释的方差，越低说明批次效应越弱。":
      "Scores 0–1, higher is better (bigger, darker dots). The last column is the variance the batch labels explain in each embedding; lower means a weaker batch effect.",
    "取消选择，回答不再针对这份文件": "Deselect — answers will no longer use this file",
    "{0}：类内 {1}，类外 {2}，{3} 项研究支持，综合排名 {4}": "{0}: {1} inside, {2} outside, supported by {3} studies, overall rank {4}",
    "其他细胞中表达的比例": "Share of other cells expressing it",
    "表达该基因的细胞比例": "Share of cells expressing the gene",
    "★ = 建议优先研究。彩色点越大，这个基因在 ZMAP 里的平均表达越高（{0}–{1}）。第一行按钮在 ZMAP UMAP 上看这个基因，第二行在你选中的数据里看；也可以直接点图上的点。":
      "★ = study first. A bigger coloured dot = higher mean expression of the gene in ZMAP ({0}–{1}). The first row of buttons shows the gene on the ZMAP UMAP, the second in your selected data; you can also click a dot.",
    "，ZMAP 平均表达 {0}": ", mean expression in ZMAP {0}",
    "ZMAP：": "ZMAP:",
    "我的数据：": "My data:",
    "画 {0} 的 ZMAP UMAP": "show the ZMAP umap for {0}",
    "在 ZMAP UMAP 上看 {0}": "See {0} on the ZMAP UMAP",
    "在选中的上传数据的 UMAP 上看 {0}": "See {0} on the selected upload's UMAP",
    "画 {0} 的 UMAP": "plot {0} on the umap",
    "置信度": "Confidence",
    "点击图例可以隐藏或单独显示某个细胞类型。": "Click a legend entry to hide it; double-click to show only that cell type."
  };

  function stored() {
    try { return localStorage.getItem("zmap-lang"); } catch { return null; }
  }
  let language = stored() || ((navigator.language || "").toLowerCase().startsWith("zh") ? "zh" : "en");
  if (!["zh", "en"].includes(language)) language = "zh";

  function fill(template, args) {
    return args.length ? template.replace(/\{(\d+)\}/g, (match, i) => (i < args.length ? String(args[i]) : match)) : template;
  }

  function t(template, ...args) {
    return fill(language === "en" && template in EN ? EN[template] : template, args);
  }

  const originals = new WeakMap();
  const ATTRIBUTES = ["data-empty", "placeholder", "title", "aria-label", "data-example", "alt"];

  /* Translate the page's own markup. Originals are kept so switching back restores the Chinese. */
  function apply(root = document) {
    document.documentElement.lang = language === "en" ? "en" : "zh-CN";
    document.title = t("ZMAP 对话");
    const walker = document.createTreeWalker(root.body || root, NodeFilter.SHOW_TEXT);
    for (let node = walker.nextNode(); node; node = walker.nextNode()) {
      if (node.parentElement?.closest("[data-i18n-skip], #conversation, script, style")) continue;
      if (!originals.has(node)) {
        const text = node.nodeValue.trim();
        if (!(text in EN)) continue;
        originals.set(node, node.nodeValue);
      }
      const original = originals.get(node);
      const key = original.trim();
      node.nodeValue = original.replace(key, t(key));
    }
    for (const element of (root.body || root).querySelectorAll(ATTRIBUTES.map(a => `[${a}]`).join(","))) {
      if (element.closest("[data-i18n-skip]") || element.parentElement?.closest("#conversation")) continue;
      let saved = originals.get(element);
      if (!saved) {
        saved = {};
        for (const name of ATTRIBUTES) if (element.getAttribute(name) in EN) saved[name] = element.getAttribute(name);
        originals.set(element, saved);
      }
      for (const [name, value] of Object.entries(saved)) element.setAttribute(name, t(value));
    }
  }

  function set(next) {
    language = next === "en" ? "en" : "zh";
    try { localStorage.setItem("zmap-lang", language); } catch {}
    apply();
  }

  return {t, apply, set, get language() { return language; }, EN};
})();

window.ZmapLang = ZmapLang;
