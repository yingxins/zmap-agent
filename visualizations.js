/* Interactive views shared by the local dialogue and exported HTML. */
const ZmapPlots = (() => {
  /* Page language (ui_i18n.js); exported pages without it stay in Chinese. */
  const t = (template, ...args) => (window.ZmapLang ? window.ZmapLang.t(template, ...args)
    : template.replace(/\{(\d+)\}/g, (match, i) => (i < args.length ? String(args[i]) : match)));
  const ink = '#173445';
  const muted = '#536c78';
  const grid = '#e5eef0';
  const config = {responsive: true, displaylogo: false, scrollZoom: true,
    modeBarButtonsToRemove: ['select2d', 'lasso2d'], toImageButtonOptions: {scale: 2}};
  let library;

  function loadPlotly() {
    if (window.Plotly) return Promise.resolve(window.Plotly);
    if (!library) {
      library = new Promise((resolve, reject) => {
        const script = document.createElement('script');
        script.src = '/plotly.js';
        script.onload = () => resolve(window.Plotly);
        script.onerror = () => { library = undefined; reject(new Error('Plotly unavailable')); };
        document.head.appendChild(script);
      });
    }
    return library;
  }

  function element(name, text, className) {
    const node = document.createElement(name);
    if (text) node.textContent = text;
    if (className) node.className = className;
    return node;
  }

  function select(label, options) {
    const root = element('label', label);
    const menu = element('select');
    for (const [value, text] of options) {
      const option = element('option', text);
      option.value = value;
      menu.appendChild(option);
    }
    root.appendChild(menu);
    return {root, menu};
  }

  function layout(height) {
    return {height, margin: {t: 25, r: 72, b: 56, l: 53}, paper_bgcolor: '#fff', plot_bgcolor: '#fff',
      font: {family: 'system-ui, sans-serif', size: 13, color: ink}, hoverlabel: {bgcolor: '#fff'},
      xaxis: {gridcolor: grid, zeroline: false, tickcolor: grid},
      yaxis: {gridcolor: grid, zeroline: false, tickcolor: grid}};
  }

  function umapLabels(host, x, y, ids, names, indices) {
    // Use Plotly's rendered ranges so placement follows the equal-aspect view after zooming.
    const {xaxis, yaxis} = host._fullLayout || {};
    if (!xaxis || !yaxis) return {annotations: [], visible: 0};
    const width = xaxis._length, height = yaxis._length;
    const [left, right] = xaxis.range;
    const [bottom, top] = yaxis.range;
    if (!(width > 0 && height > 0 && right > left && top > bottom)) return {annotations: [], visible: 0};
    const gridSize = 32;
    const gridArea = gridSize * gridSize;
    const bins = new Uint32Array(names.length * gridArea);
    const first = new Int32Array(bins.length);
    const population = new Uint32Array(names.length);
    const peak = new Uint32Array(names.length);
    const anchor = new Int32Array(names.length).fill(-1);
    const cells = indices ? indices.length : x.length;
    for (let j = 0; j < cells; j++) {
      const i = indices ? indices[j] : j;
      const category = ids[i];
      if (x[i] < left || x[i] > right || y[i] < bottom || y[i] > top || names[category] === '未注释') continue;
      population[category]++;
      const col = Math.min(gridSize - 1, Math.floor((x[i] - left) / (right - left) * gridSize));
      const row = Math.min(gridSize - 1, Math.floor((y[i] - bottom) / (top - bottom) * gridSize));
      const bin = category * gridArea + row * gridSize + col;
      if (++bins[bin] === 1) first[bin] = i;
      if (bins[bin] > peak[category]) {
        peak[category] = bins[bin];
        anchor[category] = first[bin];
      }
    }

    const groups = Array.from(names.keys()).filter(i => population[i] > 0)
      .sort((a, b) => population[b] - population[a]);
    const context = document.createElement('canvas').getContext('2d');
    if (context) context.font = '11px system-ui, sans-serif';
    const boxes = [];
    const annotations = [];
    const offsets = [[0,-14], [0,14], [-26,-17], [26,-17], [-26,17], [26,17],
      [0,-31], [0,31], [-45,0], [45,0], [-48,-32], [48,-32], [-48,32], [48,32]];
    for (const group of groups) {
      const cell = anchor[group];
      const label = names[group].replace(/_/g, ' ');
      const labelWidth = (context ? context.measureText(label).width : label.length * 6) + 12;
      if (labelWidth + 8 > width || height < 24) continue;
      const px = (x[cell] - left) / (right - left) * width;
      const py = (top - y[cell]) / (top - bottom) * height;
      for (const [dx, dy] of offsets) {
        const cx = Math.max(labelWidth / 2 + 4, Math.min(width - labelWidth / 2 - 4, px + dx));
        const cy = Math.max(12, Math.min(height - 12, py + dy));
        if (boxes.some(box => Math.abs(box.x - cx) < (box.width + labelWidth) / 2 + 2
          && Math.abs(box.y - cy) < 19)) continue;
        boxes.push({x: cx, y: cy, width: labelWidth});
        const text = label.replaceAll('&','&amp;').replaceAll('<','&lt;').replaceAll('>','&gt;');
        annotations.push({x: x[cell], y: y[cell], xref: 'x', yref: 'y', text,
          ax: cx - px, ay: cy - py, axref: 'pixel', ayref: 'pixel', showarrow: true,
          arrowhead: 0, arrowcolor: muted, arrowwidth: 0.8, standoff: 2, captureevents: false,
          bgcolor: 'rgba(255,255,255,0.92)', bordercolor: '#d5e4e7', borderwidth: 0.7, borderpad: 2,
          font: {family: 'system-ui, sans-serif', size: 11, color: ink}});
        break;
      }
    }
    return {annotations, visible: groups.length};
  }

  function decodeArray(encoded, ArrayType) {
    const binary = atob(encoded);
    const bytes = new Uint8Array(binary.length);
    for (let i = 0; i < bytes.length; i++) bytes[i] = binary.charCodeAt(i);
    return new ArrayType(bytes.buffer);
  }

  /* Box / violin plot of one numeric column with a draggable vertical threshold line.
     Counts below the plot always refer to the whole file, because saving filters the whole file. */
  function distribution(Plotly, host, controls, caption, chart, hooks) {
    const values = decodeArray(chart.values, Float32Array);
    const whole = chart.all_values ? decodeArray(chart.all_values, Float32Array) : values;
    const codes = chart.group_codes ? decodeArray(chart.group_codes, Uint16Array) : null;
    const groups = chart.groups || [];
    const unit = chart.unit;
    const shape = select(t('图形'), [['violin', t('小提琴图')], ['box', t('箱线图')]]);
    shape.menu.value = chart.plot;
    const keep = select(t('保留'), [['ge', t('≥ 阈值')], ['gt', t('> 阈值')], ['le', t('≤ 阈值')], ['lt', t('< 阈值')]]);
    keep.menu.value = chart.keep;
    const field = element('label', t('阈值'));
    const input = element('input');
    input.type = 'number';
    input.step = chart.integer ? '1' : 'any';
    field.appendChild(input);
    const save = element('button', t('按阈值另存为新的 h5ad（原文件不变）'));
    save.type = 'button';
    save.className = 'zmap-plot-action';
    controls.append(shape.root, keep.root, field);
    if (hooks.applyFilter) controls.append(save);
    const counts = element('p', '', 'zmap-plot-counts');
    caption.before(counts);
    if (chart.note) caption.before(element('p', chart.note, 'zmap-plot-note'));
    // A linked UMAP: cells whose value fails the threshold turn grey as the line moves (ZMAP prediction view).
    let linked = null;
    if (chart.linked) {
      const lx = decodeArray(chart.linked.x, Float32Array), ly = decodeArray(chart.linked.y, Float32Array);
      const lcodes = decodeArray(chart.linked.codes, Int16Array);
      const names = chart.linked.labels;
      const div = element('div', '', 'zmap-plot-linked');
      const heading = element('p', chart.linked.title, 'zmap-plot-reading');
      heading.classList.add('zmap-plot-linked');
      caption.before(heading, div);
      const summary = element('p', '', 'zmap-plot-linked zmap-plot-meta');
      caption.before(summary);
      // The same picture as 「投影到 ZMAP UMAP」: the ZMAP reference in light grey behind, your cells on top.
      const ref = chart.linked.background;
      const background = ref ? {type: 'scattergl', mode: 'markers', name: t('ZMAP 参考'),
        x: decodeArray(ref.x, Float32Array), y: decodeArray(ref.y, Float32Array),
        marker: {color: '#d5dde0', size: 2.5}, hoverinfo: 'text', showlegend: true,
        text: Array.from(decodeArray(ref.codes, Int16Array), code => (code >= 0 ? ref.names[code] : ''))} : null;
      const size2 = layout(ref ? 560 : 420);
      size2.margin = {l: 10, r: 10, t: 10, b: 10};
      size2.xaxis = {visible: false, scaleanchor: 'y'};
      size2.yaxis = {visible: false};
      size2.showlegend = true;
      size2.legend = {font: {size: 11}, itemsizing: 'constant'};
      size2.dragmode = 'pan';
      let pending = null;
      linked = {
        update(test) {
          if (pending) cancelAnimationFrame(pending);
          pending = requestAnimationFrame(() => {
            pending = null;
            const kept = new Map();
            const grey = {x: [], y: []};
            const byLabel = new Map();
            for (let i = 0; i < lx.length; i++) {
              if (!Number.isFinite(lx[i])) continue;
              if (!test(whole[i])) { grey.x.push(lx[i]); grey.y.push(ly[i]); continue; }
              const code = lcodes[i];
              if (!byLabel.has(code)) byLabel.set(code, {x: [], y: []});
              byLabel.get(code).x.push(lx[i]); byLabel.get(code).y.push(ly[i]);
              kept.set(names[code], (kept.get(names[code]) || 0) + 1);
            }
            // below the threshold: darker than the reference, so they stay visible on top of it
            const traces = [...(background ? [background] : []),
              {type: 'scattergl', mode: 'markers', name: t('低于阈值（{0}）', grey.x.length.toLocaleString()), x: grey.x, y: grey.y,
               marker: {color: background ? '#7f9197' : '#d0d6d8', size: background ? 4 : 4}, hoverinfo: 'skip'}];
            [...byLabel.keys()].sort((a, b) => byLabel.get(b).x.length - byLabel.get(a).x.length).forEach(code => {
              const n = byLabel.get(code).x.length;
              traces.push({type: 'scattergl', mode: 'markers', name: `${names[code]} (${n.toLocaleString()})`,
                           x: byLabel.get(code).x, y: byLabel.get(code).y,
                           marker: {color: labelColour(names[code], code), size: 5, opacity: 0.9},
                           hovertemplate: names[code] + '<extra></extra>'});
            });
            const top = [...kept.entries()].sort((a, b) => b[1] - a[1]).slice(0, 5)
              .map(([name, n]) => `${name} ${n.toLocaleString()}`).join(' · ');
            summary.textContent = t('达到阈值的细胞分属 {0} 个细胞类型；最多的是 {1}。', kept.size.toLocaleString(), top || t('无'));
            Plotly.react(div, traces, size2, config);
          });
        },
      };
    }
    caption.textContent = chart.sampled ? t('为保证流畅，图中画的是抽样后的数值；计数和保存使用全部数据。') : '';
    const finite = whole.filter(Number.isFinite);
    const missing = whole.length - finite.length;
    let low = Infinity, high = -Infinity;          // no spread: columns can hold hundreds of thousands of values
    for (const value of finite) { if (value < low) low = value; if (value > high) high = value; }
    let threshold = chart.integer ? Math.round(chart.threshold) : chart.threshold;
    const round = value => chart.integer ? Math.round(value) : Number(value.toPrecision(4));
    const fmt = value => chart.integer ? value.toLocaleString() : value.toLocaleString(undefined, {maximumSignificantDigits: 4});
    const passes = {ge: v => v >= threshold, gt: v => v > threshold, le: v => v <= threshold, lt: v => v < threshold};
    const symbol = {ge: '≥', gt: '>', le: '≤', lt: '<'};

    function describe() {
      let kept = 0;
      const test = passes[keep.menu.value];
      for (const value of finite) if (test(value)) kept += 1;
      const removed = whole.length - kept;
      const share = whole.length ? (100 * removed / whole.length).toFixed(1) : '0';
      counts.textContent = t('保留 {0} {1} {2}：保留 {3} 个{4}，去掉 {5} 个（{6}%）', chart.column, symbol[keep.menu.value],
          fmt(threshold), kept.toLocaleString(), t(unit), removed.toLocaleString(), share)
        + (missing ? t('，其中 {0} 个缺失值也会去掉', missing.toLocaleString()) : '')
        + (chart.filtered ? t('。计数针对整份文件的 {0} 个{1}', whole.length.toLocaleString(), t(unit)) : '') + t('。');
      save.disabled = kept === 0 || removed === 0;
      if (linked) linked.update(passes[keep.menu.value]);
      save.title = save.disabled ? (kept === 0 ? t('会去掉全部数据') : t('不会去掉任何数据')) : '';
      input.value = threshold;
    }

    function traces() {
      const kind = shape.menu.value;
      const style = kind === 'violin'
        ? {type: 'violin', orientation: 'h', points: false, spanmode: 'hard', box: {visible: true, width: 0.15},
           meanline: {visible: false}, line: {color: '#2f6f8f', width: 1.2}, fillcolor: 'rgba(47,111,143,.25)', width: 0.8}
        : {type: 'box', orientation: 'h', boxpoints: values.length <= 3000 ? 'outliers' : false,
           line: {color: '#2f6f8f'}, fillcolor: 'rgba(47,111,143,.25)', marker: {size: 3, color: '#2f6f8f'}};
      if (!codes) return [{...style, x: Array.from(values), name: chart.column, hoverinfo: 'x'}];
      return groups.map((label, index) => ({...style, name: label, hoverinfo: 'x',
        x: Array.from(values.filter((_, i) => codes[i] === index))}));
    }

    const pad = (high - low || Math.abs(high) || 1) * 0.04;
    const range = [low - pad, high + pad];
    function line() {
      // shapes[0] is the draggable threshold; shapes[1] greys out the side that would be removed.
      const removedBelow = keep.menu.value === 'ge' || keep.menu.value === 'gt';
      return [{type: 'line', xref: 'x', yref: 'paper', x0: threshold, x1: threshold, y0: 0, y1: 1,
               line: {color: '#c2410c', width: 3}, editable: true},
              {type: 'rect', xref: 'x', yref: 'paper', y0: 0, y1: 1, layer: 'below', editable: false,
               x0: removedBelow ? range[0] : threshold, x1: removedBelow ? threshold : range[1],
               fillcolor: 'rgba(120,120,120,.13)', line: {width: 0}}];
    }
    function label() {
      return [{xref: 'x', yref: 'paper', x: threshold, y: 1, yanchor: 'bottom', showarrow: false,
               text: t('阈值 {0}', fmt(threshold)), font: {color: '#c2410c', size: 12}, bgcolor: 'rgba(255,255,255,.85)'}];
    }

    const size = layout(Math.max(230, 110 + 46 * Math.max(1, groups.length)));
    size.margin = {...size.margin, t: 34, l: 40};
    size.showlegend = false;
    size.xaxis = {...size.xaxis, title: {text: chart.column}, zeroline: false, range, autorange: false};
    size.yaxis = {...size.yaxis, automargin: true, showticklabels: Boolean(codes)};
    size.dragmode = 'pan';
    size.shapes = line();
    size.annotations = label();
    const settings = {...config, edits: {shapePosition: true}};

    let syncing = false;
    function setThreshold(value, redraw = true) {
      if (!Number.isFinite(value)) return;
      threshold = round(Math.min(Math.max(value, low), high));
      describe();
      if (!redraw) return Promise.resolve();
      syncing = true;
      return Plotly.relayout(host, {shapes: line(), annotations: label()}).finally(() => { syncing = false; });
    }

    function draw() {
      return Plotly.react(host, traces(), {...size, shapes: line(), annotations: label()}, settings);
    }

    return draw().then(() => {
      describe();
      host.on('plotly_relayout', event => {
        if (syncing) return;
        const moved = event['shapes[0].x0'] ?? event['shapes[0].x1'] ?? event.shapes?.[0]?.x0;
        if (moved === undefined) return;
        // Snap back to a full-height vertical line at the dragged position.
        setThreshold(Number(moved));
      });
      shape.menu.addEventListener('change', draw);
      keep.menu.addEventListener('change', () => setThreshold(threshold));
      input.addEventListener('change', () => setThreshold(Number(input.value)));
      save.addEventListener('click', async () => {
        save.disabled = true;
        const original = save.textContent;
        save.textContent = t('正在保存…');
        try {
          await hooks.applyFilter({upload_id: chart.upload_id, table: chart.table, column: chart.column,
                                   op: keep.menu.value, threshold});
        } finally {
          save.textContent = original;
          describe();
        }
      });
      // For automated checks and the keyboard: the current state, and a way to move the line.
      host.zmapThreshold = {get: () => ({threshold, keep: keep.menu.value, text: counts.textContent}), set: setThreshold};
    });
  }

  function umap(Plotly, host, controls, caption, chart) {
    function decode(encoded, ArrayType) {
      const binary = atob(encoded);
      const bytes = new Uint8Array(binary.length);
      for (let i = 0; i < bytes.length; i++) bytes[i] = binary.charCodeAt(i);
      return new ArrayType(bytes.buffer);
    }
    const x = decode(chart.columns.x, Float32Array);
    const y = decode(chart.columns.y, Float32Array);
    const timeIds = decode(chart.columns.time, Uint8Array);
    const typeIds = decode(chart.columns.type, Uint8Array);
    const tissueIds = chart.columns.tissue ? decode(chart.columns.tissue, Uint8Array) : null;
    const levels = decode(chart.columns.color, Uint8Array);
    // the rest of ZMAP in grey: cells outside the server's selection (a cell type or stage asked for) and, when the
    // menus narrow the view, the cells they leave out — as on the threshold view
    const restX = chart.background ? decode(chart.background.x, Float32Array) : null;
    const restY = chart.background ? decode(chart.background.y, Float32Array) : null;
    const uniqueTimes = [...new Set(timeIds)].sort((a, b) => a - b);
    const uniqueTypes = [...new Set(typeIds)].sort((a, b) => a - b);
    const stage = select(t('发育时间'), [['', t('全部时间点')], ...uniqueTimes.map(i => [i, `${chart.timepoints[i]} hpf`])]);
    const type = select(t('细胞类型'), [['', t('全部细胞类型')], ...uniqueTypes.map(i => [i, chart.cell_types[i]])]);
    const labelModes = tissueIds ? [['tissue', t('组织（Tissue）')]] : [];
    labelModes.push(['type', t('细胞类型（Cell Type）')], ['none', t('隐藏标注')]);
    const labels = select(t('图上标注'), labelModes);
    controls.append(stage.root, type.root, labels.root);
    const size = layout(480);
    size.margin = {l: 18, r: 60, t: 23, b: 16};
    size.dragmode = 'pan';
    const [low, high] = chart.extent;
    size.xaxis = {visible: false, range: [low[0] - 0.2, high[0] + 0.2]};
    size.yaxis = {visible: false, range: [low[1] - 0.2, high[1] + 0.2], scaleanchor: 'x', scaleratio: 1};
    const scale = chart.palette.map((color, i) => [i / (chart.palette.length - 1), color]);
    const [minimum, maximum] = chart.bounds;
    const ticks = [0, 0.25, 0.5, 0.75, 1];
    const colorbar = {title: {text: t('RNA 表达量<br>log(TPM)'), side: 'right'}, thickness: 10, len: 0.63,
      outlinewidth: 0, tickvals: ticks.map(x => x * 255),
      ticktext: ticks.map(x => Number((minimum + x * (maximum - minimum)).toFixed(2)).toString())};
    let useGL = true;
    let indices = null;
    let status = '';
    let labelNote = '';
    let drawVersion = 0;

    function refreshLabels() {
      const mode = labels.menu.value;
      const names = mode === 'tissue' ? chart.tissues : chart.cell_types;
      const ids = mode === 'tissue' ? tissueIds : typeIds;
      const {annotations, visible} = mode === 'none' ? {annotations: [], visible: 0}
        : umapLabels(host, x, y, ids, names, indices);
      labelNote = annotations.length < visible
        ? t(' 已标注 {0} 个类别。放大可查看局部的更多标注。', annotations.length) : '';
      caption.textContent = status + labelNote;
      return Plotly.relayout(host, {annotations});
    }

    function draw() {
      const version = ++drawVersion;
      const hour = stage.menu.value;
      const label = type.menu.value;
      indices = null;
      if (hour !== '' || label !== '' || !useGL) {
        indices = [];
        const time = Number(hour), cellType = Number(label);
        for (let i = 0; i < x.length; i++) {
          if ((hour === '' || timeIds[i] === time) && (label === '' || typeIds[i] === cellType)) indices.push(i);
        }
      }
      const count = indices ? indices.length : x.length;
      if (!useGL && count > 6_000) {
        const stride = Math.ceil(count / 6_000);
        indices = indices.filter((_, i) => i % stride === 0);
      }
      const pick = values => indices ? values.constructor.from(indices, i => values[i]) : values;
      status = t('显示 {0} 个细胞 · 官网原配色。', (indices ? indices.length : count).toLocaleString());
      if (indices && indices.length < count) status += t(' 当前浏览器抽样显示所选 {0} 个细胞。', count.toLocaleString());
      if (!count) status = t('所选时间和细胞类型没有交集。');
      caption.textContent = status;
      const trace = {type: useGL ? 'scattergl' : 'scatter', mode: 'markers', x: pick(x), y: pick(y),
        marker: {color: pick(levels), size: count > 150_000 ? 2 : 3, colorscale: scale,
          cmin: 0, cmax: 255, showscale: count > 0, colorbar}, hoverinfo: 'none', showlegend: false};
      const grey = [];
      const greyTrace = (gx, gy, name) => ({type: useGL ? 'scattergl' : 'scatter', mode: 'markers', x: gx, y: gy, name,
        marker: {color: '#d5dde0', size: 2.5}, hoverinfo: 'skip', showlegend: false});
      if (useGL && restX) grey.push(greyTrace(restX, restY, t('ZMAP 参考')));
      if (useGL && (hour !== '' || label !== '')) grey.push(greyTrace(x, y, t('ZMAP 参考')));
      return Plotly.react(host, [...grey, trace], size, config).then(() => {
        if (version === drawVersion) return refreshLabels();
      }, error => {
        if (!useGL) throw error;
        useGL = false;
        return draw();
      });
    }
    stage.menu.addEventListener('change', draw);
    type.menu.addEventListener('change', draw);
    return draw().then(() => {
      labels.menu.addEventListener('change', refreshLabels);
      host.on('plotly_relayout', changes => {
        if (Object.keys(changes).some(key => key === 'autosize' || /^(xaxis|yaxis)\.(range|autorange)/.test(key))) {
          refreshLabels();
        }
      });
      host.on('plotly_hover', event => {
        const point = event.points[0];
        if (!point) return;
        if (point.curveNumber !== host.data.length - 1) return;      // a grey reference point
        const index = indices ? indices[point.pointNumber] : point.pointNumber;
        const grade = minimum + levels[index] / 255 * (maximum - minimum);
        const tissue = tissueIds ? t('组织 {0} · ', chart.tissues[tissueIds[index]]) : '';
        caption.textContent = tissue + t('细胞类型 {0} · {1} hpf · RNA 表达量（官网显示值）{2}', chart.cell_types[typeIds[index]], chart.timepoints[timeIds[index]], grade.toFixed(1)) + ' log(TPM)';
      });
      host.on('plotly_unhover', () => { caption.textContent = status + labelNote; });
    });
  }

  function official(host, caption, chart) {
    const link = element('a', t('打开官网原图'));
    link.href = chart.image_url;
    link.target = '_blank';
    link.rel = 'noopener noreferrer';
    const image = element('img', '', 'zmap-official-image');
    image.src = chart.image_url;
    image.alt = t('{0} 的 ZMAP 官网气泡图', chart.symbol);
    caption.textContent = '';
    image.addEventListener('error', () => {
      image.hidden = true;
      caption.textContent = t('官网原图暂未加载。');
    });
    host.append(image, link);
  }

  function grouped(Plotly, host, caption, chart) {
    const size = layout(Math.max(345, chart.types.length * 36 + 100));
    size.margin.l = 135;
    size.yaxis = {automargin: true, autorange: 'reversed', categoryorder: 'array', categoryarray: chart.types,
      showgrid: false, zeroline: false};
    size.xaxis.title = {text: t('发育时间（hpf）')};
    const rows = chart.values;
    const marker = {size: rows.map(row => 4 + 17 * Math.sqrt(row[2] / 100)),
      color: rows.map(row => row[3]), cmin: 0,
      cmax: Math.max(0.1, ...rows.map(row => row[3])), colorscale: 'Viridis',
      showscale: true, line: {width: 0.7, color: '#e5eef0'},
      colorbar: {title: {text: chart.mean_label, side: 'right'}, thickness: 10,
        outlinewidth: 0, len: 0.75}};
    caption.textContent = t('图中显示汇总排名靠前的 {0} 个细胞类型。', chart.types.length);
    return Plotly.react(host, [{type: 'scatter', mode: 'markers', x: rows.map(row => row[0]),
      y: rows.map(row => row[1]), marker, customdata: rows.map(row => row.slice(2)),
      hovertemplate: `%{y}<br>%{x} hpf<br>${chart.fraction_label} %{customdata[0]:.1f}%<br>${chart.mean_label} %{customdata[1]:.3f}<br>%{customdata[2]:,}${t(' 个细胞')}<extra></extra>`}], size, config);
  }

  function volcano(Plotly, host, caption, chart) {
    const fc = decodeArray(chart.log2fc, Float32Array);
    const q = decodeArray(chart.neglog10_fdr, Float32Array);
    const pa = chart.pct_a ? decodeArray(chart.pct_a, Float32Array) : null;     // pseudobulk tables have no detection rates
    const pb = chart.pct_b ? decodeArray(chart.pct_b, Float32Array) : null;
    const cutoffY = -Math.log10(chart.fdr_cutoff);
    const yCap = Math.min(300, Math.max(cutoffY * 2, ...Array.from(q).filter(Number.isFinite)));
    const groups = {up: [], down: [], none: []};
    for (let i = 0; i < fc.length; i++) {
      const significant = q[i] > cutoffY && Math.abs(fc[i]) >= chart.log2fc_cutoff;
      groups[significant ? (fc[i] > 0 ? 'up' : 'down') : 'none'].push(i);
    }
    const hover = pa ? `%{text}<br>log2FC %{x:.2f}<br>-log10 FDR %{y:.1f}<br>${chart.a} %{customdata[0]:.0%} · ${chart.b} %{customdata[1]:.0%}<extra></extra>`
      : '%{text}<br>log2FC %{x:.2f}<br>-log10 FDR %{y:.1f}<extra></extra>';
    const trace = (indices, name, color, size) => ({type: 'scattergl', mode: 'markers', name,
      x: indices.map(i => fc[i]), y: indices.map(i => Math.min(q[i], yCap)), text: indices.map(i => chart.genes[i]),
      customdata: pa ? indices.map(i => [pa[i], pb[i]]) : undefined, hovertemplate: hover,
      marker: {color, size, opacity: indices.length > 5000 ? 0.55 : 0.8}});
    const label = indices => indices.sort((i, j) => q[j] - q[i]).slice(0, 8);
    const annotations = [...label([...groups.up]), ...label([...groups.down])].map(i => ({
      x: fc[i], y: Math.min(q[i], yCap), text: chart.genes[i], showarrow: true, arrowhead: 0, arrowwidth: 0.8,
      arrowcolor: muted, ax: fc[i] > 0 ? 24 : -24, ay: -16, font: {size: 11, color: ink}, bgcolor: 'rgba(255,255,255,.8)'}));
    const size = layout(470);
    size.xaxis.title = {text: t('log2 倍数变化（{0} / {1}）', chart.a, chart.b)};
    size.yaxis.title = {text: '-log10 FDR'};
    size.legend = {orientation: 'h', y: 1.08, x: 0};
    size.annotations = annotations;
    size.shapes = [
      {type: 'line', xref: 'paper', x0: 0, x1: 1, y0: cutoffY, y1: cutoffY, line: {color: muted, width: 1, dash: 'dot'}},
      ...[-1, 1].map(sign => ({type: 'line', yref: 'paper', y0: 0, y1: 1, x0: sign * chart.log2fc_cutoff,
        x1: sign * chart.log2fc_cutoff, line: {color: muted, width: 1, dash: 'dot'}}))];
    caption.textContent = t('虚线为 FDR {0} 和 |log2FC| {1}；标出两侧最显著的各 8 个基因。', chart.fdr_cutoff, chart.log2fc_cutoff)
      + (Array.from(q).some(value => value > yCap) ? t('y 轴超过 {0} 的点画在顶部。', Math.round(yCap)) : '');
    return Plotly.react(host, [
      trace(groups.none, t('不显著'), '#b9c6cb', 4),
      trace(groups.down, t('{0} 中较低（{1}）', chart.a, groups.down.length.toLocaleString()), '#2f6fb3', 6),
      trace(groups.up, t('{0} 中较高（{1}）', chart.a, groups.up.length.toLocaleString()), '#c2410c', 6)],
      size, config);
  }

  /* MA plot: mean expression against log2 fold change, significant genes coloured. */
  function maPlot(Plotly, host, caption, chart) {
    const x = decodeArray(chart.x, Float32Array), y = decodeArray(chart.y, Float32Array);
    const fdr = decodeArray(chart.fdr, Float32Array);
    const groups = {up: [], down: [], none: []};
    for (let i = 0; i < x.length; i++) {
      const significant = fdr[i] < chart.fdr_cutoff && Math.abs(y[i]) >= chart.log2fc_cutoff;
      groups[significant ? (y[i] > 0 ? 'up' : 'down') : 'none'].push(i);
    }
    const hover = '%{text}<br>log2FC %{y:.2f}<br>%{x:.3g}<extra></extra>';
    const trace = (indices, name, color, size) => ({type: 'scattergl', mode: 'markers', name, hovertemplate: hover,
      x: indices.map(i => x[i]), y: indices.map(i => y[i]), text: indices.map(i => chart.genes[i]),
      marker: {color, size, opacity: indices.length > 5000 ? 0.55 : 0.8}});
    const label = indices => [...indices].sort((i, j) => Math.abs(y[j]) - Math.abs(y[i])).slice(0, 6);
    const size = layout(440);
    size.xaxis = {...size.xaxis, title: {text: chart.x_label}};
    size.yaxis = {...size.yaxis, title: {text: t('log2 倍数变化（{0} / {1}）', chart.a, chart.b)}, zeroline: true};
    size.legend = {orientation: 'h', y: 1.08, x: 0};
    size.annotations = [...label(groups.up), ...label(groups.down)].map(i => ({x: x[i], y: y[i], text: chart.genes[i],
      showarrow: true, arrowhead: 0, arrowwidth: 0.8, arrowcolor: muted, ax: 20, ay: y[i] > 0 ? -16 : 16,
      font: {size: 11, color: ink}, bgcolor: 'rgba(255,255,255,.8)'}));
    size.shapes = [-1, 1].map(sign => ({type: 'line', xref: 'paper', x0: 0, x1: 1, y0: sign * chart.log2fc_cutoff,
      y1: sign * chart.log2fc_cutoff, line: {color: muted, width: 1, dash: 'dot'}}));
    caption.textContent = t('虚线为 |log2FC| {0}；彩色点为 FDR < {1} 的基因，标出变化最大的几个。', chart.log2fc_cutoff, chart.fdr_cutoff);
    return Plotly.react(host, [trace(groups.none, t('不显著'), '#b9c6cb', 4),
      trace(groups.down, t('{0} 中较低（{1}）', chart.a, groups.down.length.toLocaleString()), '#2f6fb3', 6),
      trace(groups.up, t('{0} 中较高（{1}）', chart.a, groups.up.length.toLocaleString()), '#c2410c', 6)], size, config);
  }

  /* Top genes × cells (or samples), z-scored per gene; a colour strip on top shows each column's group. */
  function expressionHeatmap(Plotly, host, caption, chart) {
    const z = decodeArray(chart.z, Float32Array);
    const nGenes = chart.genes.length, nCols = chart.column_groups.length;
    const rows = chart.genes.map((_, g) => Array.from(z.subarray(g * nCols, (g + 1) * nCols)));
    const groupNames = [...new Set(chart.column_groups)];
    const palette = ['#c2410c', '#2f6fb3', '#176453', '#8b5cf6', '#b45309', '#0e7490'];
    const x = chart.columns.length ? chart.columns : chart.column_groups.map((_, i) => i);
    const size = layout(Math.max(360, 120 + 18 * nGenes));
    size.margin = {l: 10, r: 20, t: 30, b: chart.columns.length ? 90 : 30};
    size.grid = {rows: 2, columns: 1, roworder: 'top to bottom'};
    size.yaxis = {domain: [0, 0.94], autorange: 'reversed', automargin: true, tickfont: {size: 11}, dtick: 1};
    size.yaxis2 = {domain: [0.955, 1], showticklabels: false};
    size.xaxis = {anchor: 'y', showticklabels: chart.columns.length > 0, tickangle: -45, automargin: true};
    size.xaxis2 = {anchor: 'y2', matches: 'x', showticklabels: false};
    const stops = groupNames.length > 1 ? groupNames.map((_, i) => [i / (groupNames.length - 1), palette[i % palette.length]])
      : [[0, palette[0]], [1, palette[0]]];
    const strip = {type: 'heatmap', xaxis: 'x2', yaxis: 'y2', x, y: [''], showscale: false, hoverinfo: 'text',
      z: [chart.column_groups.map(g => groupNames.indexOf(g))], text: [chart.column_groups], colorscale: stops,
      zmin: 0, zmax: Math.max(groupNames.length - 1, 1)};
    const main = {type: 'heatmap', x, y: chart.genes, z: rows, zmin: -3, zmax: 3, colorscale: 'RdBu', reversescale: true,
      colorbar: {thickness: 10, len: 0.6, title: {text: 'z'}},
      hovertemplate: '%{y}<br>%{x}<br>z %{z:.2f}<extra></extra>'};
    // legend entries for the colour strip
    const keys = groupNames.map((g, i) => ({type: 'scatter', mode: 'markers', x: [null], y: [null], name: g,
      marker: {color: palette[i % palette.length], size: 10, symbol: 'square'}, hoverinfo: 'skip'}));
    size.legend = {orientation: 'h', y: 1.1, x: 0};
    caption.textContent = chart.value_label;
    return Plotly.react(host, [main, strip, ...keys], size, config);
  }

  /* Dot plot: share of cells expressing each gene (size) and mean expression (colour), per group. */
  function dotplot(Plotly, host, caption, chart) {
    const traces = [];
    const means = chart.mean.flat();
    const top = Math.max(...means, 1e-9);
    chart.groups.forEach((group, k) => {
      traces.push({type: 'scatter', mode: 'markers', x: chart.genes, y: chart.genes.map(() => group), showlegend: false,
        text: chart.genes.map((gene, i) => t('{0} · {1}<br>表达比例 {2}<br>平均 {3}', gene, group,
          `${Math.round(chart.pct[k][i] * 100)}%`, chart.mean[k][i].toFixed(2))),
        hovertemplate: '%{text}<extra></extra>',
        marker: {size: chart.pct[k].map(v => 4 + 26 * v), color: chart.mean[k], cmin: 0, cmax: top,
          colorscale: [[0, '#f1f5f6'], [0.5, '#6baed6'], [1, '#08306b']], line: {color: '#9aa9ae', width: 0.5},
          showscale: k === 0, colorbar: {thickness: 10, len: 1, lenmode: 'fraction', title: {text: t('平均')}, tickformat: '.1f', nticks: 4}}});
    });
    const size = layout(Math.max(260, 110 + 60 * chart.groups.length));
    size.xaxis = {...size.xaxis, tickangle: -45, automargin: true};
    size.yaxis = {...size.yaxis, automargin: true, type: 'category'};
    caption.textContent = t('点的大小是表达该基因的细胞比例，颜色是平均表达（{0}）。', chart.value_label);
    return Plotly.react(host, traces, size, config);
  }

  /* Violins of the most significant genes, one panel per gene, the two groups side by side. */
  function violins(Plotly, host, caption, chart) {
    const colors = ['#c2410c', '#2f6fb3'];
    const traces = [];
    const n = chart.genes.length, columns = Math.min(3, n), rowsCount = Math.ceil(n / columns);
    chart.genes.forEach((gene, j) => {
      const axis = j === 0 ? '' : String(j + 1);
      chart.groups.forEach((group, k) => {
        traces.push({type: 'violin', x: Array(decodeArray(chart.values[j][k], Float32Array).length).fill(group),
          y: Array.from(decodeArray(chart.values[j][k], Float32Array)), name: group, legendgroup: group,
          showlegend: j === 0, line: {color: colors[k % 2], width: 1}, fillcolor: colors[k % 2], opacity: 0.55,
          points: false, box: {visible: true, width: 0.15}, meanline: {visible: false}, spanmode: 'hard',
          xaxis: 'x' + axis, yaxis: 'y' + axis, hoverinfo: 'y'});
      });
    });
    const size = layout(Math.max(300, 230 * rowsCount));
    size.grid = {rows: rowsCount, columns, pattern: 'independent', xgap: 0.08, ygap: 0.25};
    size.annotations = chart.genes.map((gene, j) => ({text: `<b>${gene}</b>`, showarrow: false, font: {size: 12, color: ink},
      xref: (j === 0 ? 'x' : 'x' + (j + 1)) + ' domain', yref: (j === 0 ? 'y' : 'y' + (j + 1)) + ' domain', x: 0.5, y: 1.12}));
    size.legend = {orientation: 'h', y: 1.06 + 0.02 * rowsCount, x: 0};
    caption.textContent = t('纵轴是表达值（{0}）；{1}。', chart.value_label, chart.scope);
    return Plotly.react(host, traces, size, config);
  }

  /* Highly variable genes: mean expression against normalised dispersion (or variance), the selected genes in orange. */
  function hvg(Plotly, host, caption, chart) {
    const x = decodeArray(chart.x, Float32Array), y = decodeArray(chart.y, Float32Array);
    const chosen = decodeArray(chart.hvg, Float32Array);
    const pick = keep => Array.from(x.keys()).filter(i => (chosen[i] > 0) === keep);
    const trace = (indices, name, color, size) => ({type: 'scattergl', mode: 'markers', name,
      x: indices.map(i => x[i]), y: indices.map(i => y[i]), hoverinfo: 'skip',
      marker: {color, size, opacity: indices.length > 5000 ? 0.5 : 0.75}});
    const size = layout(440);
    size.xaxis = {...size.xaxis, title: {text: chart.x_label}};
    size.yaxis = {...size.yaxis, title: {text: chart.y_label}};
    size.legend = {orientation: 'h', y: 1.08, x: 0};
    size.annotations = (chart.labels || []).map(item => ({x: item.x, y: item.y, text: item.gene, showarrow: true,
      arrowhead: 0, arrowwidth: 0.8, arrowcolor: muted, ax: 22, ay: -14, font: {size: 11, color: ink},
      bgcolor: 'rgba(255,255,255,.8)'}));
    caption.textContent = t('标出离散度最高的几个高变基因。');
    const others = pick(false), selected = pick(true);
    return Plotly.react(host, [trace(others, t('其他基因（{0}）', others.length.toLocaleString()), '#b9c6cb', 4),
      trace(selected, t('高变基因（{0}）', selected.length.toLocaleString()), '#c2410c', 5)], size, config);
  }

  /* Differential abundance. bars: one bar per cell type (log2 change of its share; dark = FDR < 0.05 or credible).
     nhoods: Milo neighbourhoods as points, one row per cell type, x = log2FC, dark = spatial FDR < 0.1. */
  function abundance(Plotly, host, caption, chart) {
    const rows = chart.rows.filter(row => row.log2fc !== null && row.log2fc !== undefined && Number.isFinite(row.log2fc));
    const strong = row => (row.credible !== undefined ? row.credible
      : row.spatial_fdr !== undefined ? row.spatial_fdr !== null && row.spatial_fdr < 0.1 : row.fdr !== null && row.fdr < 0.05);
    const color = row => (strong(row) ? (row.log2fc > 0 ? '#c2410c' : '#2f6fb3') : '#b9c6cb');
    const detail = row => (row.fdr !== undefined && row.fdr !== null ? `FDR ${Number(row.fdr).toPrecision(2)}`
      : row.inclusion !== undefined && row.inclusion !== null ? t('纳入概率 {0}', Number(row.inclusion).toFixed(2))
      : row.spatial_fdr !== undefined && row.spatial_fdr !== null ? t('空间 FDR {0}', Number(row.spatial_fdr).toPrecision(2)) : '');
    const share = row => (row.reference !== undefined ? `<br>${chart.b} ${(row.reference * 100).toFixed(1)}% → ${chart.a} ${(row.test * 100).toFixed(1)}%` : '');
    let size;
    let traces;
    if (chart.mode === 'nhoods') {
      const types = [...new Set(rows.map(row => row.cell_type))];
      const mean = type => {
        const values = rows.filter(row => row.cell_type === type).map(row => row.log2fc);
        return values.reduce((a, b) => a + b, 0) / values.length;
      };
      types.sort((a, b) => mean(a) - mean(b));
      traces = [{type: 'scatter', mode: 'markers', x: rows.map(row => row.log2fc), y: rows.map(row => row.cell_type),
        text: rows.map(row => `${row.cell_type}<br>log2FC ${row.log2fc.toFixed(2)}<br>${detail(row)}`),
        hovertemplate: '%{text}<extra></extra>', showlegend: false,
        marker: {color: rows.map(color), size: rows.map(row => (strong(row) ? 9 : 7)), opacity: 0.75}}];
      size = layout(Math.max(320, 22 * types.length + 110));
      size.yaxis = {...size.yaxis, categoryorder: 'array', categoryarray: types, automargin: true};
      caption.textContent = t('每个点是一个邻域；深色为空间 FDR < 0.1（橙色变多，蓝色变少）。');
    } else {
      const sorted = [...rows].sort((a, b) => a.log2fc - b.log2fc);
      traces = [{type: 'bar', orientation: 'h', x: sorted.map(row => row.log2fc), y: sorted.map(row => row.cell_type),
        text: sorted.map(row => `${row.cell_type}<br>log2 ${t('倍数变化')} ${row.log2fc.toFixed(2)}${share(row)}<br>${detail(row)}`),
        hovertemplate: '%{text}<extra></extra>', textposition: 'none', showlegend: false,
        marker: {color: sorted.map(color)}}];
      size = layout(Math.max(320, 22 * sorted.length + 110));
      size.yaxis = {...size.yaxis, automargin: true};
      caption.textContent = chart.reading || '';
    }
    size.xaxis = {...size.xaxis, title: {text: t('log2 倍数变化（{0} / {1}）', chart.a, chart.b)}, zeroline: true};
    size.shapes = [{type: 'line', yref: 'paper', y0: 0, y1: 1, x0: 0, x1: 0, line: {color: muted, width: 1}}];
    return Plotly.react(host, traces, size, config);
  }

  /* Literature next to ZMAP: per cell type, a line from 0 to the share of ZMAP cells expressing the gene (left) and
     to the number of abstracts that say it is expressed (filled dot) or not (open dot, right); colour = the group. */
  /* Low-quality cells and genes (scanpy filter_cells / filter_genes): four histograms on a log scale, each with a
     draggable lower threshold; the counts of what would go, the UMAP with the removed cells in grey, and a button
     that saves the filtered copy (zmap_qc.apply). */
  function qcFilter(Plotly, host, controls, caption, chart, hooks) {
    const toLog = v => Math.log10(1 + Math.max(0, v));
    const fromLog = v => Math.max(0, Math.round(10 ** v - 1));
    const thresholds = {};
    const all = {};
    const grid = element('div', '', 'zmap-qc-grid');
    host.append(grid);
    const total = element('p', '', 'zmap-plot-counts');
    const save = element('button', t('按这些阈值另存为新的 h5ad（原文件不变）'));
    save.type = 'button';
    save.className = 'zmap-plot-action';
    if (hooks.applyFilter) controls.append(save);
    caption.before(total);
    caption.textContent = '';
    let linked = null;
    if (chart.linked) {
      const lx = decodeArray(chart.linked.x, Float32Array), ly = decodeArray(chart.linked.y, Float32Array);
      const heading = element('p', chart.linked.title, 'zmap-plot-reading');
      const div = element('div', '', 'zmap-plot-linked');
      caption.before(heading, div);
      const size2 = layout(460);
      size2.margin = {l: 10, r: 10, t: 10, b: 10};
      size2.xaxis = {visible: false, scaleanchor: 'y'};
      size2.yaxis = {visible: false};
      size2.legend = {font: {size: 11}, itemsizing: 'constant'};
      size2.dragmode = 'pan';
      let pending = null;
      linked = {
        update(keep) {
          if (pending) cancelAnimationFrame(pending);
          pending = requestAnimationFrame(() => {
            pending = null;
            const kept = {x: [], y: []}, gone = {x: [], y: []};
            for (let i = 0; i < lx.length; i++) (keep[i] ? kept : gone).x.push(lx[i]), (keep[i] ? kept : gone).y.push(ly[i]);
            Plotly.react(div, [
              {type: 'scattergl', mode: 'markers', name: t('去掉（{0}）', gone.x.length.toLocaleString()), x: gone.x, y: gone.y,
               marker: {color: '#c9d3d6', size: 4}, hoverinfo: 'skip'},
              {type: 'scattergl', mode: 'markers', name: t('保留（{0}）', kept.x.length.toLocaleString()), x: kept.x, y: kept.y,
               marker: {color: '#2f6f8f', size: 4, opacity: 0.8}, hoverinfo: 'skip'}], size2, config);
          });
        },
      };
    }

    function cellsKept() {
      const genes = all.min_genes, counts = all.min_counts;
      const keep = new Uint8Array(chart.n_cells);
      for (let i = 0; i < keep.length; i++) keep[i] = genes[i] >= thresholds.min_genes && counts[i] >= thresholds.min_counts ? 1 : 0;
      return keep;
    }
    function summarize() {
      const keep = cellsKept();
      let cells = 0;
      for (const k of keep) cells += k;
      let genes = 0;
      for (let i = 0; i < chart.n_genes; i++)
        if (all.min_cells[i] >= thresholds.min_cells && all.min_gene_counts[i] >= thresholds.min_gene_counts) genes += 1;
      total.textContent = t('保留 {0} / {1} 个细胞，约 {2} / {3} 个基因（基因按全部细胞计；保存时在保留的细胞上重新算）。',
        cells.toLocaleString(), chart.n_cells.toLocaleString(), genes.toLocaleString(), chart.n_genes.toLocaleString());
      save.disabled = cells === 0 || genes === 0 || (cells === chart.n_cells && genes === chart.n_genes);
      if (linked) linked.update(keep);
    }

    const ticks = [0, 1, 3, 10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000, 300000, 1000000];
    const draws = chart.panels.map(panel => {
      all[panel.key] = decodeArray(panel.all_values, Float32Array);
      thresholds[panel.key] = panel.threshold;
      let high = 0;
      for (const v of all[panel.key]) if (v > high) high = v;
      const top = toLog(high) * 1.04 || 1;
      const box = element('div', '', 'zmap-qc-panel');
      const head = element('div', '', 'zmap-qc-head');
      const title = element('b', panel.label);
      const field = element('label', t('下限'));
      const input = element('input');
      input.type = 'number'; input.min = '0'; input.step = '1'; input.value = panel.threshold;
      field.append(input);
      head.append(title, field);
      const plot = element('div', '', 'zmap-qc-plot');
      const note = element('p', '', 'zmap-qc-note');
      box.append(head, plot, note);
      grid.append(box);
      const values = all[panel.key];
      const shown = [];                                          // log ticks, thinned so the labels never crowd
      for (const v of ticks) if (toLog(v) <= top && (!shown.length || toLog(v) - toLog(shown[shown.length - 1]) >= top / 7)) shown.push(v);
      const size = layout(200);
      size.margin = {l: 44, r: 10, t: 14, b: 36};
      size.showlegend = false;
      size.bargap = 0;
      size.xaxis = {...size.xaxis, range: [0, top], tickvals: shown.map(toLog), ticktext: shown.map(v => v.toLocaleString()), zeroline: false};
      size.yaxis = {...size.yaxis, title: {text: panel.axis === 'cells' ? t('细胞数') : t('基因数'), font: {size: 11}}, rangemode: 'tozero'};
      size.dragmode = false;
      const line = () => {
        const x = toLog(thresholds[panel.key]);
        return [{type: 'line', xref: 'x', yref: 'paper', x0: x, x1: x, y0: 0, y1: 1, line: {color: '#c2410c', width: 3}, editable: true},
                {type: 'rect', xref: 'x', yref: 'paper', y0: 0, y1: 1, x0: 0, x1: x, layer: 'below', fillcolor: 'rgba(120,120,120,.13)',
                 line: {width: 0}, editable: false}];
      };
      const describe = () => {
        let gone = 0;
        for (const v of values) if (v < thresholds[panel.key]) gone += 1;
        note.textContent = t('低于 {0}：{1} 个{2}（{3}%），中位数 {4}', thresholds[panel.key].toLocaleString(), gone.toLocaleString(),
          panel.axis === 'cells' ? t('细胞') : t('基因'), values.length ? (100 * gone / values.length).toFixed(1) : '0',
          Math.round(panel.median).toLocaleString());
        input.value = thresholds[panel.key];
      };
      let syncing = false;
      const set = value => {
        if (!Number.isFinite(value)) return;
        thresholds[panel.key] = Math.max(0, Math.round(value));
        describe();
        summarize();
        syncing = true;
        Plotly.relayout(plot, {shapes: line()}).finally(() => { syncing = false; });
      };
      // a histogram of every value on the log axis (small values stay visible, unlike a violin's thin tail)
      const bins = 60, width = top / bins;
      const heights = new Array(bins).fill(0);
      for (const v of values) heights[Math.min(bins - 1, Math.floor(toLog(v) / width))] += 1;
      const centres = heights.map((_, i) => (i + 0.5) * width);
      const unitName = panel.axis === 'cells' ? t('细胞') : t('基因');
      const trace = {type: 'bar', x: centres, y: heights, width: width * 0.96, marker: {color: 'rgba(47,111,143,.55)'},
        text: centres.map((c, i) => t('{0}–{1}：{2} 个{3}', fromLog(c - width / 2).toLocaleString(), fromLog(c + width / 2).toLocaleString(),
          heights[i].toLocaleString(), unitName)), textposition: 'none', hovertemplate: '%{text}<extra></extra>', name: ''};
      return Plotly.react(plot, [trace], {...size, shapes: line()}, {...config, edits: {shapePosition: true}}).then(() => {
        // drawn before the grid has its final width: follow the panel's size
        if (window.ResizeObserver) new ResizeObserver(() => Plotly.Plots.resize(plot)).observe(plot);
        describe();
        plot.on('plotly_relayout', event => {
          if (syncing) return;
          const moved = event['shapes[0].x0'] ?? event['shapes[0].x1'];
          if (moved !== undefined) set(fromLog(Number(moved)));
        });
        input.addEventListener('change', () => set(Number(input.value)));
        return {key: panel.key, set};
      });
    });
    return Promise.all(draws).then(setters => {
      summarize();
      save.addEventListener('click', async () => {
        save.disabled = true;
        const original = save.textContent;
        save.textContent = t('正在保存…');
        try {
          await hooks.applyFilter({kind: 'qc', upload_id: chart.upload_id, thresholds: {...thresholds}});
        } finally {
          save.textContent = original;
          summarize();
        }
      });
      host.zmapQC = {get: () => ({...thresholds, text: total.textContent}),
                     set: (key, value) => setters.find(s => s.key === key)?.set(value)};
    });
  }

  /* Literature next to ZMAP, per cell type: the share of ZMAP cells expressing the gene, as a line from all other
     cells (grey) to this cell type (coloured), as in the markers view; the papers that name the place (that say
     it is expressed, study it there, or say it is not); and ZFIN's source papers. Dot size on the left = mean
     expression. Colour = the group. */
  function literatureCompare(Plotly, host, caption, chart) {
    const colours = {agree: '#1f7a5c', zmap_only: '#2f6fb3', papers_only: '#c2410c'};
    const rows = [...chart.rows].reverse();                     // the first group at the top
    const names = rows.map(row => row.cell_type);
    const traces = [];
    const stick = (group, axis, from, to, colour, key) => {
      const xs = [], ys = [];
      for (const row of group) { xs.push(from(row), to(row), null); ys.push(row.cell_type, row.cell_type, null); }
      return {type: 'scatter', mode: 'lines', x: xs, y: ys, xaxis: axis, line: {color: colour, width: 3}, hoverinfo: 'skip',
        showlegend: false, legendgroup: key};
    };
    const percent = v => `${Math.round(v * 100)}%`;
    // dot size = mean expression, on one scale for the grey (other cells) and the coloured (this cell type) dots
    const top = Math.max(0.1, ...rows.map(row => Math.max(row.mean || 0, row.outside_mean || 0)));
    const dot = v => 5 + 17 * Math.max(0, v || 0) / top;
    const others = ({type: 'scatter', mode: 'markers', name: t('其他细胞'), legendrank: 1, x: rows.map(row => (row.outside ?? 0) * 100),
      y: names, marker: {size: rows.map(row => dot(row.outside_mean)), color: '#9aa9ae'}, hovertemplate: '%{text}<extra></extra>',
      text: rows.map(row => t('{0} 以外的细胞：{1} 表达，平均 {2}', row.cell_type, percent(row.outside ?? 0),
        (row.outside_mean ?? 0).toFixed(1)))});
    for (const key of ['agree', 'zmap_only', 'papers_only']) {
      const group = rows.filter(row => row.category === key);
      const colour = colours[key];
      traces.push(stick(group, 'x', row => (row.outside ?? 0) * 100, row => row.share * 100, colour, key));
      // an empty group still gets its legend entry, so all three groups are always named
      traces.push({type: 'scatter', mode: 'markers', name: chart.categories[key], legendgroup: key, showlegend: true,
        x: group.length ? group.map(row => row.share * 100) : [null], y: group.length ? group.map(row => row.cell_type) : [null],
        marker: {size: group.length ? group.map(row => dot(row.mean)) : 10, color: colour, line: {color: '#fff', width: 1}},
        text: group.map(row => t('{0}：{1} 的细胞表达（其他细胞 {2}），平均 {3}', row.cell_type, percent(row.share),
          percent(row.outside ?? 0), row.mean.toFixed(1)) + '<br>' + t('点击看详情')),
        hovertemplate: '%{text}<extra></extra>'});
      const papers = row => row.positive + (row.role || 0) + row.negative;
      traces.push(stick(group, 'x2', () => 0, papers, colour, key));
      const said = group.filter(row => papers(row) > 0);
      traces.push({type: 'scatter', mode: 'markers', xaxis: 'x2', legendgroup: key, showlegend: false,
        x: said.map(papers), y: said.map(row => row.cell_type),
        marker: {color: colour, size: 10},
        text: said.map(row => t('{0}：{1} 篇提到这里（{2} 篇说有表达，{3} 篇研究了它在这里的作用，{4} 篇说没有表达）',
          row.cell_type, papers(row), row.positive, row.role || 0, row.negative) + '<br>' + t('点击看是哪几篇')),
        hovertemplate: '%{text}<extra></extra>'});
      if (chart.zfin) {
        traces.push(stick(group, 'x3', () => 0, row => row.zfin || 0, colour, key));
        traces.push({type: 'scatter', mode: 'markers', xaxis: 'x3', legendgroup: key, showlegend: false,
          x: group.map(row => row.zfin || 0), y: group.map(row => row.cell_type), marker: {size: 10, color: colour},
          text: group.map(row => t('{0}：ZFIN 的注释来自 {1} 篇论文', row.cell_type, row.zfin || 0) + '<br>' + t('点击看注释')),
          hovertemplate: '%{text}<extra></extra>'});
      }
    }
    traces.push(others);                                        // on top of the lines' grey ends
    const size = layout(Math.max(300, 26 * names.length + 130));
    const most = Math.max(1, ...rows.map(row => row.positive + (row.role || 0) + row.negative));
    const d = chart.zfin ? [[0, 0.46], [0.54, 0.76], [0.83, 1]] : [[0, 0.6], [0.7, 1]];
    size.xaxis = {...size.xaxis, domain: d[0], range: [0, 105], title: {text: t('ZMAP：表达的细胞比例（%）')}, zeroline: false};
    size.xaxis2 = {domain: d[1], range: [0, most + 0.6], dtick: most > 8 ? undefined : 1, zeroline: false, anchor: 'y',
      title: {text: t('文献')}, gridcolor: '#e4ecee'};
    if (chart.zfin) {
      const zfin = Math.max(1, ...rows.map(row => row.zfin || 0));
      size.xaxis3 = {domain: d[2], range: [0, zfin + 0.6], dtick: zfin > 8 ? undefined : 1, zeroline: false, anchor: 'y',
        title: {text: 'ZFIN'}, gridcolor: '#e4ecee'};
    }
    size.yaxis = {...size.yaxis, type: 'category', categoryorder: 'array', categoryarray: names, automargin: true};
    size.legend = {orientation: 'h', x: 0, y: 1.02, yanchor: 'bottom'};
    size.margin = {...(size.margin || {}), t: 40};
    size.shapes = [{type: 'line', xref: 'x', yref: 'paper', x0: chart.threshold * 100, x1: chart.threshold * 100, y0: 0, y1: 1,
      line: {color: '#7f9197', width: 1, dash: 'dash'}}];
    caption.textContent = '';                                   // the reading is already above the chart
    // a click on a lollipop lists what stands behind it: the papers and their sentences, the ZMAP studies, or
    // ZFIN's annotations with their source publications
    const detail = element('div', '', 'zmap-lit-detail');
    detail.hidden = true;
    caption.before(detail);
    const link = (label, url) => {
      const a = element('a', label);
      a.href = url; a.target = '_blank'; a.rel = 'noopener noreferrer';
      return a;
    };
    const showDetail = (row, axis) => {
      detail.replaceChildren();
      detail.hidden = false;
      const close = element('button', '×', 'zmap-lit-close');
      close.type = 'button';
      close.setAttribute('aria-label', t('关闭'));
      close.addEventListener('click', () => { detail.hidden = true; });
      const list = element('ul');
      let heading;
      if (axis === 'x2') {
        heading = t('{0}：文献里提到这里的论文（{1} 篇说有表达，{2} 篇研究了它在这里的作用，{3} 篇说没有表达）',
          row.cell_type, row.positive, row.role || 0, row.negative);
        const kinds = {pos: t('有表达'), role: t('研究了作用'), neg: t('没有表达')};
        for (const ref of row.paper_refs || []) {
          const item = element('li');
          const head = element('div');
          head.append(element('b', kinds[ref.kind] || ''), ' ',
            link(`#${ref.number} ${ref.title}${ref.year ? ' · ' + ref.year : ''} · ${ref.ref}`, ref.url));
          item.append(head, element('q', ref.sentence), element('span', ' ' + ref.where, 'example'));
          if (ref.figure) {                                     // the sentence is this figure's legend
            const a = link('', ref.figure.figure_url);
            const image = element('img', '', 'zmap-lit-thumb');
            image.src = ref.figure.src;
            image.alt = `${ref.figure.label} · ${ref.ref}`;
            image.loading = 'lazy';
            image.addEventListener('error', () => { a.remove(); });
            a.title = t('打开原图');
            a.append(image);
            item.append(a, element('span', ref.figure.label, 'example'));
          }
          list.append(item);
        }
        if (!(row.paper_refs || []).length) list.append(element('li', t('这次检索的论文里没有说到这里的句子。')));
      } else if (axis === 'x3') {
        heading = t('{0}：ZFIN 的注释（来自 {1} 篇论文）', row.cell_type, row.zfin || 0);
        for (const ref of row.zfin_refs || []) {
          const item = element('li');
          item.append(`${ref.anatomy} — ${ref.stages}, ${ref.assay}, `, link(ref.pub, ref.url));
          list.append(item);
        }
        if (!(row.zfin_refs || []).length) list.append(element('li', t('ZFIN 在 ZMAP 的时间范围内没有这里的注释。')));
      } else {
        heading = t('{0}：ZMAP 里 {1}% 的细胞表达，平均 {2}', row.cell_type, (row.share * 100).toFixed(0), row.mean.toFixed(1));
        list.append(element('li', t('其他所有细胞里 {0}% 表达，平均 {1}', ((row.outside ?? 0) * 100).toFixed(0),
          (row.outside_mean ?? 0).toFixed(1))));
        list.append(element('li', t('在 {0} / {1} 项 ZMAP 研究里被选为 marker{2}', row.studies, row.studies_total ?? '?',
          row.study_names?.length ? '：' + row.study_names.join(', ') : '')));
      }
      detail.append(close, element('b', heading), list);
      detail.scrollIntoView({block: 'nearest', behavior: 'smooth'});
    };
    return Plotly.react(host, traces, size, config).then(() => {
      host.on('plotly_click', event => {
        const point = event.points?.[0];
        if (!point) return;
        const row = rows.find(r => r.cell_type === point.y);
        if (row) showDetail(row, point.data.xaxis || 'x');
      });
    });
  }

  /* Pathway enrichment: one row per term, the most significant at the top. GSEA: x = NES (dashed line at 0), ORA:
     x = gene ratio; dot size = genes (leading edge / overlap), colour = −log10 FDR. A click on a term shows its
     genes (red / blue by the DE's log2FC), GSEA's running score with the hits, and links to the database. */
  function enrichment(Plotly, host, caption, chart) {
    const rows = chart.rows.slice().reverse();               // Plotly draws the first category at the bottom
    const gsea = chart.method === 'gsea';
    const short = name => (name.length > 60 ? name.slice(0, 58) + '…' : name);
    const names = rows.map((row, i) => `${short(row.name)}\u200b${'\u200b'.repeat(i % 3)}`);   // repeated names stay apart
    const fdr = row => Math.max(row.fdr ?? 1, 1e-10);
    const small = v => ((v ?? 1) < 1e-3 ? '< 0.001' : (v ?? 1).toPrecision(2));
    const most = Math.max(1, ...rows.map(row => row.n_genes || 0));
    const trace = {type: 'scatter', mode: 'markers', x: rows.map(row => (gsea ? row.nes : row.ratio)), y: names,
      customdata: rows.map((_, i) => rows.length - 1 - i),
      marker: {size: rows.map(row => 7 + 17 * Math.sqrt((row.n_genes || 0) / most)),
        color: rows.map(row => -Math.log10(fdr(row))), colorscale: [[0, '#c9d8dc'], [0.4, '#6aa6b4'], [1, '#b2182b']],
        cmin: 0, cmax: Math.max(2, ...rows.map(row => -Math.log10(fdr(row)))),
        colorbar: {title: {text: '−log10 FDR', side: 'right'}, thickness: 12, len: 0.6},
        line: {color: '#fff', width: 1}},
      text: rows.map(row => `<b>${row.name}</b><br>${row.term}<br>`
        + (gsea ? `NES ${(row.nes ?? 0).toFixed(2)} · ` : t('重叠 {0} · ', row.overlap || ''))
        + `FDR ${small(row.fdr)} · ` + t('{0} 个基因', row.n_genes || 0) + '<br>' + t('点击看基因和链接')),
      hovertemplate: '%{text}<extra></extra>'};
    const size = layout(Math.max(320, 24 * rows.length + 110));
    size.xaxis = {...size.xaxis, title: {text: gsea ? t('NES（正 = 在上调一侧富集）') : 'gene ratio'}, zeroline: gsea,
      zerolinecolor: '#9aa9ae'};
    size.yaxis = {...size.yaxis, automargin: true, tickfont: {size: 11}};
    if (gsea) size.shapes = [{type: 'line', x0: 0, x1: 0, yref: 'paper', y0: 0, y1: 1, line: {color: '#9aa9ae', dash: 'dot'}}];
    caption.textContent = chart.reading || '';
    caption.parentElement?.querySelectorAll('.zmap-lit-detail').forEach(old => old.remove());   // from another option
    const detail = element('div', '', 'zmap-lit-detail');
    detail.hidden = true;
    caption.after(detail);
    const link = (text, url) => {
      const a = element('a', text);
      a.href = url; a.target = '_blank'; a.rel = 'noopener noreferrer';
      return a;
    };
    const show = index => {
      const row = chart.rows[index];
      if (!row) return;
      detail.replaceChildren();
      detail.hidden = false;
      const close = element('button', '×', 'zmap-lit-close');
      close.type = 'button';
      close.setAttribute('aria-label', t('关闭'));
      close.addEventListener('click', () => { detail.hidden = true; });
      const head = element('div');
      head.append(element('b', row.name), ' ', link(row.term, row.url));
      if (row.map_url) head.append(' · ', link(t('KEGG 通路图（标出这些基因）'), row.map_url));
      const facts = element('div', (gsea ? `NES ${(row.nes ?? 0).toFixed(2)} · ES ${(row.es ?? 0).toFixed(2)} · `
        : t('重叠 {0} · gene ratio {1} · ', row.overlap || '', (row.ratio ?? 0).toFixed(3)))
        + `p ${small(row.p)} · FDR ${small(row.fdr)} · ` + t('基因集 {0} 个基因', row.size ?? '?'),
      'example');
      const label = element('div', gsea ? t('leading edge 基因（{0} 个）：', row.n_genes) : t('重叠的基因（{0} 个）：', row.n_genes));
      const genes = element('div', '', 'zmap-enrich-genes');
      (row.genes || []).forEach((gene, i) => {
        const fold = (row.log2fc || [])[i];
        const chip = element('span', gene, 'zmap-enrich-gene' + (fold > 0 ? ' up' : fold < 0 ? ' down' : ''));
        if (fold !== undefined && fold !== null) chip.title = `log2FC ${fold}`;
        genes.append(chip);
      });
      detail.append(close, head, facts, label, genes);
      if (row.curve) {
        const plot = element('div', '', 'zmap-enrich-curve');
        detail.append(plot);
        const c = row.curve;
        const lowest = Math.min(0, ...c.y), span = Math.max(...c.y) - lowest || 1;
        Plotly.react(plot, [
          {type: 'scatter', mode: 'lines', x: c.x, y: c.y, line: {color: '#1f7a5c', width: 2}, hoverinfo: 'skip', name: 'ES'},
          {type: 'scatter', mode: 'markers', x: c.hits, y: c.hits.map(() => lowest - 0.12 * span),
            marker: {symbol: 'line-ns-open', size: 10, color: '#33454d'}, hoverinfo: 'skip', name: t('基因集里的基因')}],
        {...layout(220), showlegend: false, margin: {l: 50, r: 10, t: 10, b: 36},
          xaxis: {title: {text: t('排序位置（左 = 上调）')}, range: [0, c.n], zeroline: false},
          yaxis: {title: {text: 'running ES'}, zeroline: true, zerolinecolor: '#9aa9ae'}}, config);
      }
      detail.scrollIntoView({block: 'nearest', behavior: 'smooth'});
    };
    return Plotly.react(host, [trace], size, config).then(() => {
      host.on('plotly_click', event => {
        const point = event.points?.[0];
        if (point && typeof point.customdata === 'number') show(point.customdata);
      });
    });
  }

  /* How the studies connect: one row per paper, placed by year; an arrow from a paper to a later one that cites it,
     coloured by what the two say at a place they share (the same, a follow-up on its role, the opposite: dashed
     even without a citation, or only a citation). A click on a paper shows its sentences, figures and links. */
  function studyMap(Plotly, host, caption, chart) {
    const colours = {same: '#1f7a5c', follows_up: '#2f6fb3', opposite: '#c2410c', cites: '#9aa9ae'};
    const names = {same: t('相同的发现'), follows_up: t('递进：在前一篇发现表达的地方研究作用'), opposite: t('说法相反'),
      cites: t('只是引用')};
    const nodes = chart.nodes;
    const row = new Map(nodes.map((node, i) => [node.number, nodes.length - 1 - i]));   // the oldest at the top
    const year = new Map(nodes.map(node => [node.number, Number(node.year) || 0]));
    const label = node => `#${node.number} ${node.author || ''} · ${node.year}`;
    const kinds = {pos: t('有表达'), role: t('研究了作用'), neg: t('没有表达')};
    const annotations = [], shapes = [], traces = [];
    for (const key of ['same', 'follows_up', 'opposite', 'cites']) {
      const edges = chart.edges.filter(edge => edge.relation === key);
      const mid = edges.map(edge => [(year.get(edge.from) + year.get(edge.to)) / 2, (row.get(edge.from) + row.get(edge.to)) / 2]);
      traces.push({type: 'scatter', mode: 'markers', name: names[key], x: edges.length ? mid.map(m => m[0]) : [null],
        y: edges.length ? mid.map(m => m[1]) : [null], marker: {size: 9, color: colours[key], symbol: 'square'},
        hovertemplate: '%{text}<extra></extra>', customdata: edges.map(() => 'edge'),
        text: edges.map(edge => (edge.cites ? t('#{1} 引用了 #{0}', edge.from, edge.to) : t('#{0} 和 #{1}（没有互相引用）', edge.from, edge.to))
          + t('：{0}', names[key]) + (edge.places.length ? ` (${edge.places.join(', ')})` : ''))});
      for (const edge of edges) {
        const [x0, y0, x1, y1] = [year.get(edge.from), row.get(edge.from), year.get(edge.to), row.get(edge.to)];
        if (key === 'opposite') {
          shapes.push({type: 'line', x0, y0, x1, y1, layer: 'below', line: {color: colours[key], width: 2, dash: 'dash'}});
        }
        if (edge.cites) {
          annotations.push({x: x1, y: y1, ax: x0, ay: y0, xref: 'x', yref: 'y', axref: 'x', ayref: 'y', text: '',
            showarrow: true, arrowhead: 3, arrowsize: 1.1, arrowwidth: key === 'cites' ? 1.2 : 2, arrowcolor: colours[key],
            standoff: 9, startstandoff: 9, opacity: 0.9});
        }
      }
    }
    traces.push({type: 'scatter', mode: 'markers', showlegend: false, x: nodes.map(node => Number(node.year) || 0),
      y: nodes.map(node => row.get(node.number)), customdata: nodes.map(node => node.number),
      marker: {size: nodes.map(node => 10 + 3 * node.findings.length), color: '#2f4f5a', line: {color: '#fff', width: 1.5}},
      text: nodes.map(node => `<b>${label(node)}</b><br>${node.title.length > 80 ? node.title.slice(0, 78) + '…' : node.title}<br>`
        + node.findings.map(f => `${f.place}：${kinds[f.kind] || ''}`).join('<br>') + '<br>' + t('点击看原句和图')),
      hovertemplate: '%{text}<extra></extra>'});
    const years = nodes.map(node => Number(node.year) || 0);
    const size = layout(Math.max(280, 34 * nodes.length + 120));
    size.xaxis = {...size.xaxis, range: [Math.min(...years) - 1, Math.max(...years) + 1], dtick: years.length &&
      Math.max(...years) - Math.min(...years) > 12 ? 5 : 1, title: {text: t('发表年份')}, zeroline: false};
    size.yaxis = {...size.yaxis, tickvals: nodes.map(node => row.get(node.number)), ticktext: nodes.map(label),
      range: [-0.7, nodes.length - 0.3], automargin: true, zeroline: false, showgrid: true, gridcolor: '#eef3f4'};
    size.annotations = annotations;
    size.shapes = shapes;
    size.legend = {orientation: 'h', x: 0, y: 1.02, yanchor: 'bottom'};
    size.margin = {...(size.margin || {}), t: 40};
    caption.textContent = '';
    const detail = element('div', '', 'zmap-lit-detail');
    detail.hidden = true;
    caption.before(detail);
    const link = (text, url) => {
      const a = element('a', text);
      a.href = url; a.target = '_blank'; a.rel = 'noopener noreferrer';
      return a;
    };
    const show = number => {
      const node = nodes.find(n => n.number === number);
      if (!node) return;
      detail.replaceChildren();
      detail.hidden = false;
      const close = element('button', '×', 'zmap-lit-close');
      close.type = 'button';
      close.setAttribute('aria-label', t('关闭'));
      close.addEventListener('click', () => { detail.hidden = true; });
      const head = element('div');
      head.append(element('b', `#${node.number} ${node.title}`), ' ', link(`${node.year} · ${node.ref}`, node.url));
      const list = element('ul');
      for (const f of node.findings) {
        const item = element('li');
        item.append(element('b', `${f.place} · ${kinds[f.kind] || ''}`), ' ', element('q', f.sentence),
          element('span', ' ' + f.where, 'example'));
        if (f.figure) {
          const a = link('', f.figure.figure_url);
          const image = element('img', '', 'zmap-lit-thumb');
          image.src = f.figure.src; image.alt = f.figure.label; image.loading = 'lazy';
          image.addEventListener('error', () => { a.remove(); });
          a.title = t('打开原图');
          a.append(image);
          item.append(a, element('span', f.figure.label, 'example'));
        }
        list.append(item);
      }
      for (const edge of chart.edges.filter(e => e.from === number || e.to === number)) {
        const other = edge.from === number ? edge.to : edge.from;
        const said = names[edge.relation] + (edge.places.length ? ` (${edge.places.join(', ')})` : '');
        const text = !edge.cites ? t('和 #{0} 没有互相引用：{1}', other, said)
          : edge.to === number ? t('引用了 #{0}：{1}', other, said) : t('被 #{0} 引用：{1}', other, said);
        list.append(element('li', text, 'example'));
      }
      if (!node.cites_known) list.append(element('li', t('查不到这篇的参考文献，它引用了谁不知道。'), 'example'));
      detail.append(close, head, list);
      detail.scrollIntoView({block: 'nearest', behavior: 'smooth'});
    };
    return Plotly.react(host, traces, size, config).then(() => {
      host.on('plotly_click', event => {
        const point = event.points?.[0];
        if (point && typeof point.customdata === 'number') show(point.customdata);
      });
    });
  }

  /* ZMAP markers: share of cells expressing each gene inside the type (dot) and outside it (grey), joined by a line.
     The genes to study first are marked; the buttons below look a gene up on the ZMAP UMAP (or in the upload). */
  function markers(Plotly, host, caption, chart, hooks) {
    const n = chart.genes.length;
    const order = Array.from({length: n}, (_, i) => n - 1 - i);          // rank 1 at the top
    const focus = new Set(chart.focus);
    const label = i => (focus.has(chart.genes[i]) ? `<b>${chart.genes[i]}</b> ★` : chart.genes[i]);
    const plot = element('div');
    const rows = element('div', '', 'zmap-chip-rows');
    host.replaceChildren(plot, rows);
    const lines = {type: 'scatter', mode: 'lines', hoverinfo: 'skip', showlegend: false, line: {color: '#c9d4d7', width: 2},
      x: order.flatMap(i => [chart.frac_out[i], chart.frac_in[i], null]), y: order.flatMap(i => [label(i), label(i), null])};
    const hover = i => t('{0}：类内 {1}，类外 {2}，{3} 项研究支持，综合排名 {4}', chart.genes[i],
      `${Math.round(chart.frac_in[i] * 100)}%`, `${Math.round(chart.frac_out[i] * 100)}%`, chart.support[i], chart.rank[i])
      + (chart.unique[i] ? t('，unique marker：只在这一类里是 marker') : t('，common marker：在其他细胞类型里也是 marker'))
      + (chart.mean ? t('，ZMAP 平均表达 {0}', chart.mean[i].toFixed(2)) : '');
    // Dot size = the gene's mean expression in ZMAP (gene_mean of the marker table; one value per gene).
    const means = chart.mean || [];
    const low = Math.min(...means), high = Math.max(...means);
    const dot = i => (means.length && high > low ? 7 + 15 * (means[i] - low) / (high - low) : 11);
    const outside = {type: 'scatter', mode: 'markers', name: t('其他细胞中表达的比例'), x: order.map(i => chart.frac_out[i]),
      y: order.map(label), text: order.map(hover), hovertemplate: '%{text}<extra></extra>', marker: {size: 9, color: '#9aa9ae'}};
    // Inside the type: one trace per colour, so the legend explains both (orange = a marker of this type only).
    const inside = (keep, name, color) => {
      const picked = order.filter(i => chart.unique[i] === keep);
      return {type: 'scatter', mode: 'markers', name, x: picked.map(i => chart.frac_in[i]), y: picked.map(label),
        text: picked.map(hover), hovertemplate: '%{text}<extra></extra>', customdata: picked.map(i => chart.genes[i]),
        marker: {size: picked.map(dot), color, line: {color: '#fff', width: 1}}};
    };
    // green: a marker of this type that is also a marker of other types (common); red: of this type only (unique)
    const traces = [lines, outside, inside(false, 'common marker', '#176453')];
    if (chart.unique.some(Boolean)) traces.push(inside(true, 'unique marker', '#c2410c'));
    const size = layout(Math.max(320, 26 * n + 110));
    size.margin = {t: 40, r: 24, b: 50, l: 150};
    // Fixed axes: a scroll over the chart must not zoom it into a few stretched rows.
    size.xaxis = {...size.xaxis, range: [0, 1], tickformat: '.0%', title: {text: t('表达该基因的细胞比例')}, fixedrange: true};
    size.yaxis = {...size.yaxis, automargin: true, type: 'category', range: [-0.6, n - 0.4], fixedrange: true};
    size.legend = {orientation: 'h', y: 1.02, yanchor: 'bottom', x: 0};
    caption.textContent = t('★ = 建议优先研究。彩色点越大，这个基因在 ZMAP 里的平均表达越高（{0}–{1}）。第一行按钮在 ZMAP UMAP 上看这个基因，第二行在你选中的数据里看；也可以直接点图上的点。',
      means.length ? low.toFixed(2) : '–', means.length ? high.toFixed(2) : '–');
    const askZmap = gene => hooks.ask && hooks.ask(t('画 {0} 的 ZMAP UMAP', gene));
    const genes = [...chart.focus, ...chart.genes.filter(g => !focus.has(g))].slice(0, 10);
    const row = (title, make) => {
      const line = element('div', '', 'zmap-chip-row');
      line.appendChild(element('span', title, 'zmap-chip-label'));
      genes.forEach(gene => line.appendChild(make(gene)));
      rows.appendChild(line);
    };
    row(t('ZMAP：'), gene => {
      const button = element('button', gene + (focus.has(gene) ? ' ★' : ''), 'zmap-plot-action');
      button.type = 'button';
      button.title = t('在 ZMAP UMAP 上看 {0}', gene);
      button.addEventListener('click', () => askZmap(gene));
      return button;
    });
    if (chart.upload) {
      row(t('我的数据：'), gene => {
        const button = element('button', gene, 'zmap-plot-action zmap-plot-action-quiet');
        button.type = 'button';
        button.title = t('在选中的上传数据的 UMAP 上看 {0}', gene);
        button.addEventListener('click', () => hooks.ask && hooks.ask(t('画 {0} 的 UMAP', gene)));
        return button;
      });
    }
    return Plotly.react(plot, traces, size, {...config, scrollZoom: false}).then(() => {
      plot.on('plotly_click', event => {
        const point = event.points && event.points[0];
        if (point && point.customdata) askZmap(point.customdata);
      });
    });
  }

  /* scIB results: one row per embedding, one column per metric (grouped: batch correction, bio conservation,
     aggregate scores), a dot whose size and colour follow the score (0–1, higher is better), the value printed.
     The last column is the share of variance the batch labels explain (lower = weaker batch effect). */
  function scib(Plotly, host, caption, chart) {
    const rows = chart.embeddings, metrics = chart.metrics;
    const groupName = {batch: t('批次校正'), bio: t('生物信号保留'), aggregate: t('汇总')};
    const short = {'Graph connectivity': 'Graph<br>connectivity', 'PCR comparison': 'PCR<br>comparison',
      'Silhouette label': 'Silhouette<br>label', 'Isolated labels': 'Isolated<br>labels', 'KMeans NMI': 'KMeans<br>NMI',
      'KMeans ARI': 'KMeans<br>ARI', 'KBET': 'kBET', 'Batch correction': t('批次') + '<br>' + t('得分'),
      'Bio conservation': t('生物') + '<br>' + t('得分'), 'Total': t('总分')};
    const columns = metrics.map(m => `<b>${short[m] || m}</b>`);
    const pcrColumn = '<b>' + t('批次解释方差') + '</b><br>(PCR)';
    const x = [], y = [], size = [], color = [], text = [], hover = [];
    rows.forEach((row, i) => metrics.forEach((metric, j) => {
      const value = chart.values[i][j];
      x.push(columns[j]); y.push(row);
      size.push(value == null ? 0 : 10 + 26 * value);
      color.push(value == null ? 0 : value);
      text.push(value == null ? '–' : value.toFixed(2));
      hover.push(`${row} · ${metric}: ${value == null ? '–' : value.toFixed(3)}`);
    }));
    const dots = {type: 'scatter', mode: 'markers', x, y, hovertext: hover, hoverinfo: 'text', showlegend: false,
      marker: {size, color, cmin: 0, cmax: 1, colorscale: [[0, '#e9eef0'], [0.5, '#7fb7a8'], [1, '#176453']],
        line: {color: '#fff', width: 1}, colorbar: {title: {text: t('分数')}, thickness: 10, len: 0.8}}};
    const labels = {type: 'scatter', mode: 'text', x, y, text, hoverinfo: 'skip', showlegend: false,
      textfont: {size: 11, color: color.map(c => (c > 0.55 ? '#fff' : '#1f2d33'))}};
    const pcr = {type: 'scatter', mode: 'text', x: rows.map(() => pcrColumn), y: rows, showlegend: false, hoverinfo: 'text',
      text: chart.pcr.map(p => (p == null ? '–' : `${(100 * p).toFixed(1)}%`)),
      hovertext: rows.map((row, i) => `${row}: ` + t('批次标签解释了 {0} 的方差', chart.pcr[i] == null ? '–' : `${(100 * chart.pcr[i]).toFixed(2)}%`)),
      textfont: {size: 12, color: '#8a3b12'}};
    const size2 = layout(Math.max(260, 70 * rows.length + 150));
    size2.margin = {t: 105, r: 30, b: 20, l: 150};
    size2.xaxis = {...size2.xaxis, type: 'category', categoryorder: 'array', categoryarray: [...columns, pcrColumn],
      tickangle: 0, showgrid: false, fixedrange: true, side: 'top', tickfont: {size: 11}};
    size2.yaxis = {...size2.yaxis, type: 'category', autorange: 'reversed', showgrid: false, fixedrange: true, automargin: true};
    const separators = [5, 10].map(at => ({type: 'line', xref: 'x', yref: 'paper', x0: at - 0.5, x1: at - 0.5, y0: 0, y1: 1,
      line: {color: '#c9d4d7', width: 1, dash: 'dot'}}));
    separators.push({type: 'line', xref: 'x', yref: 'paper', x0: metrics.length - 0.5, x1: metrics.length - 0.5, y0: 0, y1: 1,
      line: {color: '#c9d4d7', width: 1}});
    size2.shapes = separators;
    // One header per metric group, above its columns.
    const spans = {};
    chart.groups.forEach((g, j) => { (spans[g] = spans[g] || []).push(j); });
    size2.annotations = Object.entries(spans).map(([g, idx]) => ({xref: 'x', yref: 'paper', x: (idx[0] + idx[idx.length - 1]) / 2,
      y: 1, yshift: 78, showarrow: false, text: groupName[g], font: {size: 12, color: '#5b6b70'}}));
    caption.textContent = t('分数 0–1，越高越好（点越大越深）。最右一列是批次标签在这个嵌入里解释的方差，越低说明批次效应越弱。');
    return Plotly.react(host, [dots, labels, pcr], size2, {...config, scrollZoom: false});
  }

  function comparison(Plotly, host, caption, chart) {
    const n = chart.types.length;
    const size = layout(Math.max(300, n * 22 + 110));
    size.margin.l = 20;
    size.grid = {rows: 1, columns: 2, pattern: 'independent'};
    size.xaxis = {domain: [0, 0.46], gridcolor: grid, zeroline: false, title: {text: chart.upload_label}};
    size.xaxis2 = {domain: [0.54, 1], gridcolor: grid, zeroline: false, title: {text: chart.reference_label}};
    size.yaxis = {automargin: true, autorange: 'reversed', categoryorder: 'array', categoryarray: chart.types, showgrid: false};
    size.yaxis2 = {matches: 'y', showticklabels: false, autorange: 'reversed', categoryorder: 'array', categoryarray: chart.types,
      showgrid: false, anchor: 'x2'};
    size.showlegend = false;
    caption.textContent = t('左：上传数据各细胞类型的平均表达（悬停可看检出比例和细胞数）；右：ZMAP 参考图谱。两边单位不同，按相对高低比较。');
    return Plotly.react(host, [
      {type: 'bar', orientation: 'h', x: chart.upload, y: chart.types, marker: {color: '#2f6fb3'},
        customdata: chart.types.map((_, i) => [chart.detected[i], chart.upload_cells[i]]),
        hovertemplate: `%{y}<br>%{x:.3g}<br>${t('检出')} %{customdata[0]:.0%} · %{customdata[1]:,}${t(' 个细胞')}<extra></extra>`},
      {type: 'bar', orientation: 'h', x: chart.reference, y: chart.types, xaxis: 'x2', yaxis: 'y2', marker: {color: '#176453'},
        customdata: chart.reference_cells,
        hovertemplate: `%{y}<br>%{x:.2f}<br>%{customdata:,}${t(' 个细胞')}<extra></extra>`}], size, config);
  }

  function projection(Plotly, host, controls, caption, chart) {
    const bx = decodeArray(chart.background.x, Float32Array), by = decodeArray(chart.background.y, Float32Array);
    const bc = decodeArray(chart.background.codes, Int16Array);
    const qx = decodeArray(chart.query.x, Float32Array), qy = decodeArray(chart.query.y, Float32Array);
    const qc = decodeArray(chart.query.codes, Int16Array), qp = decodeArray(chart.query.prob, Float32Array);
    const names = chart.query.names;
    const mode = select(t('颜色'), [['type', t('预测细胞类型')], ['prob', t('预测置信度')]]);
    controls.append(mode.root);
    const background = {type: 'scattergl', mode: 'markers', name: t('ZMAP 参考'), x: bx, y: by,
      marker: {color: '#d5dde0', size: 2.5}, hoverinfo: bc[0] >= 0 ? 'text' : 'skip',
      text: Array.from(bc, code => (code >= 0 ? chart.background.names[code] : '')), showlegend: true};
    function query() {
      const hover = i => `${chart.query.ids[i]}<br>${names[qc[i]]} · ${(qp[i] * 100).toFixed(0)}%`;
      if (mode.menu.value === 'prob') {
        const all = Array.from(qx.keys());
        return [{type: 'scattergl', mode: 'markers', name: t('你的数据'), x: all.map(i => qx[i]), y: all.map(i => qy[i]),
          text: all.map(hover), hoverinfo: 'text',
          marker: {size: 5, color: all.map(i => qp[i]), cmin: 0, cmax: 1, colorscale: 'Viridis', showscale: true,
            colorbar: {title: {text: t('置信度')}, thickness: 10, len: 0.6}}}];
      }
      return names.map((label, code) => {
        const members = Array.from(qx.keys()).filter(i => qc[i] === code);
        return {type: 'scattergl', mode: 'markers', name: `${label} (${members.length.toLocaleString()})`,
          x: members.map(i => qx[i]), y: members.map(i => qy[i]), text: members.map(hover), hoverinfo: 'text',
          marker: {size: 5, opacity: 0.9, color: labelColour(label, code)}};
      }).sort((a, b) => b.x.length - a.x.length);
    }
    const size = layout(560);
    size.xaxis = {visible: false, scaleanchor: 'y'};
    size.yaxis = {visible: false};
    size.legend = {itemsizing: 'constant', font: {size: 11}};
    caption.textContent = t('点击图例可以隐藏或单独显示某个细胞类型。');
    const draw = () => Plotly.react(host, [background, ...query()], size, config);
    mode.menu.addEventListener('change', draw);
    return draw();
  }

  function scoreCompare(Plotly, host, caption, chart) {
    const colors = ['#c2410c', '#d97706', '#2f6fb3', '#b9c6cb'];
    const traces = chart.groups.map((label, g) => {
      const members = chart.group.map((value, i) => (value === g ? i : -1)).filter(i => i >= 0);
      return {type: 'scattergl', mode: 'markers', name: `${label} (${members.length.toLocaleString()})`,
        x: members.map(i => chart.x[i]), y: members.map(i => chart.y[i]),
        text: members.map(i => chart.ids[i] + (chart.samples ? ` · ${chart.samples[i]}` : '')),
        hovertemplate: `%{text}<br>${chart.x_label} %{x:.3f}<br>${chart.y_label} %{y:.3f}<extra></extra>`,
        marker: {color: colors[g], size: g === 3 ? 4 : 6, opacity: g === 3 ? 0.5 : 0.85}};
    }).reverse();
    const size = layout(480);
    size.xaxis.title = {text: chart.x_label};
    size.yaxis.title = {text: chart.y_label};
    size.legend = {orientation: 'h', y: 1.1, x: 0};
    caption.replaceChildren();
    if (chart.rho !== null && chart.rho !== undefined) caption.append(t('Spearman 相关 {0}。', chart.rho.toFixed(2)));
    if (chart.agreement) {
      const table = element('table', '', 'zmap-plot-table');
      const head = table.createTHead().insertRow();
      chart.agreement.headings.forEach(text => head.appendChild(element('th', text)));
      const body = table.createTBody();
      chart.agreement.rows.forEach(values => {
        const row = body.insertRow();
        values.forEach(value => { row.insertCell().textContent = value; });
      });
      caption.append(table);
    }
    return Plotly.react(host, traces, size, config);
  }

  // Enough distinct colours for cell-type labels (Plotly Dark24 + Light24, without near-duplicates).
  const PALETTE = ['#2E91E5', '#E15F99', '#1CA71C', '#FB0D0D', '#DA16FF', '#B68100', '#750D86', '#EB663B', '#511CFB',
    '#00A08B', '#FB00D1', '#FC0080', '#B2828D', '#6C7C32', '#778AAE', '#862A16', '#A777F1', '#620042', '#1616A7',
    '#DA60CA', '#6C4516', '#0D2A63', '#AF0038', '#FD3216', '#00FE35', '#6A76FC', '#FED4C4', '#FE00CE', '#0DF9FF',
    '#F6F926', '#FF9616', '#479B55', '#EEA6FB', '#DC587D', '#D626FF', '#6E899C', '#00B5F7', '#B68E00', '#C9FBE5',
    '#FF0092', '#22FFA7', '#E3EE9E', '#86CE00', '#BC7196', '#7E7DCD', '#FC6955', '#E48F72'];
  const labelColour = (label, index) => (/^(unassigned|unknown|nan)$/i.test(label) ? '#9aa3a6' : PALETTE[index % PALETTE.length]);

  function embedding(Plotly, host, controls, caption, chart) {
    const x = decodeArray(chart.x, Float32Array), y = decodeArray(chart.y, Float32Array);
    const decoded = new Map();
    const colouring = name => {
      const item = chart.colourings.find(entry => entry.name === name);
      if (item && !decoded.has(name)) decoded.set(name, item.kind === 'category'
        ? {...item, data: decodeArray(item.codes, Int16Array)} : {...item, data: decodeArray(item.values, Float32Array)});
      return decoded.get(name);
    };
    const options = chart.colourings.length ? chart.colourings.map(entry => [entry.name, entry.name]) : [['', t('无')]];
    const pick = select(t('颜色'), options);
    if (chart.colour) pick.menu.value = chart.colour;
    controls.append(pick.root);
    const size = layout(560);
    size.xaxis = {title: {text: chart.x_label}, zeroline: false, gridcolor: grid, ...(chart.equal_axes ? {showticklabels: false} : {})};
    size.yaxis = {title: {text: chart.y_label}, zeroline: false, gridcolor: grid,
      ...(chart.equal_axes ? {scaleanchor: 'x', showticklabels: false} : {})};
    size.legend = {itemsizing: 'constant', font: {size: 11}};
    const marker = x.length > 20000 ? 3 : 5;
    function traces() {
      const item = colouring(pick.menu.value);
      if (!item) return [{type: 'scattergl', mode: 'markers', x, y, marker: {size: marker, color: '#2f6fb3'}, hoverinfo: 'skip'}];
      if (item.kind === 'value') {
        return [{type: 'scattergl', mode: 'markers', x, y, name: item.name,
          text: Array.from(item.data, value => (Number.isFinite(value) ? value.toPrecision(3) : 'NA')),
          hovertemplate: `${item.name} %{text}<extra></extra>`,
          marker: {size: marker, color: item.data, colorscale: 'Viridis', showscale: true,
            colorbar: {title: {text: item.unit || item.name}, thickness: 10, len: 0.6}}}];
      }
      const order = Array.from(x.keys());
      return item.labels.map((label, code) => {
        const members = order.filter(i => item.data[i] === code);
        return {type: 'scattergl', mode: 'markers', name: `${label} (${members.length.toLocaleString()})`,
          x: members.map(i => x[i]), y: members.map(i => y[i]), hovertemplate: `${label}<extra></extra>`,
          marker: {size: marker, opacity: 0.85, color: labelColour(label, code)}};
      }).sort((a, b) => b.x.length - a.x.length);
    }
    caption.textContent = t('点击图例可以隐藏或单独显示某一类；可以在上方换颜色。');
    const draw = () => Plotly.react(host, traces(), size, config);
    pick.menu.addEventListener('change', draw);
    if (chart.variance) {
      // Scree: each PC's share of the variance (bars) and the running total (line, right axis).
      const scree = element('div', '', 'zmap-plot-linked');
      caption.before(scree);
      const pcs = chart.variance.map((_, i) => i + 1);
      let total = 0;
      const cumulative = chart.variance.map(v => (total += v));
      const size2 = layout(260);
      size2.margin = {...size2.margin, t: 20, r: 60};
      size2.xaxis = {...size2.xaxis, title: {text: 'PC'}, dtick: chart.variance.length > 30 ? 5 : 1};
      size2.yaxis = {...size2.yaxis, title: {text: t('方差比例')}, tickformat: '.1%'};
      size2.yaxis2 = {overlaying: 'y', side: 'right', tickformat: '.0%', range: [0, 1], showgrid: false, title: {text: t('累计')}};
      size2.showlegend = false;
      Plotly.react(scree, [
        {type: 'bar', x: pcs, y: chart.variance, marker: {color: '#2f6f8f'}, hovertemplate: 'PC%{x}: %{y:.2%}<extra></extra>'},
        {type: 'scatter', mode: 'lines', x: pcs, y: cumulative, yaxis: 'y2', line: {color: '#c2410c', width: 2},
         hovertemplate: t('前 %{x} 个累计 %{y:.1%}') + '<extra></extra>'},
      ], size2, config);
    }
    return draw();
  }

  /* Cross-tabulation heatmap: own cell types (rows) × ZMAP cell types (columns). */
  function heatmap(Plotly, host, controls, caption, chart) {
    const counts = decodeArray(chart.counts, Int32Array);
    const nr = chart.rows.length, nc = chart.columns.length;
    const cell = (i, j) => counts[i * nc + j];
    const scale = select(t('颜色'), [['row', t('按行比例（原有类型里的占比）')], ['col', t('按列比例（ZMAP 类型里的占比）')], ['count', t('细胞数')]]);
    const toggle = element('label', t('显示 unassigned'));
    const box = element('input');
    box.type = 'checkbox';
    box.checked = true;
    toggle.prepend(box);
    const hasUnassigned = chart.columns.includes('unassigned');
    controls.append(scale.root);
    if (hasUnassigned) controls.append(toggle);
    caption.textContent = t('悬停可看细胞数和比例；颜色深表示这一行（或列）的细胞大多落在这里。');
    function draw() {
      const cols = chart.columns.map((name, j) => j).filter(j => box.checked || chart.columns[j] !== 'unassigned');
      const rowTotal = chart.rows.map((_, i) => cols.reduce((sum, j) => sum + cell(i, j), 0));
      const colTotal = cols.map(j => chart.rows.reduce((sum, _, i) => sum + cell(i, j), 0));
      const mode = scale.menu.value;
      const z = chart.rows.map((_, i) => cols.map((j, k) => {
        const n = cell(i, j);
        if (mode === 'count') return n;
        const total = mode === 'row' ? rowTotal[i] : colTotal[k];
        return total ? n / total : 0;
      }));
      const text = chart.rows.map((row, i) => cols.map((j, k) => {
        const n = cell(i, j);
        return t('{0} → {1}<br>{2} 个细胞 · 行内 {3}% · 列内 {4}%', row, chart.columns[j], n.toLocaleString(),
          rowTotal[i] ? (100 * n / rowTotal[i]).toFixed(0) : 0, colTotal[k] ? (100 * n / colTotal[k]).toFixed(0) : 0);
      }));
      const size = layout(Math.max(380, 150 + 22 * nr));
      size.margin = {l: 10, r: 20, t: 20, b: 10};
      size.xaxis = {side: 'bottom', tickangle: -50, automargin: true, title: {text: chart.column_label}, tickfont: {size: 10}, dtick: 1};
      size.yaxis = {autorange: 'reversed', automargin: true, title: {text: chart.row_label}, tickfont: {size: 11}, dtick: 1};
      return Plotly.react(host, [{type: 'heatmap', x: cols.map(j => chart.columns[j]), y: chart.rows, z, text,
        hovertemplate: '%{text}<extra></extra>', xgap: 1, ygap: 1,
        colorscale: [[0, '#f7fbff'], [0.15, '#c6dbef'], [0.4, '#6baed6'], [0.7, '#2171b5'], [1, '#08306b']],
        zmin: 0, zmax: mode === 'count' ? undefined : 1,
        colorbar: {thickness: 10, len: 0.6, tickformat: mode === 'count' ? ',d' : '.0%'}}], size, config);
    }
    scale.menu.addEventListener('change', draw);
    box.addEventListener('change', draw);
    return draw();
  }

  /* Parallel analysis: observed share of variance per PC against the permutation mean and 95th percentile. */
  function pcaPermutation(Plotly, host, caption, chart) {
    const observed = Array.from(decodeArray(chart.observed, Float32Array));
    const mean = Array.from(decodeArray(chart.mean, Float32Array));
    const upper = Array.from(decodeArray(chart.upper, Float32Array));
    const pcs = observed.map((_, i) => i + 1);
    const size = layout(420);
    size.xaxis = {...size.xaxis, title: {text: 'PC'}};
    const ticks = [0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5];
    size.margin = {...size.margin, l: 70};
    size.yaxis = {...size.yaxis, title: {text: t('解释的方差比例'), standoff: 8}, type: 'log', tickvals: ticks,
                  ticktext: ticks.map(v => `${+(v * 100).toPrecision(2)}%`), automargin: true};
    size.legend = {orientation: 'h', y: 1.12};
    if (chart.leading) {
      size.shapes = [{type: 'line', xref: 'x', yref: 'paper', x0: chart.leading + 0.5, x1: chart.leading + 0.5, y0: 0, y1: 1,
                      line: {color: '#c2410c', width: 2, dash: 'dot'}}];
      size.annotations = [{xref: 'x', yref: 'paper', x: chart.leading + 0.5, y: 1, yanchor: 'bottom', showarrow: false,
                           text: t('前 {0} 个 PC 高于置换平均', chart.leading), font: {color: '#c2410c', size: 12}}];
    }
    caption.textContent = t('灰色带是置换的平均值到 95% 分位数；蓝点高于平均值的 PC 计入。置换 {0} 次。', chart.n_perm);
    return Plotly.react(host, [
      {type: 'scatter', mode: 'lines', x: pcs, y: upper, line: {width: 0}, hoverinfo: 'skip', showlegend: false},
      {type: 'scatter', mode: 'lines', x: pcs, y: mean, fill: 'tonexty', fillcolor: 'rgba(120,120,120,.22)',
       line: {color: '#7b8a90', width: 1.5}, name: t('置换平均（灰带到 95% 分位）'), hovertemplate: 'PC%{x}: %{y:.3%}<extra></extra>'},
      {type: 'scatter', mode: 'lines+markers', x: pcs, y: observed, name: t('观测'),
       marker: {size: 5, color: observed.map((v, i) => (v > mean[i] ? '#2f6fb3' : '#b9c4c8'))}, line: {color: '#2f6fb3', width: 1},
       hovertemplate: 'PC%{x}: %{y:.3%}<extra></extra>'},
    ], size, config);
  }

  /* Kept gene panels: small UMAPs coloured by expression, each with "compare with ZMAP" and delete. */
  function genePanels(Plotly, host, caption, chart, hooks) {
    const x = decodeArray(chart.x, Float32Array), y = decodeArray(chart.y, Float32Array);
    const gridNode = element('div', '', 'zmap-panel-grid');
    host.replaceChildren(gridNode);
    caption.textContent = t('{0} 个基因面板，存在本机（不改动 h5ad）。', chart.panels.length);
    const draws = chart.panels.map(panel => {
      const card = element('div', '', 'zmap-panel');
      const head = element('div', '', 'zmap-panel-head');
      const name = element('strong', panel.gene);
      const detected = element('span', t('{0}/{1} 检出', panel.detected.toLocaleString(), chart.n_cells.toLocaleString()), 'zmap-plot-meta');
      const compare = element('button', t('和 ZMAP 对比'));
      compare.type = 'button';
      compare.className = 'zmap-plot-action';
      const remove = element('button', '×');
      remove.type = 'button';
      remove.className = 'zmap-panel-remove';
      remove.title = t('删掉这个面板');
      head.append(name, detected, compare, remove);
      const plot = element('div');
      card.append(head, plot);
      gridNode.appendChild(card);
      const values = decodeArray(panel.values, Float32Array);
      const order = Array.from(values.keys()).sort((a, b) => values[a] - values[b]);    // expressing cells on top
      const size = layout(260);
      size.margin = {l: 6, r: 6, t: 6, b: 6};
      size.xaxis = {visible: false};
      size.yaxis = {visible: false, scaleanchor: 'x'};
      compare.addEventListener('click', () => hooks.ask && hooks.ask(t('把我的数据和 ZMAP 里 {0} 的表达对比一下', panel.gene)));
      remove.addEventListener('click', async () => {
        remove.disabled = true;
        const ok = hooks.post ? await hooks.post('/gene_panels', {action: 'remove', upload_id: chart.upload_id, gene: panel.gene}) : false;
        if (ok) {
          Plotly.purge(plot);
          card.remove();
          caption.textContent = t('{0} 个基因面板，存在本机（不改动 h5ad）。', gridNode.children.length);
        } else remove.disabled = false;
      });
      return Plotly.react(plot, [{type: 'scattergl', mode: 'markers', x: order.map(i => x[i]), y: order.map(i => y[i]),
        marker: {size: x.length > 20000 ? 2 : 4, color: order.map(i => values[i]), colorscale: 'Viridis', showscale: true,
                 colorbar: {thickness: 8, len: 0.7, title: {text: panel.unit, side: 'right', font: {size: 10}}}},
        hovertemplate: `${panel.gene} %{marker.color:.2f}<extra></extra>`}], size, config);
    });
    return Promise.all(draws);
  }

  /* Left: the gene on the upload's UMAP; right: the ZMAP UMAP loaded through the page; words underneath. */
  async function geneCompare(Plotly, host, caption, chart, hooks) {
    const pair = element('div', '', 'zmap-panel-pair');
    const left = element('div', '', 'zmap-panel');
    const right = element('div', '', 'zmap-panel');
    const leftPlot = element('div'), rightPlot = element('div');
    const rightControls = element('div', '', 'zmap-plot-controls'), rightCaption = element('p', '', 'zmap-plot-meta');
    left.append(element('strong', chart.left_title), leftPlot);
    right.append(element('strong', chart.right_title), rightControls, rightPlot, rightCaption);
    pair.append(left, right);
    host.replaceChildren(pair);
    const words = element('p', '', 'zmap-plot-note');
    words.style.whiteSpace = 'pre-line';
    words.textContent = chart.explanation;
    caption.before(words);
    caption.textContent = '';
    const x = decodeArray(chart.x, Float32Array), y = decodeArray(chart.y, Float32Array);
    const values = decodeArray(chart.values, Float32Array);
    const order = Array.from(values.keys()).sort((a, b) => values[a] - values[b]);
    const size = layout(480);
    size.margin = {l: 10, r: 10, t: 10, b: 10};
    size.xaxis = {visible: false};
    size.yaxis = {visible: false, scaleanchor: 'x'};
    await Plotly.react(leftPlot, [{type: 'scattergl', mode: 'markers', x: order.map(i => x[i]), y: order.map(i => y[i]),
      marker: {size: x.length > 20000 ? 2 : 4, color: order.map(i => values[i]), colorscale: 'Viridis', showscale: true,
               colorbar: {thickness: 8, len: 0.6, title: {text: chart.unit, side: 'right', font: {size: 10}}}},
      hovertemplate: `${chart.gene} %{marker.color:.2f}<extra></extra>`}], size, config);
    if (!hooks.loadChart) { rightCaption.textContent = t('这里无法加载 ZMAP UMAP。'); return; }
    rightCaption.textContent = t('正在加载 ZMAP UMAP…');
    try {
      const zmap = await hooks.loadChart(chart.zmap_request);
      await umap(Plotly, rightPlot, rightControls, rightCaption, zmap);
    } catch (error) {
      rightCaption.textContent = error.message || t('ZMAP UMAP 加载失败。');
    }
  }

  function embeddingGrid(Plotly, host, controls, caption, chart) {
    const panels = chart.panels.map(panel => ({...panel, x: decodeArray(panel.x, Float32Array), y: decodeArray(panel.y, Float32Array)}));
    const decoded = new Map();
    const colouring = name => {
      const item = chart.colourings.find(entry => entry.name === name);
      if (item && !decoded.has(name)) decoded.set(name, item.kind === 'category'
        ? {...item, data: decodeArray(item.codes, Int16Array)} : {...item, data: decodeArray(item.values, Float32Array)});
      return decoded.get(name);
    };
    const pick = select(t('颜色'), chart.colourings.length ? chart.colourings.map(entry => [entry.name, entry.name]) : [['', t('无')]]);
    if (chart.colour) pick.menu.value = chart.colour;
    controls.append(pick.root);
    const columns = panels.length <= 2 ? panels.length : panels.length <= 4 ? 2 : 3;
    const rows = Math.ceil(panels.length / columns);
    const gap = 0.04;
    const size = layout(Math.max(400, rows * 360 + 60));
    size.showlegend = true;
    size.legend = {itemsizing: 'constant', font: {size: 11}};
    size.annotations = [];
    panels.forEach((panel, index) => {
      const row = Math.floor(index / columns), column = index % columns;
      const suffix = index ? String(index + 1) : '';
      const x0 = column / columns + gap / 2, x1 = (column + 1) / columns - gap / 2;
      const y1 = 1 - row / rows - gap, y0 = 1 - (row + 1) / rows + gap / 2;
      size['xaxis' + suffix] = {domain: [x0, x1], visible: false, anchor: 'y' + suffix};
      size['yaxis' + suffix] = {domain: [y0, y1], visible: false, anchor: 'x' + suffix, scaleanchor: 'x' + suffix};
      size.annotations.push({text: panel.title, xref: 'paper', yref: 'paper', x: (x0 + x1) / 2, y: y1 + 0.01,
        xanchor: 'center', yanchor: 'bottom', showarrow: false, font: {size: 12, color: ink}});
    });
    const marker = panels[0].x.length > 20000 ? 2 : 3.5;
    function traces() {
      const item = colouring(pick.menu.value);
      const out = [];
      panels.forEach((panel, index) => {
        const axes = {xaxis: 'x' + (index ? index + 1 : ''), yaxis: 'y' + (index ? index + 1 : '')};
        let color = '#2f6fb3', extra = {};
        if (item && item.kind === 'category') color = Array.from(item.data, code => (code >= 0 ? labelColour(item.labels[code], code) : '#d0d6d8'));
        if (item && item.kind === 'value') {
          color = item.data;
          extra = {colorscale: 'Viridis', showscale: index === 0, colorbar: {title: {text: item.unit || item.name}, thickness: 10, len: 0.5}};
        }
        out.push({type: 'scattergl', mode: 'markers', ...axes, x: panel.x, y: panel.y, showlegend: false,
          hoverinfo: item ? 'text' : 'skip',
          text: item ? Array.from(item.data, value => (item.kind === 'category' ? (item.labels[value] ?? '') : value.toPrecision(3))) : undefined,
          marker: {size: marker, color, opacity: 0.85, ...extra}});
      });
      if (item && item.kind === 'category') {      // legend entries only (one per label)
        item.labels.forEach((label, code) => out.push({type: 'scattergl', mode: 'markers', x: [null], y: [null], name: label,
          marker: {size: 8, color: labelColour(label, code)}, hoverinfo: 'skip'}));
      }
      return out;
    }
    caption.textContent = t('每格是一组参数算出的 UMAP；颜色在上方统一切换。');
    const draw = () => Plotly.react(host, traces(), size, config);
    pick.menu.addEventListener('change', draw);
    return draw();
  }

  function mount(root, options, {start = 0, loadChart, applyFilter, ask, post} = {}) {
    root.classList.add('zmap-plot');
    const header = element('div', '', 'zmap-plot-header');
    const title = element('h3', t('想用哪种图查看？'));
    const source = element('p', '', 'zmap-plot-meta');
    header.append(title, source);
    const views = element('div', '', 'zmap-plot-views');
    const reading = element('p', '', 'zmap-plot-reading');
    const controls = element('div', '', 'zmap-plot-controls');
    const host = element('div', '', 'zmap-plot-host');
    const caption = element('p', '', 'zmap-plot-meta');
    root.replaceChildren(header, views, reading, controls, host, caption);
    let version = 0;
    let selected = null;

    async function render(option, current) {
      title.textContent = option.label || option.chart.title;
      source.textContent = '';
      reading.textContent = '';
      controls.replaceChildren();
      host.querySelectorAll('.js-plotly-plot').forEach(node => window.Plotly && window.Plotly.purge(node));
      root.querySelectorAll('.zmap-plot-counts, .zmap-plot-linked, .zmap-plot-note').forEach(node => {
        if (window.Plotly && node.classList.contains('js-plotly-plot')) window.Plotly.purge(node);
        node.remove();
      });
      if (window.Plotly && host.classList.contains('js-plotly-plot')) window.Plotly.purge(host);
      host.replaceChildren();
      caption.textContent = t('正在加载图表…');
      if (!option.chart) {
        option.loading ||= loadChart(option.request).then(chart => { option.chart = chart; })
          .finally(() => { delete option.loading; });
        await option.loading;
      }
      if (current !== version) return;
      const chart = option.chart;
      title.textContent = chart.title;
      source.textContent = `${chart.source} · ${chart.scope}`;
      reading.textContent = chart.reading || '';
      host.setAttribute('aria-label', `${chart.title} · ${chart.source}`);
      if (chart.kind === 'official') {
        official(host, caption, chart);
        return;
      }
      const Plotly = await loadPlotly();
      if (current !== version) return;
      if (chart.kind === 'umap') await umap(Plotly, host, controls, caption, chart);
      else if (chart.kind === 'groups') await grouped(Plotly, host, caption, chart);
      else if (chart.kind === 'distribution') await distribution(Plotly, host, controls, caption, chart, {applyFilter});
      else if (chart.kind === 'volcano') await volcano(Plotly, host, caption, chart);
      else if (chart.kind === 'abundance') await abundance(Plotly, host, caption, chart);
      else if (chart.kind === 'literature_compare') await literatureCompare(Plotly, host, caption, chart);
      else if (chart.kind === 'study_map') await studyMap(Plotly, host, caption, chart);
      else if (chart.kind === 'enrichment') await enrichment(Plotly, host, caption, chart);
      else if (chart.kind === 'qc_filter') await qcFilter(Plotly, host, controls, caption, chart, {applyFilter});
      else if (chart.kind === 'hvg') await hvg(Plotly, host, caption, chart);
      else if (chart.kind === 'ma') await maPlot(Plotly, host, caption, chart);
      else if (chart.kind === 'expression_heatmap') await expressionHeatmap(Plotly, host, caption, chart);
      else if (chart.kind === 'dotplot') await dotplot(Plotly, host, caption, chart);
      else if (chart.kind === 'violins') await violins(Plotly, host, caption, chart);
      else if (chart.kind === 'comparison') await comparison(Plotly, host, caption, chart);
      else if (chart.kind === 'projection') await projection(Plotly, host, controls, caption, chart);
      else if (chart.kind === 'score_compare') await scoreCompare(Plotly, host, caption, chart);
      else if (chart.kind === 'embedding') await embedding(Plotly, host, controls, caption, chart);
      else if (chart.kind === 'embedding_grid') await embeddingGrid(Plotly, host, controls, caption, chart);
      else if (chart.kind === 'pca_permutation') await pcaPermutation(Plotly, host, caption, chart);
      else if (chart.kind === 'heatmap') await heatmap(Plotly, host, controls, caption, chart);
      else if (chart.kind === 'gene_panels') await genePanels(Plotly, host, caption, chart, {ask, post});
      else if (chart.kind === 'gene_compare') await geneCompare(Plotly, host, caption, chart, {loadChart});
      else if (chart.kind === 'markers') await markers(Plotly, host, caption, chart, {ask});
      else if (chart.kind === 'scib') await scib(Plotly, host, caption, chart);
      else throw new Error(t('请重新选择图表。'));
    }

    function show(index) {
      if (index === selected) return;
      selected = index;
      const current = ++version;
      Array.from(views.children).forEach((button, i) => button.setAttribute('aria-pressed', i === index));
      return render(options[index], current).catch(error => {
        if (current !== version) return;
        selected = null;
        caption.textContent = error.message || t('图表加载失败，可以重试。');
      });
    }
    if (options.length > 1 || start === null) {
      options.forEach((option, index) => {
        const button = element('button', option.label);
        button.type = 'button';
        button.addEventListener('click', () => show(index));
        views.appendChild(button);
      });
    }
    if (start !== null) return show(start);
  }

  return {mount};
})();
