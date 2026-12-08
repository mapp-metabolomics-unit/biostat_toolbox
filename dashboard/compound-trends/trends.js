'use strict';

const alphabetical = new Intl.Collator('en', {numeric: true});

function median(values) {
  if (!values.length) return null;
  values.sort((first, second) => first - second);
  const middle = Math.floor(values.length / 2);
  return values.length % 2 ? values[middle] : values[middle - 1] + (values[middle] - values[middle - 1]) / 2;
}

function groupOf(injection, groupKey) {
  return groupKey === null ? injection.sample_id : injection.groups[groupKey] ?? null;
}

function metricValue(injection, metric) {
  if (metric === 'estimate' && injection.flag !== 'in_range') return null;
  const value = injection[metric];
  return Number.isFinite(value) ? value : null;
}

function groupPlot(compound, groupKey, metric, unit) {
  const groups = new Map();
  for (const injection of compound.samples) {
    const group = groupOf(injection, groupKey);
    if (!groups.has(group)) groups.set(group, {samples: new Map(), totalInjections: 0, contributingInjections: 0});
    const bucket = groups.get(group);
    if (!bucket.samples.has(injection.sample_id)) bucket.samples.set(injection.sample_id, []);
    bucket.totalInjections++;
    const value = metricValue(injection, metric);
    if (value !== null) {
      bucket.samples.get(injection.sample_id).push(value);
      bucket.contributingInjections++;
    }
  }
  const bars = [];
  for (const [group, bucket] of groups) {
    const medians = [];
    for (const values of bucket.samples.values()) {
      if (values.length) medians.push(median(values));
    }
    bars.push({group, value: median(medians), contributingSamples: medians.length, totalSamples: bucket.samples.size,
      contributingInjections: bucket.contributingInjections, totalInjections: bucket.totalInjections});
  }
  bars.sort((first, second) => first.group === null ? 1 : second.group === null ? -1 : alphabetical.compare(first.group, second.group));
  return {compound, groupKey, metric, unit, bars};
}

function csvCell(value) {
  if (value == null) return '';
  if (typeof value !== 'string') return String(value);
  const text = /^(?:\s*[=+@\-\uFF1D\uFF0B\uFF0D\uFF20]|[\t\r\n])/.test(value) ? "'" + value : value;
  return /[",\r\n]/.test(text) ? '"' + text.replaceAll('"', '""') + '"' : text;
}

function csvRows(plot, headers, rows, fields) {
  const lines = [['qid', 'feature_id', 'group_key', 'group', 'metric', 'unit', ...headers].join(',')];
  for (const row of rows) {
    const [group, ...values] = fields(row);
    lines.push([plot.compound.qid, plot.compound.feature_id, plot.groupKey ?? 'sample_id', group, plot.metric, plot.unit, ...values].map(csvCell).join(','));
  }
  return lines.join('\r\n') + '\r\n';
}

function summaryCsv(plot) {
  return csvRows(plot, ['median', 'contributing_samples', 'total_samples', 'contributing_injections', 'total_injections'], plot.bars,
    bar => [bar.group, bar.value, bar.contributingSamples, bar.totalSamples, bar.contributingInjections, bar.totalInjections]);
}

function injectionsCsv(plot) {
  return csvRows(plot, ['sample_id', 'filename', 'area', 'estimate', 'flag', 'included', 'metric_value'], plot.compound.samples, injection => {
    const value = metricValue(injection, plot.metric);
    return [groupOf(injection, plot.groupKey), injection.sample_id, injection.filename, injection.area, injection.estimate, injection.flag, value !== null, value];
  });
}

function comparePlots(plots) {
  const groups = new Map();
  let maximum = 0;
  for (const {compound, bars} of plots) {
    for (const bar of bars) {
      if (!groups.has(bar.group)) groups.set(bar.group, []);
      groups.get(bar.group).push({compound, bar});
      maximum = Math.max(maximum, bar.value ?? 0);
    }
  }
  return {groups, maximum};
}

function comparisonCsv(plots, exporter) {
  return plots.map((plot, index) => {
    const csv = exporter(plot);
    return index === 0 ? csv : csv.slice(csv.indexOf('\r\n') + 2);
  }).join('');
}

if (typeof module !== 'undefined') module.exports = {groupPlot, summaryCsv, injectionsCsv, comparePlots, comparisonCsv};

function element(tag, className, text) {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (text != null) node.textContent = text;
  return node;
}

function identity(compound) {
  const header = element('header', 'identity');
  const structure = element('div', 'structure', 'Structure unavailable');
  if (compound.depiction) {
    const directory = new URL('./', document.baseURI);
    const source = new URL(compound.depiction, directory);
    if (source.origin === directory.origin && source.pathname.startsWith(directory.pathname)) {
      const image = element('img');
      image.alt = `Reference structure of ${compound.label}`;
      image.loading = 'lazy';
      image.addEventListener('error', () => { structure.textContent = 'Structure unavailable'; }, {once: true});
      image.src = source.href;
      structure.replaceChildren(image);
    }
  }
  const info = element('div', 'identity-copy');
  info.append(element('h3', '', compound.label), element('p', 'formula', compound.formula || 'Formula unavailable'));
  const references = element('p', 'references');
  const entity = element('a', '', compound.qid);
  entity.href = `https://www.wikidata.org/wiki/${encodeURIComponent(compound.qid)}`;
  references.append(entity);
  info.append(references);
  if (compound.feature_id != null) info.append(element('p', 'feature', [`Feature ${compound.feature_id}`, compound.adduct].filter(Boolean).join(' · ')));
  header.append(structure, info);
  return header;
}

const decimal = new Intl.NumberFormat('en', {maximumSignificantDigits: 4});
function displayValue(value) {
  if (value === null) return 'No data';
  return value !== 0 && (Math.abs(value) < 0.0001 || Math.abs(value) >= 1e7) ? value.toExponential(3) : decimal.format(value);
}

function appendMeasure(row, bar, maximum) {
  const mark = element('div', 'measure');
  const track = element('span', 'track');
  track.setAttribute('aria-hidden', 'true');
  if (bar.value === null) track.classList.add('absent');
  else if (bar.value === 0) track.classList.add('zero');
  else {
    const fill = element('span', 'fill');
    fill.style.width = `${bar.value / maximum * 100}%`;
    track.append(fill);
  }
  const value = element('span', bar.value === null ? 'missing' : 'value', displayValue(bar.value));
  if (bar.value !== null) value.title = String(bar.value);
  mark.append(track, value);
  row.insertCell().append(mark);
  row.insertCell().textContent = `${bar.contributingSamples}/${bar.totalSamples}`;
}

function plotTable(plot, groupLabel) {
  const region = element('div', 'table-scroll');
  const table = element('table');
  const maximum = plot.bars.reduce((largest, bar) => Math.max(largest, bar.value ?? 0), 0);
  const caption = table.createCaption();
  caption.textContent = `Median ${plot.unit} by ${groupLabel} · scale from 0 to ${displayValue(maximum)}`;
  if (plot.bars.every(bar => bar.value === null)) caption.textContent = `Median ${plot.unit} by ${groupLabel} · no contributing samples`;
  const headings = table.createTHead().insertRow();
  for (const title of [groupLabel, 'Median', 'Samples (n/N)']) {
    const heading = element('th', '', title);
    heading.scope = 'col';
    headings.append(heading);
  }
  const body = table.createTBody();
  for (const bar of plot.bars) {
    const row = body.insertRow();
    const group = element('th', bar.group === null ? 'missing' : '', bar.group ?? 'Missing metadata');
    group.scope = 'row';
    row.append(group);
    appendMeasure(row, bar, maximum);
  }
  region.append(table);
  return region;
}

function flagDetails(compound) {
  const counts = new Map();
  for (const injection of compound.samples) counts.set(injection.flag, (counts.get(injection.flag) ?? 0) + 1);
  const flags = [...counts].map(([flag, count]) => `${count} ${String(flag).replaceAll('_', ' ')}`).join(', ');
  return element('p', 'flags', `Calibration flags · ${flags}`);
}

function downloadButton(label, owner, filename, makeCsv) {
  const button = element('button', '', label);
  button.type = 'button';
  button.setAttribute('aria-label', `${label} for ${owner}`);
  button.addEventListener('click', () => {
    const address = URL.createObjectURL(new Blob([makeCsv()], {type: 'text/csv;charset=utf-8'}));
    const link = element('a');
    link.href = address;
    link.download = filename.replace(/[^A-Za-z0-9._-]/g, '_');
    link.click();
    setTimeout(() => URL.revokeObjectURL(address), 1000);
  });
  return button;
}

function downloadsFor(plots, comparison) {
  const first = plots[0];
  const owner = comparison ? 'selected compounds' : first.compound.label;
  const prefix = `${comparison ? 'selected-compounds' : first.compound.qid}-${first.groupKey ?? 'sample_id'}-${first.metric}`;
  const controls = element('div', 'downloads');
  for (const [label, suffix, exporter] of [['Summary CSV', 'summary', summaryCsv], ['Injection CSV', 'injections', injectionsCsv]]) {
    controls.append(downloadButton(label, owner, `${prefix}-${suffix}.csv`, () => comparisonCsv(plots, exporter)));
  }
  return controls;
}

function renderComparison(container, selected, groupLabel, colors) {
  if (!selected.length) {
    container.replaceChildren(element('p', 'empty', 'Select a fitted compound to display its bars.'));
    return;
  }
  const {groups, maximum} = comparePlots(selected);
  const region = element('div', 'table-scroll comparison-chart');
  const table = element('table');
  table.createCaption().textContent = `Median ${selected[0].unit} by ${groupLabel} · shared scale from 0 to ${displayValue(maximum)}`;
  const headers = table.createTHead().insertRow();
  for (const label of ['Compound', 'Median', 'Samples (n/N)']) headers.append(element('th', '', label));
  for (const [group, entries] of groups) {
    const body = table.createTBody();
    const heading = element('th', 'group-heading', group ?? 'Missing metadata');
    heading.scope = 'rowgroup';
    heading.colSpan = 3;
    body.insertRow().append(heading);
    for (const {compound, bar} of entries) {
      const row = body.insertRow();
      row.dataset.qid = compound.qid;
      row.style.setProperty('--series-color', colors.get(compound.qid));
      const label = element('th', '', compound.label);
      label.scope = 'row';
      row.append(label);
      appendMeasure(row, bar, maximum);
    }
  }
  region.append(table);
  container.replaceChildren(region, downloadsFor(selected, true));
}

function renderPlot(container, plot, groupLabel) {
  container.replaceChildren(plot.bars.length ? plotTable(plot, groupLabel) : element('p', 'empty', 'No biological samples are available for this fit.'), downloadsFor([plot], false));
}

function showReport(report) {
  if (report.schema_version !== 1) throw new Error('Unsupported dataset version.');
  const byId = identifier => document.getElementById(identifier);
  const grouping = byId('group-select');
  const measurement = byId('metric-select');
  for (const group of report.groups) grouping.add(new Option(group.label, group.key));
  grouping.add(new Option('Individual sample', ''));
  const fitted = [];
  let withoutFit = 0;
  for (const compound of report.compounds) {
    const card = element('article', 'compound-card');
    card.append(identity(compound));
    if (compound.revision) {
      const entry = element('li');
      const revision = element('a', '', `${compound.label} (${compound.qid}) · revision ${compound.revision}`);
      revision.href = `https://www.wikidata.org/w/index.php?title=${encodeURIComponent(compound.qid)}&oldid=${encodeURIComponent(compound.revision)}`;
      entry.append(revision);
      byId('reference-revisions').append(entry);
    }
    if (compound.status === 'fitted') {
      const container = element('div', 'plot');
      card.append(container);
      if (compound.samples.length) card.append(flagDetails(compound));
      fitted.push({compound, container});
      byId('fitted-cards').append(card);
    } else {
      withoutFit++;
      card.append(element('p', 'empty', `No fit available · ${String(compound.status).replaceAll('_', ' ')}`));
      byId('unfitted-cards').append(card);
    }
  }
  byId('fitted-count').textContent = fitted.length;
  byId('unfitted-count').textContent = withoutFit;
  if (!fitted.length) byId('fitted-cards').append(element('p', 'empty', 'No fitted compounds in this batch.'));
  if (!withoutFit) byId('unfitted-cards').append(element('p', 'empty', 'All listed compounds have a fit.'));
  byId('batch').textContent = `Batch · ${report.batch}`;
  byId('batch').hidden = false;
  byId('provenance-content').textContent = JSON.stringify(report.provenance, null, 2);
  let plots = [];
  const colors = new Map();
  const chosen = new Set();
  const options = byId('comparison-options');
  const refreshComparison = () => renderComparison(byId('comparison-plot'), plots.filter(plot => chosen.has(plot.compound.qid)), grouping.selectedOptions[0].text, colors);
  for (const [index, {compound}] of fitted.entries()) {
    const color = `hsl(${(index * 137.5 + 174) % 360} 58% 34%)`;
    colors.set(compound.qid, color);
    chosen.add(compound.qid);
    const label = element('label');
    const input = element('input');
    input.type = 'checkbox';
    input.value = compound.qid;
    input.checked = true;
    input.style.accentColor = color;
    label.append(input, ` ${compound.label}`);
    options.append(label);
  }
  options.addEventListener('change', event => {
    const input = event.target;
    if (input.checked) chosen.add(input.value);
    else chosen.delete(input.value);
    refreshComparison();
  });
  for (const [id, checked] of [['comparison-all', true], ['comparison-none', false]]) {
    byId(id).addEventListener('click', () => {
      chosen.clear();
      for (const input of options.querySelectorAll('input')) {
        input.checked = checked;
        if (checked) chosen.add(input.value);
      }
      refreshComparison();
    });
  }
  function update() {
    const metric = measurement.value;
    const unit = metric === 'estimate' ? report.unit : 'MZmine peak area';
    const groupLabel = grouping.selectedOptions[0].text;
    byId('unit').textContent = `Measurement unit · ${unit}`;
    byId('metric-note').textContent = metric === 'estimate'
      ? 'Nominal estimates express response relative to each compound’s own standard mixture level. Only in-range estimates enter the median. Different compounds can have different contributing samples. Comparing absolute amounts would require known concentrations for each standard.'
      : 'Raw peak areas include measured zeros and responses outside calibration. Missing measurements are excluded. Different compounds can give different ion signals at the same concentration.';
    plots = fitted.map(({compound, container}) => {
      const plot = groupPlot(compound, grouping.value || null, metric, unit);
      renderPlot(container, plot, groupLabel);
      return plot;
    });
    refreshComparison();
    byId('status').textContent = `${fitted.length} fitted compounds shown by ${groupLabel} using ${unit}.`;
  }
  grouping.addEventListener('change', update);
  measurement.addEventListener('change', update);
  update();
  byId('status').className = 'assistive';
  byId('workspace').hidden = false;
}

if (typeof document !== 'undefined') {
  fetch('data.json', {signal: AbortSignal.timeout(30000)})
    .then(response => {
      if (!response.ok) throw new Error(`Dataset request returned ${response.status}.`);
      return response.json();
    })
    .then(showReport)
    .catch(error => {
      document.getElementById('status').textContent = `Could not load the dashboard. ${error.message} Serve this folder over HTTP with data.json beside index.html.`;
    });
}
