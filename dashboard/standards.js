(() => {
  'use strict';

  const find = (identifier) => document.getElementById(identifier);
  const display = (value) => value == null || value === '' ? 'Not reported' : String(value);
  const plotText = (value) => String(value).replaceAll('&', '&amp;').replaceAll('<', '&lt;').replaceAll('>', '&gt;');
  const levelAxis = 'Nominal mixture level';
  const areaAxis = 'Raw MZmine peak area';
  const storageKey = `standards-review:${location.origin}${location.pathname}`;
  function reviewToken() {
    const fragment = new URLSearchParams(location.hash.slice(1));
    const supplied = fragment.get('review');
    if (supplied !== null) {
      history.replaceState(history.state, '', location.pathname + location.search);
      try { sessionStorage.setItem(storageKey, supplied); } catch {}
      return supplied;
    }
    try { return sessionStorage.getItem(storageKey); } catch { return null; }
  }

  let token = reviewToken();
  if (token) find('run-explorer').remove();
  else if (/\/reviews\/[^/]+\/dashboard\//.test(location.pathname)) find('run-explorer').href = '../../../dashboard/index.html';
  let version;
  let rows = new Map();
  let originals = new Map();
  const dirty = new Set();
  let busy = false;
  let blocked = false;
  const fields = {feature_id: 'review-feature', evidence: 'review-evidence', weighting: 'review-weighting',
    min_level: 'review-min-level', max_level: 'review-max-level'};

  function warnBeforeLeaving(event) {
    event.preventDefault();
    event.returnValue = '';
  }

  function controls() {
    const locked = busy || blocked || !version;
    find('review-fields').disabled = locked || !rows.has(find('compound-select').value);
    find('fill-feature-evidence').disabled = locked || !rows.get(find('compound-select').value)?.feature_id;
    const accept = find('accept-suggested-feature');
    if (accept) accept.disabled = find('review-fields').disabled;
    find('review-save').disabled = locked || !dirty.size;
    find('review-fit').disabled = locked || dirty.size > 0;
    if (dirty.size) window.addEventListener('beforeunload', warnBeforeLeaving);
    else window.removeEventListener('beforeunload', warnBeforeLeaving);
  }

  function installSheet(sheet) {
    version = sheet.version;
    originals = new Map(sheet.rows.map(row => [row.qid, row]));
    rows = new Map(sheet.rows.map(row => [row.qid, {...row}]));
    dirty.clear();
  }

  function otherFeatureOwners(compound) {
    const owners = new Map();
    for (const other of compounds) {
      const feature = rows.get(other.qid)?.feature_id.trim();
      if (feature && other.qid !== compound.qid) owners.set(feature, other);
    }
    return owners;
  }

  function sameFormula(first, second) {
    return Boolean(first.formula && first.formula === second.formula);
  }

  function displayAssignment(compound) {
    const row = rows.get(compound.qid);
    find('review-compound').textContent = `${compound.label} · ${compound.qid}`;
    const feature = find('review-feature');
    feature.replaceChildren(new Option('Unassigned', ''));
    const owners = otherFeatureOwners(compound);
    find('feature-conflict').hidden = true;
    for (const candidate of compound.candidates) {
      const owner = owners.get(String(candidate.feature_id));
      const suffix = owner ? ` · assigned to ${owner.label} (${owner.qid})${sameFormula(compound, owner) ? ' · possible isomer' : ''}` : '';
      feature.add(new Option(candidateLabel(candidate) + suffix, candidate.feature_id));
    }
    if (row?.feature_id && !Array.from(feature.options).some(option => option.value === row.feature_id)) {
      feature.add(new Option(`Unavailable feature ${row.feature_id}`, row.feature_id));
    }
    for (const [field, identifier] of Object.entries(fields)) find(identifier).value = row?.[field] ?? '';
    controls();
  }

  async function request(endpoint, payload) {
    const identifier = Array.from(crypto.getRandomValues(new Uint32Array(4)), number => number.toString(16).padStart(8, '0')).join('');
    const headers = {'Authorization': `Bearer ${token}`, 'X-Request-ID': identifier};
    if (payload) headers['Content-Type'] = 'application/json';
    const response = await fetch(`/api/${endpoint}`, {method: payload ? 'POST' : 'GET', headers, redirect: 'error',
      cache: 'no-store', signal: AbortSignal.timeout(endpoint === 'fit' ? 120000 : 30000), body: payload && JSON.stringify(payload)});
    if (response.headers.get('X-Request-ID') !== identifier) throw new Error('The review service did not confirm this request. Open its printed review link.');
    if (response.status === 401 || response.status === 403) {
      blocked = true;
      token = null;
      try { sessionStorage.removeItem(storageKey); } catch {}
      find('review-directions').hidden = false;
      throw new Error('Review access expired or was denied. Copy any unsaved changes, then open the current review link.');
    }
    const result = await response.json();
    if (response.status === 409) {
      blocked = true;
      throw new Error(`${result.error} Copy any unsaved changes before reopening the current review link.`);
    }
    if (!response.ok) throw new Error(result.error || `Review request failed (HTTP ${response.status}).`);
    return result;
  }

  async function reviewAction(operation) {
    if (blocked || busy) return;
    const status = find('review-status');
    busy = true;
    status.classList.remove('error');
    status.textContent = {open: 'Opening assignment sheet…', save: 'Saving assignment sheet…', fit: 'Fitting saved assignments…'}[operation];
    controls();
    try {
      if (operation === 'fit') {
        const result = await request('fit', {version});
        version = result.version;
        try { await load(); }
        catch (error) { throw new Error(`Fit completed. Report refresh failed. ${error.message}`); }
        status.textContent = 'Fit completed. Showing the refreshed report.';
      } else {
        const payload = operation === 'save' ? {version, rows: Array.from(rows.values())} : undefined;
        installSheet(await request('assignments', payload));
        const compound = compounds[find('compound-select').selectedIndex];
        if (compound) displayAssignment(compound);
        status.textContent = operation === 'save' ? 'Assignments saved. Fit to update the report below.' : 'Viewing the saved assignment sheet.';
      }
    } catch (error) {
      status.classList.add('error');
      status.textContent = error.message;
    } finally {
      busy = false;
      controls();
    }
  }

  function updateAssignment(qid, changes) {
    const row = Object.assign(rows.get(qid), changes);
    const original = originals.get(qid);
    if (Object.keys(fields).some(key => row[key] !== original[key])) dirty.add(qid);
    else dirty.delete(qid);
    find('review-status').classList.remove('error');
    find('review-status').textContent = dirty.size ? `Unsaved assignments for ${dirty.size} compound(s).` : 'No unsaved changes.';
    controls();
  }

  function selectQuantifier(compound, feature) {
    const current = rows.get(compound.qid);
    const picker = find('review-feature');
    picker.value = current.feature_id;
    const warning = find('feature-conflict');
    const owner = feature && otherFeatureOwners(compound).get(feature);
    if (owner) {
      const identity = sameFormula(compound, owner) ? ` These standards share formula ${compound.formula} and may be isomers.` : '';
      warning.textContent = `Feature ${feature} is already assigned to ${owner.label} (${owner.qid}).${identity} The assignment for ${compound.label} (${compound.qid}) was left unchanged. Choose a different feature, or review and clear the other assignment first.`;
      warning.hidden = false;
      picker.focus();
      return;
    }
    warning.hidden = true;
    const tolerance = find('suggestion-tolerance')?.valueAsNumber;
    if (feature && (!Number.isFinite(tolerance) || tolerance < 0)) {
      find('review-status').textContent = 'Enter a valid coelution tolerance to generate evidence for this feature.';
      return;
    }
    let evidence = '';
    if (feature) {
      const selected = standardSuggestions.rankCandidates(compound.candidates, tolerance).find(row => String(row.feature) === feature);
      if (!selected) return;
      evidence = standardSuggestions.assignmentEvidence(selected, tolerance);
      const conflicts = compounds.filter(other => other.qid !== compound.qid && other.mix === compound.mix &&
        other.candidates.some(candidate => String(candidate.feature_id) === feature));
      if (conflicts.length) evidence += ` Also compatible with ${conflicts.map(other => other.label).join(', ')} in this mixture. Independent identity evidence required.`;
    }
    if ((current.feature_id && current.feature_id !== feature || current.evidence && current.evidence !== evidence) &&
        !window.confirm(`${feature ? `Use feature ${feature} and its generated evidence` : 'Clear the feature and evidence'} for ${compound.label}, replacing the current draft?`)) return;
    updateAssignment(compound.qid, {feature_id:feature, evidence});
    picker.value = feature;
    find('review-evidence').value = evidence;
  }

  const selectedCompound = () => compounds[find('compound-select').selectedIndex];
  find('review-feature').addEventListener('change', event => selectQuantifier(selectedCompound(), event.target.value));
  find('fill-feature-evidence').addEventListener('click', () => selectQuantifier(selectedCompound(), find('review-feature').value));
  for (const [field, identifier] of Object.entries(fields)) {
    if (field === 'feature_id') continue;
    find(identifier).addEventListener('input', event => updateAssignment(find('compound-select').value, {[field]:event.target.value}));
  }
  find('review-save').addEventListener('click', () => reviewAction('save'));
  find('review-fit').addEventListener('click', () => reviewAction('fit'));
  let compounds = [];
  const toleranceParameter = new URLSearchParams(location.search).get('rt_tolerance_min');
  let suggestionTolerance = toleranceParameter?.trim() && Number.isFinite(Number(toleranceParameter)) && Number(toleranceParameter) >= 0
    ? Number(toleranceParameter) : 0.05;
  find('compound-select').addEventListener('change', () => showCompound(compounds[find('compound-select').selectedIndex]));

  function element(tag, text, className) {
    const node = document.createElement(tag);
    if (text != null) node.textContent = text;
    if (className) node.className = className;
    return node;
  }

  function facts(container, entries) {
    for (const [label, value] of entries) {
      const group = element('div');
      const definition = element('dd');
      definition.append(value instanceof Node ? value : display(value));
      group.append(element('dt', label), definition);
      container.append(group);
    }
  }

  /** Shows a summary statistic as a whole number from 1000 upwards and with four significant digits below. */
  function rounded(value) {
    return Math.abs(value) >= 1000 ? String(Math.round(value)) : String(Number(value.toPrecision(4)));
  }

  function table(container, columns, rows, empty) {
    if (!rows.length) {
      container.append(element('p', empty, 'note'));
      return;
    }
    const wrapper = element('div', null, 'table-wrap');
    const grid = element('table');
    const header = grid.createTHead().insertRow();
    for (const [, label] of columns) {
      const heading = element('th', label);
      heading.scope = 'col';
      header.append(heading);
    }
    const body = grid.createTBody();
    for (const record of rows) {
      const row = body.insertRow();
      for (const [field, , format = display] of columns) row.insertCell().textContent = record[field] == null ? '—' : format(record[field]);
    }
    wrapper.append(grid);
    container.append(wrapper);
  }

  function card(container, title) {
    const section = element('section', null, 'card');
    section.append(element('h3', title));
    container.append(section);
    return section;
  }

  function clear(container) {
    for (const chart of container.querySelectorAll('.js-plotly-plot')) window.Plotly.purge(chart);
    container.replaceChildren();
  }

  function chart(container, title, horizontal, vertical, traces, empty) {
    container.append(element('h4', title));
    if (!traces.length || !window.Plotly) {
      container.append(element('p', traces.length ? 'Plotly could not be loaded. Download the report to inspect the plotted values.' : empty, 'note'));
      return;
    }
    const figure = element('div', null, 'plot');
    container.append(figure);
    const layout = {
      margin: {t: 15, r: 15, b: 65, l: 78}, xaxis: {title: horizontal, automargin: true},
      yaxis: {title: vertical, automargin: true}, legend: {orientation: 'h', y: -0.25}, hovermode: 'closest'
    };
    window.Plotly.newPlot(figure, traces, layout, {responsive: true, displaylogo: false}).catch(() => {
      if (figure.isConnected) figure.replaceWith(element('p', 'Chart unavailable. The report download contains the original values.', 'notice error'));
    });
  }

  function observations(rows, field, name) {
    const measured = rows.filter((row) => Number.isFinite(row[field]));
    if (!measured.length) return [];
    return [{type: 'scatter', mode: 'markers', name, x: measured.map((row) => row.level),
      y: measured.map((row) => row[field]), text: measured.map((row) => plotText(row.filename)),
      hovertemplate: '%{text}<br>Level %{x}<br>%{y}<extra></extra>'}];
  }

  function candidateLabel(candidate) {
    const target = Number.isFinite(candidate.target_mz) ? candidate.target_mz.toFixed(6) : display(candidate.target_mz);
    return `${candidate.adduct} · target m/z ${target} · feature ${candidate.feature_id} · ${candidate.rt} min`;
  }

  function assignedLabel(compound) {
    if (!compound.feature_id) return 'Unassigned';
    const accepted = compound.candidates.find(candidate => candidate.feature_id === compound.feature_id);
    return accepted ? candidateLabel(accepted) : `Feature ${compound.feature_id} · ion unavailable`;
  }

  function chromatogram(trace, label) {
    return {type: 'scatter', mode: trace.time.length === 1 ? 'markers' : 'lines',
      x: trace.time, y: trace.intensity, name: plotText(label)};
  }

  function showCandidate(container, candidate) {
    clear(container);
    const evidence = element('dl', null, 'identity-facts facts');
    facts(evidence, [['Feature ID', candidate.feature_id], ['Adduct', candidate.adduct], ['Target m/z', candidate.target_mz], ['Observed m/z', candidate.mz], ['Retention time (min)', candidate.rt], ['Mass error (ppm)', candidate.ppm_error]]);
    container.append(evidence);
    chart(container, 'Observed standards response', levelAxis, areaAxis, observations(candidate.points, 'area', 'Standard injection'), 'No measured peak areas for this candidate.');
    table(container, [['filename', 'Standard injection'], ['level', levelAxis], ['area', areaAxis]], candidate.points, 'No standards response rows.');
    const traces = candidate.traces.filter(trace => trace.time.length).map(trace => chromatogram(trace, `${trace.filename} · level ${trace.level}`));
    chart(container, 'Extracted ion chromatograms', 'Retention time (min)', 'Ion intensity', traces, 'No chromatogram points available for this candidate.');
    for (const trace of candidate.traces) {
      if (!trace.time.length) container.append(element('p', `No scans in the extraction window for ${trace.filename} (level ${trace.level}).`, 'note'));
    }
  }

  function compareCandidates(container, first, second) {
    const pair = [first, second];
    const styles = [
      {marker: {color: '#15676c', symbol: 'circle-open', size: 12}, line: {color: '#15676c', dash: 'solid'}},
      {marker: {color: '#a84c1d', symbol: 'cross', size: 7}, line: {color: '#a84c1d', dash: 'dash'}}
    ];
    const responses = pair.flatMap((candidate, index) => {
      const label = candidateLabel(candidate);
      const points = observations(candidate.points, 'area', plotText(label));
      if (!points.length) {
        container.append(element('p', `No measured peak areas for ${label}.`, 'note'));
        return [];
      }
      Object.assign(points[0], {marker: styles[index].marker, showlegend: true,
        hovertemplate: '%{text}<br>Level %{x}<br>Peak area %{y}<extra>%{fullData.name}</extra>'});
      return points;
    });
    chart(container, 'Peak areas by candidate', levelAxis, areaAxis, responses, 'Neither candidate has measured peak areas.');

    const secondTraces = new Map(second.traces.map(trace => [trace.filename, trace]));
    const injections = first.traces.filter(trace => secondTraces.get(trace.filename)?.level === trace.level);
    if (!injections.length) {
      container.append(element('p', 'No shared standard injection is available for a chromatogram comparison.', 'note'));
      return;
    }
    const picker = element('select');
    picker.id = 'comparison-injection';
    const label = element('label', 'Standard injection for both chromatograms');
    label.htmlFor = picker.id;
    for (const trace of injections) picker.add(new Option(`${trace.filename} · level ${trace.level}`, trace.filename));
    const detail = element('div');
    container.append(label, picker, detail);
    const render = () => {
      clear(detail);
      const injection = injections[picker.selectedIndex];
      const traces = [injection, secondTraces.get(injection.filename)].flatMap((trace, index) => {
        const label = candidateLabel(pair[index]);
        if (trace.time.length) return [{...chromatogram(trace, label), ...styles[index], showlegend: true}];
        detail.append(element('p', `No scans in the extraction window for ${label} in ${trace.filename}.`, 'note'));
        return [];
      });
      chart(detail, 'Ion intensity in the same injection', 'Retention time (min)', 'Ion intensity', traces, 'Neither extraction window contains scans.');
    };
    picker.addEventListener('change', render);
    render();
  }

  function suggestCandidates(container, compound, inspect) {
    const section = card(container, 'Suggested quantifier');
    if (typeof standardSuggestions === 'undefined') {
      section.append(element('p', 'The ranking script is unavailable. Restart the review service after updating its dashboard assets, then reload this page.', 'notice'));
      return;
    }
    section.append(element('p', 'Ranks use the dilution response first, detected level count second, and distinct supporting adducts third. Suggestions do not change your assignment.', 'note'));
    const tolerance = element('input');
    tolerance.type = 'number';
    tolerance.min = '0';
    tolerance.step = 'any';
    tolerance.id = 'suggestion-tolerance';
    tolerance.value = String(suggestionTolerance);
    const label = element('label', 'Coelution tolerance ± minutes');
    label.htmlFor = tolerance.id;
    const details = element('div');
    section.append(label, tolerance, details);
    const render = () => {
      details.replaceChildren();
      const minutes = tolerance.valueAsNumber;
      if (!Number.isFinite(minutes) || minutes < 0) {
        details.append(element('p', 'Enter a nonnegative retention-time tolerance in minutes.', 'notice'));
        return;
      }
      const ranked = standardSuggestions.rankCandidates(compound.candidates, minutes);
      const leaders = ranked.filter(row => row.rank === 1);
      const conflicts = compounds.filter(other => other.qid !== compound.qid && other.mix === compound.mix &&
        (other.formula === compound.formula || leaders.some(row => other.candidates.some(candidate => candidate.feature_id === row.feature))));
      if (!leaders.length) {
        details.append(element('p', 'No candidate meets the dilution and detection criteria.', 'notice'));
      } else {
        const summary = leaders.map(row => `${row.feature} (${row.adduct})`).join(', ');
        details.append(element('p', conflicts.length ? `Ambiguous identity. Shortlist for inspection: ${summary}. Also compatible with ${conflicts.map(other => other.label).join(', ')} in this mixture. Independent identity evidence is needed.` :
          leaders.length > 1 ? `Tied shortlist: ${summary}.` : `Suggested feature: ${summary}.`, 'notice'));
        if (leaders[0].tie) details.append(element('p', leaders[0].tie, 'note'));
        for (const leader of leaders) {
          const button = element('button', `Inspect feature ${leader.feature}`, 'button secondary');
          button.type = 'button';
          button.addEventListener('click', () => inspect(leader.feature));
          details.append(button);
        }
        if (token && leaders.length === 1 && !conflicts.length) {
          const leader = leaders[0];
          const accept = element('button', 'Accept suggested feature', 'button');
          accept.type = 'button';
          accept.id = 'accept-suggested-feature';
          accept.disabled = find('review-fields').disabled;
          accept.addEventListener('click', () => {
            selectQuantifier(compound, String(leader.feature));
            find('review-evidence').focus();
          });
          details.append(accept);
        }
      }
      const evidence = ranked.map(row => ({...row, rank:row.rank ?? '—', coverage:`${row.detected}/${row.total}`,
        trend:row.rho === null ? '—' : row.rho.toFixed(3),
        partners:row.partners.map(partner => `${partner.adduct} #${partner.feature} (Δ ${partner.delta.toFixed(4)} min)`).join(', ') || '—'}));
      table(details, [['rank','Rank'],['feature','Feature'],['adduct','Ion'],['rt','RT (min)'],['trend','Spearman ρ'],
        ['coverage','Detected levels'],['reversals','Area decreases as level rises'],['support','Other adducts'],['partners','Supporting peaks'],['reason','Exclusion']], evidence);
    };
    tolerance.addEventListener('input', () => {
      if (tolerance.validity.valid && Number.isFinite(tolerance.valueAsNumber)) {
        suggestionTolerance = tolerance.valueAsNumber;
        const locationUrl = new URL(location.href);
        locationUrl.searchParams.set('rt_tolerance_min', String(suggestionTolerance));
        history.replaceState(history.state, '', locationUrl);
      }
      render();
    });
    render();
    section.append(element('p', 'Requires positive areas at ≥3 nominal levels, Spearman ρ ≥0.70 and a positive standard chromatogram signal. At each level the trend uses the median of positive peak areas. A zero or missing area does not count as a detection. Supporting peaks must pass the same criteria, share ≥3 detected levels, and lie within the tolerance of this peak. Each other adduct counts once.', 'note'));
  }

  function candidates(container, compound) {
    let picker;
    if (compound.candidates.length) {
      suggestCandidates(container, compound, feature => {
        picker.value = feature;
        picker.dispatchEvent(new Event('change'));
        picker.focus();
      });
    }
    const section = card(container, 'Candidate feature evidence');
    if (!compound.candidates.length) {
      section.append(element('p', 'No candidate features were reported.', 'note'));
      return;
    }
    section.append(element('p', 'Inspect raw MZmine peak areas and extracted ion chromatograms. Comparing candidates leaves the assignment unchanged. Only the accepted feature supplies areas for quantification.', 'note'));
    picker = element('select');
    picker.id = 'candidate-select';
    const label = element('label', `Inspect candidate (${compound.candidates.length} available)`);
    label.htmlFor = picker.id;
    const detail = element('div');
    for (const candidate of compound.candidates) {
      const assigned = compound.feature_id === candidate.feature_id;
      const option = new Option(candidateLabel(candidate) + (assigned ? ' · assigned' : ''), candidate.feature_id, false, assigned);
      picker.add(option);
    }
    section.append(label, picker);
    const comparison = element('select');
    const plots = element('div');
    if (compound.candidates.length > 1) {
      comparison.id = 'comparison-candidate';
      const label = element('label', 'Compare with another candidate on shared axes');
      label.htmlFor = comparison.id;
      section.append(label, comparison, plots);
    }
    section.append(element('h4', 'Inspected candidate details'), detail);
    const renderComparison = () => {
      clear(plots);
      if (comparison.value) compareCandidates(plots, compound.candidates[picker.selectedIndex],
        compound.candidates.find(candidate => String(candidate.feature_id) === comparison.value));
    };
    comparison.addEventListener('change', renderComparison);
    const render = () => {
      const selected = compound.candidates[picker.selectedIndex];
      const previous = comparison.value;
      comparison.replaceChildren(new Option('No comparison', ''));
      for (const candidate of compound.candidates) {
        if (candidate !== selected) comparison.add(new Option(candidateLabel(candidate), candidate.feature_id, false, String(candidate.feature_id) === previous));
      }
      renderComparison();
      showCandidate(detail, selected);
    };
    picker.addEventListener('change', render);
    render();
  }

  function fittedCharts(section, compound) {
    const model = compound.model;
    section.append(element('p', `Fitted quantifier · ${assignedLabel(compound)}. Peak area = intercept + slope × nominal mixture level.`, 'note'));
    const parameters = element('dl', null, 'identity-facts facts');
    facts(parameters, [['Slope', model.slope], ['Intercept', model.intercept], ['R²', model.r_squared], ['Weighting', model.weighting], ['Minimum fitted level', model.min_level], ['Maximum fitted level', model.max_level]]);
    section.append(parameters);
    const included = compound.calibration.filter((row) => row.included);
    const excluded = compound.calibration.filter((row) => !row.included);
    const levels = [model.min_level, model.max_level];
    const byInclusion = (field) => [...observations(included, field, 'Included'), ...observations(excluded, field, 'Excluded')];
    chart(section, 'Calibration curve', levelAxis, areaAxis, [...byInclusion('area'), {type: 'scatter', mode: 'lines', name: 'Fitted response', x: levels, y: levels.map((level) => model.intercept + model.slope * level)}]);
    chart(section, 'Residuals', levelAxis, 'Observed minus fitted peak area', byInclusion('residual'), 'No residuals reported.');
    chart(section, 'Back-calculated bias', levelAxis, 'Bias (%)', byInclusion('bias_percent'), 'No back-calculated bias reported.');
  }

  function calibration(container, compound) {
    const section = card(container, 'Calibration and diagnostics');
    if (compound.model) fittedCharts(section, compound);
    else section.append(element('p', 'No fitted calibration is available for this compound.', 'notice'));
    if (compound.calibration.length) {
      table(section, [['filename', 'Injection'], ['level', levelAxis], ['area', areaAxis], ['included', 'Included in fit'], ['exclusion', 'Reason for exclusion'], ['residual', 'Residual'], ['back_calculated', 'Back-calculated level'], ['bias_percent', 'Bias (%)']], compound.calibration);
    }
    if (compound.precision?.length) {
      const precision = card(container, 'Within-level precision');
      table(precision, [
        ['level', 'Level'], ['injections', 'Injections'], ['detected', 'Detected'],
        ['mean_area', 'Mean area', rounded], ['sd_area', 'SD area', rounded], ['cv_area_percent', 'CV area (%)', rounded],
        ['fitted', 'Fitted'], ['mean_back_calculated', 'Mean back-calculated level', rounded],
        ['sd_back_calculated', 'SD back-calculated level', rounded], ['cv_back_calculated_percent', 'CV back-calculated (%)', rounded],
        ['mean_bias_percent', 'Mean bias (%)', rounded]
      ], compound.precision);
    }
    if (!compound.model && !compound.samples.length) return;
    const estimates = card(container, 'Blank, QC and sample estimates');
    estimates.append(element('p', 'Estimates are relative to the fitted mixture scale. Interpret each estimate with its range flag. A dash denotes an unavailable value.', 'note'));
    const responseTraces = [];
    for (const role of ['sample', 'QC', 'blank']) {
      const rows = compound.samples.filter((row) => row.role === role && Number.isFinite(row.area));
      if (rows.length) responseTraces.push({type: 'scatter', mode: 'markers', name: role,
        x: rows.map((row) => plotText(row.sample_id)), y: rows.map((row) => row.area)});
    }
    chart(estimates, 'Sample, QC and blank responses', 'Injection', areaAxis, responseTraces, 'No measured responses.');
    const quantified = compound.samples.filter((row) => row.role === 'sample' && Number.isFinite(row.estimate));
    chart(estimates, 'Relative amounts across biological samples', 'Sample', levelAxis,
      quantified.length ? [{type: 'scatter', mode: 'markers', name: 'Within fitted range',
        x: quantified.map((row) => plotText(row.sample_id)), y: quantified.map((row) => row.estimate)}] : [],
      'No biological sample has a reportable estimate within the fitted range.');
    table(estimates, [['filename', 'Injection'], ['sample_id', 'Sample ID'], ['role', 'Role'], ['area', areaAxis], ['estimate', 'Estimated nominal level'], ['flag', 'Range or measurement flag']], compound.samples, 'No sample, blank or QC rows were reported.');
  }

  function referenceStructure(container, compound, source) {
    container.append(element('h4', 'Reference structure'));
    const reference = compound.reference_structure;
    if (!reference?.smiles) {
      container.append(element('p', 'No reference SMILES was saved for this Wikidata revision.', 'note'));
      return;
    }
    const property = element('a', `${source.textContent} · ${reference.property}`);
    property.href = `${source.href}#${encodeURIComponent(reference.property)}`;
    const details = element('details');
    details.append(element('summary', 'Saved reference SMILES'), element('code', reference.smiles, 'mono'));
    container.append(property, details);
    const smiles = structureDepiction.usableSmiles(reference.smiles);
    if (!smiles) {
      container.append(element('p', 'Depiction unavailable. The service needs a SMILES of at most 5000 bytes.', 'note'));
      return;
    }
    const button = element('button', 'Load reference depiction', 'button secondary');
    button.type = 'button';
    container.append(element('p', 'Loading this image sends the saved SMILES and your network address to the Natural Products API. The drawing represents the reference compound. Review the measured ions separately.', 'note'), button);
    button.addEventListener('click', () => {
      const image = element('img', null, 'structure-depiction');
      image.alt = `Wikidata reference structure for ${compound.label} (${compound.qid})`;
      image.referrerPolicy = 'no-referrer';
      image.addEventListener('error', () => image.replaceWith(element('p', 'Depiction unavailable from the external service. The saved reference SMILES is shown above.', 'note')), {once: true});
      button.replaceWith(image);
      image.src = structureDepiction.depictionUrl(smiles, 440, 300);
    }, {once: true});
  }

  function showCompound(compound) {
    if (!find('review-editor').hidden) displayAssignment(compound);
    const container = find('compound-detail');
    clear(container);
    const heading = element('div', null, 'section-heading');
    heading.append(element('span', 'COMPOUND RECORD', 'eyebrow'), element('h2', compound.label));
    container.append(heading);
    const identity = card(container, 'Identity and assignment');
    const source = element('a', `${compound.qid} · revision ${compound.revision}`);
    source.href = `https://www.wikidata.org/w/index.php?title=${encodeURIComponent(compound.qid)}&oldid=${encodeURIComponent(compound.revision)}`;
    const values = element('dl', null, 'identity-facts facts');
    facts(values, [['Wikidata source', source], ['Molecular formula', compound.formula], ['Mixture', compound.mix], ['Reported [M−H]− m/z', compound.reported_m_minus_h_mz], ['Status', compound.status], ['Assigned quantifier', assignedLabel(compound)]]);
    identity.append(values);
    if (compound.reason) identity.append(element('p', compound.reason, 'notice'));
    if (compound.evidence) identity.append(element('h4', 'Assignment evidence'), element('p', compound.evidence));
    identity.append(element('h4', 'Searched target ions'));
    const counts = new Map();
    for (const candidate of compound.candidates) counts.set(candidate.adduct, (counts.get(candidate.adduct) ?? 0) + 1);
    table(identity, [['adduct', 'Adduct'], ['target_mz', 'Target m/z'], ['count', 'Matching features']],
      compound.targets.map(target => ({...target, count: counts.get(target.adduct) ?? 0})), 'No target ions were reported.');
    referenceStructure(identity, compound, source);
    candidates(container, compound);
    calibration(container, compound);
  }

  async function load() {
    const response = await fetch('../standards/report.json', {cache: 'no-store', signal: AbortSignal.timeout(30000)});
    if (response.status === 404) throw new Error('No standards report has been published for this batch.');
    if (!response.ok) throw new Error(`Standards report request failed (HTTP ${response.status}).`);
    const original = await response.blob();
    const report = JSON.parse(await original.text());
    if (report.schema_version !== 1 || !Array.isArray(report.compounds) || !Array.isArray(report.levels)) throw new Error('Unsupported standards report format.');
    compounds = report.compounds;
    for (const compound of compounds) {
      if (compound.targets) continue;
      const target = {adduct: compound.adduct, target_mz: compound.target_mz};
      compound.targets = [target];
      for (const candidate of compound.candidates) Object.assign(candidate, target);
    }
    find('batch-facts').replaceChildren();
    find('mapping-content').replaceChildren();
    facts(find('batch-facts'), [['Batch', report.batch], ['Report stage', report.stage], ['Estimate unit', report.unit], ['Compounds', report.compounds.length]]);
    const picker = find('compound-select');
    const selected = picker.value;
    picker.replaceChildren();
    for (const compound of report.compounds) picker.add(new Option(`${compound.label} · ${compound.qid} · ${compound.status}`, compound.qid));
    table(find('mapping-content'), [['filename', 'Standard injection'], ['mix', 'Mixture'], ['level', levelAxis]], report.levels, 'No mapping rows.');
    find('provenance-content').textContent = JSON.stringify(report.provenance, null, 2);
    find('report').hidden = false;
    if (report.compounds.length) {
      picker.disabled = false;
      if (report.compounds.some(compound => compound.qid === selected)) picker.value = selected;
      showCompound(report.compounds[picker.selectedIndex]);
    }
    const download = find('download-report');
    if (download.href) URL.revokeObjectURL(download.href);
    download.href = URL.createObjectURL(original);
    download.hidden = false;
    find('status').textContent = report.compounds.length ? `${report.batch} · ${report.stage} report · ${report.compounds.length} compounds` : 'The report contains no compounds.';
  }

  load().then(() => {
    if (!token) return;
    find('review-directions').hidden = true;
    find('review-editor').hidden = false;
    return reviewAction('open');
  }).catch((error) => {
    find('status').classList.add('error');
    find('status').textContent = error.message;
  });
})();
