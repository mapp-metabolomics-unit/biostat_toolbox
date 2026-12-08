const standardSuggestions = (() => {
  'use strict';

  function sortedMedian(values) {
    const middle = Math.floor(values.length / 2);
    return values.length % 2 ? values[middle] : (values[middle - 1] + values[middle]) / 2;
  }

  function response(candidate) {
    const groups = new Map();
    for (const {level, area} of candidate.points) {
      if (!Number.isFinite(level) || level <= 0) continue;
      if (!groups.has(level)) groups.set(level, []);
      if (Number.isFinite(area) && area > 0) groups.get(level).push(area);
    }
    const detectedLevels = new Map();
    const medians = [];
    for (const level of [...groups.keys()].sort((left, right) => left - right)) {
      const areas = groups.get(level);
      if (!areas.length) continue;
      areas.sort((left, right) => left - right);
      const median = sortedMedian(areas);
      medians.push(median);
      detectedLevels.set(level, median);
    }
    const rho = spearmanAgainstAscendingLevels(medians);
    const detected = detectedLevels.size;
    const reversals = medians.reduce((count, value, index) => count + (index > 0 && value < medians[index-1] ? 1 : 0), 0);
    const reason = detected < 3 ? 'Fewer than 3 detected levels' : rho === null ? 'Constant response' :
      rho < 0.7 ? 'Weak or reversed trend' : !candidate.traces.some(trace => trace.intensity.some(value => value > 0)) ? 'No positive standard trace' : '';
    return {feature: candidate.feature_id, adduct: candidate.adduct, rt: candidate.rt, rho, detected,
      total: groups.size, detectedLevels, reversals, reason, support: 0, partners: [], rank: null};
  }

  function spearmanAgainstAscendingLevels(values) {
    const count = values.length;
    if (count < 2) return null;
    const order = values.map((_, index) => index).sort((left, right) => values[left] - values[right]);
    const center = (count - 1) / 2;
    let covariance = 0, variance = 0;
    for (let first = 0; first < count;) {
      let end = first + 1;
      while (end < count && values[order[end]] === values[order[first]]) end++;
      const rank = (first + end - 1) / 2 - center;
      variance += (end - first) * rank ** 2;
      for (let index = first; index < end; index++) covariance += (order[index] - center) * rank;
      first = end;
    }
    if (!variance) return null;
    return covariance / Math.sqrt(variance * count * (count ** 2 - 1) / 12);
  }

  function compareEvidence(left, right) {
    return right.rho - left.rho || right.detected - left.detected || right.support - left.support;
  }

  function rankCandidates(candidates, tolerance) {
    if (!Number.isFinite(tolerance) || tolerance < 0) throw new RangeError('RT tolerance must be finite and nonnegative');
    const rows = candidates.map(response);
    const eligible = rows.filter(row => !row.reason).sort((left, right) => left.rt - right.rt);
    for (let index = 0; index < eligible.length; index++) {
      const left = eligible[index];
      for (let next = index + 1; next < eligible.length; next++) {
        const right = eligible[next];
        if (right.rt - left.rt > tolerance + Number.EPSILON * Math.max(1, right.rt)) break;
        if (left.adduct === right.adduct) continue;
        let shared = 0;
        for (const level of left.detectedLevels.keys()) {
          if (right.detectedLevels.has(level) && ++shared === 3) break;
        }
        if (shared < 3) continue;
        left.partners.push({adduct:right.adduct, feature:right.feature, delta:right.rt-left.rt});
        right.partners.push({adduct:left.adduct, feature:left.feature, delta:left.rt-right.rt});
      }
    }
    for (const row of eligible) row.support = new Set(row.partners.map(item => item.adduct)).size;
    eligible.sort(compareEvidence);
    for (let start = 0; start < eligible.length;) {
      let end = start + 1;
      while (end < eligible.length && compareEvidence(eligible[start], eligible[end]) === 0) end++;
      if (end === start + 1) eligible[start].rank = start + 1;
      else {
        const tied = eligible.slice(start, end);
        const levels = [...tied[0].detectedLevels.keys()].filter(level => tied.every(row => row.detectedLevels.has(level)));
        if (levels.length >= 3) {
          for (const row of tied) row.medianArea = sortedMedian(levels.map(level => row.detectedLevels.get(level)).sort((left,right) => left-right));
          tied.sort((left,right) => right.medianArea-left.medianArea);
        }
        const ions = tied.map(row => `${row.feature} (${row.adduct})${levels.length >= 3 ? ` = ${row.medianArea}` : ''}`).join(', ');
        const tie = `Tied on dilution trend, detected levels and adduct support. ${levels.length >= 3 ? `Median peak areas across ${levels.length} shared levels: ${ions}.` : `${ions} have ${levels.length} shared level(s). Intensity tie unresolved.`}`;
        tied.forEach((row,index) => {
          row.tie = tie;
          row.rank = index && row.medianArea === tied[index-1].medianArea ? tied[index-1].rank : start+index+1;
          eligible[start+index] = row;
        });
      }
      start = end;
    }
    return eligible.concat(rows.filter(row => row.reason));
  }

  function assignmentEvidence(row, tolerance) {
    const partners = row.partners.map(partner => `${partner.adduct} feature ${partner.feature}`).join(', ');
    const trend = row.rho === null ? 'unavailable' : row.rho.toFixed(3);
    const measurements = `Selected feature ${row.feature} (${row.adduct}), RT ${row.rt.toFixed(4)} min. Spearman ρ = ${trend} across ${row.detected}/${row.total} detected levels. Area decreases with increasing level: ${row.reversals}.`;
    if (row.reason) return `${measurements} Excluded from quantifier ranking: ${row.reason}.`;
    return `${measurements} Supporting adducts within ±${tolerance} min: ${row.support}${partners ? ` (${partners})` : ''}.${row.tie ? ` ${row.tie}` : ''}`;
  }

  return {rankCandidates, assignmentEvidence};
})();

if (typeof module !== 'undefined' && module.exports) module.exports = standardSuggestions;
