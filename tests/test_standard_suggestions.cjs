const {test} = require('node:test');
const assert = require('node:assert/strict');
const {rankCandidates, assignmentEvidence} = require('../dashboard/standard-suggestions.js');

function peak(feature, adduct, time, areas, levels = [1, 2, 3, 4, 5]) {
  return {feature_id: feature, adduct, rt: time,
    points: areas.map((area, index) => ({level: levels[index], area})), traces: [{intensity: [10]}]};
}

test('dilution trend, level coverage and distinct coeluting adducts rank in that order', () => {
  const candidates = [peak('best', 'H', 1, [2, 4, 6, 8, 10]), peak('short', 'H', 3, [1, 2, 4, 0, 0]),
    peak('rival', 'H', 2, [2, 4, 8, 6, 10]), peak('partner', 'Na', 1.05, [2, 4, 0, 6, 8]),
    peak('duplicate', 'Na', 1.02, [2, 4, 0, 6, 8]), peak('distant', 'K', 1.06, [2, 4, 0, 6, 8]),
    peak('zero', 'NH4', 1, [0, 0, 0, 0, 0]), peak('flat', 'Cl', 1, [2, 2, 2, 2, 2])];
  const [first] = rankCandidates(candidates, 0.05);
  assert.equal(first.feature, 'best'); assert.equal(first.detected, 5); assert.equal(first.support, 1);
  assert.deepEqual(first.partners.map(row => row.feature), ['duplicate', 'partner']);
  assert.equal(rankCandidates(candidates, 0.07)[0].support, 2);
  assert.equal(rankCandidates(candidates, 0)[0].support, 0);
  assert.ok(rankCandidates(candidates, 0.05).find(row => row.feature === 'short').rank < rankCandidates(candidates, 0.05).find(row => row.feature === 'rival').rank);
});

test('ties, reversals, non-detections and replicates have explicit consequences', () => {
  const repeated = peak('a', 'H', 3, [8, 0, 4, 2, 4, 200, 4], [4, 0.1, 2, 1, 3, 2, 2]);
  const same = {...repeated, feature_id: 'b'};
  const reversed = peak('c', 'Na', 3, [5, 4, 3, 2, 1]);
  const [first, second, last] = rankCandidates([same, reversed, repeated], 0.05);
  assert.equal(first.rank, 1); assert.equal(second.rank, 1); assert.equal(first.detected, 4);
  assert.equal(first.total, 5); assert.ok(Math.abs(first.rho - Math.sqrt(0.9)) < 1e-12);
  assert.equal(last.rank, null); assert.equal(first.support, 0);
});

test('support requires three shared detected levels and a measurable ion trace', () => {
  const main = peak('a','H',1,[0,1,2,4,0]);
  const other = peak('b','Na',1,[1,2,0,0,4]);
  const missing = {...peak('c','K',1,[1,2,3,4,5]), traces:[{intensity:[0]}]};
  const rows = rankCandidates([main,other,missing],0.05);
  assert.equal(rows.find(row => row.feature === 'c').rank,null);
  assert.ok(rows.every(row => row.support === 0));
});

test('assignment evidence records the selected ion and current coelution window', () => {
  const candidates = [peak('3647','[M+H]+',2.75,[1,2,4,3,8]), peak('3626','[M+Na]+',2.73,[2,4,0,6,8])];
  const evidence = tolerance => assignmentEvidence(rankCandidates(candidates,tolerance).find(row => row.feature === '3647'), tolerance);
  assert.equal(evidence(0.05), 'Selected feature 3647 ([M+H]+), RT 2.7500 min. Spearman ρ = 0.900 across 5/5 detected levels. Area decreases with increasing level: 1. Supporting adducts within ±0.05 min: 1 ([M+Na]+ feature 3626).');
  assert.match(evidence(0.01), /Supporting adducts within ±0\.01 min: 0\.$/);
});

test('a weaker selected ion retains its own evidence and the original tie', () => {
  const stronger = peak('4167','H',1,[20,40,60,80,100]);
  const weaker = peak('4179','Na',1,[2,4,6,8,10]);
  const [first, second] = rankCandidates([weaker,stronger],0.05);
  assert.equal(first.feature,'4167'); assert.equal(second.rank,2);
  for (const row of [first,second]) {
    const evidence = assignmentEvidence(row,0.05);
    assert.ok(evidence.startsWith(`Selected feature ${row.feature}`));
    assert.match(evidence,/tied/i);
    assert.match(evidence,/4167 \(H\) = 60/); assert.match(evidence,/4179 \(Na\) = 6/);
    assert.match(evidence,/5 shared levels/);
  }
});

test('sparse overlap leaves the original tie unresolved and absent areas cannot imply a trend', () => {
  const rows = rankCandidates([peak('left','H',1,[1,2,3,0,0]),peak('right','H',2,[0,0,10,20,30]),peak('missing','K',1,[0,0,0,0,0])],0.05);
  assert.deepEqual(rows.map(row=>row.rank),[1,1,null]);
  assert.match(assignmentEvidence(rows[0],0.05),/1 shared level.*unresolved/i);
  assert.match(assignmentEvidence(rows[2],0.05),/Fewer than 3 detected levels/);
});
