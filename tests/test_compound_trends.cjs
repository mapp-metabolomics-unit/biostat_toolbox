const {test} = require('node:test');
const assert = require('node:assert/strict');
const {groupPlot, summaryCsv, injectionsCsv, comparePlots, comparisonCsv} = require('../dashboard/compound-trends/trends.js');

function injection(filename, sample_id, part, area, estimate, flag) {
  return {filename, sample_id, groups: {part}, area, estimate, flag};
}

const compound = {qid: 'Q123', label: 'Test compound', revision: '789', feature_id: '42', adduct: '[M+H]+', samples: [
  injection('alpha-1', 'alpha', 'Leaf', 20, 2, 'in_range'),
  injection('alpha-2', 'alpha', 'Leaf', 40, 4, 'in_range'),
  injection('beta', 'beta', 'Leaf', 90, 9, 'in_range'),
  injection('gamma', 'gamma', 'Leaf', 150, 15, 'above_range'),
  injection('delta', 'delta', 'Stem', 0, null, 'not_detected'),
  injection('epsilon', 'epsilon', null, null, null, 'not_detected'),
]};

test('each biological sample contributes one median and censored groups remain visible', () => {
  const plot = groupPlot(compound, 'part', 'estimate', 'nominal mixture level');
  assert.deepEqual(plot.bars, [
    {group: 'Leaf', value: 6, contributingSamples: 2, totalSamples: 3, contributingInjections: 3, totalInjections: 4},
    {group: 'Stem', value: null, contributingSamples: 0, totalSamples: 1, contributingInjections: 0, totalInjections: 1},
    {group: null, value: null, contributingSamples: 0, totalSamples: 1, contributingInjections: 0, totalInjections: 1},
  ]);
});

test('raw area retains a measured zero and observations outside the curve, while a missing measurement stays empty', () => {
  const plot = groupPlot(compound, null, 'area', 'MZmine peak area');
  assert.deepEqual(plot.bars.map(bar => [bar.group, bar.value, bar.contributingInjections]), [
    ['alpha', 30, 2], ['beta', 90, 1], ['delta', 0, 1], ['epsilon', null, 0], ['gamma', 150, 1],
  ]);
});

test('CSV downloads reproduce the selected bars and preserve included and excluded injection records', () => {
  const part = 'Leaf, "young"\napical';
  const source = {...compound, samples: [
    injection('=untrusted()', 'first', part, 10, 1, 'in_range'),
    injection('second.mzML', 'second', part, 0, null, 'not_detected'),
  ]};
  const plot = groupPlot(source, 'part', 'estimate', 'nominal mixture level');
  const prefix = 'Q123,42,part,"Leaf, ""young""\napical",estimate,nominal mixture level,';
  assert.equal(summaryCsv(plot),
    'qid,feature_id,group_key,group,metric,unit,median,contributing_samples,total_samples,contributing_injections,total_injections\r\n' +
    prefix + '1,1,2,1,2\r\n');
  assert.equal(injectionsCsv(plot),
    'qid,feature_id,group_key,group,metric,unit,sample_id,filename,area,estimate,flag,included,metric_value\r\n' +
    prefix + "first,'=untrusted(),10,1,in_range,true,1\r\n" +
    prefix + 'second,second.mzML,0,,not_detected,false,\r\n');
  const raw = groupPlot(source, null, 'area', 'MZmine peak area');
  assert.match(injectionsCsv(raw), /Q123,42,sample_id,second,area,MZmine peak area,second,second\.mzML,0,,not_detected,true,0\r\n/);
});

test('comparison groups selected compounds on one axis and exports the matching series', () => {
  const second = {...compound, qid: 'Q456', samples: [injection('second', 'second', 'Leaf', 60, 12, 'in_range')]};
  const firstPlot = groupPlot(compound, 'part', 'estimate', 'nominal mixture level');
  const secondPlot = groupPlot(second, 'part', 'estimate', 'nominal mixture level');
  const combined = comparePlots([firstPlot, secondPlot]);
  assert.equal(combined.maximum, 12);
  assert.deepEqual(combined.groups.get('Leaf').map(({bar}) => bar.value), [6, 12]);
  assert.equal(combined.groups.get('Stem')[0].bar.value, null);
  assert.equal(comparePlots([firstPlot]).maximum, 6);
  assert.equal(comparePlots([]).groups.size, 0);
  for (const exporter of [summaryCsv, injectionsCsv]) {
    const text = comparisonCsv([firstPlot, secondPlot], exporter);
    assert.equal(text.match(/qid,feature_id/g).length, 1);
    assert.ok(text.includes('Q456,42,part,Leaf'));
    assert.equal(comparisonCsv([firstPlot], exporter), exporter(firstPlot));
  }
});
