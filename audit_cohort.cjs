'use strict';
const fs = require('node:fs');
const path = require('node:path');
const file = process.argv[2] || path.join(__dirname, 'semiprime_191_numeric_copy.csv');
const [header, ...lines] = fs.readFileSync(file, 'utf8').replace(/^\uFEFF/, '').trim().split(/\r?\n/);
const names = header.split(',');
const rows = lines.map(line => Object.fromEntries(line.split(',').map((entry, i) => [names[i], Number(entry)])));
for (const key of ['P','A','Sw_over_A','Sw_open_over_A','discrete_prime_model_over_A']) {
  if (rows.some(row => !Number.isFinite(row[key]))) throw Error('Missing numeric column ' + key);
}
if (new Set(rows.map(row => row.P)).size !== 191 || rows.length !== 191) throw Error('Expected 191 distinct roots');
const mu = 1.1000483179;
const fields = ['Sw_over_A', 'Sw_open_over_A','discrete_prime_model_over_A'];
for (const [left, right, count] of [[10000,15000,67],[100000,110000,96],[3995000,4000000,28]]) {
  const band = rows.filter(row => left <= row.P && row.P < right);
  if (band.length !== count) throw Error('Unexpected root count for ' + left);
  for (const row of band) {
    if (Math.abs(row.Sw_open_over_A + 1/row.A - row.Sw_over_A) > 2e-12) throw Error('Endpoint correction at ' + row.P);
  }
  const peak = band.reduce((best, row) => row.Sw_over_A > best.Sw_over_A ? row : best);
  const means = Object.fromEntries(fields.map(field => [field, band.reduce((sum, row) => sum + row[field], 0)/band.length]));
  console.log(JSON.stringify({left, right, roots: band.length, means, peakRoot: peak.P, peakSwOverA: peak.Sw_over_A, peakMinusMu: peak.Sw_over_A - mu}));
}
