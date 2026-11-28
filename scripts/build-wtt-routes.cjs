'use strict';

const fs = require('node:fs');
const path = require('node:path');
const { gzipSync } = require('node:zlib');

const dataDir = path.join(__dirname, '..', 'data');
const { locs, svcs } = JSON.parse(fs.readFileSync(path.join(dataDir, 'wtt_data.json'), 'utf8'));
const rows = svcs.filter(s => s.h && s.u && s.or != null && s.ds != null && s.ot && s.dt && s.do && s.rd)
  .map(s => JSON.stringify([s.h, s.u, s.sc, s.or, s.ds, s.ot, s.dt, s.do, s.rd]));
const uniqueRows = [...new Set(rows)];
const json = '{"locs":' + JSON.stringify(locs) + ',"routes":[' + uniqueRows.join(',') + ']}';
fs.writeFileSync(path.join(dataDir, 'wtt_routes.json.gz'), gzipSync(json));
console.log('Wrote ' + uniqueRows.length + ' WTT route records.');
