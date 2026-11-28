'use strict';

const BASE_URL = 'https://api.dataportal.orr.gov.uk/api/tables/';
const CACHE_MS = 6 * 60 * 60_000;
const RETRY_MS = 5 * 60_000;
const FREIGHT_REGIONS = [
  ['Eastern', 'eastern'],
  ['North West and Central', 'north_west_and_central'],
  ['Scotland', 'scotland'],
  ['Southern', 'southern'],
  ['Wales and Western', 'wales_and_western'],
];

async function readTable(table) {
  const response = await fetch(BASE_URL + table, {
    headers: { Accept: 'application/json' },
    signal: AbortSignal.timeout(8000),
  });
  if (!response.ok) throw new Error('ORR table unavailable: ' + table);
  const rows = await response.json();
  if (!Array.isArray(rows)) throw new Error('Unexpected ORR table format: ' + table);
  return rows;
}

function periodOrder(label) {
  const match = /^Apr (\d{4}) to Mar \d{4} \(Period (0[1-9]|1[0-3])\)$/.exec(label);
  return match ? Number(match[1]) * 100 + Number(match[2]) : 0;
}

function latestPairedPeriod(first, second) {
  const secondByPeriod = new Map(second.map(row => [row.time_period, row]));
  const latest = first.filter(row => periodOrder(row.time_period) && secondByPeriod.has(row.time_period))
    .sort((a, b) => periodOrder(b.time_period) - periodOrder(a.time_period))[0];
  if (!latest) throw new Error('ORR tables have no shared reporting period');
  return [latest, secondByPeriod.get(latest.time_period)];
}

function percentage(value) {
  if (value === null || value === undefined || String(value).trim() === '') return null;
  const number = Number(value);
  return Number.isFinite(number) && number >= 0 && number <= 100 ? number : null;
}

function cachedReport(load) {
  let snapshot;
  let request;
  let retryAt = 0;
  return async () => {
    if (!request && Date.now() >= retryAt) {
      request = load().then(data => {
        snapshot = { ...data, stale: false };
        retryAt = Date.now() + CACHE_MS;
      }).catch(() => {
        if (snapshot) snapshot = { ...snapshot, stale: true };
        retryAt = Date.now() + RETRY_MS;
      }).finally(() => { request = undefined; });
    }
    await request;
    return snapshot ?? null;
  };
}

const getPassenger = cachedReport(async () => {
  const [punctuality, cancellations] = await Promise.all([
    readTable('performance/3138'),
    readTable('performance/3124'),
  ]);
  const [timing, cancelled] = latestPairedPeriod(
    punctuality.filter(row => row.operator === 'Great Britain'),
    cancellations.filter(row => row.national_or_operator === 'Great Britain'),
  );
  return {
    period: timing.time_period,
    onTime: percentage(timing.on_time_within_59_seconds),
    timeTo3: percentage(timing.time_to_3),
    cancellations: percentage(cancelled.periodic_cancellations_percentage),
  };
});

const getFreight = cachedReport(async () => {
  const [fcals, cancellations] = await Promise.all([
    readTable('usage/1361'),
    readTable('usage/1351'),
  ]);
  const [fcal, cancelled] = latestPairedPeriod(fcals, cancellations);
  return {
    period: fcal.time_period,
    regions: FREIGHT_REGIONS.map(([name, key]) => ({
      name,
      fcal: percentage(fcal[key + '_periodic_percentage']),
      cancellations: percentage(cancelled[key + '_periodic_percentage']),
    })),
  };
});

async function getPublishedPerformance() {
  const [passenger, freight] = await Promise.all([getPassenger(), getFreight()]);
  return { passenger, freight };
}

module.exports = { getPublishedPerformance };
