'use strict';

const reportClock = new Intl.DateTimeFormat('en-GB', {
  timeZone: 'Europe/London', year: 'numeric', month: '2-digit', day: '2-digit',
  hour: '2-digit', minute: '2-digit', hourCycle: 'h23',
});
const dayNumbers = { SU: 0, M: 1, T: 2, TU: 2, W: 3, TH: 4, F: 5, S: 6 };
const dayMs = 86_400_000;
const dayMinutes = 1440;

function dayMask(code) {
  if (code === 'DAILY') return 0b1111111;
  if (code === 'EWD') return 0b0111110;
  const mode = code.slice(-1);
  const days = code.slice(0, -1);
  const tokens = days.match(/SU|TH|TU|[MTWFS]/g) || [];
  if ((mode !== 'O' && mode !== 'X') || tokens.join('') !== days) return 0;
  const mask = tokens.reduce((result, token) => result | (1 << dayNumbers[token]), 0);
  return mode === 'O' ? mask : 0b1111110 & ~mask;
}

function dateValue(value) {
  const [day, month, year] = value.split('/').map(Number);
  return Date.UTC(year, month - 1, day);
}

function minutes(value) {
  const [hour, minute] = value.split(':').map(Number);
  return hour * 60 + minute;
}

function createRouteLookup({ locs, routes }) {
  const byUid = new Map();
  const byService = new Map();
  for (const [headcode, uid, serviceCode, originId, destinationId, departure, arrival, dates, days] of routes) {
    const [first, last = first] = dates.split(' to ');
    const origin = locs[originId];
    const destination = locs[destinationId];
    const start = minutes(departure);
    const end = minutes(arrival);
    if (!origin || !destination || !Number.isFinite(start) || !Number.isFinite(end)) continue;
    const route = {
      headcode, origin, destination, start, end: end < start ? end + dayMinutes : end,
      first: dateValue(first), last: dateValue(last), days: dayMask(days.toUpperCase()),
    };
    const uidRoutes = byUid.get(uid) || [];
    uidRoutes.push(route);
    byUid.set(uid, uidRoutes);
    if (serviceCode) {
      const key = headcode + ':' + serviceCode;
      const serviceRoutes = byService.get(key) || [];
      serviceRoutes.push(route);
      byService.set(key, serviceRoutes);
    }
  }

  return function findRoute({ headcode, uid, serviceCode, planned }) {
    const candidates = uid ? byUid.get(uid) : byService.get(headcode + ':' + serviceCode);
    if (!candidates || !Number.isFinite(planned) || planned <= 0 || !Number.isFinite(new Date(planned).getTime())) return null;
    const parts = Object.fromEntries(reportClock.formatToParts(planned).map(({ type, value }) => [type, Number(value)]));
    const reportDay = Date.UTC(parts.year, parts.month - 1, parts.day);
    const reportMinute = parts.hour * 60 + parts.minute;
    const matches = candidates.filter(route => route.headcode === headcode && [0, 1].some(daysBack => {
      const date = reportDay - daysBack * dayMs;
      const time = reportMinute + daysBack * dayMinutes;
      return date >= route.first && date <= route.last && Boolean(route.days & (1 << new Date(date).getUTCDay())) &&
        time >= route.start && time <= route.end;
    }));
    const first = matches[0];
    if (!first || matches.some(route => route.origin !== first.origin || route.destination !== first.destination)) return null;
    return { origin: first.origin, destination: first.destination };
  };
}

module.exports = { createRouteLookup };
