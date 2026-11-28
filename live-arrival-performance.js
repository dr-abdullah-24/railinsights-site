'use strict';

const MINUTE_MS = 60_000;
const WINDOW_MS = 30 * MINUTE_MS;

function locationCode(value) {
  return String(value ?? '').trim().padStart(5, '0');
}

function createLiveArrivalPerformance() {
  const stops = new Map();
  let firstMovementReceivedAt = null;

  function record(header, body, type, origin, now = Date.now()) {
    const actual = Number(body.actual_timestamp);
    const recentTiming = Number.isSafeInteger(actual) && actual > now - WINDOW_MS && actual <= now + MINUTE_MS;
    if (recentTiming && firstMovementReceivedAt === null) firstMovementReceivedAt = now;

    const passenger = type === 'express' || type === 'passenger';
    if (!passenger && type !== 'freight') return;

    const booked = Number(body.planned_timestamp);
    const comparison = passenger ? Number(body.gbtt_timestamp) : booked;
    const stanox = locationCode(body.loc_stanox);
    if (!/^\d{5}$/.test(stanox) || stanox === '00000' || !Number.isSafeInteger(booked) || booked <= 0) return;

    const plannedType = body.planned_event_type;
    const originDeparture = passenger && body.event_type === 'DEPARTURE' && plannedType === 'DEPARTURE' &&
      origin && booked === origin.planned && stanox === locationCode(origin.stanox);
    const plannedArrival = body.event_type === 'ARRIVAL' &&
      (plannedType === 'DESTINATION' || (passenger && plannedType === 'ARRIVAL'));
    if (!plannedArrival && !originDeparture) return;

    const key = JSON.stringify([body.train_id, stanox, booked, body.event_type]);
    const queuedAt = Number(header.msg_queue_timestamp) || now;
    const previous = stops.get(key);
    if (previous && queuedAt <= previous.queuedAt) return;

    const validTiming = recentTiming &&
      Number.isSafeInteger(comparison) && comparison > 0 && comparison <= 8.64e15;
    const onRoute = body.offroute_ind === false || body.offroute_ind === 'false';
    if (!validTiming || !onRoute) {
      if (previous) stops.set(key, { actual: previous.actual, queuedAt });
      return;
    }
    stops.set(key, { actual, queuedAt, passenger, originDeparture, lateness: actual - comparison });
  }

  function prune(now = Date.now()) {
    for (const [key, stop] of stops) {
      if (stop.actual <= now - WINDOW_MS) stops.delete(key);
    }
  }

  function snapshot(now = Date.now()) {
    const passenger = { total: 0, departures: 0, under3: 0 };
    const freight = { total: 0, within15: 0 };
    for (const stop of stops.values()) {
      if (stop.actual <= now - WINDOW_MS || stop.actual > now || stop.lateness === undefined) continue;
      if (stop.passenger) {
        passenger.total++;
        if (stop.originDeparture) passenger.departures++;
        if (stop.lateness < 3 * MINUTE_MS) passenger.under3++;
      } else {
        freight.total++;
        if (stop.lateness <= 15 * MINUTE_MS) freight.within15++;
      }
    }
    const observedMs = firstMovementReceivedAt === null ? null : Math.min(WINDOW_MS, Math.max(0, now - firstMovementReceivedAt));
    const observedMinutes = observedMs === null ? null : Math.floor(observedMs / MINUTE_MS);
    return { passenger, freight, observedMinutes };
  }

  return { record, snapshot, prune };
}

module.exports = { createLiveArrivalPerformance };
