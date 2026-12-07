'use strict';
// TD live WebSocket bridge — Confluent Kafka → browser clients
// Run: npm install && npm start
// Serves: ws://localhost:3000  and  http://localhost:3000/status

const { Kafka, PartitionAssigners, AssignerProtocol } = require('kafkajs');

// Java/Python Kafka clients use "range" (lowercase) as their default protocol name.
// KafkaJS uses "RoundRobin" (capitalised) — zero overlap = INCONSISTENT_GROUP_PROTOCOL.
// This wrapper re-uses KafkaJS round-robin logic but announces the protocol as "range"
// so we share a common name with whatever is already in the consumer group.
const RangeCompatAssigner = ({ cluster, logger }) => {
  const rr = PartitionAssigners.roundRobin({ cluster, logger });
  return {
    ...rr,
    name: 'range',
    protocol(subscription) {
      const base = rr.protocol(subscription);
      return { ...base, name: 'range' };
    },
  };
};
const WebSocket  = require('ws');
const http       = require('http');
const fs         = require('fs');
const vm         = require('vm');
const { gunzipSync } = require('node:zlib');
const { getPublishedPerformance } = require('./orr-performance');
const { createLiveArrivalPerformance } = require('./live-arrival-performance');
const { createSpeedRestrictionStore } = require('./speed-restrictions');

// ── Berth lookup ─────────────────────────────────────────────────────────────
const berthJs = fs.readFileSync('./data/berth-locations.js', 'utf8');
const ctx = { window: {} };
vm.createContext(ctx);
vm.runInContext(berthJs, ctx);

const berthLookup = new Map(); // "TD:berth" → { lat, lon, name }
for (const loc of ctx.window.BERTH_DATA.locations) {
  for (const b of (loc.b || [])) {
    const key = `${loc.td}:${b}`;
    if (!berthLookup.has(key)) {
      berthLookup.set(key, { lat: loc.lat, lon: loc.lon, name: loc.n });
    }
  }
}
console.log(`[Berths] ${berthLookup.size} entries from ${ctx.window.BERTH_DATA.locations.length} locations`);


const RailPosition = require('./assets/rail-position.js');
const qualityContext = { window: {} };
vm.runInNewContext(fs.readFileSync('./data/berth-quality.js', 'utf8'), qualityContext);
vm.runInNewContext(fs.readFileSync('./data/uk-boundary.js', 'utf8'), qualityContext);
const positionQuality = qualityContext.window.BERTH_QUALITY;
const { createRouteLookup } = require('./assets/wtt-routes.js');
const findScheduledRoute = createRouteLookup(JSON.parse(gunzipSync(fs.readFileSync('./data/wtt_routes.json.gz'))));

// ── Train state ───────────────────────────────────────────────────────────────
// headcode → { lat, lon, name, td, berth, type, ts }
const trainState = new Map();
// headcode → { delay: number (mins, + = late), status: string, ts: number }
const trustState = new Map();
// headcode → activation identity and CIF schedule UID
const uidMap = new Map();
const sessionCancelCounts = { all: 0, freight: 0, passenger: 0 };
const liveArrivalPerformance = createLiveArrivalPerformance();

function classifyTrain(hc) {
  if (!hc) return 'special';
  switch (hc[0]) {
    case '0': return 'loco';
    case '1': return 'express';
    case '2': return 'passenger';
    case '5': return 'ecs';
    case '3': case '4': case '6': case '7': case '8': return 'freight';
    case '9': return 'special';
    default:  return 'special';
  }
}

function isBlank(descr) {
  return !descr || !descr.trim() || descr.trim() === '0000';
}

// A new unmapped berth must not inherit an old coordinate with a fresh timestamp.
function updateTDPosition({ area_id, to, descr, ts }) {
  if (isBlank(descr)) return;
  const hc = descr.trim();
  const n = Number(ts);
  const stamp = Number.isFinite(n) && n > 0 && n <= Date.now() + 30000 ? n : Date.now();
  trainState.set(hc, RailPosition.resolve({
    td: area_id, berth: to, type: classifyTrain(hc), ts: stamp,
    name: berthLookup.get(`${area_id}:${to}`)?.name || 'Unknown berth',
  }, positionQuality, qualityContext.window.UK_OPERATIONAL_MASK));
}
function handleCA(msg) { updateTDPosition(msg); }
function handleCB({ descr }) {
  if (!isBlank(descr)) trainState.delete(descr.trim());
}
function handleCC(msg) { updateTDPosition(msg); }

function handleTRUST(msg) {
  const header = msg.header;
  const body   = msg.body;
  if (!header || !body) return;
  const trainId = body.train_id;
  if (typeof trainId !== 'string' || trainId.length < 6) return;
  const hc = trainId.substring(2, 6);

  if (header.msg_type === '0001') {
    const previous = trustState.get(hc);
    if (previous?.trainId && previous.trainId !== trainId) trustState.delete(hc);
    const uid = body.train_uid || null;
    const origin = { stanox: body.sched_origin_stanox, planned: Number(body.origin_dep_timestamp) };
    uidMap.set(hc, { trainId, uid, origin });
    if (previous?.trainId === trainId) {
      previous.route = findScheduledRoute({ headcode: hc, uid, serviceCode: previous.serviceCode, planned: previous.planned });
    }
    return;
  }

  if (header.msg_type === '0003') {
    const activation = uidMap.get(hc);
    const matchingActivation = activation?.trainId === trainId ? activation : null;
    // Retain each eligible stop before the latest-per-headcode view drops older reports.
    liveArrivalPerformance.record(header, body, classifyTrain(hc), matchingActivation?.origin);
    const actual = Number(body.actual_timestamp);
    if (Number.isSafeInteger(actual) && actual > 0 && actual <= Date.now() + 60_000) {
      const existing = trustState.get(hc);
      const prev = existing?.trainId === trainId ? existing : {};
      const uid = matchingActivation?.uid ?? null;
      const planned = body.planned_timestamp ? Number(body.planned_timestamp) : null;
      const eventType = body.event_type || '';
      const stanox = body.loc_stanox || '';
      const queuedAt = Number(header.msg_queue_timestamp) || Date.now();
      const sameEvent = planned > 0 && stanox && prev.planned === planned
        && prev.stanox === stanox && prev.eventType === eventType;
      if (sameEvent && queuedAt < prev.queuedAt) return;
      const sameEventCorrection = sameEvent && (body.correction_ind === true || body.correction_ind === 'true');
      if (!sameEventCorrection && (actual < existing?.actual || (actual === existing?.actual && queuedAt <= existing.queuedAt))) return;
      const serviceCode = body.train_service_code || prev.serviceCode || '';
      const variation = String(body.timetable_variation ?? '').trim();
      trustState.set(hc, {
        trainId,
        delay: /^-?\d+$/.test(variation) && Number.isSafeInteger(Number(variation)) ? Number(variation) : null,
        status: String(body.variation_status || '').trim().toUpperCase(),
        planned,
        actual,
        queuedAt,
        stanox,
        offRoute: body.offroute_ind === true || body.offroute_ind === 'true',
        terminated: body.train_terminated === true || body.train_terminated === 'true',
        nextRunMin:  body.next_report_run_time ? Number(body.next_report_run_time) : null,
        eventType,
        platform:    body.platform    || '',
        serviceCode,
        route: findScheduledRoute({ headcode: hc, uid, serviceCode, planned }),
        cancelled:   prev.cancelled || false,
        cancelCode:  prev.cancelCode || '',
        cancelledAt: prev.cancelledAt,
        ts: Date.now(),
      });
    }
  } else if (header.msg_type === '0002') {
    const type = classifyTrain(hc);
    sessionCancelCounts.all++;
    if (type === 'freight') sessionCancelCounts.freight++;
    if (type === 'express' || type === 'passenger') sessionCancelCounts.passenger++;
    const existing = trustState.get(hc);
    const previous = existing?.trainId === trainId ? existing : {};
    trustState.set(hc, { ...previous, trainId, cancelled: true, cancelCode: body.cancel_reason_code || '', cancelledAt: Date.now() });
  } else if (header.msg_type === '0005') {
    const existing = trustState.get(hc);
    if (existing?.trainId !== trainId || !existing.cancelled) return;
    if (existing.ts === undefined) trustState.delete(hc);
    else trustState.set(hc, { ...existing, cancelled: false, cancelCode: '', cancelledAt: undefined });
  }
}

// ── HTTP + WebSocket server ───────────────────────────────────────────────────
let incidentFeedRequest;
let incidentFeedRetryAt = 0;
const defaultIncidentFeedUrl = 'https://api1.raildata.org.uk/1010-knowlegebase-incidents-xml-feed1_0/incidents.xml';

function getIncidentFeed() {
  const endpoint = process.env.NATIONAL_RAIL_INCIDENTS_URL || defaultIncidentFeedUrl;
  const apiKey = process.env.NATIONAL_RAIL_INCIDENTS_API_KEY;
  if (!apiKey) return Promise.resolve({ status: 503 });
  if (Date.now() < incidentFeedRetryAt) return incidentFeedRequest;

  incidentFeedRetryAt = Date.now() + 300_000;
  incidentFeedRequest = (async () => {
    try {
      const url = new URL(endpoint);
      if (url.protocol !== 'https:' || !/\.(raildata\.org\.uk|nationalrail\.co\.uk)$/.test(url.hostname)) {
        throw new Error('Invalid National Rail incidents endpoint');
      }
      const response = await fetch(url, {
        headers: { 'x-apikey': apiKey, Accept: 'application/xml' },
        redirect: 'error',
        signal: AbortSignal.timeout(8000),
      });
      if (!response.ok) throw new Error('National Rail feed unavailable');
      const xml = await response.text();
      return { status: 200, xml };
    } catch {
      incidentFeedRetryAt = Date.now() + 60_000;
      return { status: 502 };
    }
  })();
  return incidentFeedRequest;
}

const speedRestrictions = createSpeedRestrictionStore({
  cachePath: process.env.NETWORK_RAIL_TSR_CACHE_PATH,
  snapshotPath: process.env.NETWORK_RAIL_TSR_SNAPSHOT_PATH,
});
let restrictionFeedReady = false;

const httpServer = http.createServer(async (req, res) => {
  res.setHeader('Access-Control-Allow-Origin', '*');
  res.setHeader('Access-Control-Allow-Methods', 'GET');
  if (req.method === 'GET' && req.url === '/speed-restrictions') {
    const report = await speedRestrictions.report();
    res.writeHead(report ? 200 : 503, {
      'Content-Type': 'application/json; charset=utf-8',
      'Cache-Control': 'no-store',
    });
    res.end(JSON.stringify(report ?? { waitingForNotice: restrictionFeedReady }));
    return;
  }
  if (req.method === 'GET' && req.url === '/published-performance') {
    const report = await getPublishedPerformance();
    res.writeHead(report.passenger || report.freight ? 200 : 503, {
      'Content-Type': 'application/json; charset=utf-8',
      'Cache-Control': 'no-store',
    });
    res.end(JSON.stringify(report));
    return;
  }
  if (req.method === 'GET' && req.url === '/rail-incidents') {
    const { status, xml } = await getIncidentFeed();
    res.writeHead(status, {
      'Content-Type': 'text/plain; charset=utf-8',
      'X-Content-Type-Options': 'nosniff',
      'Cache-Control': status === 200 ? 'public, max-age=60' : 'no-store',
    });
    res.end(xml);
    return;
  }
  if (req.url === '/status') {
    res.writeHead(200, { 'Content-Type': 'application/json' });
    res.end(JSON.stringify({ trains: trainState.size, berths: berthLookup.size, uptime: Math.round(process.uptime()), clients: wss.clients.size }));
    return;
  }
  res.writeHead(404);
  res.end('Not found');
});

const wss = new WebSocket.Server({ server: httpServer });

function buildPayload() {
  const trains = {};
  for (const [hc, t] of trainState) {
    const trust = trustState.get(hc);
    const activation = uidMap.get(hc);
    const uid = (!trust || activation?.trainId === trust.trainId) ? activation?.uid || null : null;
    trains[hc] = trust ? {
      ...t,
      uid,
      serviceCode: trust.serviceCode || null,
      ...(trust.route ? { scheduledOrigin: trust.route.origin, scheduledDestination: trust.route.destination } : {}),
      delay:       trust.delay,
      delayTs:     trust.ts,
      delayStatus: trust.status,
      planned:     trust.planned,
      actual:      trust.actual,
      offRoute:    trust.offRoute,
      terminated:  trust.terminated,
      nextRunMin:  trust.nextRunMin,
      eventType:   trust.eventType,
      platform:    trust.platform,
      cancelled:   trust.cancelled  || false,
      cancelCode:  trust.cancelCode || '',
    } : { ...t, uid, serviceCode: null };
  }
  const now = Date.now();
  return JSON.stringify({
    type: 'state', trains, count: trainState.size,
    cancelCount: sessionCancelCounts.all, cancelCounts: sessionCancelCounts,
    arrivals: liveArrivalPerformance.snapshot(now), ts: now,
  });
}

let broadcastPending = false;
function scheduleBroadcast() {
  if (broadcastPending || wss.clients.size === 0) return;
  broadcastPending = true;
  setTimeout(() => {
    broadcastPending = false;
    const payload = buildPayload();
    for (const client of wss.clients) {
      if (client.readyState === WebSocket.OPEN) {
        try { client.send(payload); } catch {}
      }
    }
  }, 400); // max ~2.5 broadcasts/sec regardless of message volume
}

wss.on('connection', (ws, req) => {
  console.log(`[WS] + client (${wss.clients.size} total) from ${req.socket.remoteAddress}`);
  try { ws.send(buildPayload()); } catch {}
  ws.on('close', () => console.log(`[WS] - client (${wss.clients.size} remaining)`));
  ws.on('error', () => {});
});

const PORT = process.env.PORT || 3000;
httpServer.listen(PORT, () => {
  console.log(`[HTTP] http://localhost:${PORT}/status`);
  console.log(`[WS]   ws://localhost:${PORT}`);
});

// ── Kafka consumer ────────────────────────────────────────────────────────────
const kafka = new Kafka({
  clientId: 'railinsights-live-td',
  brokers: ['pkc-z3p1v0.europe-west2.gcp.confluent.cloud:9092'],
  ssl: true,
  sasl: { mechanism: 'plain', username: 'Y2RFWHM6GEJLEBKG', password: 'cflt7XBjbZNiqZhujMYJL6nvRog+c26a+++1DGqBdItzLK7m/sLJuCBga02d6S5w' },
  retry: { retries: 20, initialRetryTime: 3000, factor: 1.5, maxRetryTime: 60000 }
});

const consumer = kafka.consumer({
  groupId: 'SC-17cd3bcc-d000-4ffb-b5d6-2fe7a4742228',
  partitionAssigners: [RangeCompatAssigner, PartitionAssigners.roundRobin],
  sessionTimeout: 30000,
  heartbeatInterval: 3000,
  readUncommitted: false
});

const restrictionConsumer = kafka.consumer({
  groupId: process.env.NETWORK_RAIL_TSR_GROUP_ID || 'SC-e6dae970-6709-4eb7-89fa-89bb1c315df3',
  allowAutoTopicCreation: false,
  partitionAssigners: [RangeCompatAssigner, PartitionAssigners.roundRobin],
  retry: { retries: 2 },
});
let restrictionRetry;
let shuttingDown = false;

function retryRestrictionConsumer() {
  if (shuttingDown || restrictionRetry) return;
  restrictionRetry = setTimeout(async () => {
    restrictionRetry = undefined;
    await restrictionConsumer.disconnect().catch(() => {});
    if (!shuttingDown) startRestrictionConsumer();
  }, 60_000);
}

restrictionConsumer.on(restrictionConsumer.events.CRASH, ({ payload }) => {
  restrictionFeedReady = false;
  console.error('[TSR] Consumer interrupted:', payload.error?.message);
  if (!payload.restart) retryRestrictionConsumer();
});
restrictionConsumer.on(restrictionConsumer.events.GROUP_JOIN, ({ payload }) => {
  restrictionFeedReady = Boolean(payload.memberAssignment.TSR_ALL_ROUTE?.length);
});
restrictionConsumer.on(restrictionConsumer.events.DISCONNECT, () => { restrictionFeedReady = false; });

async function startRestrictionConsumer() {
  try {
    await restrictionConsumer.connect();
    await restrictionConsumer.subscribe({ topic: 'TSR_ALL_ROUTE', fromBeginning: true });
    await restrictionConsumer.run({
      autoCommit: false,
      async eachMessage({ message }) {
        if (!message.value) return;
        let snapshot;
        try {
          snapshot = JSON.parse(message.value.toString());
        } catch {
          console.warn('[TSR] Ignored an invalid notice message');
          return;
        }
        try {
          await speedRestrictions.record(snapshot);
        } catch (error) {
          console.warn('[TSR] Notice retained in memory; cache write failed:', error.code);
        }
      },
    });
  } catch (error) {
    console.error('[TSR] Unable to subscribe:', error.message);
    await restrictionConsumer.disconnect().catch(() => {});
    retryRestrictionConsumer();
  }
}

let msgCount = 0;

// Periodic stats regardless of message flow — diagnoses a silent Kafka idle
setInterval(() => {
  console.log(`[Kafka] ${msgCount} msgs/15s | trains tracked: ${trainState.size} | trust entries: ${trustState.size} | WS clients: ${wss.clients.size}`);
  msgCount = 0;
}, 15_000);

// Purge stale trust entries (older than 1 hour) so yesterday's delays don't persist
setInterval(() => {
  liveArrivalPerformance.prune();
  const cutoff = Date.now() - 60 * 60 * 1000;
  for (const [hc, t] of trustState) {
    if (Math.max(t.ts ?? 0, t.cancelledAt ?? 0) < cutoff) trustState.delete(hc);
  }
}, 10 * 60 * 1000);

async function startConsumer() {
  console.log('[Kafka] Connecting to Confluent Cloud...');
  await consumer.connect();
  console.log('[Kafka] Connected');

  // Log non-fatal KafkaJS errors (auth failures, assignment issues, etc.)
  consumer.on(consumer.events.CRASH, ({ payload }) => {
    console.error('[Kafka] CRASH event:', payload.error?.message ?? payload);
  });
  consumer.on(consumer.events.GROUP_JOIN, ({ payload }) => {
    console.log(`[Kafka] Joined group — memberId: ${payload.memberId}`);
  });
  consumer.on(consumer.events.STOP, () => {
    console.warn('[Kafka] Consumer stopped unexpectedly');
  });

  const eachMessage = async ({ topic, message }) => {
    msgCount++;
    try {
      const arr = JSON.parse(message.value.toString());
      let changed = false;
      for (const item of arr) {
        if (topic === 'TRAIN_MVT_ALL_TOC') {
          handleTRUST(item); changed = true;
        } else if (item.CA_MSG) { handleCA(item.CA_MSG); changed = true; }
        else if (item.CB_MSG) { handleCB(item.CB_MSG); changed = true; }
        else if (item.CC_MSG) { handleCC(item.CC_MSG); changed = true; }
        // CT_MSG = heartbeat, ignore
      }
      if (changed) scheduleBroadcast();
    } catch { /* malformed JSON — skip silently */ }
  };

  // After a crash KafkaJS leaves internal `running = true`, so calling run()
  // again just warns and returns immediately — looping forever. Fix: fully
  // disconnect → connect → subscribe before every run attempt, which resets
  // the internal state. Subscribe is inside the loop for the same reason.
  while (true) {
    try {
      await consumer.subscribe({ topic: 'TD_ALL_SIG_AREA', fromBeginning: false });
      await consumer.subscribe({ topic: 'TRAIN_MVT_ALL_TOC', fromBeginning: false });
      console.log('[Kafka] Subscribed — waiting for TD + TRUST messages...');
      await consumer.run({ eachMessage });
    } catch (err) {
      console.error('[Kafka] run() error:', err.message);
    }
    // Wait out the old member's session timeout (30s) before rejoining.
    console.warn('[Kafka] Consumer stopped — rejoining in 35s...');
    await new Promise(r => setTimeout(r, 35_000));
    console.log('[Kafka] Reconnecting consumer...');
    try { await consumer.disconnect(); } catch {}
    try {
      await consumer.connect();
    } catch (err) {
      console.error('[Kafka] Reconnect failed:', err.message);
    }
  }
}

startRestrictionConsumer();
startConsumer().catch(err => {
  console.error('[Kafka] Fatal error:', err.message);
  process.exit(1);
});

const shutdown = async () => {
  shuttingDown = true;
  clearTimeout(restrictionRetry);
  console.log('\n[Server] Shutting down gracefully...');
  await Promise.allSettled([consumer.disconnect(), restrictionConsumer.disconnect()]);
  httpServer.close(() => process.exit(0));
  setTimeout(() => process.exit(0), 5000);
};
process.on('SIGTERM', shutdown);
process.on('SIGINT',  shutdown);
