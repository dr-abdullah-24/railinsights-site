'use strict';

const fs = require('node:fs/promises');

function timestamp(value) {
  const number = Number(value);
  return Number.isSafeInteger(number) && number > 0 && number <= 8.64e15 ? number : null;
}

function field(value) {
  return typeof value === 'string' ? value.trim() : '';
}

function speed(value) {
  const number = Number(value);
  return Number.isSafeInteger(number) && number > 0 ? number : null;
}

function notice(message) {
  const batch = message?.TSRBatchMsgV1?.TSRBatchMsg;
  if (!batch || batch.routeGroupCoverage !== 'full' || batch.batchPublishEvent !== 'publishWON' || !Array.isArray(batch.tsr)) return null;
  const group = field(batch.routeGroup);
  const code = field(batch.routeGroupCode) || group;
  const start = timestamp(batch.WONStartDate);
  const end = timestamp(batch.WONEndDate);
  const published = timestamp(batch.publishDate);
  if (!code || start === null || end === null || start >= end || published === null) return null;
  return { batch, group, code, start, end, published, message };
}

function activeSpeedRestrictions(snapshot, now = Date.now()) {
  const groups = new Map();
  for (const message of Array.isArray(snapshot) ? snapshot : [snapshot]) {
    const entry = notice(message);
    if (!entry || entry.start > now || now >= entry.end || entry.published > now) continue;
    if (!groups.has(entry.code) || groups.get(entry.code).published < entry.published) groups.set(entry.code, entry);
  }
  if (!groups.size) return null;

  const restrictions = [];
  let omitted = 0;
  for (const { batch, group } of groups.values()) {
    for (const record of batch.tsr) {
      const start = timestamp(record?.ValidFromDate);
      const end = timestamp(record?.ValidToDate);
      const from = field(record?.FromLocation);
      const to = field(record?.ToLocation);
      if (start === null || end === null || start >= end || (!from && !to)) {
        omitted++;
        continue;
      }
      if (start > now || now >= end) continue;
      restrictions.push({
        group, from, to, line: field(record.LineName), route: field(record.RouteCode),
        passenger: speed(record.PassengerSpeed), freight: speed(record.FreightSpeed), end,
      });
    }
  }
  restrictions.sort((a, b) => a.group.localeCompare(b.group) || a.from.localeCompare(b.from) || a.to.localeCompare(b.to));
  return { groups: groups.size, omitted, restrictions };
}

async function readSnapshot(path) {
  if (!path) return [];
  try {
    const snapshot = JSON.parse(await fs.readFile(path, 'utf8'));
    return Array.isArray(snapshot) ? snapshot : [snapshot];
  } catch {
    return [];
  }
}

function createSpeedRestrictionStore({ cachePath, snapshotPath } = {}) {
  const batches = new Map();

  function retain(snapshot, now = Date.now()) {
    for (const [key, entry] of batches) {
      if (entry.end <= now) batches.delete(key);
    }
    let changed = false;
    for (const message of Array.isArray(snapshot) ? snapshot : [snapshot]) {
      const entry = notice(message);
      if (!entry || entry.end <= now) continue;
      const key = JSON.stringify([entry.code, entry.start]);
      const previous = batches.get(key);
      if (previous && previous.published >= entry.published) continue;
      batches.set(key, entry);
      changed = true;
    }
    return changed;
  }

  const ready = readSnapshot(cachePath).then(retain);
  let write = ready;
  let needsWrite = false;

  return {
    record(snapshot) {
      const operation = write.then(async () => {
        needsWrite = retain(snapshot) || needsWrite;
        if (!needsWrite || !cachePath) return;
        const temporaryPath = cachePath + '.tmp';
        await fs.writeFile(temporaryPath, JSON.stringify([...batches.values()].map(entry => entry.message)));
        await fs.rename(temporaryPath, cachePath);
        needsWrite = false;
      });
      write = operation.catch(() => {});
      return operation;
    },
    async report() {
      const [snapshot] = await Promise.all([readSnapshot(snapshotPath), ready]);
      return activeSpeedRestrictions([...batches.values()].map(entry => entry.message).concat(snapshot));
    },
  };
}

module.exports = { activeSpeedRestrictions, createSpeedRestrictionStore };
