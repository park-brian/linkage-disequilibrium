// The few general helpers the readers share: memoized promises that forget a failure (one that also forgets what was
// used longest ago), bounds on how many tasks run at once (a limiter shared by callers, a pool over one list), and
// grouping a list into a Map.

/**
 * memoize f() under key in map; a rejected promise is dropped (when it is still the cached one), so one transient
 * failure (a network error) is retried on the next call instead of poisoning the key for the session
 */
export function memo(map, key, f) {
  if (!map.has(key)) {
    const p = (async () => f())();
    map.set(key, p);
    p.catch(() => { if (map.get(key) === p) map.delete(key); });
  }
  return map.get(key);
}
/** f() once (memo with one key) */
export const once = f => { const m = new Map(); return () => memo(m, 0, f); };

/**
 * a memo that holds at most `limit` in total: get(key, f) → f()'s promise, remembered; once the sum of size(value) passes
 * the limit, what was used longest ago is forgotten (whoever holds a value keeps it). A failure is not remembered.
 */
export function boundedMemo(limit, size) {
  const held = new Map(); let total = 0; // a Map iterates in insertion order: the first entry is the least recently used
  return (key, f) => {
    const hit = held.get(key);
    if (hit) { held.delete(key); held.set(key, hit); return hit.value; }
    const entry = { value: (async () => f())(), size: 0 };
    held.set(key, entry);
    entry.value.then(v => {
      total += entry.size = size(v);
      for (const [k, e] of held) { if (total <= limit) break; if (e.size) { held.delete(k); total -= e.size; } } // 0: still loading
    }, () => held.delete(key));
    return entry.value;
  };
}

/** limiter(n) → run(f): f() once fewer than n others are running, first come first served */
export function limiter(n) {
  const waiting = []; let running = 0;
  return async f => {
    if (running < n) running++; else await new Promise(go => waiting.push(go)); // whoever finishes hands over its place
    try { return await f(); } finally { const next = waiting.shift(); if (next) next(); else running--; }
  };
}

/** Run async tasks with at most `limit` in flight (bounds memory; browsers cap concurrent requests anyway). */
export async function pool(items, limit, fn) {
  const out = new Array(items.length); let next = 0;
  await Promise.all(Array.from({ length: Math.min(limit, items.length) }, async () => {
    while (next < items.length) { const i = next++; out[i] = await fn(items[i], i); }
  }));
  return out;
}

/** items → Map(key(item) → [items in input order]), keys in first-seen order */
export function groupBy(items, key) {
  const m = new Map();
  for (const x of items) { const k = key(x); if (!m.has(k)) m.set(k, []); m.get(k).push(x); }
  return m;
}
