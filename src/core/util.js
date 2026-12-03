// The few general helpers the readers share: memoized promises that forget a failure, a bounded task pool, and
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
