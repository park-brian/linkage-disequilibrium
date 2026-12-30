// Asking a worker: caller(worker) on one side, answer(handle) on the other. Every message carries an id and every reply
// echoes it, so calls in flight at once never take each other's answers.

/** a Worker-like { postMessage, onmessage, onerror } → call(message) → its answer; a worker error fails what is waiting */
export function caller(w) {
  const waiting = new Map(); // id → { ok, fail }
  let next = 0;
  w.onmessage = ({ data: { id, value, error } }) => {
    const p = waiting.get(id); waiting.delete(id);
    if (error) p.fail(Object.assign(new Error(error.message), { stack: error.stack })); else p.ok(value);
  };
  w.onerror = e => { for (const p of waiting.values()) p.fail(e?.error ?? new Error(e?.message ?? "worker error")); waiting.clear(); };
  return message => new Promise((ok, fail) => { waiting.set(++next, { ok, fail }); w.postMessage({ id: next, message }); });
}

/** inside a worker: handle(message) → the answer (or a promise of it); give(answer) → buffers handed over, not copied */
export function answer(handle, give = () => []) {
  self.onmessage = async ({ data: { id, message } }) => {
    try { const value = await handle(message); self.postMessage({ id, value }, give(value)); }
    catch (e) { self.postMessage({ id, error: { message: String(e?.message ?? e), stack: String(e?.stack ?? "") } }); }
  };
}
