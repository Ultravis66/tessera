// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helpers of the browser self-tests: collect script errors, wait for conditions,
// write a report into the page (the runner reads it from the dumped DOM).
export function harness() {
  const errors = [], log = [];
  // (the view's orbit control cannot capture a pointer that a test made up: not a fault of the page)
  window.addEventListener('error', (e) => { if (!String(e.message).includes('setPointerCapture')) errors.push('error: ' + e.message + ' @ ' + String(e.filename || '').split('/').pop() + ':' + e.lineno); });
  window.addEventListener('unhandledrejection', (e) => errors.push('rejection: ' + ((e.reason && e.reason.message) || e.reason)));
  const original = console.error;
  console.error = (...a) => { errors.push('console.error: ' + a.map((x) => (x && x.message) || String(x)).join(' ')); original(...a); };
  const sleep = (ms) => new Promise((r) => setTimeout(r, ms));
  async function until(fn, what, ms = 20000) {
    const t = Date.now();
    while (Date.now() - t < ms) {
      try { if (fn()) return true; } catch (e) { /* not there yet */ }
      await sleep(100);
    }
    log.push('FAIL timed out waiting for ' + what);
    return false;
  }
  const check = (cond, what) => { log.push((cond ? 'ok   ' : 'FAIL ') + what); return !!cond; };
  const note = (text) => log.push('     ' + text);
  const one = (s, el = document) => el.querySelector(s);
  const all = (s, el = document) => [...el.querySelectorAll(s)];
  const click = (s) => { const el = typeof s === 'string' ? one(s) : s; if (!el) { log.push('FAIL nothing to click: ' + s); return false; } el.click(); return true; };
  const change = (el, value) => {
    if (el.type === 'checkbox') el.checked = value; else el.value = value;
    el.dispatchEvent(new Event('input', { bubbles: true })); el.dispatchEvent(new Event('change', { bubbles: true }));
  };
  const modalOpen = () => !one('#modal').hidden;
  const modalButton = (label) => {
    const b = all('#modalButtons button').find((x) => x.textContent === label);
    if (!b) { log.push('FAIL no dialog button ' + label); return false; }
    b.click(); return true;
  };
  function finish() {
    const pre = document.createElement('pre');
    pre.id = 'selftestReport'; pre.hidden = true;
    pre.textContent = JSON.stringify({ log, errors, toast: one('#toast').hidden ? '' : one('#toast').textContent, title: document.title });
    document.body.appendChild(pre);
    document.title = 'selftest done';
  }
  async function guard(fn) {
    try { await fn(); } catch (e) { errors.push('test threw: ' + e.message + ' ' + String(e.stack || '').split('\n').slice(1, 3).join(' | ')); }
    finish();
  }
  return { errors, log, sleep, until, check, note, one, all, click, change, modalOpen, modalButton, finish, guard };
}
