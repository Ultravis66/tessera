// SPDX-License-Identifier: GPL-3.0-or-later
// Shared helpers of the browser self-tests: collect script errors, wait for conditions, and report. The checks
// are sent to the server as they are made (the runner reads them there: it knows the moment a test ends, and how
// far one that hangs had got), and written into the page at the end (for a run that dumps the page).
export function harness() {
  const errors = [], log = [], asked = [];
  const run = new URLSearchParams(location.search).get('selftestRun');
  const name = new URLSearchParams(location.search).get('selftest');
  let sent = 0, timer = null, done = false;
  const send = () => {
    timer = null; sent = log.length + errors.length;
    if (!run) return;
    const body = JSON.stringify({ run, name, log, errors, asked, done, title: document.title,
      toast: document.querySelector('#toast') && !document.querySelector('#toast').hidden ? document.querySelector('#toast').textContent : '' });
    try { fetch('/api/selftest/report', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body, keepalive: body.length < 60000 }).catch(() => {}); } catch (e) { /* the report in the page remains */ }
  };
  const progress = () => { if (!timer) timer = setTimeout(send, 400); };
  for (const a of [log, errors]) { const push = a.push.bind(a); a.push = (...x) => { const n = push(...x); progress(); return n; }; }
  // A dialog of the browser (confirm, alert, prompt) stops a headless page for good: a test answers them at
  // once (yes; nothing typed) and notes what was asked.
  window.confirm = (m) => { asked.push('confirm: ' + m); log.push('     (the page asked: ' + String(m).slice(0, 140) + ' -> yes)'); return true; };
  window.alert = (m) => { asked.push('alert: ' + m); log.push('     (the page said: ' + String(m).slice(0, 140) + ')'); };
  window.prompt = (m, d) => { asked.push('prompt: ' + m); log.push('     (the page asked for text: ' + String(m).slice(0, 140) + ')'); return d === undefined ? '' : d; };
  if (run) setInterval(() => { if (!done) send(); }, 5000);          // a sign of life while a step takes long
  // (the view's orbit control cannot capture a pointer that a test made up: not a fault of the page)
  window.addEventListener('error', (e) => { if (!String(e.message).includes('setPointerCapture')) errors.push('error: ' + e.message + ' @ ' + String(e.filename || '').split('/').pop() + ':' + e.lineno); });
  window.addEventListener('unhandledrejection', (e) => errors.push('rejection: ' + ((e.reason && e.reason.message) || e.reason)));
  const original = console.error;
  console.error = (...a) => { errors.push('console.error: ' + a.map((x) => (x && x.message) || String(x)).join(' ')); original(...a); };
  // The tests' pauses and time limits count the page's own time, not the server's: while a request to the
  // server is on its way the clock of a test stands still (a pause of 300 ms after a click means "300 ms after
  // the answer"; a slow machine or a large case then changes how long a test takes, not whether it passes).
  let inflight = 0;
  const realFetch = window.fetch.bind(window);
  window.fetch = (...a) => {
    const own = String(a[0] && a[0].url ? a[0].url : a[0]).includes('/api/selftest/');
    if (own) return realFetch(...a);
    inflight++;
    let open = true; const end = () => { if (open) { open = false; inflight--; } };
    return realFetch(...a).then((r) => { setTimeout(end, 30); return r; }, (e) => { end(); throw e; });
  };
  const RealXHR = window.XMLHttpRequest;
  if (RealXHR) {
    const send0 = RealXHR.prototype.send;
    RealXHR.prototype.send = function (...a) { inflight++; let open = true; this.addEventListener('loadend', () => { if (open) { open = false; inflight--; } }); return send0.apply(this, a); };
  }
  const tick = (ms) => new Promise((r) => setTimeout(r, ms));
  const settle = async (most = 300000) => { const t = Date.now(); while (inflight > 0 && Date.now() - t < most) await tick(50); };
  const sleep = async (ms) => { await tick(ms); await settle(); };
  async function until(fn, what, ms = 20000) {
    let spent = 0; const t = Date.now();
    while (spent < ms && Date.now() - t < ms + 600000) {
      try { if (fn()) return true; } catch (e) { /* not there yet */ }
      await tick(100);
      if (inflight === 0) spent += 100;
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
    done = true; clearTimeout(timer); send();
  }
  async function guard(fn) {
    try { await fn(); } catch (e) { errors.push('test threw: ' + e.message + ' ' + String(e.stack || '').split('\n').slice(1, 3).join(' | ')); }
    finish();
  }
  return { errors, log, sleep, until, check, note, one, all, click, change, modalOpen, modalButton, finish, guard };
}
