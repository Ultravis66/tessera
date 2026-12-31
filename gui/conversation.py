# SPDX-License-Identifier: GPL-3.0-or-later
"""The assistant's conversation: kept in the memory of the GUI's server, worked on in a thread of its own.

A question can take hours (mesh, run, look at the result, mesh again), so the page does not hold a request open for it: it
asks for the news every second (news()), shows each step as it happens, can stop the work, and finds the conversation again
after a reload. Nothing of it is written to disk; it ends with the GUI.

What was said stays as it was said: the instructions and the list of tools are fixed when a conversation starts and every
message is only ever added at the end. Models check this (thinking blocks are bound to what stood before them), and the
providers' caches live on it. What changes on the way (the case selected on the page) goes into the next message. Another
model, provider or access level goes on from the plain text of what was said."""
import os
import signal
import threading
import time
import traceback
import uuid

ROUNDS = {'read': 30, 'write': 80, 'full': 600}       # tool rounds of one question before it stops and asks to go on

STOPPED = 'Stopped, its scripts too. Meshes and flow runs that were started go on; stop those on their own pages.'


class Stopped(Exception):
    """The user pressed Stop."""


class Conversation:
    def __init__(self, stop_file=None):
        self.id = uuid.uuid4().hex[:12]
        self.lock = threading.RLock()
        self.events = []          # what the page shows, numbered from 1
        self.messages = []        # as the provider wants them
        self.head = None          # what is fixed: provider, model, access, system, tools
        self.extra = {}           # what a provider needs again (container of a web search, no pictures, ...)
        self.running = False
        self.inbox = []           # what the user wrote while it was working
        self.case = None          # the case the model was told last
        self.tokens = {'read': 0, 'written': 0}
        self.stop_file = stop_file
        self._stop = threading.Event()
        self.proc = None

    # ------------------------------------------------------------ what the page sees ---
    def say(self, kind, **more):
        with self.lock:
            self.events.append(dict(more, n=len(self.events) + 1, kind=kind, time=time.time()))
            return len(self.events)

    def news(self, since=0):
        with self.lock:
            return {'id': self.id, 'running': self.running, 'n': len(self.events), 'events': self.events[max(0, since):],
                    'tokens': dict(self.tokens)}

    # ---------------------------------------------------------------- stop and go ---
    def stopped(self):
        return self._stop.is_set()

    def check(self):
        if self._stop.is_set():
            raise Stopped()

    def sleep(self, seconds):
        self._stop.wait(seconds)
        self.check()

    def stop(self):
        """Stop the work: the request that is under way is not waited for, a running program is ended."""
        self._stop.set()
        if self.stop_file:         # (tools that wait look for this file: abilities.py, in this process or another)
            self.stop_file.touch()
        p = self.proc
        if p is not None and p.poll() is None:
            try:
                os.killpg(p.pid, signal.SIGTERM)
            except OSError:
                pass

    def ask(self, text, case, work):
        """The user's next message. work(conversation, text) -> the reply; while it is working the message waits in the inbox."""
        with self.lock:
            self.say('user', text=text)
            if self.running:
                self.inbox.append(self.with_case(text, case))
                return
            self.running = True
            self._stop.clear()
            if self.stop_file:
                self.stop_file.unlink(missing_ok=True)
            text = self.with_case(text, case)
        threading.Thread(target=self._work, args=(work, text), daemon=True).start()

    def with_case(self, text, case):
        case = case or 'none selected'
        if case == self.case:
            return text
        self.case = case
        return '[Case selected in the GUI: %s]\n%s' % (case, text)

    def _work(self, work, text):
        while True:
            began = time.time()
            try:
                self.say('reply', text=work(self, text) or '(no reply)', seconds=time.time() - began)
            except Stopped:
                self.say('sys', text=STOPPED)
            except Exception as e:          # noqa: BLE001  (the reason goes to the page, whatever it is)
                if not any(c.__name__ == 'ToolError' for c in type(e).__mro__):      # (those are answers, not faults)
                    traceback.print_exc()
                if self.stopped():
                    self.say('sys', text=STOPPED)
                else:
                    self.say('error', text='Assistant error: %s' % e)
            with self.lock:
                if self.stopped():
                    self.inbox = []
                # what came in at the very end, or with a program that takes one message at a time
                if not self.inbox:
                    self.running = False
                    return
                text = '\n\n'.join(self.inbox)
                self.inbox = []

    def take_inbox(self):
        with self.lock:
            out, self.inbox = self.inbox, []
            return out

    # -------------------------------------------------------------- what the model sees ---
    def begin(self, provider, model, access, make):
        """The fixed part, made once: make() -> {system, tools}. Something else chosen since: a new start from the text."""
        key = (provider, model, access)
        if self.head is None or self.head['key'] != key:
            if self.head is not None:
                self.messages = plain(self.messages)
                self.extra = {}
            self.head = dict(make(), key=key)
        return self.head

    def count(self, read, written):
        with self.lock:
            self.tokens['read'] += int(read or 0)
            self.tokens['written'] += int(written or 0)


def text_of(content):
    if isinstance(content, str):
        return content
    return '\n'.join(c.get('text') or '' for c in content or [] if isinstance(c, dict) and c.get('type') == 'text').strip()


def plain(messages):
    """Only what was said, as text: what another model or program can go on from. Two of the same side in a row become one."""
    out = []
    for q in messages:
        if q.get('role') not in ('user', 'assistant'):
            continue
        t = text_of(q.get('content'))
        if not t:
            continue
        if out and out[-1]['role'] == q['role']:
            out[-1]['content'] += '\n\n' + t
        else:
            out.append({'role': q['role'], 'content': t})
    return out


class Quiet(Conversation):
    """For a call without a page (the tests): nobody to tell, nothing to stop."""

    def say(self, kind, **more):
        return 0
