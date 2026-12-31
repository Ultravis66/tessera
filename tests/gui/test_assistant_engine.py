#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The assistant's conversation (gui/conversation.py, the chat functions of gui/server.py) and the rules for an AI caller
(tools/mesher_mcp/server.py), against stand-ins on this machine: a server that speaks Anthropic's and OpenAI's protocol
from a script, and two small programs in the place of Claude Code and Codex. No key, no network, no model: this shows the
wiring, not that a provider accepts it."""
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from unittest import mock
import base64
import importlib.util
import io
import json
import os
import shutil
import stat
import sys
import tempfile
import threading
import time
import unittest

WORK = Path(tempfile.mkdtemp(prefix='assistant-engine-')).resolve()
os.environ['MESHER_WORK_ROOT'] = str(WORK)
_spec = importlib.util.spec_from_file_location('gui_server', Path(__file__).resolve().parents[2] / 'gui' / 'server.py')
gui = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(gui)
mcp = gui.mcp

SEEN, SCRIPT = [], []          # requests the stand-in got; what it answers, in order: a dict, or (status, headers, dict)
HOLD = threading.Event()       # cleared: the stand-in waits before it answers
HOLD.set()


class StandIn(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def do_POST(self):
        body = json.loads(self.rfile.read(int(self.headers['Content-Length'])))
        SEEN.append((self.path, {k.lower(): v for k, v in self.headers.items()}, body))
        HOLD.wait(20)
        a = SCRIPT.pop(0) if SCRIPT else {'content': [{'type': 'text', 'text': 'end'}], 'stop_reason': 'end_turn'}
        status, headers, value = a if isinstance(a, tuple) else (200, {}, a)
        data = json.dumps(value).encode()
        try:
            self.send_response(status)
            for k, v in headers.items():
                self.send_header(k, v)
            self.send_header('Content-Length', str(len(data)))
            self.end_headers()
            self.wfile.write(data)
        except OSError:
            pass


def picture(path, size=(2400, 1200)):
    from PIL import Image
    path.parent.mkdir(parents=True, exist_ok=True)
    Image.new('RGB', size, (200, 30, 30)).save(path)


def a_case(name):
    p = WORK / name
    (p / 'system').mkdir(parents=True)
    (p / 'system' / 'meshDict').write_text('FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n    object meshDict;\n}\n'
                                           'surfaceFile "constant/box.stl";\nmaxCellSize 0.1;\n')
    return p


def say(*blocks, why='end_turn', **more):
    return dict({'content': list(blocks), 'stop_reason': why, 'usage': {'input_tokens': 10, 'output_tokens': 2}}, **more)


def text(t):
    return {'type': 'text', 'text': t}


def use(name, args, i='t1'):
    return {'type': 'tool_use', 'id': i, 'name': name, 'input': args}


class Base(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.httpd = ThreadingHTTPServer(('127.0.0.1', 0), StandIn)
        cls.base = 'http://127.0.0.1:%d' % cls.httpd.server_address[1]
        threading.Thread(target=cls.httpd.serve_forever, daemon=True).start()
        if not (WORK / 'one').exists():
            a_case('one')
            picture(WORK / 'one' / 'pictures' / 'view.png')

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()
        cls.httpd.server_close()

    def setUp(self):
        del SEEN[:], SCRIPT[:]
        HOLD.set()
        gui.chat_act('new', {})
        gui._AI_STATE.clear()

    def settings(self, provider='anthropic', access='write', model='m', base=None):
        gui.ai_save({'provider': provider, 'model': model, 'baseUrl': base or self.base + ('/v1' if provider != 'anthropic' else ''),
                     'key': 'k-test', 'access': access})

    def talk(self, words, case='one', seconds=30):
        n = gui.CONVERSATION.news(10 ** 9)['n']
        gui.chat_ask(words, case)
        return self.until_done(n, seconds)

    def until_done(self, n, seconds=30):
        end = time.time() + seconds
        while time.time() < end:
            r = gui.chat_news(n)
            if not r['running']:
                return r['events']
            time.sleep(0.02)
        self.fail('no end: %s' % gui.chat_news(n)['events'][-3:])

    def kinds(self, events):
        return [e['kind'] for e in events]


class Anthropic(Base):
    def test_tool_loop_and_what_stays_the_same(self):
        self.settings()
        thinking = {'type': 'thinking', 'thinking': '', 'signature': 'SIG'}
        SCRIPT.extend([say(thinking, text('I look.'), use('get_settings', {'case': 'one'}), why='tool_use'), say(text('0.1 m')), say(text('again'))])
        ev = self.talk('How large are the cells?')
        self.assertEqual(self.kinds(ev), ['user', 'note', 'tool', 'tool_end', 'reply'])
        self.assertEqual(ev[-1]['text'], '0.1 m')
        self.assertIsNone(ev[3]['error'])
        self.talk('And now?', case='two')
        self.assertEqual(len(SEEN), 3)
        path, headers, first = SEEN[0]
        self.assertEqual((path, headers['x-api-key']), ('/v1/messages', 'k-test'))
        self.assertNotIn('anthropic-beta', headers)            # another address than Anthropic's: the plain request
        self.assertEqual(sorted(first), ['max_tokens', 'messages', 'model', 'system', 'tools'])
        self.assertGreaterEqual(first['max_tokens'], 16000)
        for _, _, body in SEEN[1:]:                            # the instructions and tools are the same bytes, the past only grows
            self.assertEqual(body['system'], first['system'])
            self.assertEqual(body['tools'], first['tools'])
        a, b, c = (s[2]['messages'] for s in SEEN)
        self.assertEqual(b[:len(a)], a)
        self.assertEqual(c[:len(b)], b)
        self.assertEqual(b[1]['content'][0], thinking)         # sent back as it came
        self.assertIn('one', a[0]['content'])                  # the case stands in the message, not in the instructions
        self.assertTrue(c[-1]['content'].startswith('[Case selected in the GUI: two]'))
        self.assertEqual(gui.CONVERSATION.tokens, {'read': 30, 'written': 6})

    def test_a_picture_goes_as_a_picture(self):
        self.settings(access='read')
        SCRIPT.extend([say(use('look_at_picture', {'case': 'one', 'picture': 'view.png'}), why='tool_use'), say(text('red'))])
        self.talk('What do you see?')
        result = SEEN[1][2]['messages'][-1]['content'][0]
        self.assertEqual([c['type'] for c in result['content']], ['text', 'image'])
        src = result['content'][1]['source']
        from PIL import Image
        im = Image.open(io.BytesIO(base64.b64decode(src['data'])))
        self.assertEqual((src['media_type'], im.size), ('image/png', (1568, 784)))
        self.assertNotIn(src['data'][:60], result['content'][0]['text'])

    def test_two_tools_in_one_answer(self):
        self.settings()
        SCRIPT.extend([say(use('list_cases', {}, 'a'), use('no_such_tool', {}, 'b'), why='tool_use'), say(text('ok'))])
        self.talk('Go')
        back = SEEN[1][2]['messages'][-1]
        self.assertEqual([(c['tool_use_id'], c['is_error']) for c in back['content']], [('a', False), ('b', True)])

    def test_long_search_declined_and_cut_answers(self):
        self.settings()
        search = {'type': 'server_tool_use', 'id': 's', 'name': 'web_search', 'input': {'query': 'wall heat'}}
        SCRIPT.extend([say(search, why='pause_turn', container={'id': 'C1'}), say(text('found'))])
        self.assertEqual(self.talk('Search')[-1]['text'], 'found')
        self.assertEqual(SEEN[1][2]['messages'][-1], {'role': 'assistant', 'content': [search]})
        self.assertEqual(SEEN[1][2]['container'], 'C1')
        SCRIPT.append(say(why='refusal', stop_details={'category': 'cyber'}))
        self.assertIn('declined', self.talk('Something')[-1]['text'])
        self.assertTrue(all(m['content'] for m in gui.CONVERSATION.messages))        # no empty message stays in it
        SCRIPT.extend([say(use('list_cases', {}), why='max_tokens'), say(text('short'), why='max_tokens')])
        ev = self.talk('Much')
        self.assertNotIn('tool', self.kinds(ev))               # a call that was cut is not carried out
        self.assertIn('cut at the length limit', SEEN[-1][2]['messages'][-1]['content'][0]['content'])
        self.assertIn('go on', ev[-1]['text'])

    def test_a_busy_provider_is_asked_again_a_wrong_request_is_not(self):
        self.settings()
        SCRIPT.extend([(529, {}, {'error': 'overloaded'}), (429, {'retry-after': '1'}, {'error': 'slow'}), say(text('here'))])
        with mock.patch.object(gui.Conversation, 'sleep', lambda self, s: None):
            ev = self.talk('Hello')
        self.assertEqual(self.kinds(ev), ['user', 'sys', 'sys', 'reply'])
        SCRIPT.append((400, {}, {'error': 'wrong'}))
        n = len(SEEN)
        self.assertEqual(self.kinds(self.talk('Hello')), ['user', 'error'])
        self.assertEqual(len(SEEN), n + 1)
        SCRIPT.append((429, {}, {'error': {'code': 'enforced_spend_limit_reached'}}))
        self.assertEqual(self.kinds(self.talk('Hello')), ['user', 'error'])

    def test_a_summed_up_conversation_starts_at_the_summary(self):
        self.settings()
        SCRIPT.extend([say(text('one')), say({'type': 'compaction', 'content': 'SUM'}, text('two')), say(text('three'))])
        for w in 'abc':
            self.talk(w)
        self.assertEqual(SEEN[2][2]['messages'][0]['content'][0], {'type': 'compaction', 'content': 'SUM'})
        self.assertEqual(len(SEEN[2][2]['messages']), 2)

    def test_what_only_anthropic_itself_is_sent(self):
        for model, betas in (('claude-opus-5-6', 3), ('claude-haiku-5-5', 1), ('claude-opus-4-7', 1), ('something', 0)):
            self.settings(model=model, access='full', base='https://api.anthropic.com')
            body, got, tools = gui.anthropic_options(gui.ai_config())
            self.assertEqual(len(got), betas, model)
            self.assertEqual(len(tools), 2 if betas else 0)
            self.assertNotIn('temperature', body)
        self.settings(model='claude-opus-5-6', base='https://api.anthropic.com')
        self.assertEqual(gui.anthropic_options(gui.ai_config())[2], [])           # no web below full access
        self.settings(model='claude-opus-5-6', base='https://api.anthropic.com.example.org')
        self.assertEqual(gui.anthropic_options(gui.ai_config()), ({}, [], []))
        self.assertEqual(gui.AI_DEFAULTS['anthropic']['model'], 'claude-opus-5-6')


class Going(Base):
    """Stop, writing in between, a new conversation, another model."""

    def test_stop(self):
        self.settings()
        HOLD.clear()
        gui.chat_ask('Work', 'one')
        time.sleep(0.2)
        self.assertTrue(gui.chat_news(0)['running'])
        gui.chat_act('stop', {})
        self.assertTrue(Path(os.environ['MESHER_STOP_FLAG']).exists())
        HOLD.set()
        self.assertEqual(self.kinds(self.until_done(0)), ['user', 'sys'])
        SCRIPT.append(say(text('back')))
        self.assertEqual(self.talk('Hello')[-1]['text'], 'back')
        self.assertFalse(Path(os.environ['MESHER_STOP_FLAG']).exists())

    def test_a_message_in_between_reaches_the_next_round(self):
        self.settings()
        SCRIPT.extend([say(use('list_cases', {}), why='tool_use'), say(text('done'))])
        HOLD.clear()
        gui.chat_ask('Work', 'one')
        time.sleep(0.1)
        gui.chat_ask('Only the small ones', 'one')
        HOLD.set()
        self.until_done(0)
        self.assertEqual(SEEN[1][2]['messages'][-1]['content'][-1], text('Only the small ones'))
        self.assertEqual(len(SEEN), 2)

    def test_a_message_at_the_end_is_answered_too(self):
        self.settings()
        SCRIPT.extend([say(text('first')), say(text('second'))])
        HOLD.clear()
        gui.chat_ask('A', 'one')
        time.sleep(0.1)
        gui.chat_ask('B', 'one')
        HOLD.set()
        self.assertEqual([e['text'] for e in self.until_done(0) if e['kind'] == 'reply'], ['first', 'second'])

    def test_another_model_goes_on_from_the_words(self):
        self.settings()
        SCRIPT.extend([say({'type': 'thinking', 'thinking': 'x', 'signature': 'S'}, use('list_cases', {}), why='tool_use'), say(text('two cases')),
                       {'choices': [{'message': {'role': 'assistant', 'content': 'yes'}}]}])
        self.talk('How many?')
        self.settings('openai')
        self.assertEqual(self.talk('Sure?')[-1]['text'], 'yes')
        sent = SEEN[-1][2]['messages']
        self.assertEqual([(m['role'], type(m['content'])) for m in sent], [('system', str), ('user', str), ('assistant', str), ('user', str)])
        self.assertNotIn('signature', json.dumps(sent))

    def test_new_conversation(self):
        self.settings()
        SCRIPT.extend([say(text('a')), say(text('b'))])
        self.talk('A')
        old = gui.CONVERSATION.id
        r = gui.chat_act('new', {})
        self.assertEqual((r['events'], r['n'], r['id'] == old), ([], 0, False))
        self.talk('B')
        self.assertEqual(len(SEEN[-1][2]['messages']), 1)

    def test_what_the_viewer_shows_comes_with_the_news(self):
        self.settings()
        SCRIPT.extend([say(use('viewer', {'action': 'clear'}), why='tool_use'), say(text('ok'))])
        ev = self.talk('Clear')
        self.assertIn('viewer', self.kinds(ev))
        self.assertEqual(gui.geometry.pop_viewer_actions(WORK), [])


class OpenAI(Base):
    def call(self, name, args, i='c1'):
        return {'choices': [{'message': {'role': 'assistant', 'content': None, 'tool_calls': [
            {'id': i, 'type': 'function', 'function': {'name': name, 'arguments': args if isinstance(args, str) else json.dumps(args)}}]}}]}

    def reply(self, t):
        return {'choices': [{'message': {'role': 'assistant', 'content': t}}], 'usage': {'prompt_tokens': 5, 'completion_tokens': 1}}

    def test_a_picture_follows_as_a_message(self):
        self.settings('openai', 'read')
        SCRIPT.extend([self.call('look_at_picture', {'case': 'one', 'picture': 'view.png'}), self.reply('red')])
        self.talk('Look')
        m = SEEN[1][2]['messages']
        self.assertEqual([x['role'] for x in m[-2:]], ['tool', 'user'])
        self.assertTrue(m[-1]['content'][1]['image_url']['url'].startswith('data:image/png;base64,'))
        self.assertNotIn('base64', m[-2]['content'])

    def test_a_model_without_eyes(self):
        self.settings('openai', 'read')
        look = self.call('look_at_picture', {'case': 'one', 'picture': 'view.png'})
        SCRIPT.extend([look, (400, {}, {'error': 'image_url is not supported'}), look, self.reply('no eyes')])
        ev = self.talk('Look')
        self.assertEqual(ev[-1]['text'], 'no eyes')
        self.assertIn('sys', self.kinds(ev))
        self.assertNotIn('image_url', json.dumps(SEEN[2][2]['messages']))
        self.assertNotIn('image_url', json.dumps(SEEN[3][2]['messages']))

    def test_broken_arguments_run_nothing(self):
        self.settings('openai')
        SCRIPT.extend([self.call('list_cases', '{"under": '), self.reply('sorry')])
        ev = self.talk('List')
        self.assertNotIn('tool', self.kinds(ev))
        self.assertIn('not a JSON object', SEEN[1][2]['messages'][-1]['content'])

    def test_room_in_a_long_conversation(self):
        old = [{'role': 'user', 'content': 'q'}] + [{'role': 'tool', 'tool_call_id': str(i), 'content': 'x' * 20000} for i in range(40)]
        gui.make_room(old)
        self.assertLessEqual(sum(gui._size(m) for m in old), 400_000)
        self.assertEqual(old[0]['content'], 'q')
        self.assertTrue(all(len(m['content']) == 20000 for m in old[-12:]))


CLI = '''#!%s
import json, os, sys, time
a = sys.argv[1:]
if '--help' in a:
    print('  --tools <tools...>   x'); sys.exit()
json.dump({'args': a, 'env': dict(os.environ)}, open(%r, 'w'))
def out(**k): print(json.dumps(k), flush=True)
if 'please hang' in ' '.join(a): time.sleep(60)
if 'please fail' in ' '.join(a): print('not signed in', file=sys.stderr); sys.exit(1)
%s
'''
CLAUDE = '''
def m(role, *c): out(type=role, message={'content': list(c)})
out(type='system')
m('assistant', {'type': 'text', 'text': 'I look.'}, {'type': 'tool_use', 'id': '1', 'name': 'mcp__mesher__list_cases', 'input': {}})
m('user', {'type': 'tool_result', 'tool_use_id': '1', 'content': 'two'})
m('assistant', {'type': 'text', 'text': 'Two cases.'})
out(type='result', result='Two cases.', is_error=False, usage={'input_tokens': 7, 'output_tokens': 3})
'''
CODEX = '''
out(type='item.completed', item={'type': 'agent_message', 'text': 'I look.'})
out(type='item.started', item={'id': '1', 'type': 'mcp_tool_call', 'tool': 'list_cases', 'arguments': {}})
out(type='item.completed', item={'id': '1', 'type': 'mcp_tool_call', 'tool': 'list_cases', 'arguments': {}})
out(type='item.completed', item={'type': 'agent_message', 'text': 'Two cases.'})
out(type='turn.completed', usage={'input_tokens': 7, 'output_tokens': 3})
'''


class Programs(Base):
    def program(self, name, body):
        d = WORK / 'bin'
        d.mkdir(exist_ok=True)
        f = d / name
        f.write_text(CLI % (sys.executable, str(d / 'seen.json'), body))
        f.chmod(f.stat().st_mode | stat.S_IXUSR)
        gui._CLI_HELP.clear()
        p = mock.patch.dict(os.environ, PATH=str(d) + ':' + os.environ['PATH'])
        p.start()
        self.addCleanup(p.stop)
        return lambda: json.loads((d / 'seen.json').read_text())

    def test_claude_code(self):
        seen = self.program('claude', CLAUDE)
        self.settings('claude-code', 'write', '')
        ev = self.talk('How many cases?')
        self.assertEqual(self.kinds(ev), ['user', 'note', 'tool', 'tool_end', 'reply'])
        a = seen()['args']
        self.assertEqual(a[a.index('--tools') + 1], '')                         # none of its own tools
        off = a[a.index('--disallowedTools') + 1:a.index('--append-system-prompt')]
        self.assertTrue({'Bash', 'Edit', 'Write', 'Read', 'WebFetch', 'WebSearch'} <= set(off))
        self.assertIn('--no-session-persistence', a)
        conf = json.loads(Path(a[a.index('--mcp-config') + 1]).read_text())['mcpServers']['mesher']['env']
        self.assertEqual((conf['MESHER_AI'], conf['MESHER_ACCESS'], conf['MESHER_WORK_ROOT']), ('1', 'write', str(WORK)))
        self.assertTrue(conf['MESHER_APPROVALS'] and conf['MESHER_STOP_FLAG'])
        self.settings('claude-code', 'full', '')
        self.talk('And now?')
        a = seen()['args']
        self.assertEqual(a[a.index('--tools') + 1], 'WebSearch')
        off = a[a.index('--disallowedTools') + 1:a.index('--append-system-prompt')]
        self.assertTrue({'Bash', 'Edit', 'Write', 'Read', 'WebFetch'} <= set(off) and 'WebSearch' not in off)
        self.assertIn('Two cases.', a[a.index('-p') + 1])                       # the conversation so far is in the prompt

    def test_codex(self):
        seen = self.program('codex', CODEX)
        self.settings('codex', 'write', '')
        ev = self.talk('How many cases?')
        self.assertEqual(self.kinds(ev), ['user', 'note', 'tool', 'tool_end', 'reply'])
        a = ' '.join(seen()['args'])
        for x in ('features.shell_tool=false', 'features.unified_exec=false', 'web_search="disabled"', '-s read-only', 'MESHER_ACCESS="write"'):
            self.assertIn(x, a)

    def test_a_program_that_fails_or_hangs(self):
        self.program('claude', CLAUDE)
        self.settings('claude-code', 'write', '')
        ev = self.talk('please fail')
        self.assertIn('not signed in', ev[-1]['text'])
        gui.chat_act('new', {})
        gui.chat_ask('please hang', 'one')
        for _ in range(100):
            if gui.CONVERSATION.proc:
                break
            time.sleep(0.05)
        p = gui.CONVERSATION.proc
        time.sleep(0.2)
        gui.chat_act('stop', {})
        self.assertEqual(self.until_done(0)[-1]['kind'], 'sys')
        self.assertIsNotNone(p.poll())


class Rules(Base):
    """What an assistant may not do, wherever it runs."""

    def no(self, name, args, words, access='full'):
        out, err, _ = gui.call_tool(name, args, access)
        self.assertTrue(err, out[:200])
        self.assertIn(words, out)

    def test_levels(self):
        read, write, full = (set(mcp.allowed_tools(a)) for a in ('read', 'write', 'full'))
        self.assertTrue(read < write < full)
        self.assertEqual(full - write, mcp.FULL_TOOLS)
        self.assertIn('script_run', mcp.FULL_TOOLS)
        self.assertFalse({'solver_rows', 'solver_set', 'run_mesh'} & read)
        self.assertIn('look_at_picture', read)
        self.no('script_run', {'code': '1'}, 'not allowed', 'write')
        with self.assertRaises(Exception):
            gui.ai_save({'provider': 'anthropic', 'access': 'everything'})
        with mock.patch.dict(os.environ):
            os.environ.pop('MESHER_ACCESS', None)
            self.assertFalse(mcp.FULL_TOOLS & set(mcp.allowed_tools()))          # not by default for a tool server of its own

    def test_not_outside_the_case_folders_with_a_key_either(self):
        out = WORK.parent / (WORK.name + '-outside')
        out.mkdir()
        self.addCleanup(shutil.rmtree, out, True)
        pid = json.loads(gui.call_tool('propose_change', {'case': 'one', 'edits': {'maxCellSize': 0.05}}, 'write')[0])['proposal']
        gui.call_tool('apply_change', {'proposal': pid, 'name': 'three', 'folder': str(out)}, 'write')
        self.assertEqual(list(out.iterdir()), [])
        self.assertTrue((WORK / 'three').exists())
        self.assertEqual(mcp.WORK_ROOTS[0], WORK)
        self.assertNotIn(out, mcp.WORK_ROOTS)
        self.no('run_mesh', {'case': 'one', 'overwrite': True}, 'overwrite')
        self.assertFalse(mcp.by_ai())                          # the user's own clicks are not an assistant's

    def test_no_code_through_a_surface(self):
        """The names in a geometry file, and the file's own name, go into meshDict: as names and nothing else."""
        facet = 'facet normal 0 0 1\nouter loop\nvertex 0 0 0\nvertex 1 0 0\nvertex 0 1 1\nendloop\nendfacet\n'
        src = WORK / 'odd "names"; $1.stl'
        self.addCleanup(src.unlink)
        for name, want in (('w; } inj { libs ("libfoo.so"); } z { newName w; type wall', 'winjlibs(libfoo.so)znewNamewtypewall'), ('#calc "1"', None), ('a$b', None),
                           ('w`id`', None), ('outer wall', 'outerwall')):
            src.write_text('solid %s\n%sendsolid\n' % (name, facet))
            out, err, _ = gui.call_tool('new_case', {'file': str(src), 'name': 'surf'}, 'write')
            text = (WORK / 'surf' / 'system' / 'meshDict').read_text() if (WORK / 'surf').exists() else ''
            shutil.rmtree(WORK / 'surf', True)
            self.assertEqual(err, want is None, (name, out))
            self.assertNotRegex(text, r'libs\s*\("|inj\s*\{')
            if want:
                self.assertIn('{ newName %s;' % want, text)
                self.assertIn('"constant/triSurface/odd__names____1.stl"', text)
        src.write_text('solid a$b\n%sendsolid\n' % facet)
        with self.assertRaises(mcp.ToolError):                 # (no mesh can come of it: the user is told so as well)
            mcp.new_case({'name': 'surf', 'path': str(src)})

    def test_nothing_but_a_time_reaches_a_command(self):
        import fields
        mark = WORK / 'reached'
        for t in ('0;>%s' % mark, '$(>%s)' % mark, '1 >%s' % mark, '../1', '', 'latestTime'):
            for call in (lambda: fields.join_time(WORK / 'one', t, '/dev/null'), lambda: fields.ensure(WORK / 'one', t, ['Q'], '/dev/null', 'fluid')):
                self.assertRaises(fields.PostError, call)
        self.assertFalse(mark.exists())
        self.assertEqual([fields.time_word(t) for t in ('0', '0.25', '1e-05', 300)], ['0', '0.25', '1e-05', '300'])

    def test_no_case_with_code_is_started(self):
        case = WORK / 'coded'
        shutil.copytree(WORK / 'one', case)
        self.addCleanup(shutil.rmtree, case, True)
        f = case / 'system' / 'functions'
        with mcp.as_ai():
            for text in ('type coded;', 'type "coded";', 'type "co ded";', 'type codedFixedValue;', 'x #calc "1";', '#calcInclude "a"', '#eval{1}',
                         'libs ("/tmp/x.so");', '#include "/tmp/x"', '#includeIfPresent "../x"', 'codeInclude 1;', 'a "%s/.assistant/work/x";' % WORK):  # privacy-scan: allow
                f.write_text(text + '\n')
                with self.assertRaises(mcp.ToolError, msg=text):
                    mcp.no_code_in_case(case, 'system')
            for text in ('libs ("libfieldFunctionObjects.so");', '// type coded; #calc', '#includeEtc "caseDicts/setConstraintTypes"', 'encoded 1;', '#ifeq a b\n#endif'):
                f.write_text(text + '\n')
                mcp.no_code_in_case(case, 'system')
            b = case / 'constant' / 'polyMesh' / 'boundary'
            b.parent.mkdir(parents=True, exist_ok=True)
            for name, fine in (('inlet', True), ('in-let_2(a)', True), ('w$(id)', False), ('w`id`', False), ('w;id', False)):
                b.write_text('1\n(\n    %s\n    {\n        type wall;\n    }\n)\n' % name)
                if fine:
                    mcp.no_code_in_case(case, 'system')
                else:
                    self.assertRaises(mcp.ToolError, mcp.no_code_in_case, case, 'system')
            b.unlink()
            f.write_text('type coded;\n')
        self.no('solver_study_start', {'case': 'coded', 'angles': [0]}, '')
        with mock.patch.object(mcp, 'no_code_in_case', side_effect=mcp.ToolError('looked')), \
                mock.patch.object(mcp.results_tools if hasattr(mcp, 'results_tools') else sys.modules['results_tools'], '_case', return_value=case):
            self.no('solver_study_start', {'case': 'coded', 'angles': [0]}, 'looked')          # a polar starts the solver too

    def test_no_code_through_a_word_or_a_mechanism(self):
        for v in ('coded', '"co ded"', 'codedFixedValue', 'systemCall'):
            self.no('propose_change', {'case': 'one', 'edits': {'maxCellSize': v}}, 'may not')
        with mcp.as_ai():
            for v in (str(WORK / '.assistant' / 'work' / 'x.dat'), '/proc/1/cwd/x.dat'):
                self.assertRaises(mcp.ToolError, mcp.no_code, {'px.species.chemkin': v})
            mcp.no_code({'px.species.chemkin': '/opt/openfoam14/tutorials/chemkin/grimech30.dat', 'name': 'encoded'})

    def test_no_code_through_a_setting(self):
        for v in ('#calc "1"', '1; } #codeStream {', 'a\nlibs ("x.so")', '$HOME', 'x"; libs ("a.so"); "'):
            self.no('propose_change', {'case': 'one', 'edits': {'maxCellSize': v}}, 'not allowed here')
            self.no('propose_change', {'case': 'one', 'edits': {'localRefinement': {v: {'cellSize': 1}}}}, 'not allowed here')
        out, err, _ = gui.call_tool('propose_change', {'case': 'one', 'edits': {'localRefinement/"wall.*"/cellSize': 0.02}}, 'write')
        self.assertFalse(err, out)
        self.no('apply_change', {'proposal': '../../x'}, 'the id that')

    def test_no_case_that_brings_its_own_code(self):
        home = WORK / '.assistant' / 'work'
        shutil.copytree(WORK / 'one', home / 'sly', dirs_exist_ok=True)
        self.no('run_mesh', {'case': str(home / 'sly')}, 'holds no cases')
        self.no('get_settings', {'case': str(home / 'sly')}, 'holds no cases')
        for i, line in enumerate(('a #calc "1";', 'type coded;', 'libs ("/tmp/x.so");', '#include "/x/.assistant/work/y"', 'type systemCall;')):  # privacy-scan: allow
            p = a_case('code%d' % i)
            with open(p / 'system' / 'meshDict', 'a') as f:
                f.write(line + '\n')
            self.no('run_mesh', {'case': str(p)}, 'code or includes of its own')
        own = mcp._solver()[0].addon_path('libx.so')
        p = a_case('honest')                                   # what Tessera and OpenFOAM write themselves is not that
        (p / 'system' / 'controlDict').write_text('// a coded; condition\nlibs ("%s" "libfieldFunctionObjects.so");\n#include "$FOAM_TUTORIALS/resources/thermoData/x"\n' % own)
        with mcp.as_ai():
            mcp.no_code_in_case(p, 'system', 'constant')
            (p / 'system' / 'controlDict').write_text('libs ("%s");' % own.replace('/lib-of', '/../lib-of'))
            with self.assertRaises(mcp.ToolError):
                mcp.no_code_in_case(p, 'system')

    def test_pictures_only_from_the_case_folders(self):
        out = WORK.parent / (WORK.name + '-secret.png')
        picture(out, (10, 10))
        self.addCleanup(out.unlink)
        self.no('look_at_picture', {'picture': str(out)}, 'inside the case folders')
        (WORK / 'one' / 'pictures' / 'link.png').symlink_to(out)
        self.no('look_at_picture', {'case': 'one', 'picture': 'link.png'}, 'inside the case folders')
        (WORK / 'one' / 'pictures' / 'bad.png').write_text('no picture')
        self.no('look_at_picture', {'case': 'one', 'picture': 'bad.png'}, 'not a readable picture')
        self.assertIn('view.png', gui.call_tool('look_at_picture', {'case': 'one'}, 'read')[0])

    def test_a_picture_the_page_is_still_making(self):
        gui.call_tool('viewer', {'action': 'picture', 'save': 'fresh'}, 'read')
        threading.Timer(1.0, picture, (WORK / 'one' / 'pictures' / 'fresh.png', (50, 50))).start()
        out, err, image = gui.call_tool('look_at_picture', {'case': 'one', 'picture': 'fresh'}, 'read')
        self.assertFalse(err, out)
        self.assertEqual(image['mime'], 'image/png')


if __name__ == '__main__':
    try:
        unittest.main()
    finally:
        shutil.rmtree(WORK, ignore_errors=True)
