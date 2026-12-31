#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The assistant's providers that speak the OpenAI protocol (OpenAI, Gemini, DeepSeek),
against a stand-in server on this machine: where each request goes, what a tool loop sends
back, and how the model list is read. No key and no network: it shows the wiring, not that
the providers accept it."""
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
import json
import threading
import unittest

import importlib.util

# gui/server.py loads the MCP server under the name 'server', so it is loaded here under its own
_spec = importlib.util.spec_from_file_location(
    'gui_server', Path(__file__).resolve().parents[2] / 'gui' / 'server.py')
server = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(server)

SEEN = []          # (method, path, headers, body) of every request the stand-in got


class StandIn(BaseHTTPRequestHandler):
    def log_message(self, *a):
        pass

    def _send(self, value):
        data = json.dumps(value).encode()
        self.send_response(200)
        self.send_header('Content-Type', 'application/json')
        self.send_header('Content-Length', str(len(data)))
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        SEEN.append(('GET', self.path, dict(self.headers), None))
        self._send({'object': 'list', 'data': [{'id': 'models/gemini-test'}, {'id': 'org/local-model'}]})

    def do_POST(self):
        body = json.loads(self.rfile.read(int(self.headers['Content-Length'])))
        SEEN.append(('POST', self.path, dict(self.headers), body))
        if not any(m.get('role') == 'tool' for m in body['messages']):
            # first answer: a tool call, with what a thinking model sends beside it
            self._send({'choices': [{'message': {
                'role': 'assistant', 'content': None, 'reasoning_content': 'thinking', 'refusal': None,
                'tool_calls': [{'id': 'call_1', 'type': 'function',
                                'function': {'name': 'app_help', 'arguments': '{}'},
                                'extra_content': {'google': {'thought_signature': 'SIG'}}}]}}]})
        else:
            self._send({'choices': [{'message': {'role': 'assistant', 'content': 'done'}}]})


class Providers(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.httpd = HTTPServer(('127.0.0.1', 0), StandIn)
        cls.base = 'http://127.0.0.1:%d/v1' % cls.httpd.server_address[1]
        threading.Thread(target=cls.httpd.serve_forever, daemon=True).start()

    @classmethod
    def tearDownClass(cls):
        cls.httpd.shutdown()

    def setUp(self):
        del SEEN[:]
        server._AI_STATE.clear()

    def loop(self, provider):
        server.ai_save({'provider': provider, 'model': 'm', 'baseUrl': self.base, 'key': 'k-test'})
        res = server.chat_openai(server.ai_config(), 'system text', [{'role': 'user', 'content': 'hello'}])
        self.assertEqual(res['reply'], 'done')
        self.assertEqual([a['tool'] for a in res['actions']], ['app_help'])
        posts = [s for s in SEEN if s[0] == 'POST']
        self.assertEqual(len(posts), 2)
        for _, path, headers, body in posts:
            self.assertEqual(path, '/v1/chat/completions')
            self.assertEqual({k.lower(): v for k, v in headers.items()}['authorization'], 'Bearer k-test')
            self.assertEqual(body['model'], 'm')
            self.assertEqual(body['messages'][0], {'role': 'system', 'content': 'system text'})
            self.assertTrue(all(t['type'] == 'function' for t in body['tools']))
        second = posts[1][3]['messages']
        self.assertEqual([m['role'] for m in second], ['system', 'user', 'assistant', 'tool'])
        self.assertEqual(second[3]['tool_call_id'], 'call_1')
        return second[2]

    def test_defaults(self):
        self.assertEqual(server.AI_DEFAULTS['gemini']['baseUrl'],
                         'https://generativelanguage.googleapis.com/v1beta/openai')
        self.assertEqual(server.AI_DEFAULTS['deepseek']['baseUrl'], 'https://api.deepseek.com')
        for p in ('gemini', 'deepseek'):
            server.ai_save({'provider': p, 'model': '', 'baseUrl': ''})
            pub = server.ai_public()
            self.assertEqual(pub['baseUrl'], server.AI_DEFAULTS[p]['baseUrl'])
            self.assertFalse(pub['ready'])          # no model and no key yet
            server.ai_save({'provider': p, 'model': 'm', 'baseUrl': '', 'key': 'k'})
            self.assertTrue(server.ai_public()['ready'])
        with self.assertRaises(Exception):
            server.ai_save({'provider': 'nobody'})

    def test_gemini_sends_back_what_came_with_the_tool_call(self):
        back = self.loop('gemini')
        self.assertEqual(back['tool_calls'][0]['extra_content'], {'google': {'thought_signature': 'SIG'}})
        self.assertEqual(back['reasoning_content'], 'thinking')
        self.assertNotIn('refusal', back)           # empty fields are not sent back

    def test_deepseek_sends_back_its_reasoning(self):
        back = self.loop('deepseek')
        self.assertEqual(back['reasoning_content'], 'thinking')
        self.assertIn('content', back)

    def test_openai_as_before(self):
        back = self.loop('openai')
        self.assertEqual(sorted(back), ['content', 'role', 'tool_calls'])

    def test_model_lists(self):
        server.ai_save({'provider': 'gemini', 'model': '', 'baseUrl': self.base, 'key': 'k-test'})
        self.assertEqual(server.api_ai_models()['models'], ['gemini-test', 'org/local-model'])
        self.assertEqual(SEEN[-1][1], '/v1/models')
        server.ai_save({'provider': 'openai', 'model': '', 'baseUrl': self.base, 'key': 'k-test'})
        self.assertEqual(server.api_ai_models()['models'], ['models/gemini-test', 'org/local-model'])


if __name__ == '__main__':
    unittest.main()
