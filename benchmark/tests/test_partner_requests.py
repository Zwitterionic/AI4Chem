"""Check the shared blind prompts and the Responses API contract without a network call."""

import hashlib
import io
import json
import os
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
from zipfile import ZipFile

from skills.amide_coupling import astra


BUNDLE = Path(__file__).resolve().parents[1] / 'external-models' / 'validation-prompts.zip'


class PartnerModelTests(unittest.TestCase):
    def test_distributed_prompts_match_the_original_gpt_run(self):
        digest = hashlib.sha256()
        with ZipFile(BUNDLE) as archive:
            manifest = json.loads(archive.read('manifest.json'))
            for mode in ('direct', 'retrieval'):
                seen = set()
                for batch in range(1, 10):
                    name = f'{mode}/batch-{batch:02d}'
                    raw = archive.read(name + '.json')
                    self.assertEqual(hashlib.sha256(raw).hexdigest(), manifest['batches_sha256'][name])
                    body = json.loads(raw)
                    self.assertEqual(body['tool_choice'], 'none')
                    self.assertEqual(body['tools'], [])
                    schema = body['text']['format']['schema']
                    digest.update(body['input'].encode())
                    digest.update(astra.compact(schema).encode())
                    seen.update(f'{p}-{c}' for p, fields in schema['properties'].items() for c in fields['required'])
                self.assertEqual(seen, set(manifest['cases']))
                self.assertEqual(len(seen), 1278)
        # Digest from the eighteen original GPT validation prompts and their response schemas.
        self.assertEqual(digest.hexdigest(), '69c36c3005fd6b4f07153a2a1afaec3bf59271447a4a8196dd4d603adf897830')

    def test_remote_settings_cache_and_unexpected_tools(self):
        fields = {'p1': ['c1']}
        values = {'p1': {'c1': 42}}
        model = 'example-flash'
        response = {'id': 'fixture-id', 'model': 'example-snapshot', 'status': 'completed',
                    'output': [{'type': 'reasoning', 'content': [{'text': 'private fixture reasoning'}]},
                               {'type': 'message', 'content': [{'type': 'output_text', 'text': json.dumps(values)}]}],
                    'usage': {'input_tokens': 35, 'output_tokens': 15}}
        calls = []

        def open_fixture(request, timeout):
            calls.append(json.loads(request.data))
            return io.BytesIO(json.dumps(response).encode())

        with TemporaryDirectory() as temp, patch.object(astra, 'urlopen', side_effect=open_fixture), \
                patch.object(astra.time, 'sleep'), patch.dict(os.environ, {'FIXTURE_MODEL_KEY': 'fixture-key'}):
            params = {'model': model, 'endpoint': 'https://example.invalid/responses',
                      'key_env': 'FIXTURE_MODEL_KEY', 'aliases': ('example-snapshot',)}
            def run(effort):
                return astra.fetch_record(('blind prompt', fields), Path(temp), effort=effort, **params)

            first = run('high')
            self.assertEqual(first['values'], values)
            self.assertEqual(calls[0]['reasoning'], {'effort': 'high'})
            self.assertEqual(calls[0]['tool_choice'], 'none')
            self.assertEqual(calls[0]['tools'], [])
            self.assertTrue(calls[0]['text']['format']['strict'])
            self.assertEqual(first['usage']['input_tokens'], 35)
            with patch.dict(os.environ, {}, clear=True):
                self.assertEqual(run('high'), first)
            self.assertEqual(len(calls), 1)
            self.assertNotIn('private fixture reasoning', json.dumps(first))
            self.assertNotIn('fixture-key', json.dumps(first))
            self.assertNotEqual(run('none')['request_sha256'], first['request_sha256'])
            response['usage']['server_tool_use'] = {'tool_search': 1}
            with self.assertRaises(ValueError):
                run('low')
            del response['usage']['server_tool_use']
            response['output'].append({'type': 'web_search_call'})
            with self.assertRaises(ValueError):
                run('low')
            response['output'].pop()
            response['model'] = 'other-model'
            with self.assertRaises(ValueError):
                run('low')
            self.assertEqual(len(list(Path(temp).glob('*.json'))), 2)


if __name__ == '__main__':
    unittest.main()
