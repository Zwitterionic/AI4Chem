"""Build the frozen prompts and run tool-free Responses API batches."""

import hashlib
import json
import math
import os
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import suppress
from datetime import datetime, timezone
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

MODEL = 'gpt-6.2-astra'
ROOT = Path(__file__).resolve().parent
PROPERTIES = json.loads((ROOT / 'site_properties.json').read_text(encoding='utf-8'))
BASE_PROMPT = (ROOT / 'retrieval.txt').read_text(encoding='utf-8').rstrip()


class ResponseProtocolError(ValueError):
    """The provider used an unexpected model or tool for a blind batch."""


def compact(value):
    return json.dumps(value, ensure_ascii=False, separators=(',', ':'))


def object_schema(properties):
    return {'type': 'object', 'properties': properties, 'required': list(properties), 'additionalProperties': False}


def schema_for(fields):
    return object_schema({k: object_schema({field: {'type': 'number'} for field in keys}) for k, keys in fields.items()})


def response_settings(fields):
    schema_format = {'type': 'json_schema', 'name': 'amide_yield_predictions', 'strict': True, 'schema': schema_for(fields)}
    return {'tools': [], 'tool_choice': 'none', 'store': False, 'max_output_tokens': 18000, 'text': {'format': schema_format}}


def checked_values(answer, fields):
    if not isinstance(answer, dict) or answer.keys() != fields.keys():
        raise ValueError('Incomplete model response')
    for group, keys in fields.items():
        values = answer[group]
        if (not isinstance(values, dict) or set(values) != set(keys)
                or any(type(v) not in (float, int) or not math.isfinite(v) or not 0 <= v <= 100 for v in values.values())):
            raise ValueError(f'Invalid model values for {group}')
    return answer


def save_json(path, data, *, keep_first=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=path.parent, delete=False) as handle:
        json.dump(data, handle, ensure_ascii=False, separators=(',', ':'))
        temporary = Path(handle.name)
    if keep_first:
        try:
            with suppress(FileExistsError):
                os.link(temporary, path)
        finally:
            temporary.unlink()
    else:
        temporary.replace(path)


def fetch_record(job, cache, *, model, effort, endpoint, key_env, aliases=()):
    prompt, fields = job
    payload = {'model': model, 'input': prompt, 'reasoning': {'effort': effort}, **response_settings(fields)}
    data = compact(payload).encode()
    path = cache / (hashlib.sha256(data).hexdigest() + '.json')
    accepted = {name.casefold() for name in (model, *aliases)}

    def read_cache():
        result = json.loads(path.read_text(encoding='utf-8'))
        if (result['model'].casefold() not in accepted or not result['response_id']
                or result.get('request_sha256', path.stem) != path.stem):
            raise ValueError('Invalid cached model or response identifier')
        checked_values(result['values'], fields)
        return result

    if path.is_file():
        return read_cache()
    key = os.environ.get(key_env)
    if not key:
        raise ValueError(f'运行新推理需要设置 {key_env}')
    request = Request(endpoint, data=data, headers={
        'Authorization': 'Bearer ' + key, 'Content-Type': 'application/json'})
    for attempt in range(3):
        try:
            started = time.monotonic()
            with urlopen(request, timeout=270) as handle:
                response = json.load(handle)
            usage = response.get('usage') or {}
            if (str(response.get('model')).casefold() not in accepted or any((usage.get('server_tool_use') or {}).values())
                    or any(x['type'] not in ('reasoning', 'message') for x in response.get('output', []))):
                raise ResponseProtocolError('Unexpected model or tool in a blind batch')
            if response.get('status') != 'completed' or not response.get('id'):
                raise ValueError('Incomplete Responses API return')
            text = ''.join(part['text'] for item in response['output'] if item['type'] == 'message'
                           for part in item.get('content', []) if part.get('type') == 'output_text')
            values = checked_values(json.loads(text), fields)
            record = {'model': response['model'], 'response_id': response['id'], 'values': values,
                      'request_sha256': path.stem, 'completed_utc': datetime.now(timezone.utc).isoformat(),
                      'attempts': attempt + 1, 'seconds': round(time.monotonic() - started, 3),
                      'usage': {key: usage[key] for key in ('input_tokens', 'output_tokens') if key in usage}}
            save_json(path, record, keep_first=True)
            return read_cache()
        except HTTPError as exc:
            if exc.code != 429 and exc.code < 500:
                raise
            if attempt == 2:
                raise
        except ResponseProtocolError:
            raise
        except (TimeoutError, URLError, ValueError):
            if attempt == 2:
                raise
        time.sleep(2 ** (attempt + 1))


def fetch(job, cache):
    return fetch_record(job, cache, model=MODEL, effort='medium', endpoint='https://api.openai.com/v1/responses',
                        key_env='OPENAI_API_KEY')['values']


def property_jobs(groups):
    jobs, keys = [], {}
    for role, questions in PROPERTIES.items():
        smiles = sorted({rows[0][role + '_smiles'] for rows in groups.values()})
        for start in range(0, len(smiles), 12):
            structures = {role + '_' + hashlib.sha256(s.encode()).hexdigest()[:12]: s for s in smiles[start:start+12]}
            keys.update({code: (role, s) for code, s in structures.items()})
            prompt = (f'Act as an organic chemist characterizing the reactive site of each {role} before an amide coupling. '
                      'Give qualitative molecular descriptors on the same continuous 0 to 100 scale for all entries. '
                      '0 means very low, 50 moderate, 100 very high. Estimate each property independently from the structure. '
                      'Use only chemical knowledge and the structures supplied, with no tools or external lookup. '
                      'Use the site most likely to form the target amide. Return the JSON object required by the schema.\n\n'
                      + compact({'properties': questions, 'molecule_smiles': structures}) + '\n')
            jobs.append((prompt, {code: list(questions) for code in structures}))
    return jobs, keys


def retrieval_jobs(query, contexts):
    pairs = list(query)
    jobs = []
    for start in range(0, len(pairs), 2):
        batch = pairs[start:start+2]
        rows = [row for pair in batch for row in query[pair]]
        payload = {'condition_smiles': {row['condition_id']: row['condition_smiles'] for row in rows},
                   'substrate_pairs': {p: contexts[p] for p in batch}}
        jobs.append((BASE_PROMPT + '\n\n' + compact(payload) + '\n', {p: contexts[p]['conditions'] for p in batch}))
    return jobs


def estimate(training, query, contexts, cache, workers):
    jobs, identities = property_jobs(training)
    more, additional = property_jobs(query)
    identities.update(additional)
    site_jobs = jobs + more
    condition_jobs = retrieval_jobs(query, contexts)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        results = list(pool.map(lambda job: fetch(job, cache), site_jobs + condition_jobs))
    sites = {role: {} for role in PROPERTIES}
    for result in results[:len(site_jobs)]:
        for code, values in result.items():
            role, smiles = identities[code]
            sites[role][smiles] = values
    by_pair = {p: v for result in results[len(site_jobs):] for p, v in result.items()}
    retrieval = {r['case_id']: by_pair[p][r['condition_id']] for p, rows in query.items() for r in rows}
    return sites, retrieval
