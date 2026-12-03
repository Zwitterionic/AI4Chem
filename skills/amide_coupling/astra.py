"""Run tool-free Astra batches with validated, content-addressed response caching."""

import hashlib
import json
import math
import os
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

MODEL = 'gpt-6.2-astra'
ROOT = Path(__file__).resolve().parent
PROPERTIES = json.loads((ROOT / 'site_properties.json').read_text(encoding='utf-8'))
BASE_PROMPT = (ROOT / 'retrieval.txt').read_text(encoding='utf-8').rstrip()


def compact(value):
    return json.dumps(value, ensure_ascii=False, separators=(',', ':'))


def object_schema(properties):
    return {'type': 'object', 'properties': properties, 'required': list(properties), 'additionalProperties': False}


def schema_for(fields):
    return object_schema({k: object_schema({field: {'type': 'number'} for field in keys}) for k, keys in fields.items()})


def checked_values(answer, fields):
    if not isinstance(answer, dict) or answer.keys() != fields.keys():
        raise ValueError('Incomplete Astra response')
    for group, keys in fields.items():
        values = answer[group]
        if (not isinstance(values, dict) or set(values) != set(keys)
                or any(type(v) not in (float, int) or not math.isfinite(v) or not 0 <= v <= 100 for v in values.values())):
            raise ValueError(f'Invalid Astra values for {group}')
    return answer


def save_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', dir=path.parent, delete=False) as handle:
        json.dump(data, handle, ensure_ascii=False, separators=(',', ':'))
        temporary = Path(handle.name)
    temporary.replace(path)


def fetch(job, cache):
    prompt, fields = job
    payload = {'model': MODEL, 'input': prompt, 'reasoning': {'effort': 'medium'}, 'tools': [], 'tool_choice': 'none',
               'store': False, 'max_output_tokens': 18000, 'text': {'format': {'type': 'json_schema',
               'name': 'amide_yield_predictions', 'strict': True, 'schema': schema_for(fields)}}}
    data = compact(payload).encode()
    path = cache / (hashlib.sha256(data).hexdigest() + '.json')
    if path.is_file():
        result = json.loads(path.read_text(encoding='utf-8'))
        if result['model'] != MODEL or not result['response_id']:
            raise ValueError('Invalid cached model or response identifier')
        return checked_values(result['values'], fields)
    key = os.environ.get('OPENAI_API_KEY')
    if not key:
        raise ValueError('需要 OPENAI_API_KEY 运行新推理。用 --replay validation 或 --replay test 可复算本次实验。')
    request = Request('https://api.openai.com/v1/responses', data=data, headers={
        'Authorization': 'Bearer ' + key, 'Content-Type': 'application/json'})
    for attempt in range(3):
        try:
            with urlopen(request, timeout=270) as handle:
                response = json.load(handle)
            if (response.get('status') != 'completed' or response.get('model') != MODEL or not response.get('id')
                    or any(x['type'] not in ('reasoning','message') for x in response.get('output', []))):
                raise ValueError('Unexpected Responses API return')
            text = ''.join(part['text'] for item in response['output'] if item['type'] == 'message'
                           for part in item.get('content', []) if part.get('type') == 'output_text')
            values = checked_values(json.loads(text), fields)
            save_json(path, {'model': MODEL, 'response_id': response['id'], 'values': values})
            return values
        except HTTPError as exc:
            if exc.code != 429 and exc.code < 500:
                raise
            if attempt == 2:
                raise
        except (TimeoutError, URLError, ValueError):
            if attempt == 2:
                raise
        time.sleep(2 ** (attempt + 1))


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
