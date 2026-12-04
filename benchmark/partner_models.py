"""Run the amide benchmark with DeepSeek or score another provider's batch answers."""

import argparse
import hashlib
import json
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from math import isfinite
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

from benchmark.__main__ import write_csv, write_json
from benchmark.dataset import EVALUATION_SPLITS, MANIFEST, load_dataset
from benchmark.scoring import PREDICTION_FIELDS, evaluate, median_predictions, score_summary
from data.download import DESTINATION
from skills.amide_coupling import astra, predict


ENDPOINT = 'https://api.deepseek.com/responses'
DEEPSEEK_MODELS = {
    'deepseek-flash': 'DeepSeek-V4.1-Flash-1017',
    'deepseek-v4-pro': 'DeepSeek-V4-Pro-0813',
}
WORK = predict.DATA / 'partner-models'
# Fingerprints of the public amide-v1 CSV exports used for the GPT comparison.
INPUT_HASHES = {
    'train': '5ea48466f5701dcb175dc469c61be3d64d5a688ce8e998f8234f5f3efb122723',
    'validation': 'fe75f41d4c275723f1a09f6355b98e31751ab4d2a8a5bb2af4864facb888f5b9',
    'test': 'ea80ef5f8f31d7f1c633ceebd248b077d2e0bb3e7524667b387c5cce42b0edc2',
}


def build_jobs(training, query, history, site_skill):
    contexts, _ = history.neighbors()
    blind = {pair: {key: entry[key] for key in ('amine_smiles', 'acid_smiles', 'conditions')}
             for pair, entry in contexts.items()}
    groups = {'direct': astra.retrieval_jobs(query, blind), 'retrieval': astra.retrieval_jobs(query, contexts)}
    identities = {}
    if site_skill:
        for name, molecules in [('site-train', training), ('site-query', query)]:
            groups[name], codes = astra.property_jobs(molecules)
            identities.update(codes)
    jobs = {f'{group}/batch-{i:02d}': job for group, batches in groups.items()
            for i, job in enumerate(batches, 1)}
    return jobs, identities


def request_body(job):
    prompt, fields = job
    return {'input': prompt, **astra.response_settings(fields)}


def encoded(value):
    return astra.compact(value).encode('utf-8')


def bundle_manifest(split, query_rows, jobs):
    release = json.loads(MANIFEST.read_text(encoding='utf-8'))
    return {'benchmark_version': release['version'], 'dataset_sha256': release['dataset_sha256'], 'split': split,
            'train_sha256': INPUT_HASHES['train'], 'inputs_sha256': INPUT_HASHES[split],
            'batches_sha256': {name: hashlib.sha256(encoded(request_body(job))).hexdigest()
                               for name, job in jobs.items()},
            'cases': {row['case_id']: [row['pair_id'], row['condition_id']] for row in query_rows},
            'data_source': 'AIChemEco / Open Reaction Database, doi:10.1039/D5SC03364K',
            'data_license': 'https://creativecommons.org/licenses/by-sa/4.0/'}


def write_zip(output, entries):
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output.parent) as temp:
        archive = Path(temp) / 'archive.zip'
        with ZipFile(archive, 'w') as bundle:
            for name, content in entries.items():
                info = ZipInfo(name, (1980, 1, 1, 0, 0, 0))
                bundle.writestr(info, content, compress_type=ZIP_DEFLATED)
        archive.replace(output)


def config_id(provider, model, effort):
    label = re.sub(r'[^a-z0-9-]+', '-', f'{provider}-{model}-{effort}'.lower()).strip('-')[:72]
    suffix = hashlib.sha256(encoded([provider, model, effort])).hexdigest()[:10]
    return f'{label}-{suffix}'


def request_deepseek(jobs, model, effort, workers):
    cache = WORK / 'cache' / config_id('deepseek', model, effort) / DEEPSEEK_MODELS[model]
    aliases = (DEEPSEEK_MODELS[model],)
    if model == 'deepseek-flash':
        aliases += ('deepseek-v4-flash', 'deepseek-v4-flash-vision-exp')

    def fetch(job):
        return astra.fetch_record(job, cache, model=model, effort=effort, endpoint=ENDPOINT,
                                  key_env='DEEPSEEK_API_KEY', aliases=aliases)

    first, *rest = jobs
    records = {first: fetch(jobs[first])}
    with ThreadPoolExecutor(max_workers=workers) as pool:
        records.update(zip(rest, pool.map(fetch, (jobs[name] for name in rest))))
    versions = {r['model'].casefold() for r in records.values()}
    if len(versions) != 1:
        raise ValueError('各批接口返回的模型标识有变化，请分版本核对缓存后再汇总。')
    if len({r['response_id'] for r in records.values()}) != len(records):
        raise ValueError('不同批次返回了相同的响应 ID。')
    # Keep response identifiers and usage for audit, while leaving answers in the per-method CSVs.
    details = {name: {key: value for key, value in r.items() if key != 'values'} for name, r in records.items()}
    metadata = {'provider': 'DeepSeek', 'model': model, 'returned_model': next(iter(records.values()))['model'],
                'official_model_table': {'as_of': '2026-12-04', 'version': DEEPSEEK_MODELS[model]},
                'reasoning_effort': effort, 'endpoint': ENDPOINT, 'tools': [], 'source': 'responses_api',
                'run_dates_utc': sorted({r['completed_utc'][:10] for r in records.values()}), 'batches': details}
    return {name: r['values'] for name, r in records.items()}, metadata


def collect_predictions(query, answers, mode):
    by_pair = {pair: values for name, answer in answers.items() if name.startswith(mode + '/')
               for pair, values in answer.items()}
    return {r['case_id']: by_pair[pair][r['condition_id']] for pair, rows in query.items() for r in rows}


def score_package(output, manifest, metadata, predictions, sites=None):
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        csvs = {}
        for mode, values in predictions.items():
            if values.keys() != manifest['cases'].keys():
                raise ValueError(f'{mode} 的结果未覆盖所选划分的全部样本。')
            if any(not isfinite(y) or not 0 <= y <= 100 for y in values.values()):
                raise ValueError(f'{mode} 含有无效产率。')
            path = folder / f'{mode}.csv'
            write_csv(path, PREDICTION_FIELDS, sorted(values.items()))
            csvs[path.name] = path.read_bytes()

        # Only the scorer opens the evaluation labels, after every prediction has been fixed.
        dataset = load_dataset(DESTINATION)
        cases = dataset.splits[manifest['split']]
        reference = evaluate(cases, median_predictions(dataset.splits['train'], cases))
        scores = {mode: score_summary(evaluate(cases, values), reference) for mode, values in predictions.items()}
        for details in scores.values():
            details['delta_vs_direct'] = round(details['score'] - scores['direct']['score'], 4)
        summary = {k: manifest[k] for k in ('benchmark_version', 'dataset_sha256', 'split', 'train_sha256',
                                            'inputs_sha256', 'batches_sha256')}
        policy = astra.ROOT / 'policy.json'
        summary.update({'run': metadata, 'scores': scores, 'policy_sha256': predict.sha256(policy),
                        'prediction_sha256': {name: hashlib.sha256(data).hexdigest() for name, data in csvs.items()}})
        entries = dict(csvs)
        if sites is not None:
            entries['sites.json'] = encoded(sites)
            summary['site_input_sha256'] = hashlib.sha256(entries['sites.json']).hexdigest()
        path = folder / 'summary.json'
        write_json(path, summary)
        write_zip(output, {**entries, 'summary.json': path.read_bytes()})
    for mode, row in scores.items():
        print(f"{mode:13} {row['score']:7.4f}/100   MAE {row['yield_prediction']['mae_pp']:.2f} pp   "
              f"Top-3 {row['condition_ranking']['top3_regret_pp']:.2f} pp   "
              f"覆盖率 {row['coverage']['percent']:.2f}%")
    print(output)


def main():
    parser = argparse.ArgumentParser(description='酰胺偶联跨模型盲测与评分')
    commands = parser.add_subparsers(dest='command', required=True)
    export = commands.add_parser('export', help='生成可分发的无标签提示包')
    online = commands.add_parser('run', help='用 DeepSeek 官方 API 运行指定模型')
    manual = commands.add_parser('import', help='导入其他平台按批次返回的数值 JSON')
    for command in (export, online, manual):
        command.add_argument('--split', choices=EVALUATION_SPLITS, default='validation')
        command.add_argument('--site-skill', action='store_true', help='同时测试冻结的位点融合 Skill')
        command.add_argument('--output', type=Path, help='输出 ZIP 路径')
    online.add_argument('--model', choices=DEEPSEEK_MODELS, required=True)
    online.add_argument('--effort', choices=('none', 'low', 'high', 'max'), default='high')
    online.add_argument('--workers', type=int, default=3)
    manual.add_argument('--answers', type=Path, required=True, help='按原始批次文件名存放数值答案的目录')
    manual.add_argument('--provider', required=True)
    manual.add_argument('--model', required=True, help='平台实际使用的完整模型标识或快照')
    manual.add_argument('--endpoint', help='平台的公开接口地址，或用 local 表示本地部署')
    manual.add_argument('--schema-mode', choices=('native', 'prompt'), default='native',
                        help='平台通过 API 约束输出，或将 schema 附加到提示词')
    manual.add_argument('--effort', required=True, help='该供应商的实际推理设置')
    manual.add_argument('--run-date', type=date.fromisoformat, required=True, help='推理日期 YYYY-MM-DD')
    args = parser.parse_args()
    if args.command == 'run' and args.workers < 1:
        parser.error('--workers 必须大于零')
    if args.command != 'export':
        release = json.loads(MANIFEST.read_text(encoding='utf-8'))
        if not DESTINATION.is_file() or predict.sha256(DESTINATION) != release['dataset_sha256']:
            parser.error('评分原始数据缺失或指纹不符，请先运行 python3 data/download.py。')
    train = predict.DATA / 'train.csv'
    inputs = predict.DATA / f'{args.split}_inputs.csv'
    for key, path in [('train', train), (args.split, inputs)]:
        if not path.is_file() or predict.sha256(path) != INPUT_HASHES[key]:
            parser.error('请先在仓库根目录运行 python3 data/download.py 和 python3 -m benchmark prepare。')
    train_rows, training = predict.load(train)
    query_rows, query = predict.load(inputs)
    history = predict.HistoricalData(training, query)
    jobs, identities = build_jobs(training, query, history, args.site_skill)
    manifest = bundle_manifest(args.split, query_rows, jobs)
    suite = 'with-site' if args.site_skill else 'core'
    if args.command == 'export':
        output = args.output or WORK / f'{args.split}-{suite}-prompts.zip'
        entries = {name + '.json': encoded(request_body(job)) for name, job in jobs.items()}
        write_zip(output, {'manifest.json': encoded(manifest), **entries})
        print(f'{len(jobs)} 批，{len(query_rows)} 个底物与条件组合。{output}')
        return

    if args.command == 'run':
        answers, metadata = request_deepseek(jobs, args.model, args.effort, args.workers)
    else:
        answers = {}
        answer_hashes = {}
        for name, (_, fields) in jobs.items():
            path = args.answers / (name + '.json')
            raw = path.read_bytes()
            answers[name] = astra.checked_values(json.loads(raw.decode('utf-8-sig')), fields)
            answer_hashes[name] = hashlib.sha256(raw).hexdigest()
        metadata = {'provider': args.provider, 'model': args.model, 'reasoning_effort': args.effort,
                    'endpoint': args.endpoint, 'schema_mode': args.schema_mode, 'run_date': args.run_date.isoformat(),
                    'tools': [], 'source': 'participant_reported', 'answer_sha256': answer_hashes}
    values = {mode: collect_predictions(query, answers, mode) for mode in ('direct', 'retrieval')}
    regression = history.regression(train_rows, query_rows)
    values['calibrated'] = predict.calibrate_retrieval(query, values['retrieval'], regression)
    sites = None
    if args.site_skill:
        sites = {role: {} for role in astra.PROPERTIES}
        for name, answer in answers.items():
            if name.startswith('site-'):
                for code, properties in answer.items():
                    role, smiles = identities[code]
                    sites[role][smiles] = properties
        profiles = predict.profile_predictions(training, query, sites)
        values['site_fusion'] = predict.fuse_profile(query, profiles, values['calibrated'])
    run_id = config_id(metadata['provider'], args.model, args.effort)
    receipt = hashlib.sha256(encoded(metadata)).hexdigest()[:12]
    output = args.output or WORK / 'submissions' / run_id / args.split / suite / f'{args.command}-{receipt}' / 'submission.zip'
    score_package(output, manifest, metadata, values, sites)


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError) as error:
        sys.exit(f'partner_models: {error}')
