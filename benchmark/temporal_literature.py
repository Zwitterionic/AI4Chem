"""Prepare a label-free panel from the Stevens et al. amidation screen and score its within-screen ranks."""

import argparse
import csv
import gzip
import hashlib
import json
import math
from bisect import bisect_left, bisect_right
from collections import defaultdict
from functools import lru_cache
from pathlib import Path
from statistics import fmean, median
from tempfile import TemporaryDirectory
from urllib.request import urlopen

from data.download import DESTINATION, sha256
from .dataset import INPUT_FIELDS, ROOT, load_dataset


REPORT = ROOT / "reports/amide-closed-loop/temporal"
WORK = ROOT / "benchmark/runs/amide-v1/temporal"
PROTOCOL = json.loads((REPORT / "protocol.json").read_text())
SHEET = "2026-05-14_amidation"


def workbook_rows(path):
    from openpyxl import load_workbook

    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with urlopen(PROTOCOL["xlsx_url"], timeout=60) as response:
            content = response.read()
        if hashlib.sha256(content).hexdigest() != PROTOCOL["xlsx_sha256"]:
            raise ValueError("External supplement download differs from the registered workbook.")
        with TemporaryDirectory(dir=path.parent) as tmp:
            downloaded = Path(tmp) / "workbook.xlsx"
            downloaded.write_bytes(content)
            downloaded.replace(path)
    if sha256(path) != PROTOCOL["xlsx_sha256"]:
        raise ValueError("Unexpected workbook. Use the registered Figshare file.")
    book = load_workbook(path, read_only=True, data_only=True)
    try:
        stream = iter(book[SHEET].values)
        fields = next(stream)
        return {i: dict(zip(fields, values)) for i, values in enumerate(stream, 2)}
    finally:
        book.close()


def write_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=tuple(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read_rows(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


@lru_cache(None)
def key(smiles):
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES {smiles}")
    return Chem.MolToInchiKey(mol)


@lru_cache(None)
def external_smiles(inchi):
    from rdkit import Chem

    # The EDC hydrochloride column omits the 'InChI=' prefix.
    mol = Chem.MolFromInchi(inchi if inchi.startswith("InChI=") else "InChI=" + inchi)
    if mol is None:
        raise ValueError(f"Invalid source InChI {inchi}")
    return Chem.MolToSmiles(mol)


def recipe_key(smiles):
    return tuple(sorted(key(part) for part in smiles.split(".") if part))


def prepare(workbook, work):
    source = workbook_rows(workbook)
    ds = load_dataset(DESTINATION)
    if ds.digest != PROTOCOL["source_csv_sha256"]:
        raise ValueError("Training dataset fingerprint changed.")
    original = {(key(c.acid_smiles), key(c.amine_smiles)) for split in ds.splits.values() for c in split}
    original_molecules = {m for pair in original for m in pair}
    medians = defaultdict(list)
    train_recipes, token = {}, {}
    for c in ds.splits["train"]:
        medians[c.condition_id].append(c.yield_pct)
        train_recipes[c.condition_id] = c.condition_smiles
    trained = {}
    for cid, smiles in sorted(train_recipes.items()):
        identity = recipe_key(smiles)
        if identity in trained:
            raise ValueError("Ambiguous ingredient identity among training conditions.")
        trained[identity] = cid
        for part in smiles.split("."):
            if part:
                token.setdefault(key(part), part)
    train_median = {cid: median(values) for cid, values in medians.items()}

    groups = defaultdict(lambda: defaultdict(list))
    for i, row in source.items():
        pair = tuple(external_smiles(row[k + "_inchi"]) for k in ("Electrophile", "Nucleophile"))
        groups[pair][row["Screen_ID"]].append((i, row))
    inputs, wells, baseline = [], [], []
    for (acid, amine), screens in sorted(groups.items()):
        identity = (key(acid), key(amine))
        if identity in original:
            continue
        pair = "p" + hashlib.sha256("|".join(identity).encode()).hexdigest()[:12]
        screen = min(screens, key=lambda s: int(s.removeprefix("KAT")))
        first = {}
        for i, row in sorted(screens[screen], key=lambda t: (int(t[1]["Entry"]), t[1]["Well"], t[0])):
            mixture = ".".join(external_smiles(row[k + "_inchi"]) for k in ("Activator", "Base", "Solvent"))
            first.setdefault(recipe_key(mixture), (i, row, mixture))
        for components, (i, row, mixture) in sorted(first.items()):
            if components in trained:
                condition = trained[components]
                smiles = train_recipes[condition]
            else:
                condition = "x" + hashlib.sha256("|".join(components).encode()).hexdigest()[:12]
                smiles = ".".join(sorted(token.get(key(part), part) for part in mixture.split(".")))
            case = f"{pair}-{condition}"
            inputs.append(dict(zip(INPUT_FIELDS, (case, pair, amine, acid, condition, smiles))))
            similarity = {c: len(set(components) & set(k)) / len(set(components) | set(k)) for k, c in trained.items()}
            top = max(similarity.values())
            baseline.append({"case_id": case, "predicted_yield_pct": fmean(train_median[c] for c in similarity
                                                                          if similarity[c] == top)})
            wells.append({"case_id": case, "pair_id": pair, "condition_id": condition, "screen": screen,
                          "well": row["Well"], "entry": row["Entry"], "xlsx_row": i,
                          "amine_new": identity[1] not in original_molecules, "acid_new": identity[0] not in original_molecules,
                          "activator": row["Activator"], "base": row["Base"], "solvent": row["Solvent"],
                          "acid_equiv": row["Electrophile_Equiv"], "amine_equiv": row["Nucleophile_Equiv"],
                          "activator_equiv": row["Activator_Equiv"], "base_equiv": row["Base_Equiv"],
                          "concentration": row["Concentration"]})
    if len({r["case_id"] for r in inputs}) != len(inputs) or not inputs:
        raise ValueError("Invalid case IDs in external panel.")
    work.mkdir(parents=True, exist_ok=True)
    for name, rows in (("inputs", inputs), ("wells", wells), ("ingredient-baseline", baseline)):
        write_rows(work / f"{name}.csv", sorted(rows, key=lambda r: r["case_id"]))
    return {"source_rows": len(source), "source_pairs": len(groups),
            "retained_pairs": len({r["pair_id"] for r in wells}), "ingredient_candidates": len(inputs),
            "inputs_sha256": sha256(work / "inputs.csv")}


def response(value):
    if value is None or value == "":
        return None
    result = float(value)
    if not math.isfinite(result) or result < 0:
        raise ValueError("Invalid published chromatographic response.")
    return result


def percentiles(observations):
    ordered = sorted(observations.values())
    if len(ordered) == 1:
        return dict.fromkeys(observations, 50.0)
    return {c: 50 * (bisect_left(ordered, v) + bisect_right(ordered, v) - 1) / (len(ordered) - 1)
            for c, v in observations.items()}


def random_best(ranks, k):
    """Exact expectation of the maximum of k uniform draws without replacement."""
    ordered = sorted(ranks)
    return math.fsum(value * math.comb(i, k - 1) for i, value in enumerate(ordered) if i >= k - 1) / math.comb(len(ordered), k)


def forecasts(path, cases):
    rows = read_rows(path)
    values = {r["case_id"]: float(r["predicted_yield_pct"]) for r in rows}
    if len(values) != len(rows) or set(values) != cases or not all(0 <= v <= 100 for v in values.values()):
        raise ValueError(f"Incomplete or invalid predictions in {path}")
    return values


def verify_predictions(work, *, role_output=None):
    from skills.amide_coupling import astra, predict

    lock = json.loads((REPORT / "prediction-lock.json").read_bytes())
    train, inputs = predict.DATA / "train.csv", work / "inputs.csv"
    archive = REPORT / "astra-responses.json.gz"
    if (sha256(train), sha256(inputs), sha256(archive)) != (
            lock["train_sha256"], lock["inputs_sha256"], lock["archived_responses_sha256"]):
        raise ValueError("Training data, blind inputs or archived responses have changed.")
    records = json.loads(gzip.decompress(archive.read_bytes()))
    by_request = {r["request_sha256"]: r for r in records}
    consumed = set()

    def values(job):
        prompt, fields = job
        payload = {"model": astra.MODEL, "input": prompt, "reasoning": {"effort": "medium"}, **astra.response_settings(fields)}
        digest = hashlib.sha256(astra.compact(payload).encode()).hexdigest()
        record = by_request[digest]
        if record["model"].lower() != astra.MODEL:
            raise ValueError("Unexpected archived model.")
        result = record["values"]
        astra.checked_values(result, fields)
        consumed.add(digest)
        return result

    train_rows, training = predict.load(train)
    query_rows, query = predict.load(inputs)
    history = predict.HistoricalData(training, query)
    sites = {role: {} for role in astra.PROPERTIES}
    for groups in (training, query):
        jobs, identities = astra.property_jobs(groups)
        for job in jobs:
            for code, features in values(job).items():
                role, smiles = identities[code]
                sites[role][smiles] = features
    contexts, _ = history.neighbors()
    retrieved = {}
    for job in astra.retrieval_jobs(query, contexts):
        retrieved.update(values(job))
    retrieval = {row["case_id"]: retrieved[p][row["condition_id"]] for p, rows in query.items() for row in rows}
    profiles = predict.profile_predictions(training, query, sites)
    calibrated = predict.calibrate_retrieval(query, retrieval, history.regression(train_rows, query_rows))
    calculated = predict.fuse_profile(query, profiles, calibrated)
    reference = forecasts(REPORT / "astra-predictions.csv.gz", set(calculated))
    error = max(abs(v - reference[c]) for c, v in calculated.items())
    if error > 1e-8 or consumed != set(by_request):
        raise ValueError("Archived responses do not reproduce the released predictions.")
    result = {"requests": len(consumed), "forecasts": len(calculated), "max_abs_error": error}
    if role_output is not None:
        revised, audit = predict.add_role_precedents(history, sites, profiles, calibrated, calculated, evidence=True)
        write_rows(role_output, [{"case_id": c, "predicted_yield_pct": v, "status": audit[c]["status"],
                                  "precedent_count": audit[c]["precedent_count"]} for c, v in sorted(revised.items())])
    return result


def score(workbook, work, prediction_path):
    import numpy as np
    from .closed_loop_study import cluster_weights

    lock = json.loads((REPORT / "prediction-lock.json").read_bytes())
    for name, field in (("inputs", "inputs_sha256"), ("wells", "wells_sha256"), ("ingredient-baseline", "baseline_sha256")):
        if sha256(work / f"{name}.csv") != lock[field]:
            raise ValueError(f"Prepared {name} differs from the registered external panel.")
    if prediction_path and prediction_path.resolve() == (REPORT / "astra-predictions.csv.gz").resolve():
        if hashlib.sha256(gzip.decompress(prediction_path.read_bytes())).hexdigest() != lock["predictions_csv_sha256"]:
            raise ValueError("Frozen forecasts differ from the prediction lock.")
    source = workbook_rows(workbook)
    manifest = read_rows(work / "wells.csv")
    inputs = read_rows(work / "inputs.csv")
    cases = {r["case_id"] for r in inputs}
    if {r["case_id"] for r in manifest} != cases or len(manifest) != len(cases):
        raise ValueError("Manifest and blind inputs disagree.")
    strategies = {"ingredients": forecasts(work / "ingredient-baseline.csv", cases)}
    if prediction_path:
        strategies["astra"] = forecasts(prediction_path, cases)
    identities = {r["pair_id"]: (r["amine_smiles"], r["acid_smiles"]) for r in inputs}
    novel = {r["pair_id"] for r in manifest if r["amine_new"] == r["acid_new"] == "True"}
    by_pair = defaultdict(list)
    total_responses = 0
    steps, pairs = [], []
    for r in manifest:
        by_pair[r["pair_id"]].append(r)
    for pair, rows in sorted(by_pair.items()):
        measurements = {}
        for r in rows:
            original = source[int(r["xlsx_row"])]
            if (original["Screen_ID"], original["Well"]) != (r["screen"], r["well"]):
                raise ValueError("Workbook row does not match the registered well.")
            value = response(original["RelYield_PDT"])
            if value is not None:
                measurements[r["case_id"]] = value
        total_responses += len(measurements)
        if not measurements:
            continue
        ranks = percentiles(measurements)
        for method, scores in strategies.items():
            ordered = sorted(rows, key=lambda r: (-scores[r["case_id"]], r["condition_id"]))
            measurable = [r for r in ordered if r["case_id"] in measurements]
            for step, r in enumerate(measurable[:5], 1):
                case = r["case_id"]
                steps.append({"pair_id": pair, "screen": r["screen"], "strategy": method, "step": step,
                              "well": r["well"], "case_id": case, "ratio": measurements[case], "percentile": ranks[case]})
            for k in (1, 3, 5):
                if len(ranks) < k:
                    continue
                random_value = random_best(ranks.values(), k)
                selected = measurable[:k]
                unknown = sum(r["case_id"] not in measurements for r in ordered[:k])
                best = max(ranks[r["case_id"]] for r in selected)
                pairs.append({"pair_id": pair, "screen": rows[0]["screen"], "both_new": pair in novel,
                              "strategy": method, "budget": k, "measurable": len(ranks), "roster": len(rows),
                              "best_percentile": best, "expected_random": random_value,
                              "difference": best - random_value, "missing_unrestricted_choices": unknown})
    summaries = []
    for subset in ("all", "both_new"):
        for k in (1, 3, 5):
            for method in strategies:
                chosen = [r for r in pairs if r["budget"] == k and r["strategy"] == method
                          and (subset == "all" or r["both_new"])]
                if not chosen:
                    continue
                delta = np.array([r["difference"] for r in chosen])
                weights = cluster_weights([r["pair_id"] for r in chosen], identities, {"draws": 10000, "seed": 42})
                lo, hi = np.quantile(weights @ delta, [0.025, 0.975])
                summaries.append({"subset": subset, "budget": k, "strategy": method, "pairs": len(chosen),
                                  "mean_best_percentile": fmean(r["best_percentile"] for r in chosen),
                                  "mean_random_percentile": fmean(r["expected_random"] for r in chosen),
                                  "delta": fmean(delta), "low95": float(lo), "high95": float(hi),
                                  "missing_unrestricted_choices": sum(r["missing_unrestricted_choices"] for r in chosen)})
    write_rows(work / "steps.csv", steps)
    write_rows(work / "pairs.csv", pairs)
    result = {"workbook_sha256": sha256(workbook), "inputs_sha256": sha256(work / "inputs.csv"),
              "source_wells": len(source), "source_yield_values": sum(r["Yield"] is not None for r in source.values()),
              "source_area_ratios": sum(response(r["RelYield_PDT"]) is not None for r in source.values()),
              "source_screens": len({r["Screen_ID"] for r in source.values()}),
              "screen_pairs": len(by_pair), "both_new": len(novel), "blind_cases": len(cases),
              "measured_cases": total_responses, "recipe_count": len({r["condition_id"] for r in manifest}),
              "known_recipe_count": len({r["condition_id"] for r in manifest if r["condition_id"].startswith("c")}),
              "summary": summaries}
    (work / "summary.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("prepare", "score", "verify-predictions"))
    parser.add_argument("--work", type=Path, default=WORK)
    parser.add_argument("--workbook", type=Path, help="Pinned SI workbook, downloaded if absent")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--predictions", type=Path, help="Score a new Astra prediction file for this roster")
    group.add_argument("--baseline-only", action="store_true", help="Score just the published ingredient rule")
    args = parser.parse_args()
    workbook = args.workbook or args.work / "stevens-si.xlsx"
    if args.command == "prepare":
        result = prepare(workbook, args.work)
    elif args.command == "verify-predictions":
        result = verify_predictions(args.work)
    else:
        prediction = None if args.baseline_only else args.predictions or REPORT / "astra-predictions.csv.gz"
        result = score(workbook, args.work, prediction)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
