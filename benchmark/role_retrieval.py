"""Offline double holdout for analogue retrieval. Forecasting opens only blind inputs and training outcomes."""

import argparse
import csv
import gzip
import io
import json
from collections import Counter, defaultdict
from pathlib import Path
from statistics import fmean, median
from typing import NamedTuple
from zipfile import ZipFile

import numpy as np

from data.download import DESTINATION, sha256
from skills.amide_coupling import predict
from skills.amide_coupling.role_retrieval import overlap, recipe, substrate_identity
from .closed_loop import csv_bytes, write_bundle
from .closed_loop_study import cluster_weights
from .dataset import INPUT_FIELDS, ROOT, load_dataset


REPORT = ROOT / "reports/amide-role-retrieval"
RUN = predict.DATA / "role-retrieval"
PROTOCOL = json.loads((REPORT / "protocol.json").read_text())
METHODS = ("frozen", "role", "ingredients")


class Prediction(NamedTuple):
    family: str
    pair_id: str
    case_id: str
    condition_id: str
    frozen: float
    role: float
    ingredients: float
    status: str
    precedent_count: int


class Precedent(NamedTuple):
    case_id: str
    source_case_id: str
    source_indices: str
    source_yield_pct: float
    recipe_similarity: float
    substrate_similarity: float


class LiteraturePair(NamedTuple):
    pair_id: str
    frozen_choices: str
    role_choices: str
    frozen_best_percentile: float
    role_best_percentile: float


def csv_rows(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))))


def families(rows):
    return {r["condition_id"]: recipe(r["condition_smiles"]).family for r in rows}


def family_panels(all_rows):
    grouped = defaultdict(lambda: defaultdict(list))
    lookup = families(all_rows)
    for r in all_rows:
        family = lookup[r["condition_id"]]
        if family:
            grouped[family][r["pair_id"]].append(r)
    for family, pairs in sorted(grouped.items()):
        eligible = {p: rs for p, rs in sorted(pairs.items()) if len(rs) >= PROTOCOL["minimum_candidates"]}
        if eligible:
            yield family, eligible


def molecules(groups):
    return {substrate_identity(rows[0][role]) for rows in groups.values() for role in ("amine_smiles", "acid_smiles")}


def ingredient_baseline(training, query):
    ys = defaultdict(list)
    for r in training:
        ys[frozenset(recipe(r["condition_smiles"]).fragments)].append(float(r["yield_pct"]))
    medians = {k: median(v) for k, v in ys.items()}
    result = {}
    for condition in {r["condition_smiles"] for r in query}:
        x = frozenset(recipe(condition).fragments)
        scores = {k: overlap(x, k) for k in medians}
        best = max(scores.values())
        result[condition] = fmean(medians[k] for k in scores if scores[k] == best)
    return {r["case_id"]: result[r["condition_smiles"]] for r in query}


def archive_inputs():
    split = PROTOCOL["primary_split"]
    archive = predict.ARCHIVE / f"{split}-astra.json.gz"
    controls = predict.ARCHIVE / "controls.zip"
    if (sha256(archive) != "535a8cc698630e25e242e8b7d29e3e9415b68df150b628882bc0ad0591fe3e5a"
            or sha256(controls) != "b2652a73dbdbf20283ee6d02c4a4074d0cff79cc3f0f289fb84dc2b437b82685"):
        raise ValueError("Released blind controls or site archive changed")
    record = json.loads(gzip.decompress(archive.read_bytes()))
    train_path, inputs_path = predict.DATA / "train.csv", predict.DATA / f"{split}_inputs.csv"
    if (sha256(train_path), sha256(inputs_path)) != (record["train_sha256"], record["inputs_sha256"]):
        raise ValueError("Prepared data disagree with the archived blind inputs")
    with ZipFile(controls) as z:
        direct = {r["case_id"]: float(r["predicted_yield_pct"]) for r in csv_rows(z.read(f"{split}/direct.csv"))}
    _, training = predict.load(train_path)
    rows, query = predict.load(inputs_path)
    if set(direct) != {r["case_id"] for r in rows} or not molecules(training).isdisjoint(molecules(query)):
        raise ValueError("Incomplete direct predictions or overlapping substrate structures")
    return training, rows, record["sites"], direct


def forecast(output):
    training, blind, sites, direct = archive_inputs()
    train_family = families([r for rows in training.values() for r in rows])
    out, refs, folds = [], [], {}
    for family, query in family_panels(blind):
        train = {p: [r for r in rs if train_family[r["condition_id"]] != family] for p, rs in training.items()}
        train = {p: rs for p, rs in train.items() if rs}
        tr = [r for rows in train.values() for r in rows]
        qr = [r for rows in query.values() for r in rows]
        train_chemistry = {recipe(r["condition_smiles"]).fragments for r in tr}
        if any(recipe(r["condition_smiles"]).fragments in train_chemistry for r in qr):
            raise ValueError("Masked family overlaps training formulations")
        h = predict.HistoricalData(train, query)
        profile = predict.profile_predictions(train, query, sites)
        calibrated = predict.calibrate_retrieval(query, direct, h.regression(tr, qr))
        frozen = predict.fuse_profile(query, profile, calibrated)
        revised, evidence = predict.add_role_precedents(h, sites, profile, calibrated, frozen, evidence=True)
        base = ingredient_baseline(tr, qr)
        training_ids = {r["case_id"] for r in tr}
        for r in qr:
            c = r["case_id"]
            seen = evidence[c]
            out.append(Prediction(family, r["pair_id"], c, r["condition_id"], round(frozen[c], 10),
                                  round(revised[c], 10), round(base[c], 10), seen["status"], seen["precedent_count"]))
            for ref in seen["precedents"]:
                if ref["case_id"] not in training_ids or train_family[ref["condition_id"]] == family:
                    raise ValueError("Held-out result used as a precedent")
                refs.append(Precedent(c, ref["case_id"], ref["source_indices"], ref["yield_pct"],
                                      round(ref["recipe_similarity"], 10), round(ref["substrate_similarity"], 10)))
        folds[family] = {"train_rows": len(tr), "train_pairs": len(train), "panels": len(query), "candidates": len(qr)}
    write_bundle(output, {"predictions.csv": csv_bytes(Prediction, out), "precedents.csv": csv_bytes(Precedent, refs),
                          "folds.json": json.dumps(folds, indent=2).encode()})
    print(f"{len(out)} frozen predictions per strategy, {len(refs)} precedent links; SHA-256 {sha256(output)}")


def score(archive, work):
    ds = load_dataset(DESTINATION)
    samples = {r.case_id: r for r in ds.splits[PROTOCOL["primary_split"]]}
    with ZipFile(archive) as z:
        rows = csv_rows(z.read("predictions.csv"))
    blind = [dict(zip(INPUT_FIELDS, case.inputs())) for case in samples.values()]
    expected = {(family, pair, row["case_id"]) for family, pairs in family_panels(blind)
                for pair, candidates in pairs.items() for row in candidates}
    if len(rows) != len(expected) or expected != {(r["family"], r["pair_id"], r["case_id"]) for r in rows}:
        raise ValueError("Incomplete or duplicate double-holdout forecasts")
    groups = defaultdict(list)
    for r in rows:
        if samples[r["case_id"]].condition_id != r["condition_id"] or not all(0 <= float(r[m]) <= 100 for m in METHODS):
            raise ValueError("Invalid forecast")
        groups[(r["family"], r["pair_id"])].append(r)
    panels = []
    for (family, pair), group in sorted(groups.items()):
        ys = {r["case_id"]: samples[r["case_id"]].yield_pct for r in group}
        best = max(ys.values())
        panel = {"family": family, "pair_id": pair, "candidates": len(group), "available_best": best}
        for m in METHODS:
            chosen = sorted(group, key=lambda r: (-float(r[m]), r["condition_id"]))[:PROTOCOL["budget"]]
            panel[m + "_choices"] = "|".join(r["condition_id"] for r in chosen)
            panel[m + "_regret"] = best - max(ys[r["case_id"]] for r in chosen)
            panel[m + "_mae"] = fmean(abs(float(r[m]) - ys[r["case_id"]]) for r in group)
        panels.append(panel)
    by_pair = defaultdict(list)
    for p in panels:
        by_pair[p["pair_id"]].append(p)
    ids = sorted(by_pair)
    structure = {c.pair_id: (c.amine_smiles, c.acid_smiles) for c in samples.values()}
    weights = cluster_weights(ids, structure, PROTOCOL["uncertainty"])
    regrets = {m: np.array([fmean(r[m + "_regret"] for r in by_pair[p]) for p in ids]) for m in METHODS}
    result = {"forecast_sha256": sha256(archive), "unique_pairs": len(ids), "panels": len(panels), "candidates": len(rows),
              "statuses": dict(Counter(r["status"] for r in rows)), "strategies": {}, "comparisons": {}, "families": {}}
    for m in METHODS:
        result["strategies"][m] = {"regret": float(regrets[m].mean()),
                                   "mae": fmean(fmean(r[m + "_mae"] for r in by_pair[p]) for p in ids)}
    for m in ("frozen", "ingredients"):
        delta = regrets[m] - regrets["role"]
        result["comparisons"][m] = {"reduction": float(delta.mean()), "interval95": np.quantile(weights @ delta, [.025, .975]).tolist(),
                                    "wins": int(sum(delta > 1e-9)), "losses": int(sum(delta < -1e-9))}
    for f in sorted({p["family"] for p in panels}):
        group = [p for p in panels if p["family"] == f]
        result["families"][f] = {"panels": len(group), **{m: fmean(p[m + "_regret"] for p in group) for m in METHODS}}
    result["promote"] = all(x["interval95"][0] > 0 for x in result["comparisons"].values())
    work.mkdir(parents=True, exist_ok=True)
    with (work / "panels.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(panels[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(panels)
    (work / "summary.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, indent=2))


def literature(work, workbook):
    """Paired development replay on the previously scored Stevens plates, using the actual frozen prompts."""
    from . import temporal_literature as temporal

    work = work / "bms"
    workbook = workbook or work / "stevens-si.xlsx"
    temporal.prepare(workbook, work)
    revised = work / "role.csv"
    verification = temporal.verify_predictions(work, role_output=revised)
    scorecard = temporal.score(workbook, work, revised)
    with ZipFile(temporal.REPORT / "bms-results.zip") as z:
        old_rows = csv_rows(z.read("pairs.csv"))
        old_steps = csv_rows(z.read("steps.csv"))

    def primary(rows, method):
        return {r["pair_id"]: float(r["best_percentile"]) for r in rows
                if r["strategy"] == method and int(r["budget"]) == PROTOCOL["budget"]}

    old = primary(old_rows, "astra")
    new = primary(temporal.read_rows(work / "pairs.csv"), "astra")
    if old.keys() != new.keys():
        raise ValueError("Development replay panels differ from the original")
    ids = sorted(old)
    def choices(steps):
        ordered = defaultdict(list)
        for r in steps:
            if r["strategy"] == "astra" and int(r["step"]) <= PROTOCOL["budget"]:
                ordered[r["pair_id"]].append(r["case_id"])
        return ordered

    before, after = choices(old_steps), choices(temporal.read_rows(work / "steps.csv"))
    panels = [LiteraturePair(p, "|".join(before[p]), "|".join(after[p]), old[p], new[p]) for p in ids]
    inputs = temporal.read_rows(work / "inputs.csv")
    structure = {r["pair_id"]: (r["amine_smiles"], r["acid_smiles"]) for r in inputs}
    weights = cluster_weights(ids, structure, PROTOCOL["uncertainty"])
    delta = np.array([new[p] - old[p] for p in ids])
    result = {"frozen_verification": verification, "candidates": len(inputs), "eligible_pairs": len(ids),
              "frozen": fmean(old.values()), "role": fmean(new.values()),
              "ingredients": fmean(primary(old_rows, "ingredients").values()),
              "random": next(r["mean_random_percentile"] for r in scorecard["summary"]
                             if r["subset"] == "all" and r["budget"] == 3),
              "role_minus_frozen": float(delta.mean()), "interval95": np.quantile(weights @ delta, [.025, .975]).tolist(),
              "wins": int(sum(delta > 1e-9)), "losses": int(sum(delta < -1e-9)),
              "changed_ordered_top3": sum(before[p] != after[p] for p in ids),
              "changed_top3_set": sum(set(before[p]) != set(after[p]) for p in ids),
              "statuses": dict(Counter(r["status"] for r in temporal.read_rows(revised)))}
    (work / "comparison.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    write_bundle(work / "comparison.zip", {"role.csv": revised.read_bytes(), "pairs.csv": csv_bytes(LiteraturePair, panels),
                                           "comparison.json": (work / "comparison.json").read_bytes()})
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=("forecast", "score", "literature"))
    parser.add_argument("--archive", type=Path, default=RUN / "predictions.zip")
    parser.add_argument("--work", type=Path, default=RUN)
    parser.add_argument("--workbook", type=Path, help="Previously downloaded Stevens SI workbook for literature replay")
    args = parser.parse_args()
    if args.action == "forecast":
        forecast(args.archive)
    elif args.action == "score":
        score(args.archive, args.work)
    else:
        literature(args.work, args.workbook)
