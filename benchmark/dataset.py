"""Load the pinned data and apply the released molecule holdouts."""

from __future__ import annotations

import csv
import json
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from statistics import median

from data.download import sha256


ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "test_data" / "amide-v1.json"
EVALUATION_SPLITS = ("validation", "test")
INPUT_FIELDS = (
    "case_id",
    "pair_id",
    "amine_smiles",
    "acid_smiles",
    "condition_id",
    "condition_smiles",
)


@dataclass(frozen=True)
class Case:
    case_id: str
    pair_id: str
    amine_smiles: str
    acid_smiles: str
    condition_id: str
    condition_smiles: str
    yield_pct: float
    source_indices: tuple[int, ...]

    def inputs(self) -> tuple[str, ...]:
        return (
            self.case_id,
            self.pair_id,
            self.amine_smiles,
            self.acid_smiles,
            self.condition_id,
            self.condition_smiles,
        )


@dataclass(frozen=True)
class Dataset:
    version: str
    digest: str
    splits: dict[str, list[Case]]

    def split_summary(self) -> dict:
        return {
            name: {
                "cases": len(cases),
                "substrate_pairs": len({case.pair_id for case in cases}),
                "source_rows": sum(len(case.source_indices) for case in cases),
            }
            for name, cases in self.splits.items()
        }


def load_dataset(path: Path, manifest_path: Path = MANIFEST) -> Dataset:
    if not path.is_file():
        raise ValueError(f"找不到数据文件 {path}。先运行 python3 data/download.py。")

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    digest = sha256(path)
    if digest != manifest["dataset_sha256"]:
        raise ValueError(f"数据文件 SHA-256 与 {manifest['version']} 固定的数据版本不符。")

    source_pairs: dict[int, tuple[str, str]] = {}
    experiments: dict[tuple[str, str, str], list[tuple[int, float]]] = defaultdict(list)
    with path.open(encoding="utf-8-sig", newline="") as source:
        reader = csv.DictReader(source)
        for row in reader:
            source_index = int(row["idx"])
            pair = (row["sub_1_smiles"], row["sub_2_smiles"])
            condition = row["condition_SMILES"]
            yield_fraction = float(row["yield"])
            if source_index in source_pairs or not all((*pair, condition)):
                raise ValueError(f"原始数据的 idx 或输入字段无效，位于第 {reader.line_num} 行。")
            if not 0 <= yield_fraction <= 1:
                raise ValueError(f"原始数据的产率超出 0 到 1，位于第 {reader.line_num} 行。")
            source_pairs[source_index] = pair
            experiments[(*pair, condition)].append((source_index, 100 * yield_fraction))

    assignments: dict[str, str] = {}
    for split in EVALUATION_SPLITS:
        for position, field in enumerate(("amine_source_indices", "acid_source_indices")):
            for source_index in manifest["holdouts"][split][field]:
                if source_index not in source_pairs:
                    raise ValueError(f"划分清单引用了未知的源记录 idx {source_index}。")
                molecule = source_pairs[source_index][position]
                if molecule in assignments:
                    raise ValueError(f"划分清单重复分配了源记录 idx {source_index} 中的底物。")
                assignments[molecule] = split

    pairs = sorted(set(source_pairs.values()))
    conditions = sorted({condition for _, _, condition in experiments})
    pair_ids = {pair: f"p{index:04d}" for index, pair in enumerate(pairs, 1)}
    condition_ids = {value: f"c{index:03d}" for index, value in enumerate(conditions, 1)}
    splits: dict[str, list[Case]] = {name: [] for name in ("train", *EVALUATION_SPLITS, "excluded")}

    for (amine, acid, condition), measurements in sorted(experiments.items()):
        amine_split = assignments.get(amine, "train")
        acid_split = assignments.get(acid, "train")
        split = amine_split if amine_split == acid_split else "excluded"
        pair_id = pair_ids[(amine, acid)]
        condition_id = condition_ids[condition]
        splits[split].append(
            Case(
                case_id=f"{pair_id}-{condition_id}",
                pair_id=pair_id,
                amine_smiles=amine,
                acid_smiles=acid,
                condition_id=condition_id,
                condition_smiles=condition,
                yield_pct=median(value for _, value in measurements),
                source_indices=tuple(sorted(index for index, _ in measurements)),
            )
        )

    for split in ("train", *EVALUATION_SPLITS):
        if not splits[split]:
            raise ValueError(f"{split} 数据为空。请核对划分清单。")
    return Dataset(manifest["version"], digest, splits)
