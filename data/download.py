"""Download and verify the pinned amide coupling dataset."""

import hashlib
import shutil
import tempfile
from pathlib import Path
from urllib.request import urlopen


SOURCE_URL = (
    "https://raw.githubusercontent.com/aichemeco/amide_coupling/"
    "fa29d551e732c22186a158b536d0579cf40cc03a/data/all_HTE_with_condition.csv"
)
EXPECTED_SHA256 = "5085e1ae50ee26173bd170a4b10a99c4e3101a46b706d115e425aff17c091b41"
DESTINATION = Path(__file__).resolve().parent / "raw" / "all_HTE_with_condition.csv"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    if DESTINATION.is_file() and sha256(DESTINATION) == EXPECTED_SHA256:
        print(f"已校验本地数据 {DESTINATION}")
        return

    DESTINATION.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=DESTINATION.parent) as directory:
        downloaded = Path(directory) / DESTINATION.name
        with urlopen(SOURCE_URL, timeout=30) as response, downloaded.open("wb") as target:
            shutil.copyfileobj(response, target)
        actual_sha256 = sha256(downloaded)
        if actual_sha256 != EXPECTED_SHA256:
            raise SystemExit(f"CSV 校验失败。预期 {EXPECTED_SHA256}，实际 {actual_sha256}。")
        downloaded.replace(DESTINATION)

    print(f"已下载并校验数据 {DESTINATION}")


if __name__ == "__main__":
    main()
