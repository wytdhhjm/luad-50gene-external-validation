"""Restore the 13 original public input files into a separate analysis workspace."""
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import tarfile
import tempfile
from urllib.request import Request, urlopen


REPLAY = Path(__file__).resolve().parents[1]


def download(url, output):
    request = Request(url, headers={"User-Agent": "LUAD-reproducibility/1.0"})
    with urlopen(request, timeout=240) as response, output.open("wb") as out:
        shutil.copyfileobj(response, out, length=1024 * 1024)


def materialise(relative, url, temp, output):
    filename = relative.name
    if filename == "Homo_sapiens.gene_info.gz":
        shutil.copyfile(REPLAY / "resources" / filename, output)
    elif filename.endswith(".sqlite"):
        chip = relative.stem
        archive = temp / (chip + ".tar.gz")
        download(url, archive)
        with tarfile.open(archive, "r:gz") as package:
            member = package.getmember(f"{chip}.db/inst/extdata/{filename}")
            with package.extractfile(member) as source, output.open("wb") as out:
                shutil.copyfileobj(source, out)
    else:
        download(url, output)


def check(path, expected_bytes, expected_hash):
    with path.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if path.stat().st_size != expected_bytes or digest != expected_hash:
        raise ValueError(f"Unexpected version of {path.name}: {path.stat().st_size} bytes, SHA-256 {digest}")


def restore(workspace):
    raw = workspace.resolve() / "公共数据"
    raw.mkdir(parents=True, exist_ok=True)
    with (REPLAY / "audit/raw_sources_sha256.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    with tempfile.TemporaryDirectory(dir=raw) as folder:
        temp = Path(folder)
        for row in rows:
            relative = Path(row["relative_path"])
            dest = (raw / relative).resolve()
            if not dest.is_relative_to(raw) or relative.is_absolute():
                raise ValueError(f"Invalid input path: {relative}")
            if dest.exists():
                check(dest, int(row["bytes"]), row["sha256"])
            else:
                dest.parent.mkdir(parents=True, exist_ok=True)
                candidate = temp / dest.name
                print(f"Restoring {relative.as_posix()}", flush=True)
                materialise(relative, row["source_url"], temp, candidate)
                check(candidate, int(row["bytes"]), row["sha256"])
                candidate.replace(dest)
            print(f"Verified {relative.as_posix()}", flush=True)
    print(f"Restored and verified {len(rows)} input files.", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workspace", type=Path, help="work directory that will contain 公共数据/")
    restore(parser.parse_args().workspace)
