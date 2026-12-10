"""Restore the exact CRRM452 replay source from the six Results documents."""

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import re
import shutil
from tempfile import TemporaryDirectory


SOURCE = Path(__file__).resolve().parent
FILE_MARKER = re.compile(rb"<!-- source-file (\{.*\}) -->\n")


def relative_path(name):
    path = PurePosixPath(name)
    if path.is_absolute() or not path.parts or ".." in path.parts or "\\" in name:
        raise ValueError(f"Invalid relative path: {name}")
    return path


def verify_files(root):
    manifest = root / "SHA256SUMS"
    expected = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, separator, name = line.partition("  ")
        if not separator or not re.fullmatch(r"[a-f0-9]{64}", digest):
            raise ValueError("Malformed checksum list")
        path = relative_path(name)
        if path in expected:
            raise ValueError(f"Repeated checksum entry: {name}")
        expected.add(path)
        if hashlib.sha256((root / path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Checksum differs: {name}")
    return expected


def restore_files(document, destination):
    with document.open("rb") as stream:
        while line := stream.readline():
            match = FILE_MARKER.fullmatch(line)
            if match is None:
                continue
            meta = json.loads(match[1])
            path = relative_path(meta["path"])
            size = meta["bytes"]
            if not isinstance(size, int) or size < 0:
                raise ValueError(f"Invalid size for {path}")
            if not re.fullmatch(rb"~~~~~~~~[a-z]*\n", stream.readline()):
                raise ValueError(f"Missing opening code fence: {path}")
            data = stream.read(size)
            if len(data) != size or hashlib.sha256(data).hexdigest() != meta["sha256"]:
                raise ValueError(f"Source block differs: {path}")
            if not data.endswith(b"\n") and stream.read(1) != b"\n":
                raise ValueError(f"Missing newline before closing code fence: {path}")
            if stream.readline() != b"~~~~~~~~\n":
                raise ValueError(f"Missing closing code fence: {path}")
            target = destination / path
            target.parent.mkdir(parents=True, exist_ok=True)
            with target.open("xb") as out:
                out.write(data)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path, help="New directory for the restored analysis files")
    args = cli.parse_args()
    output = args.output.resolve()
    if output.exists():
        cli.error(f"Choose a new output directory: {output}")

    verify_files(SOURCE)
    documents = sorted((SOURCE / "results").glob("*.md"))
    if len(documents) != 6:
        raise ValueError("Expected six Results source documents")
    output.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".crrm452-", dir=output.parent) as tmp:
        staged = Path(tmp) / "source"
        staged.mkdir()
        shutil.copytree(SOURCE / "data", staged / "data")
        shutil.copyfile(SOURCE / "LICENSE", staged / "LICENSE")
        for item in [*documents, SOURCE / "Shared_workflows.md", SOURCE / "Technical_reference.md"]:
            restore_files(item, staged)
        expected = verify_files(staged)
        actual = {PurePosixPath(p.relative_to(staged).as_posix())
                  for p in staged.rglob("*") if p.is_file()}
        if actual != expected | {PurePosixPath("SHA256SUMS")}:
            raise ValueError("The restored file inventory differs from the checksummed source")
        staged.rename(output)
    print(f"Restored and verified {len(actual)} source files in {output}")


if __name__ == "__main__":
    main()
