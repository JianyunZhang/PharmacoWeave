"""Read one immutable CSV snapshot together with its original byte digest."""

import csv
import hashlib
import io
from collections.abc import Callable
from pathlib import Path

from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.errors import IngestError


def read_csv_source(
    path: Path, required: set[str], role: str, *, select: Callable[[dict[str, str]], bool] | None = None
) -> tuple[list[dict[str, str]], SourceFile]:
    digest = hashlib.sha256()

    # Hash the same bytes consumed by the decoder, including BOMs and original record terminators.
    class Reader(io.RawIOBase):
        def readable(self):
            return True

        def readinto(self, buf):
            count = raw.readinto(buf)
            digest.update(memoryview(buf)[:count])
            return count

    try:
        with (
            path.open("rb") as raw,
            io.TextIOWrapper(io.BufferedReader(Reader()), encoding="utf-8-sig", newline="") as text,
        ):
            reader = csv.reader(text, strict=True)
            header = [name.strip() for name in next(reader, [])]
            if not header or "" in header or len(set(header)) != len(header) or required.difference(header):
                raise IngestError(f"{path.name}: invalid, duplicate or missing columns; required {sorted(required)}.")
            rows = []
            for row in reader:
                if not row:
                    continue
                if len(row) != len(header):
                    raise IngestError(f"{path.name}: wrong field count at line {reader.line_num}.")
                record = dict(zip(header, row, strict=True))
                if select is None or select(record):
                    rows.append(record)
    except (csv.Error, UnicodeError) as exc:
        raise IngestError(f"{path.name}: invalid UTF-8 CSV: {exc}") from exc
    return rows, SourceFile(relative_path=path.name, role=role, sha256=digest.hexdigest())
