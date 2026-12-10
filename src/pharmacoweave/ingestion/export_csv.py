"""Read one immutable CSV snapshot together with its original byte digest."""

import csv
import hashlib
import io
from pathlib import Path

from pharmacoweave.core.evidence import SourceFile
from pharmacoweave.errors import IngestError


def read_csv_source(path: Path, required: set[str], role: str) -> tuple[list[dict[str, str]], SourceFile]:
    data = path.read_bytes()
    try:
        reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""), strict=True)
        header = [name.strip() for name in next(reader, [])]
        if not header or "" in header or len(set(header)) != len(header) or required.difference(header):
            raise IngestError(f"{path.name}: invalid, duplicate or missing columns; required {sorted(required)}.")
        rows = []
        for row in reader:
            if not row:
                continue
            if len(row) != len(header):
                raise IngestError(f"{path.name}: wrong field count at line {reader.line_num}.")
            rows.append(dict(zip(header, row, strict=True)))
    except (csv.Error, UnicodeError) as exc:
        raise IngestError(f"{path.name}: invalid UTF-8 CSV: {exc}") from exc
    return rows, SourceFile(relative_path=path.name, role=role, sha256=hashlib.sha256(data).hexdigest())
