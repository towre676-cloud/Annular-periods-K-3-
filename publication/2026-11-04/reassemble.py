#!/usr/bin/env python3
"""Reconstruct the original November 4 Annular manuscript, byte for byte."""
from pathlib import Path
import hashlib, json
root = Path(__file__).resolve().parent
m = json.loads((root / "MANIFEST.json").read_text(encoding="utf-8"))
parts = []
for p in m["parts"]:
    b = (root / p["path"]).read_bytes()
    oid = hashlib.sha1(b"blob " + str(len(b)).encode() + b"\0" + b).hexdigest()
    if len(b) != p["bytes"] or oid != p["git_sha"]:
        raise ValueError("Part integrity failure: " + p["path"])
    parts.append(b)
raw = b"".join(parts)
if len(raw) != m["bytes"] or hashlib.sha256(raw).hexdigest() != m["sha256"]:
    raise ValueError("Original manuscript integrity failure")
dst = root / m["name"]
if dst.exists() and dst.read_bytes() != raw:
    raise FileExistsError("Refusing to overwrite a different manuscript")
dst.write_bytes(raw)
print("Verified exact original manuscript:", dst, len(raw), "bytes")
