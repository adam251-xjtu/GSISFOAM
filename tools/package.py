#!/usr/bin/env python3
"""Package public source, build definitions and interface documentation."""
import hashlib
from pathlib import Path
import tarfile

root = Path(__file__).resolve().parents[1]
archive = root.parent / "GSISOpenFOAM-source.tar.gz"
entries = (
    "README.md", "COPYING", ".gitignore", "Allwmake", "Allclean",
    "applications", "src", "etc", "docs", "tutorials", "tools",
)
members = []
for entry in entries:
    base = root / entry
    for file in sorted(base.rglob("*")) if base.is_dir() else (base,):
        relative = file.relative_to(root)
        parts = relative.parts
        if not file.is_file() or file.is_symlink():
            continue
        if any(part in ("lnInclude", "polyMesh", "__pycache__", ".DS_Store") for part in parts):
            continue
        if "Make" in parts and file.parent.name != "Make":
            continue
        if file.suffix in (".o", ".dep", ".pyc"):
            continue
        members.append(file)
with tarfile.open(archive, "w:gz") as output:
    for file in sorted(set(members)):
        info = output.gettarinfo(str(file), arcname=str(Path(root.name) / file.relative_to(root)))
        info.uid = info.gid = 0
        info.uname = info.gname = ""
        info.mtime = 0
        with file.open("rb") as source:
            output.addfile(info, source)
digest = hashlib.sha256(archive.read_bytes()).hexdigest()
archive.with_suffix(archive.suffix + ".sha256").write_text(f"{digest}  {archive.name}\n")
print(f"{archive}: {len(set(members))} source files; SHA-256 {digest}")
