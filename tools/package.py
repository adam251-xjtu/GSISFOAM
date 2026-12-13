#!/usr/bin/env python3
"""Package public source, build definitions, unit tests, tutorial and documentation."""
import argparse
import hashlib
import re
import tarfile
import zipfile
from pathlib import Path

TIME_DIR_RE = re.compile(r"^(?:0\.\d+|[1-9]\d*(?:\.\d+)?)$")


def collect_members(root: Path):
    entries = (
        "README.md", "COPYING", ".gitignore", "Allwmake", "Allclean",
        "applications", "src", "etc", "docs", "tutorials", "tests", "tools",
    )
    members = []
    for entry in entries:
        base = root / entry
        if not base.exists():
            continue
        for file in sorted(base.rglob("*")) if base.is_dir() else (base,):
            relative = file.relative_to(root)
            parts = relative.parts
            if not file.is_file() or file.is_symlink():
                continue
            if any(
                part in ("lnInclude", "polyMesh", "__pycache__", ".DS_Store", "platforms", "postProcessing")
                or part.startswith("processor")
                for part in parts
            ):
                continue
            if "tutorials" in parts and (
                file.name.startswith("log.")
                or any(TIME_DIR_RE.match(p) for p in parts)
            ):
                continue
            if "Make" in parts and file.parent.name != "Make":
                continue
            if file.suffix in (".o", ".dep", ".pyc"):
                continue
            members.append(file)
    return sorted(set(members))


def main():
    parser = argparse.ArgumentParser(description="Package GSISOpenFOAM source release.")
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Destination .tar.gz archive path (default: ../GSISOpenFOAM-source.tar.gz)",
    )
    parser.add_argument(
        "--also-zip",
        action="store_true",
        help="Also emit a matching .zip archive alongside the .tar.gz",
    )
    args = parser.parse_args()

    root = Path(__file__).resolve().parents[1]
    archive = args.output.resolve() if args.output else (root.parent / "GSISOpenFOAM-source.tar.gz")
    archive.parent.mkdir(parents=True, exist_ok=True)
    members = collect_members(root)

    with tarfile.open(archive, "w:gz") as output:
        for file in members:
            arcname = str(Path(root.name) / file.relative_to(root))
            info = output.gettarinfo(str(file), arcname=arcname)
            info.uid = info.gid = 0
            info.uname = info.gname = ""
            info.mtime = 0
            with file.open("rb") as source:
                output.addfile(info, source)

    digest = hashlib.sha256(archive.read_bytes()).hexdigest()
    archive.with_suffix(archive.suffix + ".sha256").write_text(f"{digest}  {archive.name}\n", encoding="utf-8")
    print(f"{archive}: {len(members)} source files ({archive.stat().st_size} bytes); SHA-256 {digest}")

    if args.also_zip:
        zip_path = archive.with_name(re.sub(r"\.tar\.gz$", ".zip", archive.name))
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zout:
            for file in members:
                arcname = str(Path(root.name) / file.relative_to(root))
                zi = zipfile.ZipInfo(arcname, date_time=(2026, 1, 1, 0, 0, 0))
                zi.compress_type = zipfile.ZIP_DEFLATED
                # Preserve executable permissions on Unix
                zi.external_attr = (file.stat().st_mode & 0xFFFF) << 16
                zout.writestr(zi, file.read_bytes())
        zdigest = hashlib.sha256(zip_path.read_bytes()).hexdigest()
        print(f"{zip_path}: {len(members)} source files ({zip_path.stat().st_size} bytes); SHA-256 {zdigest}")


if __name__ == "__main__":
    main()
