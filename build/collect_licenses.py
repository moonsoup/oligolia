"""Gather licence texts for the installers. Used by build/oligolia.spec."""

from __future__ import annotations

import re
import shutil
import sys
import sysconfig
from importlib import metadata
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WANTED = re.compile(r"(LICEN[CS]E|COPYING|NOTICE|AUTHORS)", re.IGNORECASE)
LICENCE_DIRS = {"licenses", "licences", "license_files"}


def collect(out_dir: str) -> str:
    """Write our notices, GPL v3 and each installed package's licence files to out_dir."""
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    shutil.copy(ROOT / "LICENSE", out / "Oligolia-LICENSE.txt")
    shutil.copy(ROOT / "THIRD_PARTY_NOTICES.md", out / "THIRD_PARTY_NOTICES.md")
    shutil.copy(ROOT / "build" / "licenses" / "GPL-3.0.txt", out / "GPL-3.0.txt")

    python_licence = Path(sysconfig.get_paths()["stdlib"]) / "LICENSE.txt"
    if not python_licence.is_file():  # the Windows layout
        python_licence = Path(sys.base_prefix) / "LICENSE.txt"
    if python_licence.is_file():
        shutil.copy(python_licence, out / "Python-LICENSE.txt")

    index = []
    sources = [
        "Source code for the parts of this build.",
        "Oligolia: https://github.com/moonsoup/oligolia (the tag matching this version)",
        f"Python {sys.version.split()[0]}: https://www.python.org/downloads/source/",
    ]
    for dist in metadata.distributions():
        name = dist.metadata["Name"]
        if not name:
            continue
        declared = dist.metadata.get("License-Expression") or dist.metadata.get("License") or ""
        classifiers = [
            c.split("::")[-1].strip()
            for c in dist.metadata.get_all("Classifier") or []
            if c.startswith("License ::")
        ]
        summary = (declared.strip().splitlines() or ["see licence files"])[0][:100]
        index.append(f"{name} {dist.version}: {', '.join(classifiers) or summary}")
        sources.append(f"{name} {dist.version}: https://pypi.org/project/{name}/{dist.version}/#files")
        if name.lower() in ("pyqt6-qt6", "pyqt6_qt6"):
            series = ".".join(dist.version.split(".")[:2])
            sources.append(f"Qt {dist.version}: https://download.qt.io/official_releases/qt/{series}/{dist.version}/")
        for item in dist.files or []:
            source = Path(dist.locate_file(item))
            wanted = WANTED.search(item.name) or (
                LICENCE_DIRS & {part.lower() for part in item.parts[:-1]}
                and any(part.endswith(".dist-info") for part in item.parts)
            )
            if item.suffix in (".py", ".pyc") or not wanted or not source.is_file():
                continue
            target = out / "packages" / name / "_".join(p for p in item.parts if p != "..")
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(source, target)
    (out / "packages.txt").write_text("\n".join(sorted(set(index))) + "\n", encoding="utf-8")
    (out / "SOURCES.txt").write_text("\n".join(sources) + "\n", encoding="utf-8")
    return str(out)
