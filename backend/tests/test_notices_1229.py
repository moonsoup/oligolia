"""NCBI self-identification, ClustalW link and the licence files in installers."""

from pathlib import Path

import httpx
import pytest

from backend.routers import alignment
from backend.services import ncbi

ROOT = Path(__file__).resolve().parents[2]


def _record(monkeypatch: pytest.MonkeyPatch) -> list[httpx.Request]:
    seen: list[httpx.Request] = []

    def handler(request: httpx.Request) -> httpx.Response:
        seen.append(request)
        body = request.content.decode() + str(request.url)
        if "CMD=Put" in body:
            return httpx.Response(200, text="    RID = ABC\n")
        if "SearchInfo" in body:
            return httpx.Response(200, text="QBlastInfoBegin\nStatus=READY\nQBlastInfoEnd\n")
        return httpx.Response(200, json={"ok": True})

    real = httpx.Client
    monkeypatch.setattr(
        ncbi.httpx, "Client", lambda **kw: real(transport=httpx.MockTransport(handler), **kw)
    )
    return seen


def test_eutils_requests_name_the_tool_and_carry_no_built_in_address(monkeypatch) -> None:
    seen = _record(monkeypatch)
    ncbi.NCBIClient().esearch("gene", "TP53")
    assert seen[0].url.params["tool"] == "oligolia"
    assert "email" not in seen[0].url.params


def test_every_blast_request_names_the_tool_and_not_the_key(monkeypatch) -> None:
    seen = _record(monkeypatch)
    client = ncbi.NCBIClient(api_key="k")
    client.BLAST_POLL_SECONDS = 0
    client.blast_search("ACGT")
    assert len(seen) == 3
    for request in seen:
        sent = request.content.decode() + str(request.url)
        assert "tool=oligolia" in sent
        assert "api_key" not in sent


def test_clustalw_advice_has_no_dead_host() -> None:
    status = alignment.aligner_status("clustalw")
    assert "clustal.org" not in status.url + status.hint
    assert status.url in status.hint
    assert "brew install brewsci/bio/clustal-w" in status.hint


def test_installer_licence_page_holds_mit_and_gpl() -> None:
    page = (ROOT / "build" / "installer_license.txt").read_text(encoding="utf-8")
    assert (ROOT / "LICENSE").read_text(encoding="utf-8") in page
    assert (ROOT / "build" / "licenses" / "GPL-3.0.txt").read_text(encoding="utf-8") in page
    assert "LicenseFile=build\\installer_license.txt" in (ROOT / "build" / "inno_setup.iss").read_text()


def test_collected_licences_include_ours_gpl_and_packages(tmp_path: Path) -> None:
    import importlib.util

    spec = importlib.util.spec_from_file_location("collect", ROOT / "build" / "collect_licenses.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    out = Path(module.collect(str(tmp_path / "licenses")))
    for name in ("Oligolia-LICENSE.txt", "THIRD_PARTY_NOTICES.md", "GPL-3.0.txt", "packages.txt", "SOURCES.txt"):
        assert (out / name).stat().st_size > 0, name
    assert "biopython" in (out / "packages.txt").read_text(encoding="utf-8").lower()
    for package in ("biopython", "httpx"):
        assert any((out / "packages" / package).iterdir()), package
    assert "https://pypi.org/project/biopython/" in (out / "SOURCES.txt").read_text(encoding="utf-8")


def test_macos_patch_carries_the_licence_folder() -> None:
    for rel in ("scripts/make_patch.py", ".github/workflows/release.yml"):
        text = (ROOT / rel).read_text(encoding="utf-8")
        assert "Contents/Resources/licenses/GPL-3.0.txt" in text, rel
        assert "licenses/SOURCES.txt\"" not in text and "licenses/packages" not in text, rel


def test_release_workflow_never_pastes_the_ref_into_shell_text() -> None:
    lines = (ROOT / ".github/workflows/release.yml").read_text(encoding="utf-8").splitlines()
    pasted = [ln for ln in lines if "github.ref_name" in ln and not ln.strip().startswith(("REF_NAME:", "tag_name:", "name:"))]
    assert pasted == []
