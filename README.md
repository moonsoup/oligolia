<div align="center">

# 🧬 Oligolia

**A sequence editor and design toolkit for the lab bench**

Search NCBI, Ensembl, UniProt and KEGG. Design CRISPR guides.  
Align sequences. Annotate variants. All on your desktop.

[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Platform](https://img.shields.io/badge/platform-Windows%20%7C%20macOS%20%7C%20Linux-blue)](#download)
[![Release](https://img.shields.io/github/v/release/moonsoup/oligolia)](https://github.com/moonsoup/oligolia/releases/latest)

[**Download Free**](#download) · [Report Bug](https://github.com/moonsoup/oligolia/issues/new?template=bug_report.yml) · [Request Feature](https://github.com/moonsoup/oligolia/issues/new?template=feature_request.yml) · [Integrate Your Workflow](https://moonsoup.github.io/oligolia/integrate.html) · [**Donate ❤**](#support-oligolia)

</div>

---

## Features

| | Feature | Description |
|---|---|---|
| 🔍 | **Multi-DB Search** | Search NCBI Gene, Ensembl, UniProt, and KEGG. Load sequences directly into the editor. |
| ✂️ | **CRISPR Design** | Design guide RNAs for SpCas9, SpCas9-HF1, AsCas12a, and LwaCas13a. PAM detection on both strands. |
| ✏️ | **Sequence Editor** | Insert, delete, replace, reverse complement, translate, transcribe. IUPAC-aware motif search. Color-coded by nucleotide or amino acid property. |
| ↔ | **Alignment** | Needleman-Wunsch and Smith-Waterman pairwise alignment. |
| 🔬 | **Variant Analysis** | VCF viewer. Filter by gene, chromosome, or allele. |
| 🧪 | **Protein Analysis** | Molecular weight, isoelectric point, extinction coefficient, GRAVY, instability index, ORF finder. |
| 🔩 | **Primer Design** | PCR primer pairs with Tm, GC content, and product size constraints. Restriction enzyme site mapping for 24 enzymes, with cut geometry from Biopython's `Bio.Restriction`. |

---

## Download

Free and open source. No Python installation required.

| Platform | Requirements | Link |
|---|---|---|
| 🍎 **macOS** | macOS 12+ · Apple Silicon (arm64) | [Download `.dmg`](https://github.com/moonsoup/oligolia/releases/latest/download/Oligolia-mac.dmg) |
| 🪟 **Windows** | Windows 10/11 · 64-bit | [Download Installer](https://github.com/moonsoup/oligolia/releases/latest/download/Oligolia-Setup.exe) · [Source zip](https://github.com/moonsoup/oligolia/archive/refs/heads/main.zip) |
| 🐧 **Linux** | Linux · x86_64 | [Download AppImage](https://github.com/moonsoup/oligolia/releases/latest/download/Oligolia-x86_64.AppImage) · [Source zip](https://github.com/moonsoup/oligolia/archive/refs/heads/main.zip) |

> ⚡ **Already installed?** Use **Help → Check for Updates**.

---

## Support Oligolia

Oligolia is free and always will be. Donations fund server costs, database API fees, and developer time to add new features.

<div align="center">

[![Ko-fi](https://img.shields.io/badge/☕%20Ko--fi-FF5E5B?style=for-the-badge&logo=ko-fi&logoColor=white)](https://ko-fi.com/moonsoup)
[![PayPal](https://img.shields.io/badge/💳%20PayPal-003087?style=for-the-badge&logo=paypal&logoColor=white)](https://www.paypal.com/donate?business=moonsoup%40gmail.com&item_name=Oligolia+Gene+Platform)

</div>

All donations go directly to project development. Thank you!

---

## Bugs, Features & Integrations

Found a bug or have an idea? The tracker is open — all issues are reviewed weekly and prioritized.

- 🐛 [Report a Bug](https://github.com/moonsoup/oligolia/issues/new?template=bug_report.yml)
- 💡 [Request a Feature](https://github.com/moonsoup/oligolia/issues/new?template=feature_request.yml)
- 🏢 [Integrate Your Workflow](https://moonsoup.github.io/oligolia/integrate.html) — running a lab or company that wants Oligolia's Workflow builder to plug into your own LIMS, pipeline, or ordering system? Tell us what input/output shape you need. Every submission is reviewed by a maintainer before anything is built.
- 📋 [View All Issues](https://github.com/moonsoup/oligolia/issues)

---

## License

MIT © 2026 Oligolia Project · Built with Biopython, PyQt6, FastAPI

Oligolia's source code is MIT licensed. The installers include PyQt6 (GPL v3), so the packaged app is distributed under GPL v3: see [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

Some data comes from NCBI; NCBI does not endorse Oligolia. See NCBI's [Disclaimer and Copyright notice](https://www.ncbi.nlm.nih.gov/home/about/policies/).
