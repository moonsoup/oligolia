# Licences and third-party notices

Oligolia's own source code is MIT licensed (`LICENSE`).

The installers bundle PyQt6, which is licensed under the GNU GPL version 3
unless a commercial licence is bought. The packaged app is therefore distributed
under **GPL version 3**. The full text is `build/licenses/GPL-3.0.txt` here, and
`licenses/GPL-3.0.txt` in an installed app.

## Source code

Each installed app lists the exact version of every bundled package, with the
address of that version's source, in `licenses/SOURCES.txt`. An app updated by a
small patch keeps the list from its last full install; if it has none, install
the current full download to get it.

| Part | Licence | Source |
|---|---|---|
| Oligolia | MIT | <https://github.com/moonsoup/oligolia> (each release is a tag) |
| PyQt6 | GPL v3 | <https://pypi.org/project/PyQt6/#files> |
| Qt 6 | LGPL v3 / GPL v3 | <https://download.qt.io/official_releases/qt/> |
| Biopython | Biopython License Agreement (some files also BSD 3-Clause, as marked) | <https://pypi.org/project/biopython/#files> |
| Python | PSF License | <https://www.python.org/downloads/source/> |
| Inter, JetBrains Mono fonts | SIL OFL 1.1 | `assets/fonts/` |

Other Python packages keep their own licences. When an installer is built,
`build/collect_licenses.py` copies the licence and notice files of the packages
in the build environment into the app's `licenses` folder.
