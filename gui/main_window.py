"""Oligolia main application window."""

from __future__ import annotations
import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from PyQt6.QtWidgets import (
    QMainWindow, QWidget, QHBoxLayout, QTabWidget,
    QMessageBox,
    QFileDialog, QApplication,
)
from PyQt6.QtGui import QAction

from .styles import DARK_STYLESHEET
from .tab_rail import RailTabBar
from .panels import (
    SequencePanel, SearchPanel, CRISPRPanel,
    AlignmentPanel, PrimersPanel, VariantsPanel, PathwaysPanel, WorkflowPanel,
    SettingsPanel, StructurePanel,
)
from .updater import UpdateChecker
from .workers import worker_busy
from .update_dialog import UpdateDialog
from backend.formats import write_fasta, write_genbank
from backend.models.sequence import Sequence
from backend.services.ncbi import NCBI_NOTICE, NCBI_POLICY_URL

try:
    from version import VERSION
except ImportError:
    VERSION = "0.0.0"


#: Set to 1/true/yes/on to suppress the *startup* update check. gui/conftest.py
#: sets it for the whole GUI test session, so a test that forgets
#: `check_updates=False` still makes no request (#84).
NO_UPDATE_CHECK_ENV = "OLIGOLIA_NO_UPDATE_CHECK"


def update_check_disabled_by_env() -> bool:
    """Has the environment opted out of the startup update check? (#84)"""
    return os.environ.get(NO_UPDATE_CHECK_ENV, "").strip().lower() in {"1", "true", "yes", "on"}


NOTICES_URL = "https://github.com/moonsoup/oligolia/blob/main/THIRD_PARTY_NOTICES.md"


class MainWindow(QMainWindow):
    def __init__(self, check_updates: bool = True) -> None:
        """#84: `check_updates=False` builds the window without the startup check.

        The default is unchanged — users still get the check on launch, and Help →
        Check for Updates is unaffected either way. The opt-out exists because the
        check is a live request from a QThread, and because an available update
        raises a *modal* dialog that nothing can dismiss under
        `QT_QPA_PLATFORM=offscreen`, which hangs an offscreen test run.
        """
        super().__init__()
        self.setWindowTitle(f"Oligolia {VERSION} — Sequence Editor and Design Toolkit")
        self.resize(1400, 900)
        self.setMinimumSize(900, 600)
        self._build_menu()
        self._build_ui()
        self._build_status()
        self.setStyleSheet(DARK_STYLESHEET)
        self._update_checker: UpdateChecker | None = None
        self._check_updates = check_updates and not update_check_disabled_by_env()
        self._start_update_check()

    # ── Menu ─────────────────────────────────────────────────────────────────

    def _build_menu(self) -> None:
        mb = self.menuBar()

        # File
        file_menu = mb.addMenu("File")
        act_open = QAction("Open sequence file…", self)
        act_open.setShortcut("Ctrl+O")
        act_open.triggered.connect(self._open_file_menu)
        file_menu.addAction(act_open)

        act_open_vcf = QAction("Open VCF file…", self)
        act_open_vcf.triggered.connect(lambda: self._tabs.setCurrentWidget(self._variants_panel) or self._variants_panel._open_vcf())
        file_menu.addAction(act_open_vcf)

        file_menu.addSeparator()
        act_save_fasta = QAction("Save all sequences as FASTA…", self)
        act_save_fasta.setShortcut("Ctrl+S")
        act_save_fasta.triggered.connect(self._save_fasta)
        file_menu.addAction(act_save_fasta)

        act_save_gb = QAction("Save all sequences as GenBank…", self)
        act_save_gb.triggered.connect(self._save_genbank)
        file_menu.addAction(act_save_gb)

        file_menu.addSeparator()
        act_quit = QAction("Quit", self)
        act_quit.setShortcut("Ctrl+Q")
        act_quit.triggered.connect(QApplication.quit)
        file_menu.addAction(act_quit)

        # Tools
        tools_menu = mb.addMenu("Tools")
        act_gc = QAction("GC Content of active sequence", self)
        act_gc.triggered.connect(self._show_gc)
        tools_menu.addAction(act_gc)

        act_codon = QAction("Codon Usage of active sequence", self)
        act_codon.triggered.connect(self._show_codon_usage)
        tools_menu.addAction(act_codon)

        act_optimize = QAction("Optimize Codons for Organism…", self)
        act_optimize.triggered.connect(self._optimize_codons)
        tools_menu.addAction(act_optimize)

        # Help
        help_menu = mb.addMenu("Help")
        act_check_update = QAction("Check for Updates…", self)
        act_check_update.triggered.connect(self._manual_update_check)
        help_menu.addAction(act_check_update)
        help_menu.addSeparator()
        act_about = QAction("About Oligolia", self)
        act_about.triggered.connect(self._show_about)
        help_menu.addAction(act_about)

    # ── UI ───────────────────────────────────────────────────────────────────

    def _build_ui(self) -> None:
        central = QWidget()
        self.setCentralWidget(central)
        layout = QHBoxLayout(central)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)

        self._tabs = QTabWidget()
        # RailTabBar keeps the labels upright so all ten tabs fit a 800 px-high
        # window without a scroll arrow (#78.1, #78.2).
        self._tabs.setTabBar(RailTabBar())
        self._tabs.setTabPosition(QTabWidget.TabPosition.West)
        self._tabs.setMovable(True)

        # Instantiate panels
        self._seq_panel = SequencePanel()
        self._search_panel = SearchPanel()
        self._crispr_panel = CRISPRPanel()
        self._align_panel = AlignmentPanel()
        self._primers_panel = PrimersPanel()
        self._variants_panel = VariantsPanel()
        self._pathways_panel = PathwaysPanel()
        self._workflow_panel = WorkflowPanel()
        self._settings_panel = SettingsPanel()
        self._structure_panel = StructurePanel()

        # Connect cross-panel signals
        self._seq_panel.sequence_selected.connect(self._on_seq_selected)
        self._search_panel.sequence_fetched.connect(self._seq_panel.add_sequence)
        self._search_panel.sequence_fetched.connect(
            lambda seq: (self._tabs.setCurrentWidget(self._seq_panel), self._status.showMessage(f"Loaded: {seq.id}"))
        )

        def _add(panel: QWidget, icon: str, label: str) -> None:
            self._tabs.addTab(panel, f"{icon} {label}")

        _add(self._seq_panel,      "🧬", "Sequences")
        _add(self._search_panel,   "🔍", "DB Search")
        _add(self._crispr_panel,   "✂️", "CRISPR")
        _add(self._align_panel,    "↔", "Alignment")
        _add(self._primers_panel,  "🔩", "Primers")
        _add(self._variants_panel, "🔬", "Variants")
        _add(self._pathways_panel, "🗺️", "Pathways")
        _add(self._workflow_panel, "⛓", "Workflow")
        _add(self._structure_panel, "🧪", "Structure")
        _add(self._settings_panel, "⚙", "Settings")

        layout.addWidget(self._tabs)

    def _build_status(self) -> None:
        self._status = self.statusBar()
        self._status.showMessage("Oligolia ready — open a file or search a database to start.")

    # ── Signal handlers ───────────────────────────────────────────────────────

    def _on_seq_selected(self, seq: Sequence) -> None:
        self._status.showMessage(
            f"Active: {seq.id}  |  {seq.molecule_type.value}  |  {seq.length:,} bp"
        )
        # Pre-fill other panels with the active sequence
        if seq.molecule_type.value in ("DNA", "RNA"):
            self._crispr_panel.set_target(seq.seq)
            self._primers_panel.set_template(seq.seq, seq.is_circular)
            self._workflow_panel.set_sequence(seq.seq)
        elif seq.molecule_type.value == "PROTEIN":
            uniprot_id = seq.accession if seq.source_db == "uniprot" else None
            self._structure_panel.set_target(seq.seq, uniprot_id=uniprot_id)

    # ── Menu actions ──────────────────────────────────────────────────────────

    def _open_file_menu(self) -> None:
        self._tabs.setCurrentWidget(self._seq_panel)
        self._seq_panel._open_file()

    def _save_fasta(self) -> None:
        seqs = list(self._seq_panel.sequences.values())
        if not seqs:
            QMessageBox.information(self, "Nothing to save", "Load or create sequences first.")
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save FASTA", "", "FASTA (*.fa *.fasta);;All files (*)")
        if path:
            if not self._write_text(path, write_fasta(seqs)):
                return
            self._status.showMessage(f"Saved {len(seqs)} sequences to {path}")

    def _save_genbank(self) -> None:
        seqs = list(self._seq_panel.sequences.values())
        if not seqs:
            return
        path, _ = QFileDialog.getSaveFileName(self, "Save GenBank", "", "GenBank (*.gb);;All files (*)")
        if path:
            if not self._write_text(path, write_genbank(seqs)):
                return
            self._status.showMessage(f"Saved {len(seqs)} sequences to {path}")

    def _write_text(self, path: str, text: str) -> bool:
        """Write a file, reporting why not rather than dying.

        Saving to an unwritable location raised PermissionError straight out of a
        slot, and PyQt6 turns that into exit -6 — the user lost the session for
        picking the wrong folder (#55).
        """
        try:
            with open(path, "w") as f:
                f.write(text)
            return True
        except OSError as e:
            QMessageBox.critical(
                self, "Could not save",
                f"{path}\n\n{e.strerror or e}\n\nPick a different location and try again.",
            )
            return False

    def _show_gc(self) -> None:
        if not self._seq_panel._active:
            QMessageBox.information(self, "No sequence", "Select a sequence first.")
            return
        seq = self._seq_panel._active.seq.upper()
        gc = (seq.count("G") + seq.count("C")) / len(seq) * 100 if seq else 0.0
        QMessageBox.information(
            self, "GC Content",
            f"Sequence: {self._seq_panel._active.id}\n"
            f"Length: {len(seq):,} bp\n"
            f"GC content: {gc:.2f}%\n"
            f"AT content: {100 - gc:.2f}%"
        )

    def _show_codon_usage(self) -> None:
        if not self._seq_panel._active:
            return
        seq = self._seq_panel._active.seq.upper()
        counts: dict[str, int] = {}
        for i in range(0, len(seq) - 2, 3):
            codon = seq[i:i+3]
            if len(codon) == 3:
                counts[codon] = counts.get(codon, 0) + 1
        total = sum(counts.values())
        lines = [f"Codon usage for {self._seq_panel._active.id} ({total} codons total)\n"]
        for codon, cnt in sorted(counts.items()):
            pct = cnt / total * 100 if total else 0
            lines.append(f"{codon}  {cnt:4d}  {pct:.1f}%")
        msg = QMessageBox(self)
        msg.setWindowTitle("Codon Usage")
        msg.setText("\n".join(lines))
        msg.exec()

    def _optimize_codons(self) -> None:
        if not self._seq_panel._active:
            QMessageBox.warning(self, "No sequence", "Load a sequence first.")
            return
        from PyQt6.QtWidgets import QInputDialog
        organisms = [
            "human", "mouse", "rat", "zebrafish", "xenopus",
            "ecoli", "bsubtilis",
            "yeast", "pichia",
            "drosophila", "celegans",
            "arabidopsis", "tobacco",
            "cho",
        ]
        labels = [
            "Human (Homo sapiens)",
            "Mouse (Mus musculus)",
            "Rat (Rattus norvegicus)",
            "Zebrafish (Danio rerio)",
            "Xenopus laevis (oocyte expression)",
            "E. coli K12",
            "Bacillus subtilis",
            "Yeast (S. cerevisiae)",
            "Pichia pastoris (secreted proteins)",
            "Drosophila melanogaster",
            "C. elegans",
            "Arabidopsis thaliana",
            "Tobacco (N. tabacum, molecular farming)",
            "CHO cells (biopharmaceutical production)",
        ]
        label, ok = QInputDialog.getItem(
            self, "Optimize Codons", "Target expression organism:", labels, 0, False
        )
        if not ok:
            return
        organism = organisms[labels.index(label)]
        from backend.routers.analysis import optimize_codons
        try:
            result = optimize_codons(
                dna_sequence=self._seq_panel._active.seq,
                organism=organism,
            )
            # _commit_edit pushes an undo checkpoint, re-renders and updates the undo
            # buttons. The previous code assigned .seq directly and then called
            # _refresh_active(), which does not exist — so the sequence was mutated and
            # *then* an "Optimization failed" dialog appeared, with no way back (#60).
            self._seq_panel._commit_edit(
                result.optimized, f"Codon-optimized for {label} ({result.changes} codons changed)"
            )
            QMessageBox.information(
                self, "Codon Optimization Complete",
                f"Optimized for {label}\n"
                f"Codons changed: {result.changes} / {len(result.optimized) // 3}\n"
                f"Sequence updated in editor."
            )
        except Exception as e:
            QMessageBox.critical(self, "Optimization failed", str(e))

    # ── Auto-update ───────────────────────────────────────────────────────────

    def _start_update_check(self) -> None:
        """Fire-and-forget background update check on startup."""
        # Opted out (#84). The guard is here rather than only at the __init__ call
        # site so that nothing — a subclass, a plugin, a future caller — can start
        # a startup check on a window that was built without one.
        if not self._check_updates:
            return
        # Refuse rather than rebind a live QThread, which Qt aborts on (#54).
        if worker_busy(self, "_update_checker"):
            return
        self._update_checker = UpdateChecker()
        self._update_checker.update_available.connect(self._on_update_available)
        # check_failed is intentionally ignored — no UI noise for network issues
        self._update_checker.start()

    def _on_update_available(self, info: object) -> None:
        # This is the startup check's handler, and `dlg.exec()` below is modal:
        # under the offscreen platform plugin there is nobody to dismiss it, so a
        # test run verifying a commit older than the latest release would hang
        # here forever (#84). Help → Check for Updates has its own handler and
        # still shows the dialog.
        if not self._check_updates:
            return
        from .updater import UpdateInfo as _UI
        if not isinstance(info, _UI):
            return
        dlg = UpdateDialog(info, parent=self)
        dlg.setStyleSheet(self.styleSheet())
        dlg.exec()

    def _manual_update_check(self) -> None:
        """Called from Help → Check for Updates."""
        # The startup check may still be running; replacing it would drop the
        # last reference to a live QThread and abort the process (#54).
        if worker_busy(self, "_update_checker"):
            self._status.showMessage("An update check is already running…")
            return
        self._status.showMessage("Checking for updates…")
        checker = UpdateChecker()

        def _on_result(info: object) -> None:
            from .updater import UpdateInfo as _UI
            self._status.showMessage("Update check complete.")
            if isinstance(info, _UI):
                dlg = UpdateDialog(info, parent=self)
                dlg.setStyleSheet(self.styleSheet())
                dlg.exec()

        def _on_fail(err: str) -> None:
            self._status.showMessage("Update check failed — check your connection.")
            QMessageBox.information(
                self, "No updates found",
                f"Could not reach the update server.\n\nError: {err}\n\n"
                "You can check manually at:\nhttps://github.com/moonsoup/oligolia/releases"
            )

        def _on_up_to_date() -> None:
            self._status.showMessage(f"Oligolia {VERSION} is up to date.")
            QMessageBox.information(self, "Up to date", f"Oligolia {VERSION} is the latest version.")

        # If no update signal fires before thread finishes, we're up to date
        checker.update_available.connect(_on_result)
        checker.check_failed.connect(_on_fail)
        checker.finished.connect(lambda: (
            None if hasattr(checker, "_fired") else _on_up_to_date()
        ))
        checker.update_available.connect(lambda _: setattr(checker, "_fired", True))
        checker.start()
        self._update_checker = checker  # keep reference

    def _show_about(self) -> None:
        QMessageBox.about(
            self, "About Oligolia",
            "<h2>Oligolia</h2>"
            "<p>Advanced gene editing and viewing platform.</p>"
            "<p><b>Features:</b><br>"
            "• Sequence editing (insert/delete/replace/RC/translate/transcribe)<br>"
            "• Multi-database search (NCBI, Ensembl, UniProt, KEGG)<br>"
            "• CRISPR guide RNA design (SpCas9, Cas12a, Cas13)<br>"
            "• Pairwise &amp; multiple sequence alignment<br>"
            "• PCR primer design + restriction enzyme analysis<br>"
            "• VCF variant viewer<br>"
            "• FASTA, FASTQ, GenBank, EMBL, GFF3/GTF, VCF support</p>"
            f"<p><b>Version:</b> {VERSION}<br>"
            "<b>Backend:</b> Biopython 1.85</p>"
            f"<p>{NCBI_NOTICE}<br>"
            f'<a style="color:#4ade80" href="{NCBI_POLICY_URL}">NCBI Disclaimer and Copyright notice</a></p>'
            "<p>Oligolia's own source code is MIT licensed. The installed app includes "
            "PyQt6, which is GPL v3, so the packaged app is distributed under GPL v3.<br>"
            f'<a style="color:#4ade80" href="{NOTICES_URL}">Licences, third-party notices and source</a></p>'
        )
