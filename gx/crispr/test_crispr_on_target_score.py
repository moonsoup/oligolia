"""CR-9, CR-10 — the number in the "On-target" column, and what it picks.

Neither needs an external authority: they hold the app to its own single score
field and to its own candidate count.
"""

from __future__ import annotations

import pytest

from crispr_oracle import (
    CANONICAL_LENGTH,
    overlaps,
    requirement,
)


# ── CR-9: one field, one scale ───────────────────────────────────────────────

@pytest.mark.parametrize("cas", ["SpCas9", "SpCas9-HF1", "AsCas12a", "LwaCas13a"])
def test_cr_9_design_and_score_guide_agree_on_the_same_guide(puc19, design, cas):
    from backend.routers.crispr import score_guide

    resp = design(puc19, cas, max_guides=10)
    mismatches = []
    for g in resp.guides:
        theirs = score_guide(g.sequence)["on_target_score"]
        if g.on_target_score != theirs:
            mismatches.append((g.sequence, g.on_target_score, theirs))
    assert not mismatches, (
        f"{cas}: /crispr/design and /crispr/score_guide disagree on "
        f"{len(mismatches)} of {len(resp.guides)} guides, e.g. {mismatches[0]}"
    )


# ── CR-10: does max_guides select, or collapse? ──────────────────────────────

@pytest.mark.parametrize(
    ("input_name", "cas"),
    [("NG_007400.1", "LwaCas13a"), ("puc19_L09137.2", "LwaCas13a"),
     ("NG_007400.1", "AsCas12a"), ("NG_007400.1", "SpCas9")],
)
def test_cr_10_shown_guides_are_not_one_locus_in_n_shifted_copies(
    corpus, design, input_name, cas
):
    params = requirement("CR-10")["parameters"]
    target = corpus[input_name]
    resp = design(target, cas, max_guides=params["max_guides"])
    positions = [g.position for g in resp.guides]
    L = CANONICAL_LENGTH[cas]

    non_overlapping = sum(
        1
        for i, a in enumerate(positions)
        for b in positions[i + 1:]
        if not overlaps(a, b, L)
    )
    assert non_overlapping >= params["min_non_overlapping_pairs"], (
        f"{cas} on {input_name}: {resp.total_candidates} candidates searched, "
        f"{len(positions)} shown, and every pair overlaps — positions {positions} "
        f"span {max(positions) - min(positions)} nt of a {len(target)} nt molecule"
    )
