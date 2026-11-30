# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Efesto contributors.
"""Comparison helpers for recorded protein observations."""

def topology_verdict(expected_topology, phobius_row):
    """
    Compare a registry's expected_topology for this stem against Phobius's
    prediction for this ORF.

    Conservative by design, mirrors eggnog.confirm_hit's neutral-biased
    policy: only contradicts on a clear architectural mismatch, stays
    neutral on borderline calls (a single predicted TM helix, or a
    lipoprotein signal Phobius' Sec-signal model may not catch cleanly).

    Returns one of "confirmed", "contradicted", "neutral".
    """
    if not expected_topology or phobius_row is None:
        return "neutral"
    tm = phobius_row.get("tm_helices", 0)
    sp = bool(phobius_row.get("signal_peptide"))

    if expected_topology == "signal_peptide":
        if sp:
            return "confirmed"
        if tm >= 2:
            return "contradicted"
        return "neutral"
    if expected_topology == "multi_pass_tm":
        if tm >= 2:
            return "confirmed"
        if tm == 0 and not sp:
            return "contradicted"
        return "neutral"
    if expected_topology == "cytoplasmic":
        if tm == 0 and not sp:
            return "confirmed"
        if sp or tm >= 2:
            return "contradicted"
        return "neutral"
    return "neutral"


def heme_verdict(expected_heme_c, observed_heme_c, tolerance=0.7):
    """
    Compare the observed heme-c motif count (operon.count_heme, already
    computed for every hit today) against the registry's expected_heme_c
    for this stem.

    Confirmed if observed >= tolerance * expected (allows minor regex
    undercount near sequence termini/overlapping matches). Contradicted only
    when the defining feature is essentially absent (observed == 0 while a
    substantial count, >=4, was expected) — a decaheme cytochrome hit with
    zero heme motifs is a strong signal; a partial undercount is not.
    Neutral otherwise, and always when expected_heme_c is unset.

    Returns one of "confirmed", "contradicted", "neutral".
    """
    if expected_heme_c is None or observed_heme_c is None:
        return "neutral"
    if observed_heme_c >= tolerance * expected_heme_c:
        return "confirmed"
    if observed_heme_c == 0 and expected_heme_c >= 4:
        return "contradicted"
    return "neutral"
