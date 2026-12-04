"""Strict split and vault exclusion guard for juncmech parsers.

Usage:
    guard = load_pcawg_split_guard()  # defaults to DEV only; raises if tampered
    for row in reader:
        if not guard.allow_donor(row["Donor_ID"]):
            continue
"""

from __future__ import annotations

import csv
import hashlib
import re
from dataclasses import dataclass
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
SPLITS_DIR = REPO_ROOT / "splits"
DONOR_MANIFEST = SPLITS_DIR / "pcawg_donor_splits.tsv"
ALIQUOT_MANIFEST = SPLITS_DIR / "pcawg_aliquot_splits.tsv"
PROTOCOL_MD = SPLITS_DIR / "SPLIT_PROTOCOL.md"

SEALED_SPLITS = frozenset({"VAL_DEV", "VAULT_FINAL"})


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _parse_protocol_hashes(protocol_path: Path) -> dict[str, str]:
    text = protocol_path.read_text(encoding="utf-8")
    out: dict[str, str] = {}
    for m in re.finditer(r"^\|\s*`([^`]+)`\s*\|\s*`([0-9a-f]{64})`\s*\|$", text, flags=re.M):
        out[m.group(1)] = m.group(2)
    return out


@dataclass(frozen=True)
class PCAWGSplitGuard:
    allowed_splits: frozenset[str]
    allowed_donors: frozenset[str]
    allowed_aliquots: frozenset[str]
    allowed_specimens: frozenset[str]
    donor_to_split: dict[str, str]
    aliquot_to_donor: dict[str, str]
    specimen_to_donor: dict[str, str]

    def allow_donor(self, donor_id: str) -> bool:
        return donor_id in self.allowed_donors

    def allow_aliquot(self, aliquot_id: str) -> bool:
        return aliquot_id in self.allowed_aliquots

    def allow_specimen(self, specimen_id: str) -> bool:
        return specimen_id in self.allowed_specimens


def load_pcawg_split_guard(
    allowed_splits: tuple[str, ...] = ("DEV",),
    *,
    allow_sealed_vault: bool = False,
    verify_sha256: bool = True,
) -> PCAWGSplitGuard:
    allowed = frozenset(allowed_splits)
    if not allowed:
        raise ValueError("allowed_splits must be non-empty")
    if (allowed & SEALED_SPLITS) and not allow_sealed_vault:
        raise PermissionError(
            f"Refusing to open sealed vault split(s) {sorted(allowed & SEALED_SPLITS)} "
            "without explicit allow_sealed_vault=True (forbidden during SANDBOX)."
        )

    if verify_sha256:
        expected = _parse_protocol_hashes(PROTOCOL_MD)
        for rel, path in (
            ("splits/pcawg_donor_splits.tsv", DONOR_MANIFEST),
            ("splits/pcawg_aliquot_splits.tsv", ALIQUOT_MANIFEST),
        ):
            if rel not in expected:
                raise RuntimeError(f"Missing SHA256 entry for {rel} in {PROTOCOL_MD}")
            actual = _sha256_file(path)
            if actual != expected[rel]:
                raise RuntimeError(f"SHA256 mismatch for {rel}: expected {expected[rel]}, got {actual}")

    donor_to_split: dict[str, str] = {}
    allowed_donors: set[str] = set()
    with DONOR_MANIFEST.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            did = row["icgc_donor_id"]
            sp = row["split"]
            donor_to_split[did] = sp
            if sp in allowed:
                allowed_donors.add(did)

    aliquot_to_donor: dict[str, str] = {}
    specimen_to_donor: dict[str, str] = {}
    allowed_aliquots: set[str] = set()
    allowed_specimens: set[str] = set()
    with ALIQUOT_MANIFEST.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            aid = row["aliquot_id"]
            sid = row["icgc_specimen_id"]
            did = row["icgc_donor_id"]
            sp = row["split"]
            aliquot_to_donor[aid] = did
            specimen_to_donor[sid] = did
            if sp in allowed:
                allowed_aliquots.add(aid)
                allowed_specimens.add(sid)

    return PCAWGSplitGuard(
        allowed_splits=allowed,
        allowed_donors=frozenset(allowed_donors),
        allowed_aliquots=frozenset(allowed_aliquots),
        allowed_specimens=frozenset(allowed_specimens),
        donor_to_split=donor_to_split,
        aliquot_to_donor=aliquot_to_donor,
        specimen_to_donor=specimen_to_donor,
    )
