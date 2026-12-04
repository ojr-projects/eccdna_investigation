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
GATE1_MANIFEST = SPLITS_DIR / "gate1_sample_splits.tsv"
GATE1_PROTOCOL_MD = SPLITS_DIR / "GATE1_SPLIT_PROTOCOL.md"
HMF_AMP_MANIFEST = SPLITS_DIR / "hmf_amplicon_splits.tsv"
GATE2B_PROTOCOL_MD = SPLITS_DIR / "GATE2B_SPLIT_PROTOCOL.md"

SEALED_SPLITS = frozenset({"VAULT_FINAL"})  # VAL_DEV unsealed after AUDIT 1 clearance (ce2cb2d); VAULT_FINAL remains sealed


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


@dataclass(frozen=True)
class Gate1SplitGuard:
    allowed_splits: frozenset[str]
    allowed_sample_keys: frozenset[str]
    sample_key_to_split: dict[str, str]
    sample_key_to_arm: dict[str, str]
    sample_key_to_cell_line: dict[str, str]

    def allow_sample_key(self, sample_key: str) -> bool:
        return sample_key in self.allowed_sample_keys


def load_gate1_split_guard(
    allowed_splits: tuple[str, ...] = ("DEV",),
    *,
    allow_sealed_vault: bool = False,
    verify_sha256: bool = True,
) -> Gate1SplitGuard:
    allowed = frozenset(allowed_splits)
    if not allowed:
        raise ValueError("allowed_splits must be non-empty")
    if (allowed & SEALED_SPLITS) and not allow_sealed_vault:
        raise PermissionError(
            f"Refusing to open sealed Gate 1 vault split(s) {sorted(allowed & SEALED_SPLITS)} "
            "without explicit allow_sealed_vault=True (forbidden during SANDBOX)."
        )

    if verify_sha256:
        expected = _parse_protocol_hashes(GATE1_PROTOCOL_MD)
        rel = "splits/gate1_sample_splits.tsv"
        if rel not in expected:
            raise RuntimeError(f"Missing SHA256 entry for {rel} in {GATE1_PROTOCOL_MD}")
        actual = _sha256_file(GATE1_MANIFEST)
        if actual != expected[rel]:
            raise RuntimeError(f"SHA256 mismatch for {rel}: expected {expected[rel]}, got {actual}")

    key_to_split: dict[str, str] = {}
    key_to_arm: dict[str, str] = {}
    key_to_cl: dict[str, str] = {}
    allowed_keys: set[str] = set()
    with GATE1_MANIFEST.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sk = row["sampleKey"]
            sp = row["split"]
            key_to_split[sk] = sp
            key_to_arm[sk] = row["pathway_arm"]
            key_to_cl[sk] = row["cell_line"]
            if sp in allowed:
                allowed_keys.add(sk)

    return Gate1SplitGuard(
        allowed_splits=allowed,
        allowed_sample_keys=frozenset(allowed_keys),
        sample_key_to_split=key_to_split,
        sample_key_to_arm=key_to_arm,
        sample_key_to_cell_line=key_to_cl,
    )


@dataclass(frozen=True)
class HMFAmpliconSplitGuard:
    allowed_splits: frozenset[str]
    allowed_samples: frozenset[str]
    sample_to_split: dict[str, str]
    sample_to_top_class: dict[str, str]

    def allow_sample(self, sample_name: str) -> bool:
        return sample_name in self.allowed_samples


def load_hmf_amplicon_split_guard(
    allowed_splits: tuple[str, ...] = ("DEV",),
    *,
    allow_sealed_vault: bool = False,
    verify_sha256: bool = True,
) -> HMFAmpliconSplitGuard:
    allowed = frozenset(allowed_splits)
    if not allowed:
        raise ValueError("allowed_splits must be non-empty")
    if (allowed & SEALED_SPLITS) and not allow_sealed_vault:
        raise PermissionError(
            f"Refusing to open sealed HMF Amplicon vault split(s) {sorted(allowed & SEALED_SPLITS)} "
            "without explicit allow_sealed_vault=True (forbidden during SANDBOX)."
        )
    if verify_sha256:
        expected = _parse_protocol_hashes(GATE2B_PROTOCOL_MD)
        rel = "splits/hmf_amplicon_splits.tsv"
        if rel not in expected:
            raise RuntimeError(f"Missing SHA256 entry for {rel} in {GATE2B_PROTOCOL_MD}")
        actual = _sha256_file(HMF_AMP_MANIFEST)
        if actual != expected[rel]:
            raise RuntimeError(f"SHA256 mismatch for {rel}: expected {expected[rel]}, got {actual}")

    s_to_sp: dict[str, str] = {}
    s_to_cls: dict[str, str] = {}
    allowed_s: set[str] = set()
    with HMF_AMP_MANIFEST.open("r", encoding="utf-8", newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            sn = row["sample_name"]
            sp = row["split"]
            s_to_sp[sn] = sp
            s_to_cls[sn] = row["top_amplicon_class"]
            if sp in allowed:
                allowed_s.add(sn)

    return HMFAmpliconSplitGuard(
        allowed_splits=allowed,
        allowed_samples=frozenset(allowed_s),
        sample_to_split=s_to_sp,
        sample_to_top_class=s_to_cls,
    )
