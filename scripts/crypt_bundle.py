#!/usr/bin/env python3
"""Encrypt / decrypt the D39 Pathway Studio runtime data bundle (AES-256-GCM + PBKDF2-SHA256).

Usage:
  /Users/shamlokto/.local/bin/uv run --offline --with cryptography python scripts/crypt_bundle.py lock
  /Users/shamlokto/.local/bin/uv run --offline --with cryptography python scripts/crypt_bundle.py verify
"""
from __future__ import annotations

import base64
import gzip
import hashlib
import json
import os
import re
import sys
from pathlib import Path

from cryptography.hazmat.primitives.ciphers.aead import AESGCM

ROOT = Path(__file__).resolve().parent.parent
DATA_DIR = ROOT / "data"
OUT_PATH = DATA_DIR / "studio.enc.json"

ITERATIONS = 250_000
DEFAULT_PASSWORD = "BCEAD"

BUNDLE_FILES = {
    "featured": "presets_featured.json",
    "glycan": "d39_glycan_pathways.json",
    "atlas": "atlas_pathways.json",
    "chem": "chem_structures.json",
    "genes": "d39_genes.json",
    "cazy": "d39_cazy.json",
    "rxns": "d39_reactions.json",
    "recon": "d39_db_reconciliation.json",
}


def normalize(pw: str) -> bytes:
    return re.sub(r"\s+", "", pw.strip().lower()).encode("utf-8")


def derive_key(password: str, salt: bytes, iterations: int = ITERATIONS) -> bytes:
    return hashlib.pbkdf2_hmac("sha256", normalize(password), salt, iterations, dklen=32)


def lock(password: str) -> dict:
    payload = {}
    for key, fname in BUNDLE_FILES.items():
        p = DATA_DIR / fname
        if not p.exists():
            raise FileNotFoundError(f"Missing required data file: {p}")
        payload[key] = json.loads(p.read_text(encoding="utf-8"))

    raw_json = json.dumps(payload, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    gz_bytes = gzip.compress(raw_json, compresslevel=9)

    salt = os.urandom(16)
    iv = os.urandom(12)
    key = derive_key(password, salt, ITERATIONS)
    ciphertext = AESGCM(key).encrypt(iv, gz_bytes, None)

    envelope = {
        "v": 1,
        "cipher": "AES-256-GCM",
        "kdf": "PBKDF2",
        "hash": "SHA-256",
        "iterations": ITERATIONS,
        "compression": "gzip",
        "salt": base64.b64encode(salt).decode("ascii"),
        "iv": base64.b64encode(iv).decode("ascii"),
        "data": base64.b64encode(ciphertext).decode("ascii"),
    }
    OUT_PATH.write_text(json.dumps(envelope, separators=(",", ":")), encoding="utf-8")
    return {
        "raw_bytes": len(raw_json),
        "gz_bytes": len(gz_bytes),
        "enc_bytes": OUT_PATH.stat().st_size,
        "keys": list(payload.keys()),
    }


def verify(password: str) -> dict:
    env = json.loads(OUT_PATH.read_text(encoding="utf-8"))
    salt = base64.b64decode(env["salt"])
    iv = base64.b64decode(env["iv"])
    ct = base64.b64decode(env["data"])

    # Verify wrong password fails GCM auth tag
    bad_failed = False
    try:
        AESGCM(derive_key("WRONG_PASSWORD", salt, env["iterations"])).decrypt(iv, ct, None)
    except Exception:
        bad_failed = True
    if not bad_failed:
        raise RuntimeError("SECURITY FAIL: wrong password decrypted payload!")

    gz = AESGCM(derive_key(password, salt, env["iterations"])).decrypt(iv, ct, None)
    data = json.loads(gzip.decompress(gz).decode("utf-8"))
    missing = [k for k in BUNDLE_FILES if k not in data]
    if missing:
        raise RuntimeError(f"Missing keys in decrypted bundle: {missing}")
    return {
        "ok": True,
        "bad_password_rejected": True,
        "keys": list(data.keys()),
        "featured_count": len(data["featured"].get("pathways", [])),
        "glycan_count": len(data["glycan"].get("pathways", [])),
        "atlas_count": len(data["atlas"].get("pathways", [])),
        "genes_count": len(data["genes"]),
        "reactions_count": len(data["rxns"]),
        "structures_count": len(data["chem"]),
    }


def main() -> int:
    mode = sys.argv[1] if len(sys.argv) > 1 else "lock"
    pw = os.environ.get("STUDIO_PASSWORD", DEFAULT_PASSWORD)
    if mode == "lock":
        res = lock(pw)
        print(
            f"Locked {len(res['keys'])} datasets -> {OUT_PATH.name} "
            f"(raw {res['raw_bytes']/1e6:.2f} MB -> gz {res['gz_bytes']/1e6:.2f} MB -> enc {res['enc_bytes']/1e6:.2f} MB)"
        )
        vres = verify(pw)
        print(f"Verified round-trip: {vres}")
        return 0
    if mode == "verify":
        print(json.dumps(verify(pw), indent=2))
        return 0
    print("Usage: crypt_bundle.py lock|verify", file=sys.stderr)
    return 2


if __name__ == "__main__":
    raise SystemExit(main())
