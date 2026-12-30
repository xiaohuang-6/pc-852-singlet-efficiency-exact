#!/usr/bin/env python3
"""Repository hygiene, SHA-256 manifest, bytecode, leak, and Markdown math checker."""
import hashlib, json, os, re, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MANIFEST = os.path.join(ROOT, "manifest.json")

LEAK_PATTERNS = [
    r"/global/homes/",
    r"/pscratch/",
    r"answer_keys",
    r"OPENPHYSICS-BENCH CANARY",
    r"f7db0867-a372-446c-8e93-2ede7d987d52",
    r"gho_[A-Za-z0-9]{20,}",
    r"ghp_[A-Za-z0-9]{20,}",
    r"sk-[A-Za-z0-9]{20,}",
]

FORBIDDEN_EXTS = (".pdf", ".tex", ".pyc", ".pyo")

def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()

def iter_repo_files():
    out = []
    for dp, dirs, files in os.walk(ROOT):
        dirs[:] = sorted(d for d in dirs if d != ".git")
        for fn in sorted(files):
            full = os.path.join(dp, fn)
            rel = os.path.relpath(full, ROOT)
            out.append((rel, full))
    return out

def check_math_delimiters(md_text):
    # Strip fenced code blocks and inline code spans
    s = re.sub(r"```.*?```", "", md_text, flags=re.DOTALL)
    s = re.sub(r"`[^`\n]*`", "", s)
    # Remove escaped literal dollars
    s = s.replace(r"\$", "")
    dd = s.count("$$")
    if dd % 2 != 0:
        return False, f"unbalanced $$ count={dd}"
    s2 = s.replace("$$", "")
    sd = s2.count("$")
    if sd % 2 != 0:
        return False, f"unbalanced $ count={sd}"
    if re.search(r"^[ \t]*>[ \t]*```math", md_text, flags=re.MULTILINE):
        return False, "forbidden > ```math block"
    return True, "ok"

def build_manifest():
    entries = {}
    for rel, full in iter_repo_files():
        if rel == "manifest.json":
            continue
        if rel in ("cpp/crosscheck_bin", "cpp/sep31_verify_bin"):
            continue  # compiled binaries not tracked in manifest
        if rel.endswith(".pyc") or "__pycache__" in rel.split(os.sep):
            continue
        entries[rel] = {"sha256": sha256_file(full), "bytes": os.path.getsize(full)}
    with open(MANIFEST, "w") as f:
        json.dump({"schema": "pc-manifest/1", "problem": "PC-852", "files": entries}, f, indent=2, sort_keys=True)
    print(f"WROTE manifest.json with {len(entries)} files")

def verify_all():
    pyc_count = 0
    leak_hits = 0
    bad_ext = []
    for rel, full in iter_repo_files():
        if rel.endswith(".pyc") or "__pycache__" in rel.split(os.sep):
            pyc_count += 1
        if rel.lower().endswith(FORBIDDEN_EXTS):
            bad_ext.append(rel)
        if rel.endswith((".md", ".py", ".sh", ".json", ".jsonl", ".cpp", ".h", ".txt")):
            if rel == "scripts/check_hygiene.py":
                continue
            txt = open(full, "r", errors="replace").read()
            for pat in LEAK_PATTERNS:
                if re.search(pat, txt):
                    print(f"LEAK HIT in {rel}: pattern {pat}", file=sys.stderr)
                    leak_hits += 1
            if rel.endswith(".md"):
                ok, msg = check_math_delimiters(txt)
                if not ok:
                    print(f"MATH ERROR in {rel}: {msg}", file=sys.stderr)
                    sys.exit(1)
    assert not bad_ext, f"forbidden file extensions: {bad_ext}"
    assert pyc_count == 0, f"PYC_COUNT={pyc_count}"
    assert leak_hits == 0, f"LEAK_HITS={leak_hits}"

    m = json.load(open(MANIFEST))
    files = m["files"]
    for rel, meta in files.items():
        full = os.path.join(ROOT, rel)
        assert os.path.isfile(full), f"missing manifest file: {rel}"
        actual = sha256_file(full)
        assert actual == meta["sha256"], f"SHA-256 mismatch for {rel}: {actual} != {meta['sha256']}"
        assert os.path.getsize(full) == meta["bytes"], f"size mismatch for {rel}"
    print(f"HYGIENE PASS: manifest={len(files)} files verified, PYC_COUNT={pyc_count}, LEAK_HITS={leak_hits}")

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--build":
        build_manifest()
    else:
        verify_all()
