#!/usr/bin/env python3
"""Build site/data.json, the data behind the GitHub Pages dashboard (site/index.html).

Modelled on project-herring-copy. Nothing on the page is typed in; it is assembled from:

* data/phases.yaml              where each phase of PLAN.md stands, and open decisions
* data/mirror_projects.yaml     public BioProjects in scope, and the release to watch
* metadata/hifi_samples.tsv     the eight HiFi fish
* metadata/hifi_bases.tsv       reads and bases per fish (absent until counted)
* metadata/sra_runs.tsv         the committed SRA run table
* data/findings.yaml            the answer so far, results per phase, and the genotype table they point to
* gannet (data/data_host.yaml)  raw/hifi/manifest.tsv and raw/<BIOPROJECT>/mirror_manifest.tsv
* NCBI and GitHub (live)        whether the pangenome data have been released
* $CHAT_API_URL                 address of the chat service behind site/ask.html (chat/README.md)

Run from the repo root: python3 scripts/build_dashboard.py
"""
import sys
import csv
import json
import os
import subprocess
import urllib.error
import urllib.request
from collections import defaultdict
from datetime import datetime, timezone
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parent.parent
GENOME_GB = 2.4   # approximate haploid genome size, for depth
UA = {"User-Agent": "nama-cush-dashboard"}


def tsv(path):
    if not path.exists():
        return []
    with path.open(newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def get(url, timeout=30):
    """Text of a URL, '' if the server says 404, None if it could not be reached."""
    try:
        with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=timeout) as r:
            return r.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as e:
        return "" if e.code == 404 else None
    except Exception:
        return None


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return 0.0


def hifi(url_base):
    bases = {r["sample"]: r for r in tsv(REPO / "metadata" / "hifi_bases.tsv")}
    text = get(f"{url_base}/raw/hifi/manifest.tsv")
    on_gannet = {}
    if text:
        for r in csv.DictReader(text.splitlines(), delimiter="\t"):
            if r.get("file", "").endswith(".bam"):
                on_gannet[r["file"]] = r
    out = []
    for s in tsv(REPO / "metadata" / "hifi_samples.tsv"):
        b = bases.get(s["sample"], {})
        g = next((v for k, v in on_gannet.items() if s["sample"] in k), None)
        gb = num(b.get("bases")) / 1e9
        known = [k for k in ("lake", "tissue", "sex") if s.get(k) not in (None, "", "NA")]
        out.append({
            "sample": s["sample"], "ecotype": s["ecotype"], "run": s["run"],
            "reads": int(num(b.get("reads"))) or None,
            "gb": round(gb, 2) or None,
            "depth": round(gb / GENOME_GB, 1) or None,
            "n50": int(num(b.get("n50"))) or None,
            "bam_gb": round(num(g["bytes"]) / 1e9, 2) if g else None,
            "on_gannet": bool(g), "copy_ok": bool(g) and g.get("copy_check") == "OK",
            "url": f"{url_base}/raw/hifi/{g['run']}/{g['file']}" if g else None,
            "metadata_known": known,
        })
    return out, text is not None


def public(url_base, cfg):
    by = defaultdict(lambda: {"runs": 0, "gb": 0.0, "sra_gb": 0.0})
    for r in tsv(REPO / "metadata" / "sra_runs.tsv"):
        a = by[r["BioProject"]]
        a["runs"] += 1
        a["gb"] += num(r["bases"]) / 1e9
        a["sra_gb"] += num(r["size_MB"]) / 1e3
    out, reachable = [], True
    for p in cfg.get("projects", []):
        a = by.get(p["accession"], {"runs": 0, "gb": 0.0, "sra_gb": 0.0})
        text = get(f"{url_base}/raw/{p['accession']}/mirror_manifest.tsv")
        if text is None:
            reachable = False
        rows = list(csv.DictReader(text.splitlines(), delimiter="\t")) if text else []
        runs_done = len({r.get("run") or r.get("Run") or r.get("file", "").split("_")[0].split(".")[0] for r in rows})
        out.append({**p, "runs": a["runs"], "gb": round(a["gb"], 1), "sra_gb": round(a["sra_gb"], 1),
                    "mirrored_runs": runs_done,
                    "mirrored_gb": round(sum(num(r.get("bytes")) for r in rows) / 1e9, 1)})
    return out, reachable


def watch(cfg):
    w = cfg.get("watch", {})
    out = {"checked": [], "public": False}
    eu = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?retmode=json"
    for label, db, term in (("BioProject " + w.get("bioproject", ""), "bioproject", w.get("bioproject")),
                            ("GenBank assembly " + w.get("assembly_example", ""), "nuccore", w.get("assembly_example"))):
        if not term:
            continue
        text = get(f"{eu}&db={db}&term={term}")
        try:
            n = int(json.loads(text)["esearchresult"]["count"]) if text else None
        except (ValueError, KeyError):
            n = None
        out["checked"].append({"what": label, "found": None if n is None else n > 0})
    if w.get("github"):
        text = get(f"https://api.github.com/repos/{w['github']}")
        out["checked"].append({"what": "GitHub " + w["github"], "found": None if text is None else bool(text)})
    out["public"] = any(c["found"] for c in out["checked"])
    return out


def findings():
    path = REPO / "data" / "findings.yaml"
    if not path.exists():
        return {"phases": [], "panel": None, "answer": None, "key_results": None}
    f = yaml.safe_load(path.read_text())
    answer = f.get("answer")
    if answer:
        # due for revision when any phase was updated after the answer was written
        latest = max((str(ph.get("updated", "")) for ph in f.get("phases", [])), default="")
        answer = {"text": answer["text"], "as_of": str(answer["as_of"]), "stale": latest > str(answer["as_of"])}
    panel = f.get("genotype_panel")
    if panel:
        rows = tsv(REPO / panel["file"])
        samples = [s["sample"] for s in tsv(REPO / "metadata" / "hifi_samples.tsv")]
        eco = {s["sample"]: s["ecotype"] for s in tsv(REPO / "metadata" / "hifi_samples.tsv")}
        samples.sort(key=lambda x: (eco[x], x))
        by = {(r["site"], r["sample"]): r for r in rows}
        panel = {"title": panel["title"], "file": panel["file"], "phase": str(panel.get("phase", "1")),
                 "samples": [{"sample": x, "ecotype": eco[x]} for x in samples],
                 "rows": [{"label": st["label"],
                           "cells": [{"alt": int(by[(st["site"], x)]["alt_reads"]),
                                      "n": int(by[(st["site"], x)]["alt_reads"]) + int(by[(st["site"], x)]["ref_reads"])}
                                     if (st["site"], x) in by else None for x in samples]}
                          for st in panel["sites"]]}
    phases = f.get("phases", [])
    key = f.get("key_results")
    for ph in phases:
        # optional per-phase tables: [{title, file, columns: [{key, label, num}]}]
        # (a single `table` is accepted too)
        tables = ph.pop("tables", [])
        if ph.get("table"):
            tables.insert(0, ph.pop("table"))
        for t in tables:
            path_t = REPO / t["file"]
            t["rows"] = tsv(path_t) if path_t.exists() else []
        tables = [t for t in tables if t["rows"]]
        # a table with `card:` (a card's claim, word for word) is shown inside that card
        by_claim = {f["claim"]: f for f in ph.get("findings", [])}
        for t in tables:
            if t.get("card"):
                if t["card"] not in by_claim:
                    sys.exit(f"findings.yaml: table '{t['title'][:50]}...' names a card that does not exist: {t['card']}")
                by_claim[t["card"]].setdefault("tables", []).append(t)
        keys = {g["key"] for g in ph.get("groups", [])}
        for f in ph.get("findings", []):
            if keys and f.get("group") not in keys:
                sys.exit(f"findings.yaml: card '{f['claim']}' has no group from the phase's groups list")
        ph["tables"] = [t for t in tables if not t.get("card")]
    # the key-results strip: every item must name a card that exists
    if key:
        claims = {c["claim"] for ph in phases for c in ph.get("findings", [])}
        for it in key.get("items", []):
            if it.get("card") not in claims:
                sys.exit(f"findings.yaml: key result '{it['region']}' names a card that does not exist: {it.get('card')}")
    return {"phases": phases, "panel": panel, "answer": answer, "key_results": key}


def main():
    host = yaml.safe_load((REPO / "data" / "data_host.yaml").read_text())
    ph = yaml.safe_load((REPO / "data" / "phases.yaml").read_text())
    cfg = yaml.safe_load((REPO / "data" / "mirror_projects.yaml").read_text())
    fish, gannet_ok = hifi(host["url_base"])
    projects, mirror_ok = public(host["url_base"], cfg)
    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=REPO, capture_output=True,
                                text=True, check=True).stdout.strip()
    except Exception:
        commit = ""
    phases = ph.get("phases", [])
    data = {
        "generated_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "commit": commit,
        "repo_url": "https://github.com/sr320/project-nama-cush",
        "gannet_url": host["url_base"],
        "gannet_available": gannet_ok and mirror_ok,
        # Empty until the chat service is deployed; ask.html then says it is not live.
        "chat_api": os.environ.get("CHAT_API_URL", "").strip().rstrip("/"),
        "phases": phases,
        "open_decisions": ph.get("open_decisions", []),
        "hifi": fish,
        "projects": projects,
        "watch": watch(cfg),
        "findings": findings(),
        "totals": {
            "fish": len(fish),
            "fish_on_gannet": sum(f["copy_ok"] for f in fish),
            "hifi_gb": round(sum(f["gb"] or 0 for f in fish), 1),
            "hifi_counted": sum(f["gb"] is not None for f in fish),
            "runs": sum(p["runs"] for p in projects),
            "sra_gb": round(sum(p["sra_gb"] for p in projects), 1),
            "mirrored_runs": sum(p["mirrored_runs"] for p in projects),
            "phases_done": sum(p["status"] == "done" for p in phases),
        },
    }
    out = REPO / "site" / "data.json"
    out.write_text(json.dumps(data, indent=1) + "\n")
    print(f"wrote {out.relative_to(REPO)}: {len(fish)} fish, {len(projects)} projects, "
          f"gannet {'ok' if data['gannet_available'] else 'unreachable'}")


if __name__ == "__main__":
    main()
