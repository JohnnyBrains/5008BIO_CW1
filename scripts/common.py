"""Shared helpers: project paths, target config, polite HTTP GET that saves raw files and logs provenance."""
import csv, datetime as dt, json, pathlib, time
import requests

ROOT = pathlib.Path.home() / "5008BIO_CW1"
PROV = ROOT / "logs" / "data_provenance.csv"


def load_target():
    """Read config/target.json (filled in only AFTER the gene-identification gate is passed)."""
    return json.loads((ROOT / "config" / "target.json").read_text())


def log_provenance(path, source, query, params="", release="", notes=""):
    rel = pathlib.Path(path).resolve().relative_to(ROOT.resolve())
    with open(PROV, "a", newline="") as fh:
        csv.writer(fh).writerow([str(rel), source, query, params, dt.date.today().isoformat(), release, notes])


def fetch(url, out, source, params=None, headers=None, release="", notes="", pause=1.0):
    """Download once, save the raw bytes, log provenance. Never overwrites an existing raw file."""
    out = pathlib.Path(out)
    if out.exists():
        print(f"[reuse] {out.name} already saved - not downloading again")
        return out.read_bytes()
    out.parent.mkdir(parents=True, exist_ok=True)
    r = requests.get(url, params=params, headers=headers, timeout=90)
    if r.ok:
        out.write_bytes(r.content)
        log_provenance(out, source, r.url, "", release, f"HTTP {r.status_code}; {notes}".rstrip("; "))
    else:
        err = out.with_name(out.name + ".error.txt")
        err.write_bytes(r.content)
        print(f"[ERROR] HTTP {r.status_code} from {r.url}\n        response saved to {err.name}")
    time.sleep(pause)
    r.raise_for_status()
    return r.content
