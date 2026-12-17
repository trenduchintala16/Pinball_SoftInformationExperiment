"""Phase 8: download the Zenodo record (concept DOI 10.5281/zenodo.13961129) into real_soft/data/.
Rerunnable: files whose md5 already matches are skipped. Writes artifacts/phase8/A/zenodo_files.json."""
import hashlib, json, os, sys, urllib.request
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "real_soft", "data")
API = "https://zenodo.org/api/records/13961129"

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "research-client"})
    return urllib.request.urlopen(req, timeout=120)

def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()

rec = json.load(get(API))
files = sorted(rec["files"], key=lambda f: f["size"])
out = {"record_id": rec["id"], "concept_doi": rec.get("conceptdoi"), "doi": rec.get("doi"),
       "total_bytes": sum(f["size"] for f in files), "files": []}
print("total GB", out["total_bytes"] / 1e9, flush=True)
for f in files:
    p = os.path.join(DATA, f["key"]); want = f["checksum"].split(":")[1]
    if not (os.path.exists(p) and md5(p) == want):
        print("downloading", f["key"], f["size"], flush=True)
        with get(f["links"]["self"]) as r, open(p + ".part", "wb") as w:
            for b in iter(lambda: r.read(1 << 22), b""):
                w.write(b)
        os.replace(p + ".part", p)
    ok = md5(p) == want
    print(f["key"], "md5 ok" if ok else "MD5 MISMATCH", flush=True)
    out["files"].append({"name": f["key"], "bytes": f["size"], "md5": want, "md5_ok": ok})
os.makedirs(os.path.join(ROOT, "artifacts/phase8/A"), exist_ok=True)
json.dump(out, open(os.path.join(ROOT, "artifacts/phase8/A/zenodo_files.json"), "w"), indent=1)
print("DONE", flush=True)
