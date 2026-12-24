"""Ranged downloader for ScienceDB spatial.rds with conservative concurrency."""
import os, time, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor, as_completed

URL = "https://download.scidb.cn/download?fileId=846a6662032b190739d6947caeb7f6e1&path=/V1/spatial.rds&fileName=spatial.rds"
OUT = r"E:\宫颈癌巨胞饮(Macropinocytosis)探究\多组学整合_巨胞饮\upgrade_261\optimization_v8_public_validation\data\independent_spatial\scidb11624\spatial.rds"
TOTAL = 150119371
CHUNK = 4 * 1024 * 1024
WORKERS = 6

def fetch(idx, start, end):
    part = OUT + f".part{idx:04d}"
    need = end - start + 1
    for attempt in range(8):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if have >= need:
            return idx, need
        try:
            req = urllib.request.Request(URL, headers={"Range": f"bytes={start + have}-{end}", "User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=60) as r:
                with open(part, "ab") as f:
                    while True:
                        b = r.read(128 * 1024)
                        if not b:
                            break
                        f.write(b)
            if os.path.getsize(part) >= need:
                return idx, need
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(15 + attempt * 10)
            else:
                time.sleep(3 + attempt * 3)
        except Exception:
            time.sleep(3 + attempt * 3)
    raise RuntimeError(f"chunk {idx} failed")

def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    chunks = []
    idx = 0
    for start in range(0, TOTAL, CHUNK):
        chunks.append((idx, start, min(TOTAL - 1, start + CHUNK - 1)))
        idx += 1
    done = 0
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=WORKERS) as ex:
        futs = [ex.submit(fetch, *c) for c in chunks]
        for fut in as_completed(futs):
            i, n = fut.result()
            done += n
            print(f"chunk {i} done; {done/1e6:.1f}/{TOTAL/1e6:.1f} MB; {done/(time.time()-t0)/1e6:.2f} MB/s", flush=True)
    with open(OUT, "wb") as out:
        for i, _, _ in chunks:
            part = OUT + f".part{i:04d}"
            with open(part, "rb") as f:
                out.write(f.read())
            os.remove(part)
    print("DONE", os.path.getsize(OUT), flush=True)

if __name__ == "__main__":
    main()