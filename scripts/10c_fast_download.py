"""Fast resumable parallel HTTP range downloader (many connections; servers limit speed per connection).

Usage: python 10c_fast_download.py URL OUTFILE SIZE [--conns 24] [--parts-dir DIR] [--reuse-8parts DIR]
--reuse-8parts: reuse the partial files p0..p7 of the earlier 8-range download (same equal split).
Each piece is written to its own file and retried until complete; finally pieces are concatenated in order.
"""
import argparse, os, sys, time, threading
from concurrent.futures import ThreadPoolExecutor
import requests

ap = argparse.ArgumentParser()
ap.add_argument("url"); ap.add_argument("out"); ap.add_argument("size", type=int)
ap.add_argument("--conns", type=int, default=24); ap.add_argument("--parts-dir")
ap.add_argument("--reuse-8parts")
a = ap.parse_args()
pdir = a.parts_dir or a.out + ".pieces"; os.makedirs(pdir, exist_ok=True)

pieces = []  # (path, start, end) in final order; a piece file may already hold a prefix of its range
if a.reuse_8parts:
    N = 8; P = (a.size + N - 1) // N
    for i in range(N):
        s, e = i * P, min((i + 1) * P, a.size) - 1
        f0 = os.path.join(a.reuse_8parts, f"p{i}")
        have = os.path.getsize(f0) if os.path.exists(f0) else 0
        pieces.append((f0, s, s + have - 1, True))  # already-complete prefix (fixed)
        rs = s + have; k = max(1, a.conns // N)
        step = (e - rs + k) // k if e >= rs else 0
        for j in range(k):
            ss = rs + j * step; ee = min(rs + (j + 1) * step, e + 1) - 1
            if ss <= ee:
                pieces.append((os.path.join(pdir, f"p{i}_{j}"), ss, ee, False))
else:
    step = (a.size + a.conns - 1) // a.conns
    for j in range(a.conns):
        s, e = j * step, min((j + 1) * step, a.size) - 1
        pieces.append((os.path.join(pdir, f"q{j:03d}"), s, e, False))

lock = threading.Lock(); done = {"b": 0}


def fetch(p):
    path, s, e, fixed = p
    if fixed:
        return
    want = e - s + 1
    for attempt in range(200):
        have = os.path.getsize(path) if os.path.exists(path) else 0
        if have >= want:
            return
        try:
            with requests.get(a.url, headers={"Range": f"bytes={s + have}-{e}"}, stream=True, timeout=60) as r:
                if r.status_code != 206:
                    raise RuntimeError(f"status {r.status_code}")
                with open(path, "ab") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
                        with lock:
                            done["b"] += len(chunk)
        except Exception as ex:
            time.sleep(min(60, 5 * (attempt + 1)))
    raise RuntimeError(f"gave up {path}")


def reporter():
    t0, b0 = time.time(), 0
    while not stop.is_set():
        time.sleep(30)
        have = sum(os.path.getsize(p[0]) for p in pieces if os.path.exists(p[0]))
        with lock:
            rate = (done["b"] - b0) / (time.time() - t0) / 1e6; b0 = done["b"]; t0 = time.time()
        print(f"[{time.strftime('%H:%M:%S')}] {have/1e9:.2f}/{a.size/1e9:.2f} GB, {rate:.1f} MB/s, "
              f"ETA {(a.size-have)/max(rate,0.01)/1e6/60:.0f} min", flush=True)


stop = threading.Event(); threading.Thread(target=reporter, daemon=True).start()
todo = [p for p in pieces if not p[3]]
print(f"{len(todo)} connections, {len(pieces)} pieces", flush=True)
with ThreadPoolExecutor(len(todo)) as ex:
    list(ex.map(fetch, todo))
stop.set()
with open(a.out + ".tmp", "wb") as out:
    for path, s, e, fixed in pieces:
        if s > e:
            continue
        sz = os.path.getsize(path)
        assert sz == e - s + 1, (path, sz, e - s + 1)
        with open(path, "rb") as fh:
            while True:
                b = fh.read(1 << 24)
                if not b:
                    break
                out.write(b)
os.replace(a.out + ".tmp", a.out)
assert os.path.getsize(a.out) == a.size
print(f"[{time.strftime('%H:%M:%S')}] DONE {a.out} {a.size} bytes", flush=True)
