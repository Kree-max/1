#!/usr/bin/env python
"""分块下载到磁盘 + 长度校验 + 重试；完成后拼接为单文件"""
import os, sys, time, requests
from concurrent.futures import ThreadPoolExecutor

def head_len(url):
    r = requests.head(url, allow_redirects=True, timeout=30)
    n = int(r.headers.get("content-length", 0))
    if n == 0:
        r = requests.get(url, headers={"Range": "bytes=0-0"}, timeout=30, stream=True)
        n = int(r.headers.get("content-range", "0-0/0").split("/")[-1])
        r.close()
    return n

def chunk_job(args):
    url, out, s, e, tries = args
    need = e - s + 1
    for t in range(tries):
        if os.path.exists(out) and os.path.getsize(out) == need:
            return out, True
        try:
            r = requests.get(url, headers={"Range": f"bytes={s}-{e}"}, timeout=180)
            if r.status_code in (200, 206) and len(r.content) == need:
                with open(out, "wb") as fh:
                    fh.write(r.content)
                return out, True
        except Exception:
            pass
        time.sleep(3 * (t + 1))
    return out, False

def run(url, out, n=16, chunk_mb=8):
    total = head_len(url)
    if total == 0:
        print("cannot determine size", url, flush=True); return False
    if os.path.exists(out) and os.path.getsize(out) == total:
        print("skip", out, flush=True); return True
    chunk = chunk_mb * 1024 * 1024
    jobs = []
    i = 0
    for s in range(0, total, chunk):
        e = min(s + chunk - 1, total - 1)
        jobs.append((url, f"{out}.c{i:04d}", s, e, 10)); i += 1
    t0 = time.time(); done = 0
    with ThreadPoolExecutor(n) as ex:
        for path, ok in ex.map(chunk_job, jobs):
            done += 1
            if done % 5 == 0:
                got = sum(os.path.getsize(p) for p, _ in [(j[1], 0) for j in jobs]
                          if os.path.exists(p))
                print(f"  {out}: {got/1e6:.0f}/{total/1e6:.0f} MB ({done}/{len(jobs)})", flush=True)
    okall = all(os.path.exists(j[1]) and os.path.getsize(j[1]) == j[3]-j[2]+1 for j in jobs)
    if not okall:
        print("FAILED chunks for", out, flush=True); return False
    with open(out, "wb") as w:
        for j in jobs:
            with open(j[1], "rb") as r: w.write(r.read())
            os.remove(j[1])
    print(f"ok {out} {os.path.getsize(out)}/{total} {time.time()-t0:.0f}s", flush=True)
    return True

if __name__ == "__main__":
    ok = run(sys.argv[1], sys.argv[2], int(sys.argv[3]) if len(sys.argv)>3 else 16)
    sys.exit(0 if ok else 1)
