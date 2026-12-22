#!/usr/bin/env python3
"""Параллельный загрузчик olean-кэша mathlib (4 потока, агрессивные ретраи)."""
import os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed

CACHE = os.path.expanduser("~/.cache/mathlib")
START = int(sys.argv[1]) if len(sys.argv) > 1 else 0
BATCH = int(sys.argv[2]) if len(sys.argv) > 2 else 500

def collect_urls():
    urls = []
    cfgs = [f for f in os.listdir(CACHE) if f.startswith("curl-") and f.endswith(".cfg")]
    for c in cfgs:
        t = open(os.path.join(CACHE, c)).read()
        for m in re.finditer(r"url = (\S+)", t):
            urls.append(m.group(1))
    seen = set(); out = []
    for u in urls:
        if u not in seen:
            seen.add(u); out.append(u)
    return out

def fetch_one(url):
    name = url.rsplit("/", 1)[-1]
    dest = os.path.join(CACHE, name)
    if os.path.exists(dest) and os.path.getsize(dest) > 100:
        return (name, True)
    for attempt in range(8):
        try:
            r = subprocess.run(
                ["curl", "-s", "-o", dest, "-w", "%{http_code}", "--max-time", "25",
                 "--connect-timeout", "8", url],
                capture_output=True, text=True, timeout=30)
            if r.stdout.strip() == "200" and os.path.exists(dest) and os.path.getsize(dest) > 100:
                return (name, True)
        except Exception:
            pass
        if os.path.exists(dest):
            try: os.remove(dest)
            except Exception: pass
    return (name, False)

def main():
    urls = collect_urls()
    done = set()
    if os.path.exists(CACHE):
        for f in os.listdir(CACHE):
            if f.endswith(".ltar") and ".part" not in f:
                done.add(f[:-5])
    todo = [u for u in urls if u.rsplit("/", 1)[-1][:-5] not in done]
    print(f"Всего: {len(urls)}, есть: {len(urls)-len(todo)}, качаем: {len(todo)}")
    todo = todo[START:START + BATCH]
    ok = fail = 0
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(fetch_one, u): u for u in todo}
        for i, fut in enumerate(as_completed(futs)):
            name, success = fut.result()
            if success: ok += 1
            else: fail += 1
            if (i + 1) % 50 == 0:
                dt = time.time() - t0
                print(f"... {i+1}/{len(todo)} ok={ok} fail={fail} ({dt:.0f}с)")
    print(f"Партия {START}-{START+BATCH}: ok={ok} fail={fail}")

if __name__ == "__main__":
    main()
