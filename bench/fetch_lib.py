"""下载库：按 bench/config/<code>.json 下载参考数据并记录 sha256，支持断点续传与重复运行跳过。"""
import hashlib
import json
import os
import subprocess
import time


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_config(path):
    with open(path) as handle:
        return json.load(handle)


def remote_size(url, curl="curl"):
    """用 1 字节 Range 请求从 Content-Range 里取文件总大小；取不到返回 None。"""
    result = subprocess.run([curl, "-sS", "-L", "--connect-timeout", "20", "--max-time", "60",
                             "-r", "0-0", "-D", "-", "-o", os.devnull, url],
                            capture_output=True, text=True)
    for line in result.stdout.splitlines():
        if line.lower().startswith("content-range:") and "/" in line:
            total = line.rsplit("/", 1)[-1].strip()
            if total.isdigit():
                return int(total)
    return None


def fetch_with_resume(url, part, curl="curl", attempts=50, grace=6):
    """断点续传重试：镜像/NCBI 都可能中途断流，每轮从 .part 断点继续，直到大小与远端一致。"""
    total = remote_size(url, curl)
    last = -1
    stall = 0
    for attempt in range(1, attempts + 1):
        result = subprocess.run([curl, "-L", "-C", "-", "--retry", "2", "--connect-timeout", "20",
                                 "-sS", "-o", part, url])
        size = os.path.getsize(part) if os.path.exists(part) else 0
        if result.returncode == 0 and (total is None or size == total):
            return True
        if size == last:
            stall += 1
            if stall >= grace:
                break
            time.sleep(3)
        else:
            stall = 0
            last = size
    return False


def resolve_url(item, mirror="auto"):
    """按镜像策略挑选下载地址，返回 (url, 是否使用镜像)。"""
    if mirror == "source":
        return item["url"], False
    if mirror == "ngdc":
        if not item.get("mirror_url"):
            raise ValueError(f"no mirror_url for {item['name']}")
        return item["mirror_url"], True
    if mirror != "auto":
        raise ValueError(f"unknown mirror mode: {mirror}")
    if item.get("mirror_url"):
        return item["mirror_url"], True
    return item["url"], False


def download(config, outdir, mirror="auto", curl="curl"):
    os.makedirs(outdir, exist_ok=True)
    manifest_path = os.path.join(outdir, "fetch_manifest.json")
    manifest = {}
    if os.path.isfile(manifest_path):
        with open(manifest_path) as handle:
            manifest = json.load(handle)
    for item in config["files"]:
        if item.get("status") == "todo":
            continue
        target = os.path.join(outdir, item["name"])
        record = manifest.get(item["name"], {})
        expected = item.get("sha256")
        url, used_mirror = resolve_url(item, mirror)
        known = {item["url"]}
        if item.get("mirror_url"):
            known.add(item["mirror_url"])
        if os.path.isfile(target) and record.get("url") in known:
            if not expected or sha256_file(target) == expected:
                print(f"skip {item['name']} (cached)", flush=True)
                continue
        print(f"fetch {item['name']} <- {url}" + (" (mirror)" if used_mirror else ""), flush=True)
        part = target + ".part"
        ok = fetch_with_resume(url, part, curl)
        if not ok and used_mirror:
            print(f"mirror failed for {item['name']}, falling back to source (resume)", flush=True)
            url, used_mirror = item["url"], False
            ok = fetch_with_resume(url, part, curl)
        if not ok:
            raise SystemExit(f"download failed for {item['name']}: {url}")
        os.replace(part, target)
        manifest[item["name"]] = {"url": url, "source_url": item["url"], "mirror": used_mirror,
                                  "role": item.get("role", ""),
                                  "bytes": os.path.getsize(target), "sha256": sha256_file(target)}
        with open(manifest_path, "w") as handle:
            json.dump(manifest, handle, ensure_ascii=False, indent=2)
            handle.write("\n")
    return manifest
