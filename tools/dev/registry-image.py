#!/usr/bin/env python3
"""Reads a published image's digest and source commit from Docker Hub, anonymously.

    python3 -I tools/dev/registry-image.py scrumpis/dndsr v0.5.1

Prints "<digest> <revision>": the digest that `docker pull repo@digest` and the documents use,
and the image's org.opencontainers.image.revision label (the commit it was built from), or "-"
if it has none. Exits 3 if the tag does not exist, 1 on any other failure. Standard library only.
"""
import json
import sys
import urllib.error
import urllib.request

ACCEPT = ", ".join([
    "application/vnd.oci.image.index.v1+json",
    "application/vnd.docker.distribution.manifest.list.v2+json",
    "application/vnd.oci.image.manifest.v1+json",
    "application/vnd.docker.distribution.manifest.v2+json",
])


def get(url, token, accept=ACCEPT):
    req = urllib.request.Request(url, headers={"Authorization": "Bearer " + token, "Accept": accept})
    with urllib.request.urlopen(req, timeout=60) as r:
        return r.headers, r.read()


def main(repo, tag):
    with urllib.request.urlopen(
        "https://auth.docker.io/token?service=registry.docker.io&scope=repository:%s:pull" % repo, timeout=60
    ) as r:
        token = json.load(r)["token"]
    base = "https://registry-1.docker.io/v2/%s" % repo
    try:
        headers, body = get("%s/manifests/%s" % (base, tag), token)
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return 3
        raise
    digest = headers["Docker-Content-Digest"]
    manifest = json.loads(body)
    if "manifests" in manifest:  # an index: take the linux/amd64 image
        amd64 = [m for m in manifest["manifests"]
                 if m.get("platform", {}).get("os") == "linux" and m.get("platform", {}).get("architecture") == "amd64"]
        if len(amd64) != 1:
            print("registry-image: expected one linux/amd64 image in %s:%s" % (repo, tag), file=sys.stderr)
            return 1
        _, body = get("%s/manifests/%s" % (base, amd64[0]["digest"]), token)
        manifest = json.loads(body)
    _, config = get("%s/blobs/%s" % (base, manifest["config"]["digest"]), token, accept="*/*")
    labels = json.loads(config).get("config", {}).get("Labels") or {}
    print(digest, labels.get("org.opencontainers.image.revision") or "-")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print(__doc__, file=sys.stderr)
        sys.exit(1)
    try:
        sys.exit(main(sys.argv[1], sys.argv[2]))
    except Exception as e:  # network or format problems: say so, do not guess
        print("registry-image: %s" % e, file=sys.stderr)
        sys.exit(1)
