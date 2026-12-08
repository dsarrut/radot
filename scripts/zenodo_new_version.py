#!/usr/bin/env python3
"""
Create a new version of a Zenodo record and upload its files; stops at the draft unless --publish.

    python scripts/zenodo_new_version.py --record 23809698 --version 1.3 \
        --file data/zenodo/radot_opengate_p142_v1.3.zip \
        --notes data/zenodo/radot_opengate_p142_v1.3_notes.html

- --record: id of a published version of the record (any version of the concept).
- The files of the previous version are removed from the draft; the given files are uploaded.
- Metadata copied from the previous version; changed: version, publication_date (today), and the
  notes / description when given (HTML files).
- Without --publish: prints the draft URL, to check it on Zenodo and publish there (or rerun with
  --publish --draft <id>). Publishing cannot be undone (the version gets a DOI).

Token: a Zenodo personal access token (scopes deposit:write, deposit:actions) in
~/.config/zenodo/token (or $ZENODO_TOKEN_FILE). It is never printed. --sandbox uses sandbox.zenodo.org.
Only the standard library.
"""

import argparse
import datetime
import json
import os
import sys
import urllib.error
import urllib.request
from pathlib import Path


def read_token() -> str:
    path = Path(os.environ.get("ZENODO_TOKEN_FILE", "~/.config/zenodo/token")).expanduser()
    if not path.exists():
        sys.exit(f"No Zenodo token in {path}")
    token = path.read_text().strip()
    if not token:
        sys.exit(f"Empty Zenodo token in {path}")
    return token


class Zenodo:
    def __init__(self, token: str, sandbox: bool = False):
        self.api = "https://sandbox.zenodo.org/api" if sandbox else "https://zenodo.org/api"
        self.token = token

    def request(self, method: str, url: str, data=None, content_type="application/json", length=None):
        if not url.startswith("http"):
            url = self.api + url
        headers = {"Authorization": f"Bearer {self.token}"}
        if data is not None:
            headers["Content-Type"] = content_type
            if isinstance(data, (dict, list)):
                data = json.dumps(data).encode()
            if length is not None:
                headers["Content-Length"] = str(length)
        req = urllib.request.Request(url, data=data, method=method, headers=headers)
        try:
            with urllib.request.urlopen(req) as resp:
                body = resp.read()
        except urllib.error.HTTPError as e:
            sys.exit(f"{method} {url}: HTTP {e.code}\n{e.read().decode(errors='replace')}")
        return json.loads(body) if body else None


def new_version_draft(z: Zenodo, record: str) -> dict:
    """The draft of the new version (an existing draft of the concept is reused)."""
    result = z.request("POST", f"/deposit/depositions/{record}/actions/newversion")
    return z.request("GET", result["links"]["latest_draft"])


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--record", help="id of a published version (to create the new version)")
    parser.add_argument("--draft", help="id of an existing draft (instead of --record)")
    parser.add_argument("--version", help="version string, e.g. 1.3")
    parser.add_argument("--file", action="append", default=[], help="file to upload (repeat)")
    parser.add_argument("--notes", help="HTML file: the version notes (metadata 'notes')")
    parser.add_argument("--description", help="HTML file: the record description")
    parser.add_argument("--publish", action="store_true", help="publish the draft (cannot be undone)")
    parser.add_argument("--sandbox", action="store_true", help="use sandbox.zenodo.org")
    args = parser.parse_args()
    if bool(args.record) == bool(args.draft):
        sys.exit("give --record (new version) or --draft (existing draft)")
    files = [Path(f) for f in args.file]
    for f in files:
        if not f.is_file():
            sys.exit(f"No such file: {f}")

    z = Zenodo(read_token(), args.sandbox)
    draft = new_version_draft(z, args.record) if args.record else z.request("GET", f"/deposit/depositions/{args.draft}")
    draft_id = draft["id"]
    print(f"Draft {draft_id}: {draft['links'].get('html', '')}")

    if files:
        for old in draft.get("files", []):
            z.request("DELETE", old["links"]["self"])
            print(f"  removed {old['filename']}")
        bucket = draft["links"]["bucket"]
        for f in files:
            size = f.stat().st_size
            print(f"  uploading {f.name} ({size / 1e6:.1f} MB) ...", flush=True)
            with open(f, "rb") as fh:
                z.request("PUT", f"{bucket}/{f.name}", data=fh, content_type="application/octet-stream", length=size)

    metadata = dict(draft["metadata"])
    metadata["publication_date"] = datetime.date.today().isoformat()
    if args.version:
        metadata["version"] = args.version
    if args.notes:
        metadata["notes"] = Path(args.notes).read_text()
    if args.description:
        metadata["description"] = Path(args.description).read_text()
    draft = z.request("PUT", f"/deposit/depositions/{draft_id}", data={"metadata": metadata})
    names = [f["filename"] for f in draft.get("files", [])]
    print(f"  metadata: version {draft['metadata'].get('version')}, date {draft['metadata'].get('publication_date')}")
    print(f"  files: {names}")

    if args.publish:
        done = z.request("POST", f"/deposit/depositions/{draft_id}/actions/publish")
        print(f"Published: record {done['id']}, DOI {done.get('doi')}")
    else:
        print(f"Not published. Check the draft on Zenodo, then publish there or rerun with --draft {draft_id} --publish")


if __name__ == "__main__":
    main()
