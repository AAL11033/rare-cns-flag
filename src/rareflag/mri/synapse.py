"""Download BraTS data from Synapse.

Login is read by synapseclient itself, from ~/.synapseConfig (written by `synapse config`)
or the SYNAPSE_AUTH_TOKEN environment variable. This code never asks for, prints or
stores a token. Access to BraTS needs your own account, the BraTS data access form and
membership of the data access team; downloads fail with a 403 until that is granted.
"""

from __future__ import annotations

from pathlib import Path


def login():
    import synapseclient

    syn = synapseclient.Synapse(skip_checks=True, silent=True)
    try:
        syn.login(silent=True)
    except Exception as e:  # no config / bad token
        raise SystemExit(
            "Synapse login failed. In your own terminal, run `synapse config` and paste a personal "
            "access token from synapse.org (Account Settings > Personal Access Tokens, with View and "
            f"Download scopes). Details: {type(e).__name__}"
        ) from None
    return syn


def list_entity(entity: str, depth: int = 2) -> list[dict]:
    """List folders/files under a Synapse entity (to find the right IDs and sizes before downloading)."""
    syn = login()
    out = []

    def walk(parent, level):
        for child in syn.getChildren(parent, includeTypes=["folder", "file"]):
            row = {"id": child["id"], "name": child["name"], "type": child["type"].split(".")[-1], "level": level}
            if row["type"] == "FileEntity":
                try:
                    fh = syn.get(child["id"], downloadFile=False)
                    row["size_mb"] = round((fh.get("_file_handle", {}) or {}).get("contentSize", 0) / 1e6, 1)
                except Exception as e:
                    row["error"] = type(e).__name__
            out.append(row)
            if row["type"] == "Folder" and level + 1 < depth:
                walk(child["id"], level + 1)

    head = syn.get(entity, downloadFile=False)
    if head.concreteType.endswith("FileEntity"):
        return [{"id": entity, "name": head.name, "type": "FileEntity", "level": 0}]
    walk(entity, 0)
    return out


def download(entity: str, out_dir: str | Path) -> list[Path]:
    """Download a file or a whole folder (recursively) into out_dir; resumes files already present."""
    import synapseutils

    syn = login()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    files = synapseutils.syncFromSynapse(syn, entity, path=str(out_dir), ifcollision="keep.local")
    return [Path(f.path) for f in files]
