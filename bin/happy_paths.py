"""Locate hap.py output files: flat (pipeline --outdir: <dir>/<id>.<ext>) or nested (<dir>/<id>/<id>.<ext>)."""
import os


def ids(d, ext):
    """Sorted ids (e.g. HG001_dv) that have a <id>.<ext> file in either layout."""
    found = set()
    for n in os.listdir(d):
        if n.endswith("." + ext) and "_" in n and "." not in n[: -len(ext) - 1]:
            found.add(n[: -len(ext) - 1])
        elif os.path.isdir(f"{d}/{n}") and os.path.exists(f"{d}/{n}/{n}.{ext}"):
            found.add(n)
    return sorted(found)


def path(d, id_, ext):
    flat = f"{d}/{id_}.{ext}"
    return flat if os.path.exists(flat) else f"{d}/{id_}/{id_}.{ext}"
