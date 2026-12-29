"""Make a small offline --taxdump for a fixed list of sample taxids."""
import argparse
import hashlib
import json
from pathlib import Path
import stat


# Match Rust str::trim (Unicode White_Space). Python's default strip also
# removes U+001C through U+001F, which would survive in the copied rows.
FIELD_SPACE = (" \t\n\r\v\f\x85\xa0\u1680\u2000\u2001\u2002\u2003\u2004\u2005"
               "\u2006\u2007\u2008\u2009\u200a\u2028\u2029\u202f\u205f\u3000")


def local_path(value):
    if "://" in value or value.replace("\\", "/").startswith("//"):
        raise argparse.ArgumentTypeError("expected a local path")
    return Path(value)


def number(field, label="taxid", minimum=1):
    field = field.strip(FIELD_SPACE)
    if field.isascii() and field.isdecimal():
        value = int(field)
        if minimum <= value <= 0xffffffff:
            return value
    raise ValueError(f"invalid {label} {field!r}")


def stamp(path):
    try:
        info = path.stat()
    except FileNotFoundError:
        if not path.is_symlink():
            return None
        raise
    if not stat.S_ISREG(info.st_mode):
        raise ValueError(f"expected a regular file at {path}")
    return info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns


def scan(path, visit):
    digest = hashlib.sha256()
    rows = 0
    with path.open("rb") as stream:
        for rows, raw in enumerate(stream, 1):
            digest.update(raw)
            try:
                visit(raw.decode("utf-8"), raw)
            except (ValueError, IndexError) as error:
                raise ValueError(f"{path} line {rows} — {error}") from error
        return dict(rows=rows, bytes=stream.tell(), sha256=digest.hexdigest())


def subset(root, ids, output):
    files = {name: root / name for name in ("nodes.dmp", "names.dmp", "merged.dmp")}
    files["taxids"] = ids
    if output.exists() or output.is_symlink():
        raise ValueError(f"destination already exists at {output}")
    if output.name.lower() == "merged.dmp" and output.parent.samefile(root):
        raise ValueError("destination would replace the optional merged.dmp")
    before = {key: stamp(path) for key, path in files.items()}
    inputs = {}
    requested = set()
    inputs["taxids"] = scan(ids, lambda line, _: requested.add(number(line)))
    if not requested:
        raise ValueError("empty taxid list")

    merged = {}

    def merge(line, raw):
        fields = line.split("|", 2)
        if len(fields) < 2:
            raise ValueError("missing merged taxid")
        old, new = number(fields[0]), number(fields[1])
        if old in merged:
            raise ValueError(f"duplicate merged taxid {old}")
        merged[old] = (new, raw)

    if before["merged.dmp"] is not None:
        inputs["merged.dmp"] = scan(files["merged.dmp"], merge)

    # Keep only parent links for the full snapshot. Copy the original node
    # lines in a second verified pass, preserving ranks, codes and extra fields.
    parents = {}

    def node(line, _):
        fields = line.split("|", 8)
        if len(fields) < 8 or not fields[2].strip(FIELD_SPACE):
            raise ValueError("expected node, parent, rank, nuclear code and inheritance flag")
        key, parent = number(fields[0]), number(fields[1], "parent")
        number(fields[6], "nuclear code", 0)
        if fields[7].strip(FIELD_SPACE) not in ("0", "1"):
            raise ValueError("invalid nuclear code inheritance flag")
        if key in parents:
            raise ValueError(f"duplicate node {key}")
        if key == 1 and parent != 1:
            raise ValueError("root node 1 must be its own parent")
        parents[key] = parent

    inputs["nodes.dmp"] = scan(files["nodes.dmp"], node)
    links, keep, resolved = set(), set(), {}
    for original in sorted(requested):
        key = original
        seen = set()
        while key in merged:
            if key in seen:
                raise ValueError(f"cycle in merged IDs for taxid {original} at {key}")
            if key in parents:
                raise ValueError(f"taxid {key} is both merged and a current node")
            seen.add(key)
            links.add(key)
            key = merged[key][0]
        resolved[original] = key
        seen.clear()
        while key not in keep:
            if key in seen:
                raise ValueError(f"ancestry cycle for taxid {original} at {key}")
            if key not in parents or key in merged:
                raise ValueError(f"cannot resolve taxid {original}, missing or merged node {key}")
            seen.add(key)
            if key == 1:
                break
            key = parents[key]
        keep.update(seen)
    del parents

    rows = {"nodes.dmp": [], "names.dmp": []}
    if "merged.dmp" in inputs:
        rows["merged.dmp"] = [raw for key, (_, raw) in merged.items() if key in links]

    def copy_node(line, raw):
        if number(line.partition("|")[0]) in keep:
            rows["nodes.dmp"].append(raw)

    if scan(files["nodes.dmp"], copy_node) != inputs["nodes.dmp"]:
        raise ValueError("nodes.dmp changed during subsetting")

    named = set()

    def name(line, raw):
        fields = line.split("|", 4)
        key = number(fields[0])
        if key in keep:
            if len(fields) < 4 or not fields[3].strip(FIELD_SPACE):
                raise ValueError(f"missing name class for node {key}")
            if fields[3].strip(FIELD_SPACE) == "scientific name":
                if key in named or not fields[1].strip(FIELD_SPACE):
                    raise ValueError(f"empty or duplicate scientific name for node {key}")
                named.add(key)
                rows["names.dmp"].append(raw)

    inputs["names.dmp"] = scan(files["names.dmp"], name)
    for key, path in files.items():
        if before[key] != stamp(path):
            raise ValueError(f"input changed during subsetting at {path}")

    data = {key: b"".join(lines) for key, lines in rows.items()}
    outputs = {key: dict(rows=len(rows[key]), bytes=len(raw),
                         sha256=hashlib.sha256(raw).hexdigest())
               for key, raw in data.items()}
    report = dict(schema=1, taxdump=str(root), taxids=str(ids), inputs=inputs,
                  outputs=outputs, requested_count=len(requested),
                  resolved_count=len(set(resolved.values())), resolved=resolved)
    data["provenance.json"] = (json.dumps(report, indent=2, sort_keys=True) + "\n").encode()

    # Reserve an absent directory only after all validation. Exclusive files
    # never replace existing entries. Write the required node table last.
    output.mkdir(mode=0o700)
    for filename in reversed(data):
        with (output / filename).open("xb") as stream:
            stream.write(data[filename])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taxdump", type=local_path, required=True, help="local NCBI snapshot")
    parser.add_argument("--taxids", type=local_path, required=True,
                        help="text file with one positive taxid per line")
    parser.add_argument("-o", "--output", type=local_path, required=True, help="new directory")
    args = parser.parse_args()
    try:
        subset(args.taxdump, args.taxids, args.output)
    except (OSError, ValueError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
