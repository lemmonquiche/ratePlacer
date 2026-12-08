"""Shared helpers for the simulation scripts (Python standard library only).

- Newick parsing and writing that keeps branch lengths exactly as written in the input file.
- ratePlacer node numbering (docs/file_formats.md, "Node numbering").
- FASTA/FASTQ reading (plain or gzipped; detected from the first byte, not the extension).
- Read-name parsing for reads written by sample_reads.py.
"""

import gzip
import sys


# ---------------------------------------------------------------------------
# Newick
# ---------------------------------------------------------------------------

class Node:
    __slots__ = ("name", "length", "children", "parent", "number", "comma")

    def __init__(self):
        self.name = ""          # tip label ("" for internal nodes)
        self.length = None      # branch length string as written, or None
        self.children = []
        self.parent = None
        self.number = None      # ratePlacer node number (1-based), set by number_nodes()
        self.comma = None       # index of the comma separating this node's children

    def is_tip(self):
        return not self.children

    def tips(self):
        """Tips below this node, in Newick (left-to-right) order."""
        if self.is_tip():
            return [self]
        out = []
        stack = [self]
        while stack:
            n = stack.pop()
            if n.is_tip():
                out.append(n)
            else:
                stack.extend(reversed(n.children))
        return out


def parse_newick(text):
    """Parse a single Newick tree. Internal node labels are read and discarded."""
    s = text.strip()
    if not s.endswith(";"):
        raise ValueError("Newick string does not end with ';'")
    s = s[:-1]
    pos = 0
    n = len(s)

    def read_label():
        nonlocal pos
        start = pos
        while pos < n and s[pos] not in ",():;":
            pos += 1
        return s[start:pos].strip()

    def read_length():
        nonlocal pos
        if pos < n and s[pos] == ":":
            pos += 1
            start = pos
            while pos < n and s[pos] not in ",();":
                pos += 1
            return s[start:pos].strip()
        return None

    def read_subtree(parent):
        nonlocal pos
        node = Node()
        node.parent = parent
        if pos < n and s[pos] == "(":
            pos += 1
            while True:
                node.children.append(read_subtree(node))
                if pos >= n:
                    raise ValueError("unbalanced parentheses in Newick string")
                if s[pos] == ",":
                    pos += 1
                    continue
                if s[pos] == ")":
                    pos += 1
                    break
                raise ValueError(f"unexpected character {s[pos]!r} at position {pos}")
            read_label()                    # internal node label or support value: dropped
        else:
            node.name = read_label()
            if not node.name:
                raise ValueError(f"empty tip label at position {pos}")
        node.length = read_length()
        return node

    root = read_subtree(None)
    if pos != n:
        raise ValueError(f"trailing characters after tree: {s[pos:]!r}")
    return root


def read_newick(path):
    with open(path) as fh:
        return parse_newick(fh.read())


def number_nodes(root):
    """Assign ratePlacer node numbers: tip k (k-th in Newick order) -> k; internal node whose
    separating comma is the c-th comma of the string -> n + c. Requires a binary tree."""
    tips = root.tips()
    ntip = len(tips)
    for k, t in enumerate(tips, start=1):
        t.number = k
    comma = 0

    def visit(node):
        nonlocal comma
        if node.is_tip():
            return
        if len(node.children) != 2:
            raise ValueError("tree is not strictly binary (a node has %d children)" % len(node.children))
        visit(node.children[0])
        comma += 1
        node.comma = comma
        node.number = ntip + comma
        visit(node.children[1])

    sys.setrecursionlimit(max(10000, 4 * ntip))
    visit(root)
    return tips


def write_newick(root, label=None):
    """Write the tree. `label(tip)` gives the tip label (default: tip name). Internal labels
    are never written. Branch lengths are written as in the input; the root's length is dropped."""
    label = label or (lambda t: t.name)

    def w(node):
        if node.is_tip():
            out = label(node)
        else:
            out = "(" + ",".join(w(c) for c in node.children) + ")"
        if node is not root and node.length is not None:
            out += ":" + node.length
        return out

    return w(root) + ";"


# ---------------------------------------------------------------------------
# Sequence files
# ---------------------------------------------------------------------------

def open_text(path):
    """Open a plain or gzipped text file for reading (detected from the magic bytes)."""
    with open(path, "rb") as fh:
        magic = fh.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt")
    return open(path, "r")


def open_out(path):
    """Open for writing; gzip if the name ends in .gz (no timestamp, so output is reproducible)."""
    if path.endswith(".gz"):
        return gzip.GzipFile(path, "wb", mtime=0)
    return open(path, "wb")


def read_fasta(path):
    """Yield (name, sequence). The name is the header up to the first whitespace."""
    name, chunks = None, []
    with open_text(path) as fh:
        for line in fh:
            line = line.rstrip("\r\n")
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0] if len(line) > 1 else ""
                chunks = []
            elif name is not None:
                chunks.append(line.strip())
    if name is not None:
        yield name, "".join(chunks)


def read_fastq(path):
    """Yield (name, sequence, quality). Assumes 4-line records."""
    with open_text(path) as fh:
        while True:
            head = fh.readline()
            if not head:
                return
            head = head.rstrip("\r\n")
            if not head:
                continue
            if not head.startswith("@"):
                raise ValueError(f"{path}: expected '@' header, got {head[:40]!r}")
            seq = fh.readline().rstrip("\r\n")
            fh.readline()
            qual = fh.readline().rstrip("\r\n")
            yield head[1:].split()[0], seq, qual


def sequence_format(path):
    """'fasta' or 'fastq', from the first non-empty line."""
    with open_text(path) as fh:
        for line in fh:
            if line.strip():
                return "fastq" if line.startswith("@") else "fasta"
    return "fasta"


def read_reads(path):
    """Yield (name, sequence, quality-or-None) from a FASTA or FASTQ file."""
    if sequence_format(path) == "fastq":
        yield from read_fastq(path)
    else:
        for name, seq in read_fasta(path):
            yield name, seq, None


# ---------------------------------------------------------------------------
# Read names
# ---------------------------------------------------------------------------

def parse_read_name(name):
    """Split a read name written by sample_reads.py, `<sample>_<start>_<index>`, into
    (sample, start). ART appends `-<n>` to the index (e.g. Sample_21_1043_7-1); that is fine."""
    parts = name.rsplit("_", 2)
    if len(parts) != 3:
        raise ValueError(f"read name {name!r} is not <sample>_<start>_<index>")
    try:
        start = int(parts[1])
    except ValueError:
        raise ValueError(f"read name {name!r}: start position {parts[1]!r} is not an integer")
    return parts[0], start


def read_true_assignment(path):
    """Read a true-assignment CSV (sample -> ratePlacer node of the sister branch).
    Accepts the `Name,Sibling` files written by true_assignment.py and the older
    `Name,Parent,Sibling` files used in the paper (only Sibling is used)."""
    out = {}
    with open(path) as fh:
        header = [h.strip() for h in fh.readline().strip().split(",")]
        if "Name" not in header or "Sibling" not in header:
            raise ValueError(f"{path}: header must contain Name and Sibling, got {header}")
        i_name, i_sib = header.index("Name"), header.index("Sibling")
        for line in fh:
            line = line.strip()
            if not line:
                continue
            f = [x.strip() for x in line.split(",")]
            out[f[i_name]] = f[i_sib]
    return out


def die(msg):
    sys.stderr.write("error: " + msg + "\n")
    sys.exit(1)
