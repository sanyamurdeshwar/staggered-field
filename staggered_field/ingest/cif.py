"""A small, tolerant CIF reader for MAGNDATA .mcif files.

Strict CIF parsers reject about 4% of MAGNDATA files because of damage in fields
we never use (a Windows-1252 dash in a journal volume, a curly quote in a
space-group name, an unclosed quote in an author list, an unclosed text block).
This reader repairs what it can, records every repair in ``warnings``, and
leaves it to the caller to be strict about the fields that matter.

Tag names are normalised so that DDL1 and DDLm spellings coincide:
lower case, and '.' -> '_' (so ``_atom_site_moment.crystalaxis_x`` and
``_atom_site_moment_crystalaxis_x`` are the same key).
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path

_QUOTE_FIX = str.maketrans({"’": "'", "‘": "'", "“": '"', "”": '"'})
_TAG_LINE = re.compile(r"^_[A-Za-z]")


def norm_tag(tag: str) -> str:
    return tag.lower().replace(".", "_")


@dataclass
class Token:
    text: str
    quoted: bool = False   # quoted strings and text fields are never keywords
    line: int = 0


@dataclass
class CifBlock:
    name: str = ""
    items: dict[str, str | None] = field(default_factory=dict)
    loops: list[dict[str, list[str]]] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)

    def get(self, *tags: str) -> str | None:
        """First present single-valued item among ``tags`` (any spelling)."""
        for t in tags:
            v = self.items.get(norm_tag(t))
            if v not in (None, "?", "."):
                return v
        return None

    def loop(self, *tags: str) -> dict[str, list[str]] | None:
        """The loop containing the first present tag among ``tags``."""
        for t in tags:
            key = norm_tag(t)
            for lp in self.loops:
                if key in lp:
                    return lp
        return None

    def column(self, *tags: str) -> list[str] | None:
        for t in tags:
            key = norm_tag(t)
            for lp in self.loops:
                if key in lp:
                    return lp[key]
        return None


def _tokenize(text: str, warnings: list[str]) -> list[Token]:
    tokens: list[Token] = []
    lines = text.splitlines()
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith(";"):                       # text field
            buf = [line[1:]]
            i += 1
            while i < len(lines) and not lines[i].startswith(";"):
                if _TAG_LINE.match(lines[i]):          # unclosed text field
                    warnings.append(f"line {i + 1}: unterminated text field closed before tag")
                    break
                buf.append(lines[i])
                i += 1
            else:
                i += 1                                 # skip closing ';'
            tokens.append(Token("\n".join(buf).strip(), quoted=True, line=i))
            continue
        j, n = 0, len(line)
        while j < n:
            c = line[j]
            if c.isspace():
                j += 1
            elif c == "#":
                break
            elif c in "'\"":
                k = j + 1
                while k < n and not (line[k] == c and (k + 1 == n or line[k + 1].isspace())):
                    k += 1
                if k >= n:
                    warnings.append(f"line {i + 1}: unterminated {c} string; took rest of line")
                    tokens.append(Token(line[j + 1:].rstrip(c).strip(), quoted=True, line=i))
                    j = n
                else:
                    tokens.append(Token(line[j + 1:k], quoted=True, line=i))
                    j = k + 1
            elif c == "[":                             # CIF 2 list, e.g. [1/2 0 0]
                k = line.find("]", j)
                k = n - 1 if k < 0 else k
                tokens.append(Token(line[j:k + 1], quoted=True, line=i))
                j = k + 1
                while j < n and line[j] == "]":        # e.g. '[1/2 -1/2 1/2]]'
                    warnings.append(f"line {i + 1}: extra ']' ignored")
                    j += 1
            else:
                k = j
                while k < n and not line[k].isspace():
                    k += 1
                if set(line[j:k]) == {"]"}:            # stray bracket, e.g. '[1/2 [1/2 1/2] ]'
                    warnings.append(f"line {i + 1}: stray ']' ignored")
                else:
                    tokens.append(Token(line[j:k], line=i))
                j = k
        i += 1
    return tokens


def _looks_numeric(text: str) -> bool:
    try:
        float(text.split("(")[0].replace("/", "e0/").split("/")[0])
        return True
    except ValueError:
        return False


def _is_keyword(tok: Token) -> bool:
    if tok.quoted:
        return False
    t = tok.text.lower()
    return tok.text.startswith("_") or t == "loop_" or t.startswith("data_")


def parse_cif_text(text: str) -> CifBlock:
    text = text.translate(_QUOTE_FIX)
    block = CifBlock()
    toks = _tokenize(text, block.warnings)
    i, n = 0, len(toks)
    while i < n:
        tok = toks[i]
        low = tok.text.lower()
        if not tok.quoted and low.startswith("data_"):
            if block.name and tok.text[5:] == block.name:
                block.warnings.append("repeated data block header merged")
            elif block.name:
                block.warnings.append(f"second data block {tok.text!r} ignored")
                break
            block.name = tok.text[5:]
            i += 1
        elif not tok.quoted and low == "loop_":
            i += 1
            tags = []
            while i < n and not toks[i].quoted and toks[i].text.startswith("_"):
                tags.append(norm_tag(toks[i].text))
                i += 1
            vtoks = []
            while i < n and not _is_keyword(toks[i]):
                vtoks.append(toks[i])
                i += 1
            vals = [t.text for t in vtoks]
            if tags:
                nt = len(tags)
                rows = {}
                for t in vtoks:
                    rows.setdefault(t.line, []).append(t.text)
                one_row_per_line = all(0 < len(r) <= nt and not _looks_numeric(r[0])
                                       for r in rows.values())
                if one_row_per_line and any(len(r) < nt for r in rows.values()):
                    # every line starts with a label, so each line is one row:
                    # pad rows that are missing trailing values
                    block.warnings.append(f"loop {tags[0]}: rows with missing values padded with '?'")
                    vals = [v for r in rows.values() for v in r + ["?"] * (nt - len(r))]
                elif len(vals) % nt:
                    block.warnings.append(
                        f"loop {tags[0]}: {len(vals)} values for {nt} tags; truncated")
                    vals = vals[: len(vals) - len(vals) % nt]
                block.loops.append({t: vals[k::nt] for k, t in enumerate(tags)})
        elif not tok.quoted and tok.text.startswith("_"):
            key = norm_tag(tok.text)
            if i + 1 < n and not _is_keyword(toks[i + 1]):
                val = toks[i + 1].text
                i += 2
            else:
                block.warnings.append(f"{tok.text} has no value")
                val = None
                i += 1
            if key in block.items:
                block.warnings.append(f"duplicate tag {tok.text}; kept first value")
            else:
                block.items[key] = val
        else:
            block.warnings.append(f"stray token {tok.text[:30]!r} ignored")
            i += 1
    return block


def read_cif(path: str | Path) -> CifBlock:
    raw = Path(path).read_bytes()
    text = raw.decode("utf-8", errors="replace").lstrip("﻿")
    block = parse_cif_text(text)
    if "�" in text:
        block.warnings.append("non-UTF-8 bytes replaced")
    return block
